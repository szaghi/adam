#!/usr/bin/env python3
"""Measure the rotating magnetic field of the paper's cavity (issue #142, Part D).

* The field at the centre: PRISM's history of B at the centre of the domain (its sample point), against the Biot-Savart
  field of the four rectangular coils (thin wires) at that point, with the currents of the run, I(t) = A g(t) cos(omega (t -
  t_d) + phase), g = 10 s^3 - 15 s^4 + 6 s^5, s = min(1, t / t_d). After the switch-on (t >= t_d):
  max |B - B_BS| / max |B_BS| for B_x and B_y.
* max |div B| of the divergence history, all times, beside max |B| at the centre over the cell size (the size a
  divergence at truncation level would have).
* the mid-plane z = 0 slice of B at the four phases (t = 10, 11, 12, 13 ns), kept as slices.npz for the figure.

Criteria, fixed before the run: centre within 2 % on both components; max |div B| <= 1e-10 T/m; the wavelength (1.2 m) is
several times the cavity, so the Biot-Savart field misses retardation and the images in the walls.

Usage: rmf_cavity.py <work>      writes <work>/results.json and <work>/slices.npz; exit status 0 when the criteria hold.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

MU0 = 4.0e-7 * math.pi
A0, FREQ, TD = 99.5, 250.0e6, 1.0e-8
LX, LZ, OFF = 0.05, 0.10, 0.03  # rectangle sides in its plane (lateral, axial z), distance of its centre from the axis
PHASE_Y, PHASE_X = -90.0, 0.0  # degrees of the coils facing y and x
TIMES = (1.0e-8, 1.1e-8, 1.2e-8, 1.3e-8)
NGC = 3
MAX_CENTRE, MAX_DIV = 0.02, 1.0e-10


def segment(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return B at p of a unit current along the straight segment a -> b (Biot-Savart)."""
    l1, l2 = p - a, p - b
    e = (b - a) / np.linalg.norm(b - a)
    cross = np.cross(e, l1)
    d2 = float(np.dot(cross, cross))
    if d2 == 0.0:
        return np.zeros(3)
    return MU0 / (4.0 * math.pi) * (np.dot(e, l1) / np.linalg.norm(l1) - np.dot(e, l2) / np.linalg.norm(l2)) * cross / d2


def coils(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return B at p of unit currents in the pair facing y (first) and in the pair facing x: each rectangle of normal +y or +x."""
    out = []
    for axis in (1, 0):
        tot = np.zeros(3)
        u = np.zeros(3)
        w = np.array([0.0, 0.0, 1.0])
        u[1 - axis if axis == 1 else 1] = 1.0  # lateral direction: x for the y-facing pair, y for the x-facing pair
        n = np.zeros(3)
        n[axis] = 1.0
        for s in (OFF, -OFF):
            c = s * n
            pts = [c + 0.5 * LX * a * u + 0.5 * LZ * b * w for a, b in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
            f = sum(segment(p, pts[k], pts[(k + 1) % 4]) for k in range(4))
            if np.dot(f, n) < 0.0:  # orient the loop along its normal
                f = -f
            tot += f
        out.append(tot)
    return out[0], out[1]


def current(t: np.ndarray, phase: float) -> np.ndarray:
    s = np.clip(t / TD, 0.0, 1.0)
    return A0 * (10.0 * s**3 - 15.0 * s**4 + 6.0 * s**5) * np.cos(2.0 * math.pi * FREQ * (t - TD) + math.radians(phase))


def read_history(path: Path) -> np.ndarray:
    rows = [[float(v) for v in ln.split()] for ln in path.read_text().splitlines() if ln.strip() and ln.lstrip()[0] in "+-0123456789"]
    return np.array(rows)


def slices(work: Path) -> dict[str, np.ndarray]:
    """Return B on the cell plane nearest z = 0 of the checkpoints at the four phases."""
    import h5py

    out: dict[str, np.ndarray] = {}
    files = [p for p in work.glob("rmf_cavity-*-proc*.h5") if "restart" not in p.name]
    by_step: dict[int, list[Path]] = {}
    for p in files:
        by_step.setdefault(int(p.name.split("-")[-2]), []).append(p)
    for step in sorted(by_step):
        t = step * 1.0e-12
        if not any(abs(t - tt) < 1.0e-13 for tt in TIMES):
            continue
        cells: dict[tuple[float, float], tuple[float, float, float]] = {}
        for path in by_step[step]:
            with h5py.File(path, "r") as h5:
                for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                    d = h5[f"{blk}-dxdydz"][()][::-1]
                    o = h5[f"{blk}-origin"][()][::-1] + NGC * d
                    b = {c: h5[f"{blk}-{c}"][()][(slice(NGC, -NGC),) * 3] for c in ("Bx", "By", "Bz")}
                    nz, ny, nx = b["Bx"].shape
                    zc = o[2] + (np.arange(nz) + 0.5) * d[2]
                    if zc.min() > 0.5 * d[2] or zc.max() < 0.5 * d[2]:
                        continue
                    k = int(np.argmin(np.abs(zc - 0.5 * d[2])))
                    for j in range(ny):
                        for i in range(nx):
                            cells[round(o[0] + (i + 0.5) * d[0], 9), round(o[1] + (j + 0.5) * d[1], 9)] = tuple(float(b[c][k, j, i]) for c in ("Bx", "By", "Bz"))
        xs = np.array(sorted({c[0] for c in cells}))
        ys = np.array(sorted({c[1] for c in cells}))
        f = np.full((3, len(ys), len(xs)), np.nan)
        ix, iy = {x: i for i, x in enumerate(xs)}, {y: j for j, y in enumerate(ys)}
        for (x, y), v in cells.items():
            f[:, iy[y], ix[x]] = v
        out[f"b_{step}"], out["x"], out["y"] = f, xs, ys
    return out


def main() -> int:
    work = Path(sys.argv[1])
    h = read_history(next(work.glob("*-magnetic_field_at_center_domain.dat")))
    t, p = h[:, 2], h[0, 6:9]
    by_unit, bx_unit = coils(p)
    ref = np.outer(current(t, PHASE_Y), by_unit) + np.outer(current(t, PHASE_X), bx_unit)
    late = t >= TD
    scale = float(np.abs(ref[late][:, :2]).max())
    err = {c: float(np.abs(h[late, 3 + i] - ref[late, i]).max()) / scale for i, c in enumerate(("Bx", "By"))}
    dv = read_history(next(work.glob("*-divergence_history.dat")))
    head = next(ln for ln in next(work.glob("*-divergence_history.dat")).read_text().splitlines() if "VARIABLES" in ln)
    names = head.replace('"', " ").split()
    sl = slices(work)
    np.savez_compressed(work / "slices.npz", **sl)
    res = {"sample_point": p.tolist(), "B0_biot_savart": scale, "centre_error": err, "divergence_header": names,
           "divergence_columns_max": np.abs(dv).max(axis=0).tolist(), "phases": sorted(k for k in sl if k.startswith("b_")),
           "history": {"t": t[:].tolist(), "Bx": h[:, 3].tolist(), "By": h[:, 4].tolist(), "Bx_ref": ref[:, 0].tolist(), "By_ref": ref[:, 1].tolist()},
           "divergence": dv.tolist()}
    cols = [n for n in names if n not in ("%VARIABLES=", "VARIABLES=")]
    col = cols.index("B_divergence") if "B_divergence" in cols else None
    ok = {"centre": max(err.values()) <= MAX_CENTRE, "phases": len(res["phases"]) == 4}
    if col is not None:
        res["max_divb"] = float(np.abs(dv[:, col]).max())
        ok["divergence"] = res["max_divb"] <= MAX_DIV
    res["criteria"] = {k: bool(v) for k, v in ok.items()}
    (work / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"rmf-cavity: |B| reference at the centre {scale:.5e} T, error after the switch-on Bx {err['Bx']:.4f}, By {err['By']:.4f}"
          f" (relative to it), max |div B| {res.get('max_divb', float('nan')):.3e}, phases {len(res['phases'])}")
    for k, v in ok.items():
        print(f"{'PASS' if v else 'FAIL'} [{k}]")
    return 0 if all(ok.values()) and col is not None else 1


if __name__ == "__main__":
    sys.exit(main())
