#!/usr/bin/env python3
"""Measure the time-step dependence of PRISM's fWLayer against the continuum transmission (issue #134, 2.5, D9).

Why: the fWLayer damps the returning characteristic of the tangential D, B (the wave that travels away from the
layer's face; the wave that travels toward the face is kept). Before #134 it multiplied it by f(x) <= 1 once per step,
so the damping per unit time grew as 1/dt. It is now a relaxation with the time tau: over SELAH's flow sub-step h the
factor is f**(h/tau), composed with the field step by the Lie splitting. A wave that crosses the layer from x to its
inner edge is then multiplied, in the continuum, by T(x) = exp(int ln f dx' / (c tau)), whatever dt.

The pulse starts inside the layer and leaves it inward, so no face takes part. With u0(x) the energy density of the
first checkpoint (after the t0 projection), the absorbed energy fraction A = 1 - E(t_end)/E(0) of the continuum is

    A_exact = 1 - sum u0 T^2 / sum u0.

Criteria, fixed before the runs:
1. every A of the -x runs is in (0, 1];
2. the +x control: |A| <= 1e-5 (the layer leaves the wave that travels toward its face unchanged);
3. `relax` (tau fixed): |A(dt) - A(dt/2)| / |A(dt/2) - A(dt/4)| >= 1.8 (first order);
4. `filter` (tau = dt, the former filter): the same ratio < 1.8;
5. `relax`: |A(dt/4) - A_exact| <= 2 % of A_exact.

Usage:
    fwl_relaxation.py <out>                                     (the run directories written by run.sh)
    fwl_relaxation.py --figure <docs/public/prism> <out>/results.json

Writes <out>/results.json; exit status 0 when every criterion holds.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

MU0, EPS0 = 1.256637e-6, 8.854187e-12  # PRISM's constants (adam_prism_parameters)
C0 = 1.0 / math.sqrt(MU0 * EPS0)
NGC = 3
CFLS = ("0.125", "0.0625", "0.03125")
X_FACE, WIDTH, DX = 0.1, 0.1, 1.0e-3  # the +x face, the layer width, the cell [m]
MIN_RATIO, MAX_CONTROL, MAX_EXACT = 1.8, 1.0e-5, 0.02


def profile(work: Path, which: str):  # noqa: ANN201
    """x and the electromagnetic energy of each x slab, first (step 0) or last checkpoint, every rank and block."""
    import h5py
    import numpy as np

    files = [p for p in work.glob("fwl_relaxation-*-proc*.h5") if "restart" not in p.name]
    if not files:
        sys.exit(f"fwl_relaxation: no checkpoint in {work}")
    steps = sorted({int(p.name.split("-")[1]) for p in files})
    step = steps[0] if which == "first" else steps[-1]
    if which == "first" and step != 0:
        sys.exit(f"fwl_relaxation: {work} has no checkpoint at step 0")
    cut = (slice(NGC, -NGC),) * 3
    slabs: dict[float, float] = {}
    for path in (p for p in files if int(p.name.split("-")[1]) == step):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                dens = sum(h5[f"{blk}-{v}"][()][cut] ** 2 for v in ("Dx", "Dy", "Dz")) / EPS0
                dens = dens + sum(h5[f"{blk}-{v}"][()][cut] ** 2 for v in ("Bx", "By", "Bz")) / MU0
                e = 0.5 * dens.sum(axis=(0, 1)) * float(np.prod(dxyz))
                for i, v in enumerate(e):
                    x = round(float(origin[0] + (i + NGC + 0.5) * dxyz[0]), 9)
                    slabs[x] = slabs.get(x, 0.0) + float(v)
    xs = np.array(sorted(slabs))
    return xs, np.array([slabs[x] for x in xs])


def ln_f(x: float) -> float:
    """ln f of compute_fwl_factor at x (100 cells, so f_i = 25; the distance is from the boundary-cell centre)."""
    if x < X_FACE - WIDTH:
        return 0.0
    r = max(0.0, min(1.0, (X_FACE - 0.5 * DX - x) / WIDTH))
    return math.log(math.log10(r * (10.0**25 - 1.0) + 1.0) / 25.0) if r > 0.0 else -math.inf


def exact(xs, u0, tau: float) -> float:  # noqa: ANN001
    """The absorbed fraction of the continuum: T(x) integrated with 200 midpoints per cell."""
    n = 200
    kept = 0.0
    for x, u in zip(xs, u0, strict=True):
        length = x - (X_FACE - WIDTH)
        integral = 0.0
        if length > 0.0 and u > 0.0:
            m = max(1, int(round(length / DX * n)))
            integral = sum(ln_f((X_FACE - WIDTH) + (j + 0.5) * length / m) for j in range(m)) * length / m
        kept += u * (math.exp(2.0 * integral / (C0 * tau)) if integral > -math.inf else 0.0)
    return float(1.0 - kept / float(u0.sum()))


def measure(out: Path) -> dict:
    res: dict = {}
    for kind in ("relax", "filter"):
        absorbed, oracle = [], []
        for c in CFLS:
            work = out / f"{kind}-{c}"
            xs, u0 = profile(work, "first")
            absorbed.append(1.0 - float(profile(work, "last")[1].sum()) / float(u0.sum()))
            oracle.append(exact(xs, u0, json.loads((work / "tau.json").read_text())["tau"]))
        d1, d2 = abs(absorbed[0] - absorbed[1]), abs(absorbed[1] - absorbed[2])
        res[kind] = {"cfl": list(CFLS), "absorbed": absorbed, "exact": oracle, "differences": [d1, d2],
                     "ratio": d1 / d2 if d2 > 0.0 else float("inf")}
    u0, u1 = profile(out / "control-0.125", "first")[1], profile(out / "control-0.125", "last")[1]
    res["control"] = {"absorbed": 1.0 - float(u1.sum()) / float(u0.sum())}
    r, f = res["relax"], res["filter"]
    criteria = {
        "1 sane": all(0.0 < a <= 1.0 for k in (r, f) for a in k["absorbed"]),
        "2 control": abs(res["control"]["absorbed"]) <= MAX_CONTROL,
        "3 relax first order": r["ratio"] >= MIN_RATIO,
        "4 filter not": f["ratio"] < MIN_RATIO,
        "5 relax to the continuum": abs(r["absorbed"][2] - r["exact"][2]) <= MAX_EXACT * r["exact"][2],
    }
    res["criteria"] = {k: bool(v) for k, v in criteria.items()}
    return res


def figure(results: Path, docs: Path) -> None:
    """The absorbed energy against dt: relaxation flow, former filter, continuum (light and dark)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "docs" / "scripts"))
    from figure_theme import theme

    res = json.loads(results.read_text())
    docs.mkdir(parents=True, exist_ok=True)
    h = [1.0, 0.5, 0.25]
    for name in ("light", "dark"):
        with (
            matplotlib.rc_context({"figure.facecolor": "#f3ede1", "savefig.facecolor": "#f3ede1", "font.size": 8.0}),
            theme(name),
        ):
            fig, ax = plt.subplots(figsize=(4.6, 3.2), layout="constrained")
            ax.plot(h, res["relax"]["absorbed"], marker="o", label=r"relaxation flow, $\tau$ fixed")
            ax.plot(h, res["filter"]["absorbed"], marker="s", label=r"former filter ($\tau = \Delta t$)")
            ax.axhline(res["relax"]["exact"][2], color="0.4", ls="--", lw=0.8, label=r"continuum, $\tau$ fixed")
            ax.set_xscale("log", base=2)
            ax.set_xlabel(r"$\Delta t / \Delta t_0$ (CFL 0.125, 0.0625, 0.03125)")
            ax.set_ylabel("absorbed energy fraction")
            ax.grid(True, which="major")
            ax.legend(fontsize=6.5)
            fig.savefig(docs / "fwl-relaxation.png", dpi=150)  # theme("dark") saves fwl-relaxation-dark.png
            plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("path", type=Path)
    ap.add_argument("--figure", type=Path, metavar="DOCS_DIR")
    args = ap.parse_args()
    if args.figure:
        figure(args.path, args.figure)
        return 0
    res = measure(args.path)
    (args.path / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    for kind in ("relax", "filter"):
        r = res[kind]
        print(f"{kind:6s} absorbed {', '.join(f'{x:.8f}' for x in r['absorbed'])}  continuum "
              f"{', '.join(f'{x:.6f}' for x in r['exact'])}  differences {r['differences'][0]:.3e} "
              f"{r['differences'][1]:.3e}  ratio {r['ratio']:.3f}")
    print(f"control (+x) absorbed {res['control']['absorbed']:.3e}")
    for k, v in res["criteria"].items():
        print(f"{'PASS' if v else 'FAIL'} [{k}]")
    return 0 if all(res["criteria"].values()) else 1


if __name__ == "__main__":
    sys.exit(main())
