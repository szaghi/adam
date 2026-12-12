#!/usr/bin/env python3
"""3-D volume views of the 3-D Album runs (figs. 257-261): the numerical schlieren |grad rho| rendered as a volume.

Three stages, the first two where the data are (the cluster: they read the checkpoints and the slices), the last on a
machine with a GPU (pyvista + VTK):

extract RUN CASE OUT [--spacing 64] [--procs 8]
    |grad rho| of the last 3-D checkpoint, each block at its own spacing (its ghost cells close the differences at its
    faces), max-pooled onto a uniform grid of spacing 1/--spacing calibres over the case's box (VOL below), aligned with
    the run's root grid so that the AMR spacings (powers of two of it) pool exactly: a block finer than the grid is
    reduced by its maximum over each grid cell (a thin shock keeps its peak), a coarser one is repeated. The runs are
    quarter domains (y, z >= 0, the planes through the axis are walls), stored as such: OUT/CASE-g-STEP.npz (float16).
    (The checkpoints are written every 500 steps: 23-42 per run, too few for a transient: the transients come from the
    slices.)
slices RUN CASE OUT [--frames 240]
    |grad rho| of the meridian slices (the plates' animation frames, album3d_frames.py: --frames slices nearest to
    equal times), in the meridian plane (d/dx, d/dr), max-pooled onto the same grid in (x, r): OUT/CASE-slices.npz. The
    renderer revolves each about the axis: exact for an axisymmetric flow (the shocks, the fans), the wake's unsteady
    3-D structures become rings (album3d_frames.py's --check measured it: correlation 0.78 in fig. 259's wake core).
render CASE DATA OUTDIR [--body STL] [--stills] [--orbit] [--transient-axi] [--hq]
    the volume: the field blurred by 0.65 grid cells, normalised by its 99.8th percentile on the last checkpoint, log
    scaled (log(1 + 20 g) / log 21), 8 bits, mirrored to the full revolution, faded out over the box's last 0.6 calibre
    (no flat cap where the data stop), the immersed boundary's stair-stepped skin (2.5 cells around the body) removed;
    an opacity ramp with five narrow bands (contour-like layers) and soft gradient shading; magma on white; the STL
    body opaque; the bow shock opened by a 90 deg wedge towards the camera, applied to the bow shock's band only (the
    outermost strong sheet of the meridian plane, +-0.3 calibre), every other structure whole.
    --stills: OUTDIR/fig-NNN-3d-front.png and -3d-rear.png (2700 x 1560 with --hq, half a cell per ray sample at
    --hq a quarter); --orbit: OUTDIR/fig-NNN-3d-orbit.mp4, a 360 deg turn from the rear view (240 frames, 24 fps);
    --transient-axi: OUTDIR/fig-NNN-3d-axi-{front,rear}.mp4 from the revolved slices (240 frames).

Usage: album3d_volume.py extract|slices|render ...   (extract and slices: numpy and h5py; render: pyvista, ffmpeg)
"""

from __future__ import annotations

import argparse
import configparser
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# the cases: the body's base flag (make_album3d.py --base), the box's x range (calibres from the tip; the last 0.6 fades
# out), its radius (the runs' quarter domains reach r = 5); the cameras scale with the box
VOL = {
    "fig257": dict(base=True, x=(-0.4, 6.6)),
    "fig258": dict(base=True, x=(-0.8, 4.6)),
    "fig259": dict(base=True, x=(-0.2, 6.6)),
    "fig260": dict(base=False, x=(-0.4, 8.1)),
    "fig261": dict(base=True, x=(-0.4, 9.45)),
}
RMAX = 4.6
GAMMA_LOG = 20.0


def read_ini(run: Path) -> configparser.ConfigParser:
    """The run's input (the first .ini of the run's directory)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",))
    ini.read(sorted(run.glob("*.ini"))[0])
    return ini


def grid_of(run: Path, case: str, spacing: float):
    """The box's grid: its lower corner aligned with the root grid (emin + k s), its shape."""
    ini = read_ini(run)
    emin = np.array([float(ini["grid"][f"emin_{a}"]) for a in "xyz"])
    x0, x1 = VOL[case]["x"]
    lo = np.array([emin[0] + np.floor((x0 - emin[0]) / spacing) * spacing, emin[1], emin[2]])
    n = np.array([int(np.ceil((x1 - lo[0]) / spacing)), int(np.ceil((RMAX - lo[1]) / spacing)),
                  int(np.ceil((RMAX - lo[2]) / spacing))])
    return lo, n, int(ini["grid"]["ngc"])


def checkpoint_steps(run: Path, case: str) -> list[int]:
    """The steps of the 3-D checkpoints."""
    pat = re.compile(rf"^{case}-(\d{{9}})-proc\d+\.h5$")
    return sorted({int(m.group(1)) for p in run.iterdir() for m in [pat.match(p.name)] if m})


def time_of(run: Path, case: str, step: int) -> float:
    """A checkpoint's time (its XDMF)."""
    xd = run / f"{case}-{step:09d}.xdmf"
    m = re.search(r'<Time Value="([^"]+)"', xd.read_text()) if xd.exists() else None
    return float(m.group(1)) if m else float("nan")


def pool_file(args):
    """The max-pooled |grad rho| of one checkpoint file's blocks on the box's grid (a local array)."""
    path, lo, n, s, ngc = args
    import h5py

    G = np.zeros(n, np.float32)
    with h5py.File(path, "r") as h5:
        for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
            d = h5[f"{blk}-dxdydz"][()][::-1]
            o = h5[f"{blk}-origin"][()][::-1]
            r = h5[f"{blk}-r"][()].transpose(2, 1, 0).astype(np.float64)
            g = np.sqrt(sum(np.gradient(r, d[a], axis=a) ** 2 for a in range(3)))[ngc:-ngc, ngc:-ngc, ngc:-ngc]
            blo = o + ngc * d
            q = s / d[0]
            if q >= 1.0 - 1e-9:  # finer than the grid (or equal): the maximum over each grid cell
                k = int(round(q))
                m = np.array(g.shape) // k
                g = g[: m[0] * k, : m[1] * k, : m[2] * k].reshape(m[0], k, m[1], k, m[2], k).max(axis=(1, 3, 5))
            else:  # coarser: each cell repeated over the grid cells it covers
                k = int(round(1.0 / q))
                g = g.repeat(k, 0).repeat(k, 1).repeat(k, 2)
            off = np.round((blo - lo) / s).astype(int)
            t0 = np.maximum(off, 0)
            t1 = np.minimum(off + np.array(g.shape), n)
            if np.any(t1 <= t0):
                continue
            src = tuple(slice(t0[a] - off[a], t1[a] - off[a]) for a in range(3))
            dst = tuple(slice(t0[a], t1[a]) for a in range(3))
            G[dst] = np.maximum(G[dst], g[src].astype(np.float32))
    return G


def extract(a) -> int:
    """|grad rho| of the 3-D checkpoints on the box's grid."""
    from multiprocessing import Pool

    s = 1.0 / a.spacing
    lo, n, ngc = grid_of(a.run, a.case, s)
    steps = checkpoint_steps(a.run, a.case)[-1:]
    a.out.mkdir(parents=True, exist_ok=True)
    with Pool(a.procs) as pool:
        for st in steps:
            out = a.out / f"{a.case}-g-{st:09d}.npz"
            if out.exists():
                continue
            files = sorted(a.run.glob(f"{a.case}-{st:09d}-proc*.h5"))
            G = np.zeros(n, np.float32)
            for Gl in pool.imap_unordered(pool_file, [(f, lo, n, s, ngc) for f in files]):
                np.maximum(G, Gl, out=G)
            np.savez_compressed(out, g=G.astype(np.float16), lo=lo, s=s, step=st, time=time_of(a.run, a.case, st))
            print(f"{a.case} step {st} (t {time_of(a.run, a.case, st):.4f}): {len(files)} files, grid {tuple(n)}, "
                  f"max {float(G.max()):.3f} -> {out.name}", flush=True)
    return 0


def slices(a) -> int:
    """|grad rho| of the meridian slices nearest to equal times, pooled onto the box's grid in (x, r)."""
    import album3d_frames as fr

    s = 1.0 / a.spacing
    lo, n, _ = grid_of(a.run, a.case, s)
    pat = re.compile(r"-slice_01-(\d{9})\.mat$")
    files = sorted((int(pat.search(p.name).group(1)), p) for p in a.run.glob(f"{a.case}-slice_01-*.mat"))
    its, ts = fr.times(a.run, a.case)
    st = np.array([f[0] for f in files])
    tf = np.interp(st, its, ts)
    want = tf[-1] * np.arange(1, a.frames + 1) / a.frames
    pick = [int(np.argmin(np.abs(tf - w))) for w in want]
    out = np.zeros((len(pick), n[0], n[1]), np.float16)
    for f, i in enumerate(pick):
        x, r, rho = fr.read_slice(files[i][1])
        gx, gr = np.gradient(rho, x[1] - x[0], r[1] - r[0])
        g = np.hypot(gx, gr)
        ix = np.floor((x - lo[0]) / s).astype(int)
        ir = np.floor(r / s).astype(int)
        okx, okr = (ix >= 0) & (ix < n[0]), (ir >= 0) & (ir < n[1])
        G = np.zeros((n[0], n[1]), np.float32)
        ii, jj = np.meshgrid(ix[okx], ir[okr], indexing="ij")
        np.maximum.at(G, (ii.ravel(), jj.ravel()), g[np.ix_(okx, okr)].ravel().astype(np.float32))
        out[f] = G
    np.savez_compressed(a.out / f"{a.case}-slices.npz", g=out, lo=lo, s=s, steps=st[pick], times=tf[pick])
    print(f"{a.case}: {len(pick)} frames ({len(set(pick))} distinct slices of {len(files)}), grid ({n[0]}, {n[1]}), "
          f"t {tf[pick[0]]:.3f} .. {tf[pick[-1]]:.3f}", flush=True)
    return 0


def main() -> int:
    """The stages."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("run", type=Path)
    e.add_argument("case", choices=sorted(VOL))
    e.add_argument("out", type=Path)
    e.add_argument("--spacing", type=int, default=64)
    e.add_argument("--procs", type=int, default=8)
    sl = sub.add_parser("slices")
    sl.add_argument("run", type=Path)
    sl.add_argument("case", choices=sorted(VOL))
    sl.add_argument("out", type=Path)
    sl.add_argument("--frames", type=int, default=240)
    sl.add_argument("--spacing", type=int, default=64)
    r = sub.add_parser("render")
    r.add_argument("case", choices=sorted(VOL))
    r.add_argument("data", type=Path)
    r.add_argument("outdir", type=Path)
    r.add_argument("--body", type=Path, default=None)
    r.add_argument("--stills", action="store_true")
    r.add_argument("--orbit", action="store_true")
    r.add_argument("--transient-axi", action="store_true")
    r.add_argument("--hq", action="store_true")
    a = ap.parse_args()
    if a.cmd == "extract":
        return extract(a)
    if a.cmd == "slices":
        return slices(a)
    import album3d_volume_render as vr

    return vr.render(a)


if __name__ == "__main__":
    sys.exit(main())
