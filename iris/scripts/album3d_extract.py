#!/usr/bin/env python3
"""Visualisation data of one checkpoint per 3-D Album run (issue #170, 5.3/5.4), saved as .npz for album3d_render.py:

* per block on the first cell layer above the symmetry plane z = 0 (a meridian plane, the flow is axisymmetric): the
  in-plane box, its spacing, and rho, p, Mach, |grad rho| (in-plane), u_x, u_r and the axisymmetric divergence
  du/dx + dv/dy + v/y (the shock / expansion sensor);
* the line-of-sight shadowgraph, schlieren (|grad rho|) and schlieren_y (d rho / dy, a horizontal knife edge)
  (shadowgraph.py, along z).

Usage: album3d_extract.py OUTDIR CASE:RUNDIR:STEP [CASE:RUNDIR:STEP ...]   (needs h5py; runs where the checkpoints are)
"""

import re
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import shadowgraph as sg  # noqa: E402

GAMMA = 1.4
VARS = ("r", "ru", "rv", "rw", "rE")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
for spec in sys.argv[2:]:
    case, run, st = spec.split(":")
    run, st = Path(run), int(st)
    ngc = int(sg.read_ini(run)["grid"]["ngc"])
    los, ds, fields = [], [], {k: [] for k in ("rho", "p", "mach", "grad", "lap", "u", "v", "div")}
    for path in sorted(run.glob(f"*-{st:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                d = h5[f"{blk}-dxdydz"][()][::-1]
                lo = h5[f"{blk}-origin"][()][::-1] + ngc * d
                if abs(lo[2]) > 1e-12:
                    continue  # only the blocks on the symmetry plane z = 0
                q = np.stack([h5[f"{blk}-{v}"][()].transpose(2, 1, 0)[:, :, ngc] for v in VARS])  # [v, x, y] ghosts
                r = q[0]
                u, v = q[1] / r, q[2] / r
                u2 = (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / r**2
                p = (GAMMA - 1.0) * (q[4] - 0.5 * r * u2)
                mach = np.sqrt(u2 / (GAMMA * np.maximum(p, 1e-30) / r))
                ci = (slice(1, -1), slice(1, -1))
                ddx = lambda f: (f[2:, 1:-1] - f[:-2, 1:-1]) / (2 * d[0])  # noqa: E731
                ddy = lambda f: (f[1:-1, 2:] - f[1:-1, :-2]) / (2 * d[1])  # noqa: E731
                yc = lo[1] + (np.arange(r.shape[1]) - ngc + 0.5) * d[1]
                div = ddx(u) + ddy(v) + v[ci] / np.maximum(yc[None, 1:-1], 0.5 * d[1])
                grad = np.hypot(ddx(r), ddy(r))
                # the plane's Laplacian of the density (the shadowgraph of the meridian plane itself, no 1/r term)
                lap = ((r[2:, 1:-1] - 2 * r[1:-1, 1:-1] + r[:-2, 1:-1]) / d[0] ** 2
                       + (r[1:-1, 2:] - 2 * r[1:-1, 1:-1] + r[1:-1, :-2]) / d[1] ** 2)
                sl = (slice(ngc, -ngc), slice(ngc, -ngc))
                sl1 = (slice(ngc - 1, -(ngc - 1)), slice(ngc - 1, -(ngc - 1)))
                los.append(lo[:2].copy())
                ds.append(d[:2].copy())
                for k, f in (("rho", r[sl]), ("p", p[sl]), ("mach", mach[sl]), ("u", u[sl]), ("v", v[sl]),
                             ("grad", grad[sl1]), ("lap", lap[sl1]), ("div", div[sl1])):
                    fields[k].append(np.asarray(f, dtype=np.float32))
    xd = run / f"{case}-{st:09d}.xdmf"
    mm = re.search(r'<Time Value="([^"]+)"', xd.read_text()) if xd.exists() else None
    t = float(mm.group(1)) if mm else -1.0
    images = {}
    for kind in ("shadowgraph", "schlieren", "schlieren-y"):  # schlieren-y: the horizontal knife edge (figs. 257, 258)
        img, ext, _ = sg.image_of_run(run, st, kind, "z", [])
        images[kind.replace("-", "_")] = np.asarray(img, dtype=np.float32)
        images["extent"] = np.array(ext)
    obj = {k: np.array(v + [None], dtype=object)[:-1] for k, v in fields.items()}
    np.savez_compressed(out / f"{case}.npz", lo=np.array(los), d=np.array(ds), step=st, time=t, **obj, **images)
    print(case, st, t, len(los), "blocks on z = 0", images["shadowgraph"].shape, flush=True)
