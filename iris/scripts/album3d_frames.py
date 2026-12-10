#!/usr/bin/env python3
"""Animation frames of the 3-D Album runs (IRIS figs. 259 and 261) from FLUME's meridian slices, numpy only (it runs
where the slices are).

The flow is axisymmetric, so the line-of-sight shadowgraph across the axis is the Abel projection of the meridian
plane's Laplacian of the density, L = rho_xx + rho_rr + rho_r / r:
    I(x, y) = sum over the shells r_k > |y| of L(x, r_k) times the chord of the shell at height y,
    the chord 2 (sqrt(r_out^2 - y^2) - sqrt(r_in^2 - y^2)),
on the slice's uniform (x, r) lattice (the slice: `[slice_1]` of make_album3d.py --slices, z = dz/2 at the finest
spacing; the file: 4 int32 ni, nj, nk, nvar, then per point 3 coordinates and the conservative variables, i fastest).
Each frame is styled as the plate (album3d_render.py): grey film, grain, vignette, the body black, the photograph's
window, no text; written as an 8-bit grey PNG (zlib, no matplotlib).
The schlieren plates (figs. 257 and 258, a horizontal knife edge: album3d_geometry.PLATES kind "schlieren_y") take the
line-of-sight integral of d rho / dy, which is the y-derivative of the Abel projection of the density itself:
    I(x, y) = d/dy sum over the shells r_k > |y| of (rho(x, r_k) - rho_far) times the chord,
odd about the axis (the two halves of the picture in opposite shades); rho_far is the slice's upstream top corner.

The frames: the N slices nearest to the equal times k t_max / N (k = 1..N), the times from the residuals log.
--check NPZ compares the projection of the last slice with the line-of-sight shadowgraph of album3d_extract.py's NPZ
(the last checkpoint), over the fluid of the window: the two images normalised and blurred by two cells of the coarser
one (a second derivative of two discretisations differs mostly at the grid scale), their correlation against
--check-tol (0.95), the relative L2 reported. With --base the wake core behind the base (r < 1.6 calibre radii = 0.8)
is reported apart and not gated: the projection assumes an axisymmetric flow, and the wake's unsteady 3-D structures
are not (fig. 259 at t = 8.70: 0.992 ahead of the base, 0.994 behind it outside the core, 0.778 in the core, which holds
92 % of the image's energy); there the frames show the meridian plane's structures revolved about the axis.

Usage: album3d_frames.py RUN CASE OUTDIR [--frames 240] [--base] [--width 1600] [--check NPZ]
"""

import argparse
import re
import struct
import sys
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import album3d_geometry as geo  # noqa: E402


def read_slice(path: Path):
    """x (ni), r (nj) and the density [ni, nj] of a meridian slice."""
    raw = path.read_bytes()
    ni, nj, nk, nv = np.frombuffer(raw[:16], dtype=np.int32)
    d = np.frombuffer(raw[16:], dtype=np.float64).reshape(nk, nj, ni, nv)[0]
    return d[0, :, 0].copy(), d[:, 0, 1].copy(), d[:, :, 3].T.copy()


def times(run: Path, case: str):
    """Steps and times of the residuals log, increasing: a restarted run appends to the log from its restart step, so
    the steps between that and the stop are listed twice (the later entry is kept)."""
    rows = {}
    for ln in (run / f"{case}-residuals.dat").read_text().splitlines():
        p = ln.split()
        if p and p[0].lstrip("+").isdigit():
            rows[int(p[0])] = float(p[1])
    its = np.array(sorted(rows))
    return its, np.array([rows[i] for i in its])


def abel_matrix(r: np.ndarray) -> np.ndarray:
    """A[j, k]: the chord of the shell k at height r_j (uniform r, shell edges halfway)."""
    dr = r[1] - r[0]
    ri, ro = np.maximum(r - 0.5 * dr, 0.0), r + 0.5 * dr
    y = r[:, None]
    return 2.0 * (np.sqrt(np.maximum(ro[None, :] ** 2 - y**2, 0.0)) - np.sqrt(np.maximum(ri[None, :] ** 2 - y**2, 0.0)))


def laplacian_axi(rho: np.ndarray, x: np.ndarray, r: np.ndarray) -> np.ndarray:
    """rho_xx + rho_rr + rho_r / r on the (x, r) lattice, the axis by symmetry (rho(-r) = rho(r))."""
    dx, dr = x[1] - x[0], r[1] - r[0]
    p = np.concatenate([rho[:, :1][:, ::-1], rho, rho[:, -1:]], axis=1)  # the mirror at the axis, a copy at the top
    p = np.concatenate([p[:1], p, p[-1:]], axis=0)
    rxx = (p[2:, 1:-1] - 2 * p[1:-1, 1:-1] + p[:-2, 1:-1]) / dx**2
    rrr = (p[1:-1, 2:] - 2 * p[1:-1, 1:-1] + p[1:-1, :-2]) / dr**2
    rr = (p[1:-1, 2:] - p[1:-1, :-2]) / (2 * dr)
    return rxx + rrr + rr / r[None, :]


def projection(rho, x, r, amat, kind="shadowgraph"):
    """The line-of-sight image I[x, y >= 0]: the shadowgraph, or the schlieren of a horizontal knife edge."""
    if kind == "shadowgraph":
        return laplacian_axi(rho, x, r) @ amat.T
    a = (rho - rho[0, -1]) @ amat.T  # the projected density excess (even in y)
    dr = r[1] - r[0]
    q = np.concatenate([a[:, :1], a, a[:, -1:]], axis=1)  # even at the axis (r_0 = dr/2 mirrors onto itself), a copy on top
    return (q[:, 2:] - q[:, :-2]) / (2.0 * dr)


def blur(a, sigma):
    """Separable Gaussian blur, reflect padding."""
    rad = int(3 * sigma) + 1
    k = np.exp(-0.5 * (np.arange(-rad, rad + 1) / sigma) ** 2)
    k /= k.sum()
    out = a
    for ax in (0, 1):
        pad = [(0, 0), (0, 0)]
        pad[ax] = (rad, rad)
        q = np.pad(out, pad, mode="reflect")
        out = sum(k[i] * np.take(q, range(i, i + out.shape[ax]), axis=ax) for i in range(2 * rad + 1))
    return out


def style(img, x, r, case, base, scale, seed):
    """The plate's look on the window: [rows top-down, columns left-right] in [0, 1]."""
    pl = geo.PLATES[case]
    odd = pl.get("kind", "shadowgraph") != "shadowgraph"
    full = np.concatenate([-img[:, ::-1] if odd else img[:, ::-1], img], axis=1)  # y from -r_max to r_max
    yy = np.concatenate([-r[::-1], r])
    x0, x1 = pl["x"][0], min(pl["x"][1], x[-1])
    ix = (x >= x0) & (x <= x1)
    iy = (yy >= -pl["down"]) & (yy <= pl["up"])
    v = full[np.ix_(ix, iy)]
    xs, ys = x[ix], yy[iy]
    v = (v if odd else -v) / scale
    v = 0.5 + 0.5 * np.tanh(1.6 * blur(np.nan_to_num(v), 1.1))
    v = v + blur(np.random.default_rng(seed).normal(0, 0.05, v.shape), 0.7)
    rad = np.hypot((xs[:, None] - 0.5 * (x0 + x1)) / (0.6 * (x1 - x0)),
                   (ys[None, :] - 0.5 * (pl["up"] - pl["down"])) / (0.6 * (pl["up"] + pl["down"])))
    v = np.clip(v * (1.0 - 0.3 * np.clip(rad - 0.4, 0, None) ** 1.5), 0, 1)
    v[np.abs(ys[None, :]) < geo.radius(case, base, xs)[:, None]] = 0.03  # the body
    return v.T[::-1]  # rows: y from top to bottom


def upsample(a, f):
    """Bilinear upsampling by an integer factor."""
    if f <= 1:
        return a
    ny, nx = a.shape
    yi, xi = np.linspace(0, ny - 1, ny * f), np.linspace(0, nx - 1, nx * f)
    a1 = np.array([np.interp(xi, np.arange(nx), row) for row in a])
    return np.array([np.interp(yi, np.arange(ny), col) for col in a1.T]).T


def write_png(path: Path, a: np.ndarray):
    """An 8-bit grey PNG of a in [0, 1]."""
    img = np.clip(np.round(255 * a), 0, 255).astype(np.uint8)
    h, w = img.shape
    raw = b"".join(b"\x00" + row.tobytes() for row in img)

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    path.write_bytes(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 0, 0, 0, 0))
                     + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def check(run, case, npz, amat_cache):
    """Correlation of the projected last slice with the line-of-sight shadowgraph of the last checkpoint."""
    pat = re.compile(r"-slice_01-(\d{9})\.mat$")
    last = max(run.glob(f"{case}-slice_01-*.mat"), key=lambda p: int(pat.search(p.name).group(1)))
    x, r, rho = read_slice(last)
    kind = geo.PLATES[case].get("kind", "shadowgraph")
    a = projection(rho, x, r, amat_cache(r), kind)
    z = np.load(npz, allow_pickle=True)
    b, ext = z[kind], z["extent"]  # [x, y >= 0], the quarter domain: half the chord
    bx = ext[0] + (np.arange(b.shape[0]) + 0.5) * (ext[1] - ext[0]) / b.shape[0]
    by = ext[2] + (np.arange(b.shape[1]) + 0.5) * (ext[3] - ext[2]) / b.shape[1]
    # b on a's lattice (nearest), the fluid of the window away from the body and the outflow face
    ib = np.clip(np.searchsorted(bx, x) - 1, 0, len(bx) - 1)
    jb = np.clip(np.searchsorted(by, r) - 1, 0, len(by) - 1)
    bb = b[np.ix_(ib, jb)]
    pl = geo.PLATES[case]
    m = ((x[:, None] >= pl["x"][0]) & (x[:, None] <= min(pl["x"][1], x[-1] - 0.2)) & (r[None, :] <= pl["up"])
         & (r[None, :] > geo.radius(case, args.base, x)[:, None] + 4 * (r[1] - r[0])))
    sig = 2.0 * (bx[1] - bx[0]) / (x[1] - x[0])  # two cells of the coarser image, in the slice's cells
    a, bb = blur(a, sig), blur(bb, sig)

    def stats(mask):
        an, bn = a[mask] / np.sqrt(np.mean(a[mask] ** 2)), bb[mask] / np.sqrt(np.mean(bb[mask] ** 2))
        return float(np.mean(an * bn)), float(np.sqrt(np.mean((an - bn) ** 2)) / np.sqrt(np.mean(bn**2))), int(mask.sum())

    core = np.zeros_like(m)
    if args.base:  # the wake core: not axisymmetric, reported apart
        core = m & (x[:, None] > geo.BASE[case]) & (r[None, :] < 0.8)
    corr, rel, n = stats(m & ~core)
    print(f"check: {last.name} vs {npz.name}: blurred by {sig:.1f} slice cells, correlation {corr:.4f}, relative L2 "
          f"{100 * rel:.2f} % ({n} pixels of the window's fluid{', the wake core apart' if core.any() else ''})")
    if core.any():
        cc, cr, cn = stats(core)
        share = float((bb[core] ** 2).sum() / (bb[m] ** 2).sum())
        print(f"       the wake core (x > {geo.BASE[case]:.3f}, r < 0.8; not axisymmetric, not gated): correlation "
              f"{cc:.4f}, relative L2 {100 * cr:.2f} % ({cn} pixels, {100 * share:.0f} % of the image's energy)")
    return corr


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path)
    ap.add_argument("case", choices=sorted(geo.PLATES))
    ap.add_argument("out", type=Path)
    ap.add_argument("--frames", type=int, default=240)
    ap.add_argument("--base", action="store_true", help="the body with its flat base (make_album3d.py --base)")
    ap.add_argument("--width", type=int, default=1600, help="the frames' width in pixels (integer upsampling)")
    ap.add_argument("--check", type=Path, default=None, help="album3d_extract.py's NPZ of the last checkpoint")
    ap.add_argument("--check-tol", type=float, default=0.95, help="the least correlation of --check")
    global args
    args = ap.parse_args()
    cache = {}

    def amat(r):
        key = (r.size, float(r[0]), float(r[-1]))
        if key not in cache:
            cache[key] = abel_matrix(r)
        return cache[key]

    if args.check is not None:
        return 0 if check(args.run, args.case, args.check, amat) >= args.check_tol else 1
    pat = re.compile(r"-slice_01-(\d{9})\.mat$")
    files = sorted((int(pat.search(p.name).group(1)), p) for p in args.run.glob(f"{args.case}-slice_01-*.mat"))
    its, ts = times(args.run, args.case)
    st = np.array([s for s, _ in files])
    tt = np.interp(st, its, ts)
    tmax = float(ts[-1])
    pick = []
    for k in range(1, args.frames + 1):
        i = int(np.argmin(np.abs(tt - k * tmax / args.frames)))
        pick.append(i)
    args.out.mkdir(parents=True, exist_ok=True)
    x, r, rho = read_slice(files[pick[-1]][1])  # the scale: the last frame's, kept for every frame
    kind = geo.PLATES[args.case].get("kind", "shadowgraph")
    scale = float(np.percentile(np.abs(projection(rho, x, r, amat(r), kind)), 99.3))
    f = max(1, round(args.width / int(np.sum((x >= geo.PLATES[args.case]["x"][0]) & (x <= geo.PLATES[args.case]["x"][1])))))
    with (args.out / "frames.txt").open("w") as fh:
        fh.write("frame step time\n")
        for n, i in enumerate(pick):
            x, r, rho = read_slice(files[i][1])
            v = style(projection(rho, x, r, amat(r), kind), x, r, args.case, args.base, scale, seed=1000 + n)
            write_png(args.out / f"frame-{n:04d}.png", upsample(v, f))
            fh.write(f"{n} {files[i][0]} {tt[i]:.6f}\n")
    print(f"{len(pick)} frames ({len(set(pick))} distinct slices of {len(files)}) -> {args.out}, upsampling x{f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
