#!/usr/bin/env python3
"""Numerical shadowgraph and schlieren images from ADAM's AMR HDF5 output (issue #170, step 5.1).

A shadowgraph records the second derivatives of the refractive index, so of the density: its intensity contrast is
proportional to the Laplacian of the density integrated along the line of sight (Merzkirch, Flow Visualization; the
fluid-motion-album bundle of the llm-wiki, "numerical counterpart" of each figure). A schlieren records the first
derivatives: the gradient component normal to the knife edge, integrated along the line of sight. This tool makes both
from the checkpoints FLUME writes (`<basename>-<it>-proc<rank>.h5`, every block with its ghost cells):

1. per block, on its own cells, the second-order central differences of the density, the ghosts giving the stencil
   at the block faces: the Laplacian over the non-null axes (shadowgraph), or the gradient's magnitude or one of its
   components (schlieren);
2. onto a uniform image at the finest spacing h of the run: a 2-D run gives the field itself on its plane; a 3-D run
   is integrated along the line of sight `--axis` (the sum of the cell values times their extent along it, block by
   block); a coarse cell spans 2^(L - l) pixels per axis, filled by linear interpolation between its centre and its
   neighbours' (the derivative is also computed on the first ghost layer, so ngc >= 2), second order like the
   differences;
3. optionally mirrored about the low face of an image axis (`--mirror`), for the symmetry domains of decision D5;
4. rendered in grey (`-image`, dark where the Laplacian is positive, as on the photographic plate where the light
   leaves), clipped at percentiles, to PNG; or, `--kind interferogram` (Album fig. 256, issue #174), the density itself
   (its line-of-sight integral in 3-D) as an infinite-fringe interferogram: the intensity cos^2(pi (rho - rho_ref) /
   drho), dark where (rho - rho_ref) / drho is a half-integer, `--fringe DRHO` the fringe's density step and
   `--rho-ref` the uniform stream's density (no fringe: a uniform field is one shade); `fringe_count` counts the dark
   fringes crossed along a polyline; `--npy` also saves the image array; `--body` paints the body over it (a
   FOSSIL curve file, or an STL by its projected silhouette), since its solid cells hold the IB extension, not flow;
   `--all --movie FILE.gif` also assembles the frames into an animation.

The image is a sum of per-block contributions, each independent of the rank that wrote the block: two runs on
different rank counts (or the same blocks in other files) give the same image to round-off (--self-test checks it).

Usage:
  shadowgraph.py RUN [--step N|--all] [--kind shadowgraph|schlieren|schlieren-x|...|interferogram --fringe D] [--axis z] [--mirror y]
                 [--clip 1 99] [--out PNG] [--npy]
  shadowgraph.py --self-test
"""

from __future__ import annotations

import argparse
import configparser
import math
import re
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

AXES = "xyz"


def read_ini(run: Path) -> configparser.ConfigParser:
    """The run's input (the first INI of the directory)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(sorted(run.glob("*.ini"))[0])
    return ini


def steps(run: Path) -> list[int]:
    """Checkpoint steps of a run."""
    pat = re.compile(r"-(\d{9})-proc\d+\.h5$")
    return sorted({int(m.group(1)) for p in run.glob("*-proc*.h5") if "restart" not in p.name
                   for m in [pat.search(p.name)] if m})


def read_blocks(run: Path, step: int, ngc: int, var: str = "r"):
    """[(lo corner of the interior (x, y, z), spacing (dx, dy, dz), field with ghosts [x, y, z])] of one checkpoint."""
    out = []
    for path in sorted(run.glob(f"*-{step:09d}-proc*.h5")):
        if "restart" in path.name:
            continue
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                d = h5[f"{blk}-dxdydz"][()][::-1].astype(float)  # stored (z, y, x)
                lo = h5[f"{blk}-origin"][()][::-1].astype(float) + ngc * d
                f = h5[f"{blk}-{var}"][()].transpose(2, 1, 0).astype(float)
                out.append((lo, d, f))
    return out


def derivative_field(f, d, ngc, null, kind, ext=0):
    """The chosen derivative of f (with ghosts) on one block: its interior cells extended by `ext` ghost layers along
    the non-null axes (the stencil needs ngc >= ext + 1)."""
    if ngc < ext + 1:
        sys.exit(f"shadowgraph: {ngc} ghost layers, {ext + 1} needed")
    inner = []
    for a in range(3):
        if null[a]:  # a null axis keeps its ghost layers in the file: take its middle layer
            inner.append(slice(f.shape[a] // 2, f.shape[a] // 2 + 1))
        else:
            inner.append(slice(ngc - ext, f.shape[a] - ngc + ext))
    c = f[tuple(inner)]

    def shifted(a, s):
        sl = list(inner)
        sl[a] = slice(inner[a].start + s, inner[a].stop + s)
        return f[tuple(sl)]

    if kind in ("density", "interferogram"):  # the field itself (the interferogram's fringes are its levels)
        return c.copy()
    if kind == "shadowgraph":
        out = np.zeros_like(c)
        for a in range(3):
            if not null[a]:
                out += (shifted(a, 1) - 2.0 * c + shifted(a, -1)) / d[a] ** 2
        return out
    grads = [np.zeros_like(c) if null[a] else (shifted(a, 1) - shifted(a, -1)) / (2.0 * d[a]) for a in range(3)]
    if kind == "schlieren":
        return np.sqrt(sum(gr**2 for gr in grads))
    return grads[AXES.index(kind[-1])]  # schlieren-x, -y, -z


def upsample(v, rep, k):
    """Linear interpolation along axis k of cell values with one extra layer on each side (v.shape[k] = n + 2) onto `rep`
    sub-cells per cell: second order, where a piecewise-constant copy would be first order."""
    n = v.shape[k] - 2
    if rep == 1:
        return np.take(v, range(1, n + 1), axis=k)
    out = []
    for m in range(rep):
        t = (m + 0.5) / rep - 0.5  # sub-cell centre, in cells from the cell centre
        c = np.take(v, range(1, n + 1), axis=k)
        nb = np.take(v, range(2, n + 2) if t > 0 else range(0, n), axis=k)
        out.append((1.0 - abs(t)) * c + abs(t) * nb)
    stacked = np.stack(out, axis=k + 1)  # [.., n, rep, ..] -> [.., n * rep, ..]
    shape = list(v.shape)
    shape[k] = n * rep
    return stacked.reshape(shape)


def make_image(blocks, ngc, null, kind, axis):
    """The uniform image (and its extent) of the derivative field, integrated along `axis` when 3-D."""
    dims = [a for a in range(3) if not null[a]]
    if len(dims) == 3:
        img_axes = [a for a in range(3) if a != axis]
    elif len(dims) == 2:
        img_axes = dims
    else:
        sys.exit("shadowgraph: a 1-D run has no image")
    h = [min(b[1][a] for b in blocks) for a in range(3)]
    lo = [min(b[0][a] for b in blocks) for a in range(3)]
    hi = [max(b[0][a] + (b[2].shape[a] - (0 if null[a] else 2 * ngc)) * b[1][a] for b in blocks) for a in range(3)]
    n = [int(round((hi[a] - lo[a]) / h[a])) for a in img_axes]
    img = np.zeros(n)
    for b_lo, d, f in blocks:
        v = derivative_field(f, d, ngc, null, kind, ext=1)
        if len(dims) == 3:
            v = np.take(v, range(1, v.shape[axis] - 1), axis=axis)  # the interior along the line of sight
            v = (v * d[axis]).sum(axis=axis)  # the line of sight inside the block; the blocks along it add up
        else:
            v = v.squeeze(axis=[a for a in range(3) if null[a]][0])
        rep = [int(round(d[a] / h[a])) for a in img_axes]
        v = upsample(upsample(v, rep[0], 0), rep[1], 1)
        i0 = [int(round((b_lo[a] - lo[a]) / h[a])) for a in img_axes]
        img[i0[0]:i0[0] + v.shape[0], i0[1]:i0[1] + v.shape[1]] += v
    extent = (lo[img_axes[0]], hi[img_axes[0]], lo[img_axes[1]], hi[img_axes[1]])
    return img, extent, img_axes


def mirror(img, extent, img_axes, axis_name):
    """Reflect the image about the low face of one of its axes (D5 symmetry planes)."""
    k = img_axes.index(AXES.index(axis_name))
    img = np.concatenate([np.flip(img, axis=k), img], axis=k)
    e = list(extent)
    e[2 * k] = e[2 * k] - (e[2 * k + 1] - e[2 * k])
    return img, tuple(e)


def body_polygons(path: Path, img_axes, mirror_axes) -> list[np.ndarray]:
    """The body's footprint on the image plane: the loops of a FOSSIL curve file (2-D), or every triangle of an STL
    projected (3-D, their union is the silhouette); mirrored like the image."""
    polys = []
    if path.suffix.lower() == ".stl":
        raw = path.read_bytes()
        if raw[:5].lower() == b"solid" and b"facet" in raw[:512]:
            v = [list(map(float, ln.split()[1:4])) for ln in raw.decode().splitlines() if ln.strip().startswith("vertex")]
            tri = np.array(v).reshape(-1, 3, 3)
        else:
            n = int(np.frombuffer(raw[80:84], dtype="<u4")[0])
            rec = np.frombuffer(raw[84:84 + 50 * n], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)),
                                                                        ("a", "<u2")]))
            tri = rec["v"].astype(float)
        polys = [t[:, img_axes] for t in tri]
    else:
        cur = []
        for ln in path.read_text().splitlines():
            parts = ln.split()
            if not parts or parts[0].startswith("#"):
                if cur:
                    polys.append(np.array(cur))
                cur = []
                continue
            cur.append([float(parts[0]), float(parts[1])])
        if cur:
            polys.append(np.array(cur))
    for m in mirror_axes:
        k = img_axes.index(AXES.index(m))
        polys = polys + [p * np.where(np.arange(2) == k, -1.0, 1.0) for p in polys]
    return polys


def fringes(img, fringe, rho_ref):
    """The infinite-fringe interferogram's intensity of a density image: cos^2(pi (rho - rho_ref) / fringe), 1 on the
    uniform stream, 0 on the dark fringes."""
    return np.cos(np.pi * (img - rho_ref) / fringe) ** 2


def fringe_count(img, extent, points, fringe, rho_ref, samples=4000):
    """The dark fringes crossed along a polyline (points [(x, y), ...] in the image's coordinates): the half-integer
    levels of (rho - rho_ref) / fringe passed, the density sampled by bilinear interpolation at `samples` points."""
    nx, ny = img.shape
    hx, hy = (extent[1] - extent[0]) / nx, (extent[3] - extent[2]) / ny
    pts = np.asarray(points, float)
    seg = np.hypot(*np.diff(pts, axis=0).T)
    s = np.linspace(0.0, seg.sum(), samples)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    x = np.interp(s, cum, pts[:, 0])
    y = np.interp(s, cum, pts[:, 1])
    fx = np.clip((x - extent[0]) / hx - 0.5, 0.0, nx - 1.000001)
    fy = np.clip((y - extent[2]) / hy - 0.5, 0.0, ny - 1.000001)
    i, j = fx.astype(int), fy.astype(int)
    tx, ty = fx - i, fy - j
    i1, j1 = np.minimum(i + 1, nx - 1), np.minimum(j + 1, ny - 1)
    rho = ((1 - tx) * (1 - ty) * img[i, j] + tx * (1 - ty) * img[i1, j] + (1 - tx) * ty * img[i, j1]
           + tx * ty * img[i1, j1])
    level = np.floor((rho - rho_ref) / fringe - 0.5)
    return int(np.abs(np.diff(level)).sum())


def render(img, extent, img_axes, kind, clip, out: Path, title: str = "", bodies=None, fringe=None, rho_ref=None):
    """A grey PNG of the image; the bodies (polygons in the image plane) painted over in a flat dark grey."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if kind == "interferogram":
        shown, vmin, vmax = fringes(img, fringe, rho_ref), 0.0, 1.0
    else:
        shown = -img if kind == "shadowgraph" else img
        vmin, vmax = np.percentile(shown, clip)
    if kind == "shadowgraph":  # symmetric about zero: no light change is mid-grey
        m = max(abs(vmin), abs(vmax))
        vmin, vmax = -m, m
    w = extent[1] - extent[0]
    hgt = extent[3] - extent[2]
    fig = plt.figure(figsize=(8.0, 8.0 * hgt / w), dpi=150)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(shown.T, origin="lower", extent=extent, cmap="gray", vmin=vmin, vmax=vmax, interpolation="nearest")
    if bodies:
        from matplotlib.collections import PolyCollection

        ax.add_collection(PolyCollection(bodies, facecolors="0.15", edgecolors="0.15", linewidths=0.6))
    ax.set_xlim(extent[0], extent[1])  # a body beyond the domain (a plate through the outflow) must not widen the view
    ax.set_ylim(extent[2], extent[3])
    ax.set_axis_off()
    if title:
        ax.text(0.01, 0.98, title, transform=ax.transAxes, va="top", ha="left", color="w", fontsize=9)
    fig.savefig(out)
    plt.close(fig)


def image_of_run(run: Path, step: int, kind: str, axis: str, mirror_axes: list[str], var: str = "r"):
    """The image of one checkpoint of a run."""
    ini = read_ini(run)
    ngc = int(ini["grid"]["ngc"])
    null = [ini["grid"].get(f"null_{a}", ".false.").strip().lower() in (".true.", "true", "t") for a in AXES]
    img, extent, img_axes = make_image(read_blocks(run, step, ngc, var), ngc, null, kind, AXES.index(axis))
    for m in mirror_axes:
        img, extent = mirror(img, extent, img_axes, m)
    return img, extent, img_axes


# --------------------------------------------------------------------------------------------------------------------
# self-test: a Gaussian blob on a synthetic 2-level AMR grid written in ADAM's layout
# --------------------------------------------------------------------------------------------------------------------

def write_synthetic(run: Path, layout: int, sigma: float, ngc: int, nc: int) -> None:
    """A density 1 + exp(-r^2 / sigma^2) on [-0.5, 0.5]^3: 4^3 blocks of nc^3 cells, the central 2^3 refined once
    (8 children each), in `layout` files (blocks dealt round-robin), ADAM's dataset layout and names."""
    run.mkdir(parents=True, exist_ok=True)
    (run / "input.ini").write_text(f"[grid]\nngc = {ngc}\nnull_x = .false.\nnull_y = .false.\nnull_z = .false.\n")
    blocks = []
    h0 = 1.0 / (4 * nc)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                lo = np.array([-0.5 + i * nc * h0, -0.5 + j * nc * h0, -0.5 + k * nc * h0])
                if all(1 <= c <= 2 for c in (i, j, k)):
                    for ci in range(2):
                        for cj in range(2):
                            for ck in range(2):
                                blocks.append((lo + np.array([ci, cj, ck]) * nc * h0 / 2.0, h0 / 2.0))
                else:
                    blocks.append((lo, h0))
    files = [h5py.File(run / f"blob-000000000-proc{p:06d}.h5", "w") for p in range(layout)]
    for b, (lo, h) in enumerate(blocks):
        x = lo[0] + (np.arange(-ngc, nc + ngc) + 0.5) * h
        y = lo[1] + (np.arange(-ngc, nc + ngc) + 0.5) * h
        z = lo[2] + (np.arange(-ngc, nc + ngc) + 0.5) * h
        xx, yy, zz = np.meshgrid(x, y, z, indexing="ij")
        r = 1.0 + np.exp(-(xx**2 + yy**2 + zz**2) / sigma**2)
        f = files[b % layout]
        name = f"block_{b + 1:09d}-proc{b % layout:06d}"
        f[f"{name}-dxdydz"] = np.array([h, h, h])[::-1]
        f[f"{name}-origin"] = (lo - ngc * h)[::-1]
        f[f"{name}-r"] = r.transpose(2, 1, 0)
    for f in files:
        f.close()


def closed_form(x, y, sigma, half):
    """The line-of-sight integral over z in [-half, half] of the Laplacian of exp(-r^2 / sigma^2)."""
    g = np.exp(-(x**2 + y**2) / sigma**2)
    r2 = x**2 + y**2
    lap2 = (4.0 * r2 / sigma**4 - 4.0 / sigma**2) * g  # 2-D Laplacian of g
    iz = sigma * math.sqrt(math.pi) * math.erf(half / sigma)  # integral of exp(-z^2 / sigma^2)
    dz = -4.0 * half / sigma**2 * math.exp(-half**2 / sigma**2)  # [d/dz exp(-z^2 / sigma^2)] from -half to half
    return lap2 * iz + g * dz


def self_test() -> int:
    """The closed form on a 2-level grid (relative L2 <= 1e-3) and the layout independence (1 vs 4 files, 1e-12)."""
    sigma, ngc, nc = 0.15, 2, 32
    status = 0
    with tempfile.TemporaryDirectory() as tmp:
        one, four = Path(tmp) / "np1", Path(tmp) / "np4"
        write_synthetic(one, 1, sigma, ngc, nc)
        write_synthetic(four, 4, sigma, ngc, nc)
        img1, ext, _ = image_of_run(one, 0, "shadowgraph", "z", [])
        img4, _, _ = image_of_run(four, 0, "shadowgraph", "z", [])
    n = img1.shape[0]
    h = (ext[1] - ext[0]) / n
    c = ext[0] + (np.arange(n) + 0.5) * h
    xx, yy = np.meshgrid(c, c, indexing="ij")
    exact = closed_form(xx, yy, sigma, 0.5)
    err = float(np.linalg.norm(img1 - exact) / np.linalg.norm(exact))
    ok = err <= 1.0e-3
    status |= 0 if ok else 1
    print(f"self-test: Gaussian blob sigma {sigma}, 2 levels (h {2 * h:.5f}, {h:.5f}), image {n}x{n}: relative L2 "
          f"error against the closed form {err:.3e} <= 1e-3  {'PASS' if ok else 'FAIL'}")
    diff = float(np.max(np.abs(img1 - img4)) / np.max(np.abs(img1)))
    ok = diff <= 1.0e-12
    status |= 0 if ok else 1
    print(f"self-test: the same blocks in 1 and in 4 files: max relative difference {diff:.3e} <= 1e-12  "
          f"{'PASS' if ok else 'FAIL'}")
    status |= self_test_interferogram(sigma, ngc, nc)
    return status


def self_test_interferogram(sigma, ngc, nc) -> int:
    """The density image against its closed form (the line-of-sight integral of the blob), and the fringes of a linear
    ramp of 7.4 fringe steps: 7 counted on every path, the dark fringes at the half-integers within one pixel."""
    status = 0
    with tempfile.TemporaryDirectory() as tmp:
        one = Path(tmp) / "np1"
        write_synthetic(one, 1, sigma, ngc, nc)
        img, ext, _ = image_of_run(one, 0, "interferogram", "z", [])
    n = img.shape[0]
    h = (ext[1] - ext[0]) / n
    c = ext[0] + (np.arange(n) + 0.5) * h
    xx, yy = np.meshgrid(c, c, indexing="ij")
    exact = 1.0 + np.exp(-(xx**2 + yy**2) / sigma**2) * sigma * math.sqrt(math.pi) * math.erf(0.5 / sigma)
    err = float(np.linalg.norm(img - exact) / np.linalg.norm(exact))
    ok = err <= 1.0e-3
    status |= 0 if ok else 1
    print(f"self-test: the density's line-of-sight integral (interferogram), relative L2 error {err:.3e} <= 1e-3  "
          f"{'PASS' if ok else 'FAIL'}")
    m = 740
    ramp = np.repeat((np.arange(m) + 0.5)[:, None] / m * 7.4, m, axis=1)  # rho - rho_ref in fringe steps, along x
    e2 = (0.0, 1.0, 0.0, 1.0)
    counts = [fringe_count(ramp, e2, p, 1.0, 0.0) for p in ([(0.0, 0.5), (1.0, 0.5)], [(0.0, 0.0), (1.0, 1.0)],
                                                           [(0.0, 0.9), (0.5, 0.1), (1.0, 0.9)])]
    inten = fringes(ramp[:, 0], 1.0, 0.0)
    minima = [k for k in range(1, m - 1) if inten[k] <= inten[k - 1] and inten[k] <= inten[k + 1]]
    want = [((j + 0.5) / 7.4) * m - 0.5 for j in range(7)]
    off = max(min(abs(k - w) for k in minima) for w in want) if minima else math.inf
    ok = counts == [7, 7, 7] and len(minima) == 7 and off <= 1.0
    status |= 0 if ok else 1
    print(f"self-test: a ramp of 7.4 fringe steps: {counts} fringes counted on three paths, {len(minima)} dark minima "
          f"within {off:.2f} px of the half-integers  {'PASS' if ok else 'FAIL'}")
    return status


def main() -> int:
    """Entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path, nargs="?", help="work directory of the run")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--step", type=int, default=None, help="checkpoint step (default the last)")
    ap.add_argument("--all", action="store_true", help="every checkpoint (frames for an animation)")
    ap.add_argument("--kind", default="shadowgraph",
                    choices=["shadowgraph", "schlieren", "schlieren-x", "schlieren-y", "schlieren-z", "interferogram"])
    ap.add_argument("--fringe", type=float, default=None, help="interferogram: the density step of one fringe")
    ap.add_argument("--rho-ref", type=float, default=1.4, help="interferogram: the uniform stream's density")
    ap.add_argument("--axis", default="z", choices=list(AXES), help="line of sight of a 3-D run")
    ap.add_argument("--mirror", action="append", default=[], choices=list(AXES),
                    help="reflect about the low face of this image axis (repeatable)")
    ap.add_argument("--clip", type=float, nargs=2, default=[1.0, 99.0], help="percentiles of the grey scale")
    ap.add_argument("--out", type=Path, default=None, help="PNG (default <run>/<kind>-<step>.png)")
    ap.add_argument("--npy", action="store_true", help="also save the image array (.npy)")
    ap.add_argument("--movie", type=Path, default=None,
                    help="with --all: also an animated GIF of the frames (640 pixels wide, 0.3 s per frame)")
    ap.add_argument("--body", type=Path, default=None,
                    help="paint the body over the image: a FOSSIL curve file (2-D, body frame = world) or an STL")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.run is None:
        ap.error("RUN is required (or --self-test)")
    available = steps(a.run)
    if not available:
        sys.exit(f"shadowgraph: no checkpoint in {a.run}")
    chosen = available if a.all else [a.step if a.step is not None else available[-1]]
    frames = []
    for st in chosen:
        img, ext, axes = image_of_run(a.run, st, a.kind, a.axis, a.mirror)
        out = a.out if (a.out is not None and not a.all) else a.run / f"{a.kind}-{st:09d}.png"
        bodies = body_polygons(a.body, axes, a.mirror) if a.body is not None else None
        if a.kind == "interferogram" and a.fringe is None:
            ap.error("--kind interferogram needs --fringe")
        render(img, ext, axes, a.kind, a.clip, out, bodies=bodies, fringe=a.fringe, rho_ref=a.rho_ref)
        if a.npy:
            np.save(out.with_suffix(".npy"), img)
        print(f"{out} ({img.shape[0]}x{img.shape[1]})")
        frames.append(out)
    if a.movie is not None and len(frames) > 1:
        from PIL import Image

        ims = [Image.open(f).convert("L") for f in frames]
        w = 640
        ims = [im.resize((w, round(w * im.height / im.width)), Image.LANCZOS) for im in ims]
        ims[0].save(a.movie, save_all=True, append_images=ims[1:], duration=300, loop=0)
        print(f"{a.movie} ({len(ims)} frames)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
