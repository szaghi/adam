#!/usr/bin/env python3
"""FLUME verification oracle of the FOSSIL solids in a flow (issue #170, G2): faceting convergence, symmetry, sanity.

The runs share one setup and differ only by the faceting of one body (an N-gon curve, an icosphere STL) or by its
analytic twin. Given a reference run (the finest faceting) and the coarser runs, the oracle reports, on the last
checkpoint, the L1 difference of the density from the reference over the fluid cells farther than `--margin` cells
from the body (|x - c| > R + margin dx), and checks:

* convergence: the difference falls with a fitted order >= `--order` in the facet size l (the mean segment length of
  a curve, the square root of the mean facet area of an STL), fitted over the runs whose faceting classifies every cell
  centre as the analytic body does (below);
* mirror symmetry of every run about the planes y = cy (and z = cz with `--mirror-z`) within `--mirror-tol` (relative,
  as the shock-cylinder oracle): the bodies are mirror-symmetric meshes (make_bodies.py) and the setup is symmetric;
* sanity: density and pressure positive and finite in the fluid.

Why the fit skips some runs (#170 G2, 2026-12-13): an inscribed faceting lies inside its analytic surface, by up to its
sagitta s. A cell centre between the two surfaces is fluid for the faceting and solid for the analytic body: it flips.
While a faceting flips centres, its error is dominated by those whole cells, which disappear at once when the sagitta
falls below the distance of the nearest centres from the surface; the drop at that step is not a convergence rate (the
128^3 sphere: 192 centres flipped by the two coarsest icospheres, none by the finer ones, L1 ratios 1.31, 7.20, then
1.54, 3.35). The oracle counts the flipped centres of every run (a ray from the centre of the body through each
candidate centre, cast against the facets) and fits the order over the runs that flip none; the reference must flip
none. The per-step orders are reported, not checked: they scatter about the fit.

The stored normals of an inscribed faceting err by O(l / R), so the asymptote is first order in l.

An analytic-twin run (`--analytic`) is compared with the reference and reported, not checked: its normals are central
differences of phi, the FOSSIL ones exact (decision D3), so the two differ by the normal representation, O(dx^2), not
by the faceting.

Usage: fossil_flow_oracle.py --reference REF --runs R1 R2 ... --center cx cy [cz] --radius R [--analytic A]
"""

from __future__ import annotations

import argparse
import configparser
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shock-cylinder"))
from shock_cylinder_oracle import last_blocks  # noqa: E402


def gamma_of(work: Path) -> float:
    """Ratio of the specific heats of a run."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(next(work.glob("*.ini")))
    return float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])


def read_body(work: Path) -> np.ndarray:
    """Facets of the run's FOSSIL body: triangles (n, 3, 3) of its STL, or segments (n, 2, 2) of its closed loop."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(next(work.glob("*.ini")))
    sol = ini["solid_1"]
    if any(k in sol for k in ("scale", "translate_x", "translate_y", "translate_z")):
        sys.exit(f"fossil_flow_oracle: {work.name}: a scaled or translated body is not supported")
    path = work / sol["file"]
    if sol["definition"].strip() == "stl":
        with open(path) as f:
            v = [ln.split()[1:] for ln in f if ln.lstrip().startswith("vertex")]
        return np.asarray(v, dtype=float).reshape(-1, 3, 3)
    uv = np.loadtxt(path, comments="#")
    return np.stack([uv, np.roll(uv, -1, axis=0)], axis=1)


def facet_size(body: np.ndarray) -> float:
    """Facet size l: the mean segment length of a loop, the square root of the mean facet area of an STL."""
    if body.shape[2] == 2:
        return float(np.mean(np.linalg.norm(body[:, 1] - body[:, 0], axis=1)))
    return float(np.sqrt(np.mean(0.5 * np.linalg.norm(np.cross(body[:, 1] - body[:, 0], body[:, 2] - body[:, 0]),
                                                         axis=1))))


def sagitta(body: np.ndarray, center, radius) -> float:
    """Largest depth of the faceted surface below the analytic one: R minus the least distance of a facet's line or
    plane from the centre (the facets of an inscribed body)."""
    c = np.asarray(center[: body.shape[2]], dtype=float)
    a = body[:, 0] - c
    if body.shape[2] == 2:
        t = body[:, 1] - body[:, 0]
        n = np.stack([t[:, 1], -t[:, 0]], axis=1)
    else:
        n = np.cross(body[:, 1] - body[:, 0], body[:, 2] - body[:, 0])
    n = n / np.linalg.norm(n, axis=1)[:, None]
    return radius - float(np.min(np.abs(np.einsum("ij,ij->i", a, n))))


def surface_radius(body: np.ndarray, center, u: np.ndarray) -> np.ndarray:
    """Distance from the centre at which the rays of unit directions u (m, d) leave the faceted surface (the body is
    star-shaped about its centre, so each ray leaves it once; a ray through an edge takes either facet)."""
    c = np.asarray(center[: body.shape[2]], dtype=float)
    a = body[:, 0] - c
    e1 = body[:, 1] - body[:, 0]
    rad = np.full(len(u), np.nan)
    for i, d in enumerate(u):
        if body.shape[2] == 2:  # ray t d = a + s e1, 0 <= s <= 1
            det = d[0] * (-e1[:, 1]) - d[1] * (-e1[:, 0])
            with np.errstate(divide="ignore", invalid="ignore"):
                t = (a[:, 0] * (-e1[:, 1]) - a[:, 1] * (-e1[:, 0])) / det
                sp = (d[0] * a[:, 1] - d[1] * a[:, 0]) / det
            hit = (sp >= -1e-12) & (sp <= 1 + 1e-12) & (t > 0)
        else:  # Moller-Trumbore from the centre
            e2 = body[:, 2] - body[:, 0]
            p = np.cross(d, e2)
            det = np.einsum("ij,ij->i", e1, p)
            with np.errstate(divide="ignore", invalid="ignore"):
                s0 = -a
                uu = np.einsum("ij,ij->i", s0, p) / det
                q = np.cross(s0, e1)
                vv = (q @ d) / det
                t = np.einsum("ij,ij->i", e2, q) / det
            hit = (uu >= -1e-12) & (vv >= -1e-12) & (uu + vv <= 1 + 1e-12) & (t > 0)
        if not hit.any():
            sys.exit("fossil_flow_oracle: a ray from the centre leaves the body through no facet")
        rad[i] = float(t[hit][0])
    return rad


def flipped_centres(blocks, body, center, radius) -> int:
    """Cell centres inside the analytic body and outside the faceted one (an inscribed faceting flips no other)."""
    d = body.shape[2]
    s = sagitta(body, center, radius)
    cand = []
    for lo, (dx, q) in blocks.items():
        axes = [lo[k] + (np.arange(q.shape[k + 1]) + 0.5) * dx[k] for k in range(d)]
        pts = np.stack([g.ravel() for g in np.meshgrid(*axes, indexing="ij")], axis=1) - np.asarray(center[:d])
        r = np.linalg.norm(pts, axis=1)
        cand.append(pts[(r < radius) & (r > radius - s)])
    pts = np.concatenate(cand) if cand else np.empty((0, d))
    if not len(pts):
        return 0
    r = np.linalg.norm(pts, axis=1)
    return int(np.sum(r >= surface_radius(body, center, pts / r[:, None])))


def fluid_mask(lo, dx, q, center, radius, margin):
    """Cells of a block farther than radius + margin * dx from the body centre."""
    xs = lo[0] + (np.arange(q.shape[1]) + 0.5) * dx[0]
    ys = lo[1] + (np.arange(q.shape[2]) + 0.5) * dx[1]
    zs = lo[2] + (np.arange(q.shape[3]) + 0.5) * dx[2]
    xx, yy, zz = np.meshgrid(xs, ys, zs, indexing="ij")
    r2 = (xx - center[0]) ** 2 + (yy - center[1]) ** 2
    if len(center) == 3:
        r2 = r2 + (zz - center[2]) ** 2
    return np.sqrt(r2) > radius + margin * float(max(dx[0], dx[1]))


def l1_difference(a, b, center, radius, margin):
    """Volume-weighted L1 difference of the density over the masked fluid cells, normalised by the volume."""
    if a.keys() != b.keys():
        sys.exit("fossil_flow_oracle: the runs hold different block sets")
    num, vol = 0.0, 0.0
    for k, (dx, qa) in a.items():
        qb = b[k][1]
        m = fluid_mask(k, dx, qa, center, radius, margin)
        dv = float(np.prod(dx))
        num += float(np.sum(np.abs(qa[0][m] - qb[0][m]))) * dv
        vol += float(np.sum(m)) * dv
    return num / vol


def asymmetry(blocks, center, mirror_z):
    """Max relative mirror asymmetry about y = cy (and z = cz)."""
    scale = np.max([np.max(np.abs(q), axis=(1, 2, 3)) for _, q in blocks.values()], axis=0)
    scale = np.where(scale > 0.0, scale, 1.0)
    asym = 0.0
    for axis, c, comp in ((1, center[1], 2), (2, center[2] if mirror_z else None, 3)):
        if c is None:
            continue
        for lo, (dx, q) in blocks.items():
            ext = q.shape[axis + 1] * dx[axis]  # q is [variable, x, y, z]
            key = list(lo)
            key[axis] = round(2.0 * c - lo[axis] - ext, 12)
            key = tuple(key)
            if key not in blocks:
                sys.exit(f"fossil_flow_oracle: block {lo} has no mirror block {key}")
            m = np.flip(blocks[key][1], axis=axis + 1).copy()
            m[comp] = -m[comp]
            asym = max(asym, float(np.max(np.max(np.abs(q - m), axis=(1, 2, 3)) / scale)))
    return asym


def sanity(blocks, gamma, center, radius):
    """Non-finite count and minimum density and pressure in the fluid."""
    bad, rmin, pmin = 0, math.inf, math.inf
    for lo, (dx, q) in blocks.items():
        m = fluid_mask(lo, dx, q, center, radius, 0.0)
        r = q[0][m]
        p = (gamma - 1.0) * (q[4][m] - 0.5 * (q[1][m] ** 2 + q[2][m] ** 2 + q[3][m] ** 2) / r)
        bad += int(np.sum(~np.isfinite(r)) + np.sum(~np.isfinite(p)))
        if r.size:
            rmin, pmin = min(rmin, float(r.min())), min(pmin, float(p.min()))
    return bad, rmin, pmin


def main() -> int:
    """Run the checks, print a report, return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reference", type=Path, required=True, help="work directory of the finest faceting")
    ap.add_argument("--runs", type=Path, nargs="+", required=True, help="coarser runs, coarsest first")
    ap.add_argument("--analytic", type=Path, default=None, help="the analytic twin's run (reported only)")
    ap.add_argument("--center", type=float, nargs="+", required=True, help="body centre (2 or 3 coordinates)")
    ap.add_argument("--radius", type=float, required=True, help="body radius")
    ap.add_argument("--margin", type=float, default=2.0, help="cells excluded around the body (default 2)")
    ap.add_argument("--order", type=float, default=0.9,
                    help="minimum fitted order in the facet size over the flip-free runs (default 0.9)")
    ap.add_argument("--mirror-z", action="store_true", help="also check the mirror symmetry about z = cz")
    ap.add_argument("--mirror-tol", type=float, default=1.0e-10, help="mirror tolerance (relative, default 1e-10)")
    a = ap.parse_args()

    center = a.center if len(a.center) == 3 else [a.center[0], a.center[1]]
    ref = last_blocks(a.reference)
    gamma = gamma_of(a.reference)
    status = 0
    rows = []  # (name, l, L1, flipped) of the coarser runs
    for run in [*a.runs, a.reference]:
        blk = ref if run == a.reference else last_blocks(run)
        body = read_body(run)
        ell, sag, flips = facet_size(body), sagitta(body, center, a.radius), flipped_centres(blk, body, center,
                                                                                               a.radius)
        asym = asymmetry(blk, center + [0.0] * (3 - len(center)), a.mirror_z)
        bad, rmin, pmin = sanity(blk, gamma, center, a.radius)
        ok = asym <= a.mirror_tol and bad == 0 and rmin > 0.0 and pmin > 0.0
        line = (f"{run.name}: {len(body)} facets, l {ell:.3e}, sagitta {sag:.3e}, flipped centres {flips}; "
                f"asymmetry {asym:.3e}, min rho {rmin:.4f}, min p {pmin:.4f}, non-finite {bad}")
        if run == a.reference:
            if flips:
                ok = False
                line += " (the reference must flip no centre)"
        else:
            d = l1_difference(blk, ref, center, a.radius, a.margin)
            rows.append((run.name, ell, d, flips))
            line += f", L1(rho - reference) {d:.4e}"
        status |= 0 if ok else 1
        print(f"{line}  {'PASS' if ok else 'FAIL'}")
    for (n0, l0, d0, _), (n1, l1, d1, _) in zip(rows[:-1], rows[1:], strict=True):
        o = math.log(d0 / d1) / math.log(l0 / l1) if d0 > 0.0 and d1 > 0.0 else math.inf
        print(f"step {n0} -> {n1}: ratio {d0 / d1:.2f}, order in l {o:.2f} (reported)")
    free = [r for r in rows if r[3] == 0]
    if len(free) < 2 or any(r[2] <= 0.0 for r in free):
        status = 1
        print(f"convergence: {len(free)} flip-free runs with a nonzero difference, at least 2 needed  FAIL")
    else:
        fit = float(np.polyfit(np.log([r[1] for r in free]), np.log([r[2] for r in free]), 1)[0])
        ok = fit >= a.order
        status |= 0 if ok else 1
        print(f"convergence over the flip-free runs ({', '.join(r[0] for r in free)}): fitted order in l {fit:.2f}"
              f"  {'PASS' if ok else 'FAIL'} (>= {a.order})")
    if a.analytic is not None:
        d = l1_difference(last_blocks(a.analytic), ref, center, a.radius, a.margin)
        print(f"analytic twin {a.analytic.name} vs reference: L1(rho) {d:.4e} (reported: normal representation, D3)")
    return status


if __name__ == "__main__":
    sys.exit(main())
