#!/usr/bin/env python3
"""FLUME verification oracle of the FOSSIL solids in a flow (issue #170, G2): faceting convergence, symmetry, sanity.

The runs share one setup and differ only by the faceting of one body (an N-gon curve, an icosphere STL) or by its
analytic twin. Given a reference run (the finest faceting) and the coarser runs, the oracle reports, on the last
checkpoint, the L1 difference of the density from the reference over the fluid cells farther than `--margin` cells
from the body (|x - c| > R + margin dx), and checks:

* convergence: the difference falls by at least `--ratio` from one run to the next (4x more facets each);
* mirror symmetry of every run about the planes y = cy (and z = cz with `--mirror-z`) within `--mirror-tol` (relative,
  as the shock-cylinder oracle): the bodies are mirror-symmetric meshes (make_bodies.py) and the setup is symmetric;
* sanity: density and pressure positive and finite in the fluid.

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
    ap.add_argument("--ratio", type=float, default=3.0, help="minimum decrease per 4x facets (default 3)")
    ap.add_argument("--mirror-z", action="store_true", help="also check the mirror symmetry about z = cz")
    ap.add_argument("--mirror-tol", type=float, default=1.0e-10, help="mirror tolerance (relative, default 1e-10)")
    a = ap.parse_args()

    center = a.center if len(a.center) == 3 else [a.center[0], a.center[1]]
    ref = last_blocks(a.reference)
    gamma = gamma_of(a.reference)
    status = 0
    diffs = []
    for run in [*a.runs, a.reference]:
        blk = ref if run == a.reference else last_blocks(run)
        asym = asymmetry(blk, center + [0.0] * (3 - len(center)), a.mirror_z)
        bad, rmin, pmin = sanity(blk, gamma, center, a.radius)
        ok = asym <= a.mirror_tol and bad == 0 and rmin > 0.0 and pmin > 0.0
        status |= 0 if ok else 1
        line = f"{run.name}: asymmetry {asym:.3e}, min rho {rmin:.4f}, min p {pmin:.4f}, non-finite {bad}"
        if run != a.reference:
            d = l1_difference(blk, ref, center, a.radius, a.margin)
            diffs.append(d)
            line += f", L1(rho - reference) {d:.4e}"
        print(f"{line}  {'PASS' if ok else 'FAIL'}")
    for i in range(1, len(diffs)):
        ratio = diffs[i - 1] / diffs[i] if diffs[i] > 0.0 else math.inf
        ok = ratio >= a.ratio
        status |= 0 if ok else 1
        print(f"convergence {a.runs[i - 1].name} -> {a.runs[i].name}: ratio {ratio:.2f}  {'PASS' if ok else 'FAIL'}"
              f" (>= {a.ratio})")
    if len(diffs) >= 2 and all(d > 0.0 for d in diffs):
        # each run has 4x the facets of the previous one: the observed order per step and fitted over the sequence
        # (reported, not checked: the normals of an inscribed faceting carry an O(l / R) error, so the asymptote is
        # first order, 4x per step, and the per-step ratio scatters before it)
        orders = [math.log(diffs[i - 1] / diffs[i]) / math.log(4.0) for i in range(1, len(diffs))]
        k = np.arange(len(diffs), dtype=float)
        fit = -float(np.polyfit(k * math.log(4.0), np.log(diffs), 1)[0])
        print("observed order per step " + ", ".join(f"{o:.2f}" for o in orders) + f"; fitted {fit:.2f} (reported)")
    if a.analytic is not None:
        d = l1_difference(last_blocks(a.analytic), ref, center, a.radius, a.margin)
        print(f"analytic twin {a.analytic.name} vs reference: L1(rho) {d:.4e} (reported: normal representation, D3)")
    return status


if __name__ == "__main__":
    sys.exit(main())
