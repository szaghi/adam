#!/usr/bin/env python3
"""FLUME verification IV-0 oracle: the supersonic vortex between two immersed walls (issue #178 0.1).

Why this oracle exists: no committed case measured the order of the immersed-boundary wall closure (the shock-cylinder
oracle checks symmetry and positivity, and says itself that it cannot catch a symmetric wrong wall law). The supersonic
vortex of Aftosmis, Gaitonde and Tavares (1994) is an exact steady isentropic solution between two concentric circles,
so with both circles immersed walls every error of a run comes from the walls and the interior scheme; the observed
order between resolutions is the order of the worse of the two, and the wall closure dominates near the walls.

The exact solution uses the formulas of FLUME's `supersonic-vortex` initial condition (adam_flume_ic_object):
s = r_i / r, rho = rho_i [1 + (gamma-1)/2 M_i^2 (1 - s^2)]^(1/(gamma-1)), p = p_i (rho / rho_i)^gamma, tangential speed
M_i c_i s. The errors are taken over the fluid cells only, r_i < r < r_o at the cell centre (the cells the immersed
boundary marks as fluid: phi < 0 for both solids), in density, pressure and the velocity magnitude; the L1 norm is
the mean over the fluid cells.

Usage:
    annulus_oracle.py <work-dir> [<work-dir> ...] [--order-min P] [--var rho|p|speed] [--compare <work-dir> ...]

Each work directory holds one run (its INI and final checkpoint). With --compare, the given baseline directories (one
per resolution, matched by cells per side) are measured too and the ratio of each run's L1 error to the baseline's is
printed: the planted-defect leg of check.sh uses it, and `--ratio-min R` fails unless every ratio is at least R.
"""

from __future__ import annotations

import argparse
import configparser
import math
import sys
from pathlib import Path

import h5py
import numpy as np


def read_ini(path: Path) -> configparser.ConfigParser:
    """Read a FLUME INI file (`;` comments, no interpolation)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(path)
    return ini


def exact(
    x: np.ndarray, y: np.ndarray, ini: configparser.ConfigParser
) -> dict[str, np.ndarray]:
    """Return the exact density, pressure and speed of the supersonic vortex at points (x, y)."""
    gamma = float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])
    ic, region = ini["initial_conditions"], ini["initial_conditions_region_1"]
    x0, y0, r_i, mach = (float(ic[k]) for k in ("x0", "y0", "r_inner", "mach"))
    rho_i, p_i = float(region["r"]), float(region["p"])
    r = np.maximum(np.hypot(x - x0, y - y0), r_i)
    s = r_i / r
    rho = rho_i * (1.0 + 0.5 * (gamma - 1.0) * mach**2 * (1.0 - s * s)) ** (1.0 / (gamma - 1.0))
    return {
        "rho": rho,
        "p": p_i * (rho / rho_i) ** gamma,
        "speed": mach * math.sqrt(gamma * p_i / rho_i) * s,
    }


def walls(ini: configparser.ConfigParser) -> tuple[float, float, float, float]:
    """Return the centre and the inner and outer radii from the two solids of the input."""
    inner, outer = ini["solid_1"], ini["solid_2"]
    if inner.get("inside", "solid").strip() != "solid" or outer.get("inside", "solid").strip() != "fluid":
        sys.exit("annulus_oracle: expected solid_1 inside = solid (inner wall) and solid_2 inside = fluid (outer wall)")
    return (
        float(inner["circle_center_x"]),
        float(inner["circle_center_y"]),
        float(inner["circle_radius"]),
        float(outer["circle_radius"]),
    )


def run_error(work: Path, var: str) -> tuple[int, float, float, int]:
    """Return cells per side, L1 (mean) and Linf errors of `var` over the fluid cells, and their count."""
    ini = read_ini(next(work.glob("annulus-*.ini")))
    ngc = int(ini["grid"]["ngc"])
    gamma = float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])
    xc0, yc0, r_in, r_out = walls(ini)
    basename = ini["IO"]["output_basename"]
    null_z = ini["grid"].get("null_z", ".true.").strip().lower() in (".true.", "true", "t")
    files = sorted(work.glob(f"{basename}-*-proc*.h5"))
    if not files:
        sys.exit(f"annulus_oracle: no {basename}-*-proc*.h5 in {work}")
    last = max(int(f.name.split("-")[-2]) for f in files)
    err1, errinf, count = 0.0, 0.0, 0
    dxyz = None
    for path in (f for f in files if int(f.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                # geometry is stored (z, y, x) and the origin is the corner of the first ghost cell
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]

                def field(name: str, blk: str = blk, h5: h5py.File = h5) -> np.ndarray:
                    data = h5[f"{blk}-{name}"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc]
                    if null_z:
                        if not np.all(data == data[:, :, :1]):
                            sys.exit(f"annulus_oracle: copies along the null z direction differ in {path.name}:{blk}")
                        return data[:, :, :1]
                    return data  # a 3-D grid (issue #178 3.3, IV-8): every plane is measured

                rho = field("r")
                xc = origin[0] + (np.arange(rho.shape[0]) + ngc + 0.5) * dxyz[0]
                yc = origin[1] + (np.arange(rho.shape[1]) + ngc + 0.5) * dxyz[1]
                xx, yy = np.meshgrid(xc, yc, indexing="ij")
                xx = np.repeat(xx[:, :, None], rho.shape[2], axis=2)
                yy = np.repeat(yy[:, :, None], rho.shape[2], axis=2)
                rr = np.hypot(xx - xc0, yy - yc0)
                fluid = (rr > r_in) & (rr < r_out)
                if not fluid.any():
                    continue
                ex = exact(xx, yy, ini)
                if var == "rho":
                    num = rho
                else:
                    mx, my = field("ru"), field("rv")
                    speed = np.hypot(mx, my) / rho
                    if var == "speed":
                        num = speed
                    else:
                        num = (gamma - 1.0) * (field("rE") - 0.5 * rho * speed**2)
                diff = np.abs(num - ex[var])[fluid]
                err1 += float(diff.sum())
                errinf = max(errinf, float(diff.max()))
                count += int(diff.size)
    if count == 0 or dxyz is None:
        sys.exit(f"annulus_oracle: no fluid cell found in {work}")
    lx = float(ini["grid"]["emax_x"]) - float(ini["grid"]["emin_x"])
    return round(lx / dxyz[0]), err1 / count, errinf, count


def main() -> int:
    """Measure the errors of every run and the observed orders, print a report, return the exit status."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path, nargs="+", help="work directories, one per resolution")
    parser.add_argument("--var", choices=("rho", "p", "speed"), default="rho", help="variable measured")
    parser.add_argument("--order-min", type=float, default=None, help="minimum L1 order of the finest pair")
    parser.add_argument("--compare", type=Path, nargs="+", default=None, help="baseline work directories")
    parser.add_argument("--ratio-min", type=float, default=None, help="minimum error ratio against the baseline")
    args = parser.parse_args()

    results = sorted(run_error(w, args.var) for w in args.work)
    status = 0
    prev = None
    for n, e1, einf, count in results:
        line = f"N {n:4d}: fluid cells {count:7d}  L1({args.var}) = {e1:.6e}  Linf({args.var}) = {einf:.6e}"
        if prev is not None:
            p1 = math.log(prev[1] / e1) / math.log(n / prev[0])
            pinf = math.log(prev[2] / einf) / math.log(n / prev[0])
            line += f"  order L1 {p1:+.2f}  Linf {pinf:+.2f}"
        print(line)
        prev = (n, e1, einf)
    if args.order_min is not None and len(results) > 1:
        (n0, e0, _, _), (n1, e1, _, _) = results[-2], results[-1]
        p = math.log(e0 / e1) / math.log(n1 / n0)
        ok = p >= args.order_min
        status = 0 if ok else 1
        print(f"finest-pair L1 order {p:+.2f} {'>=' if ok else '<'} {args.order_min}: {'PASS' if ok else 'FAIL'}")
    if args.compare:
        base = {n: e1 for n, e1, _, _ in (run_error(w, args.var) for w in args.compare)}
        for n, e1, _, _ in results:
            if n not in base:
                sys.exit(f"annulus_oracle: no baseline run with N = {n}")
            ratio = e1 / base[n]
            ok = args.ratio_min is None or ratio >= args.ratio_min
            status = status if ok else 1
            verdict = "" if args.ratio_min is None else (" PASS" if ok else " FAIL")
            print(f"N {n:4d}: L1 ratio against the baseline {ratio:.3e}{verdict}")
    return status


if __name__ == "__main__":
    sys.exit(main())
