#!/usr/bin/env python3
"""Measure the time order of PRISM's coil-driven rmf case on three integrator paths (issue #134, step 2.6, D10).

Why: #134 1.2 (L2) stamps the coil currents at each stage's time (SELAH's `stage_time`) instead of the step's start.
A current taken at the step's start is a first-order error in time, whatever the scheme; at the stage time the scheme
keeps its order. This measures it: the rmf case of input.ini (four AC coils switched on by the C^2 envelope over
time_delay, 32^3 cells, the run ending at time_max exactly) on

* `runge-kutta-2` (Heun, order 2) and `runge-kutta-3` (TVD-RK3, order 3): the two-register path of the stepper;
* `runge-kutta-ssp-54` (SSP(5,4), order 4): the Butcher path;

each at dt, dt/2, dt/4 and at dt/16 (the reference): CFL 0.1, 0.05, 0.025, 0.00625 for the two-register schemes (Heun
is mildly unstable on the imaginary axis, |R(iy)|^2 = 1 + y^4/4: a small CFL keeps the growth of the grid modes out of
the measure) and CFL 0.4, 0.2, 0.1, 0.025 for SSP(5,4) (at CFL 0.1 its fourth-order error, 4.6e-12, already sits on the
round-off floor of the measure, ~4e-13: the scheme conserves energy, so rounding accumulates about linearly in the
number of steps, ~N eps at the reference). The grid and the space
operator are the same in every run, so a difference between two runs is the time error alone. The error of a run is
the electromagnetic energy norm of its difference from the reference at time_max, over the reference's:

    e = ( sum_cells (|dD|^2 / eps0 + |dB|^2 / mu0) / sum_cells (|D_ref|^2 / eps0 + |B_ref|^2 / mu0) )^(1/2),

interior cells of every block (the decomposition is the same in every run). The observed order of a halving is
p = log2(e(h) / e(h/2)); the finest halving (dt/2 to dt/4) must be within 0.15 of the scheme's order. With the
reference at dt/16 the measured error is e(h) - e(dt/16), which biases p by less than 0.07 for these orders.

Usage:
    coils_order.py <out>                      (the run directories <out>/<scheme>-<cfl>/, written by run.sh)
    coils_order.py --figure <docs/public/prism> <out>/results.json   (the figure, light and dark, from the results)

Writes <out>/results.json; exit status 0 when every scheme passes, 1 otherwise.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

C0 = 299792458.0
MU0 = 1.25663706212e-6
EPS0 = 1.0 / (MU0 * C0**2)
NGC = 3
BASENAME = "coils_order"
SCHEMES = {"rk2": ("runge-kutta-2", 2), "rk3": ("runge-kutta-3", 3), "ssp54": ("runge-kutta-ssp-54", 4)}
LADDER = {  # (dt, dt/2, dt/4), dt/16 as CFL
    "rk2": (("0.1", "0.05", "0.025"), "0.00625"),
    "rk3": (("0.1", "0.05", "0.025"), "0.00625"),
    "ssp54": (("0.4", "0.2", "0.1"), "0.025"),
}
TOL = 0.15


def final_fields(run: Path) -> tuple[float, dict]:
    """Return the final time (from the run log) and {block: (D, B)} of the last checkpoint of every rank."""
    import h5py
    import numpy as np

    files = [p for p in run.glob(f"{BASENAME}-*-proc*.h5") if "restart" not in p.name]
    if not files:
        sys.exit(f"coils_order: no checkpoint in {run}")
    last = max(int(p.name.split("-")[1]) for p in files)
    fields = {}
    for path in (p for p in files if int(p.name.split("-")[1]) == last):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                cut = (slice(NGC, -NGC),) * 3
                d = np.stack([h5[f"{blk}-{v}"][()][cut] for v in ("Dx", "Dy", "Dz")])
                b = np.stack([h5[f"{blk}-{v}"][()][cut] for v in ("Bx", "By", "Bz")])
                fields[blk] = (d, b)
    saves = [ln for ln in (run / "log.txt").read_text().splitlines() if "save HDF5 files t:" in ln]
    t_end = max(float(ln.split("time:")[1].split(",")[0]) for ln in saves)
    return t_end, fields


def energy(d, b) -> float:  # noqa: ANN001
    return float((d**2).sum() / EPS0 + (b**2).sum() / MU0)


def measure(out: Path) -> dict:
    """The errors and observed orders of every scheme."""
    res: dict = {}
    for name, (scheme, order) in SCHEMES.items():
        cfls, ref_cfl = LADDER[name]
        t_ref, ref = final_fields(out / f"{name}-{ref_cfl}")
        norm = sum(energy(d, b) for d, b in ref.values())
        errs, times = [], []
        for cfl in cfls:
            t, run = final_fields(out / f"{name}-{cfl}")
            if set(run) != set(ref):
                sys.exit(f"coils_order: {name}-{cfl} and the reference have different blocks")
            errs.append(math.sqrt(sum(energy(run[k][0] - ref[k][0], run[k][1] - ref[k][1]) for k in ref) / norm))
            times.append(t)
        orders = [math.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]
        res[name] = {
            "scheme": scheme,
            "expected_order": order,
            "cfl": list(cfls),
            "cfl_reference": ref_cfl,
            "time_end": times + [t_ref],
            "error": errs,
            "orders": orders,
            "pass": abs(orders[-1] - order) <= TOL,
        }
    return res


def figure(results: Path, docs: Path) -> None:
    """The error against dt for the three schemes, with the slopes 2, 3, 4 (light and dark, figure_theme)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "docs" / "scripts"))
    from figure_theme import theme

    res = json.loads(results.read_text())
    docs.mkdir(parents=True, exist_ok=True)
    for name in ("light", "dark"):
        with (
            matplotlib.rc_context({"figure.facecolor": "#f3ede1", "savefig.facecolor": "#f3ede1", "font.size": 8.0}),
            theme(name),
        ):
            fig, ax = plt.subplots(figsize=(4.6, 3.4), layout="constrained")
            for key, marker in zip(SCHEMES, ("o", "s", "^"), strict=True):
                r = res[key]
                h = [1.0, 0.5, 0.25]
                ax.loglog(h, r["error"], marker=marker, label=f"{r['scheme']} (p = {r['orders'][-1]:.2f})")
                p = r["expected_order"]
                ax.loglog(h, [r["error"][-1] * (x / h[-1]) ** p for x in h], color="0.5", lw=0.7, ls="--")
            ax.set_xlabel(r"$\Delta t / \Delta t_0$ ($\Delta t_0$: CFL 0.1, SSP(5,4) 0.4)")
            ax.set_ylabel("energy-norm error at $t_{end}$")
            ax.grid(True, which="major")
            ax.legend(fontsize=6.5)
            fname = docs / "coils-order.png"  # theme("dark") saves it as coils-order-dark.png
            fig.savefig(fname, dpi=150)
            plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("path", type=Path, help="the run directory, or results.json with --figure")
    ap.add_argument("--figure", type=Path, metavar="DOCS_DIR")
    args = ap.parse_args()
    if args.figure:
        figure(args.path, args.figure)
        return 0
    res = measure(args.path)
    (args.path / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    ok = True
    for r in res.values():
        e = ", ".join(f"{x:.3e}" for x in r["error"])
        p = ", ".join(f"{x:.3f}" for x in r["orders"])
        span = max(r["time_end"]) - min(r["time_end"])
        print(f"{r['scheme']:20s} errors {e}  orders {p}  expected {r['expected_order']}  "
              f"t_end spread {span:.1e} s  {'PASS' if r['pass'] else 'FAIL'}")
        ok &= r["pass"]
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
