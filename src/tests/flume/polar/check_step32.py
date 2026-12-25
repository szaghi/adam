#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 3.2 (SELAH IMEX RK steppers).

Runs `test_stepper_imex` (CPU or FNL) and, on CPU, `test_stepper_object` and
`test_stepper_object_xfail`, parsing observed stiff-ODE and 1-D stiff-split
advection-diffusion PDE temporal convergence orders across all seven exposed
SELAH IMEX pairs (`ars-222`, `ars-232`, `ars-343`, `ars-443`, `kc-ark-3`,
`kc-ark-4`, `kc-ark-5`) and asserting:
- `ars-232`: `p_obs >= 1.95` on both stiff ODE and stiff PDE;
- `ars-343`: `p_obs >= 2.90` on both stiff ODE and stiff PDE;
- `kc-ark-4`: `p_obs >= 3.90` on both stiff ODE and stiff PDE;
- zero failed checks, zero NaNs, and CPU vs FNL convergence agreement when
  `--compare-json` is provided.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path
from typing import Any

REQUIRED_ORDERS: dict[str, float] = {
    "ars-222": 1.95,
    "ars-232": 1.95,
    "ars-343": 2.90,
    "ars-443": 2.90,
    "kc-ark-3": 2.90,
    "kc-ark-4": 3.90,
    "kc-ark-5": 4.50,
}

DT_ODE = [0.40 / 10, 0.40 / 20, 0.40 / 40, 0.40 / 80]
DT_PDE = [0.20 / 5, 0.20 / 10, 0.20 / 20, 0.20 / 40]


class Step32Error(RuntimeError):
    """Raised when a Step 3.2 gate assertion fails."""


def run_exe(cmd: list[str], expect_rc: int = 0) -> str:
    """Execute `cmd` and assert exit code equals `expect_rc`."""
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if proc.returncode != expect_rc:
        raise Step32Error(
            f"Command {' '.join(cmd)} exited with {proc.returncode} "
            f"(expected {expect_rc}):\n{proc.stdout}"
        )
    return proc.stdout


def parse_conv_table(text: str, prefix: str) -> dict[str, dict[str, Any]]:
    """Parse `ODE_CONV` or `PDE_CONV` lines emitted by `test_stepper_imex`."""
    pat = re.compile(
        rf"^{prefix}\s+(\S+)\s+e1=\s*([0-9.E+-]+)\s+e2=\s*([0-9.E+-]+)\s+"
        rf"e3=\s*([0-9.E+-]+)\s+e4=\s*([0-9.E+-]+)\s+p_obs=\s*([0-9.+-]+)",
        re.MULTILINE,
    )
    table: dict[str, dict[str, Any]] = {}
    for m in pat.finditer(text):
        scheme = m.group(1)
        errs = [float(m.group(i)) for i in range(2, 6)]
        p_obs = float(m.group(6))
        table[scheme] = {"errors": errs, "p_obs": p_obs}
    return table


def main() -> int:
    """CLI entry point for Step 3.2 verification."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--imex-exe",
        type=Path,
        required=True,
        help="Path to test_stepper_imex (or test_stepper_imex_fnl).",
    )
    parser.add_argument(
        "--stepper-exe",
        type=Path,
        default=None,
        help="Optional path to test_stepper_object (explicit RK regression).",
    )
    parser.add_argument(
        "--xfail-exe",
        type=Path,
        default=None,
        help="Optional path to test_stepper_object_xfail.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional output JSON summary path.",
    )
    parser.add_argument(
        "--compare-json",
        type=Path,
        default=None,
        help="Optional peer backend JSON summary for CPU vs FNL parity check.",
    )
    args = parser.parse_args()

    imex_exe = args.imex_exe.resolve()
    out_imex = run_exe([str(imex_exe)])
    if "test_stepper_imex: PASSED" not in out_imex or "FAIL " in out_imex:
        raise Step32Error(f"test_stepper_imex failed:\n{out_imex}")

    backend = "fnl" if "BACKEND: fnl" in out_imex else "cpu"
    ode_conv = parse_conv_table(out_imex, "ODE_CONV")
    pde_conv = parse_conv_table(out_imex, "PDE_CONV")

    for scheme, min_ord in REQUIRED_ORDERS.items():
        if scheme not in ode_conv or scheme not in pde_conv:
            raise Step32Error(f"Missing convergence record for {scheme}")
        if ode_conv[scheme]["p_obs"] < min_ord:
            raise Step32Error(
                f"{scheme} ODE order {ode_conv[scheme]['p_obs']:.4f} < {min_ord}"
            )
        if pde_conv[scheme]["p_obs"] < min_ord:
            raise Step32Error(
                f"{scheme} PDE order {pde_conv[scheme]['p_obs']:.4f} < {min_ord}"
            )

    explicit_reg: dict[str, str] = {}
    if args.stepper_exe is not None and args.stepper_exe.is_file():
        out_st = run_exe([str(args.stepper_exe.resolve())])
        if "test_stepper_object: ok" not in out_st or "FAIL " in out_st:
            raise Step32Error(f"test_stepper_object failed:\n{out_st}")
        explicit_reg["test_stepper_object"] = "PASSED"

    if args.xfail_exe is not None and args.xfail_exe.is_file():
        xf = args.xfail_exe.resolve()
        run_exe([str(xf)], expect_rc=1)
        run_exe([str(xf), "ars-343"], expect_rc=0)
        run_exe([str(xf), "kc-ark-4"], expect_rc=0)
        explicit_reg["test_stepper_object_xfail"] = "PASSED"

    summary: dict[str, Any] = {
        "backend": backend,
        "exe": str(imex_exe),
        "dt_ode": DT_ODE,
        "dt_pde": DT_PDE,
        "ode_convergence": ode_conv,
        "pde_convergence": pde_conv,
        "explicit_regression": explicit_reg,
    }

    if args.compare_json is not None:
        peer = json.loads(args.compare_json.read_text(encoding="utf-8"))
        max_abs_diff = 0.0
        max_scaled_ratio = 0.0
        for key in ("ode_convergence", "pde_convergence"):
            for scheme in REQUIRED_ORDERS:
                e_loc = summary[key][scheme]["errors"]
                e_peer = peer[key][scheme]["errors"]
                for a, b in zip(e_loc, e_peer, strict=True):
                    diff = abs(a - b)
                    tol = 1.0e-12 + 2.0e-5 * abs(b)
                    max_abs_diff = max(max_abs_diff, diff)
                    max_scaled_ratio = max(max_scaled_ratio, diff / tol)
        if max_scaled_ratio > 1.0:
            raise Step32Error(
                f"CPU vs FNL convergence error mismatch: ratio {max_scaled_ratio:.3e} > 1 "
                f"(max |diff| = {max_abs_diff:.3e})"
            )
        summary["peer_max_abs_error_diff"] = max_abs_diff
        summary["peer_max_tol_ratio"] = max_scaled_ratio
        print(
            f"[3.2 compare] PASS: CPU vs FNL error curves match "
            f"(max |diff|={max_abs_diff:.3e}, tol_ratio={max_scaled_ratio:.3e})"
        )

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    o232, p232 = ode_conv["ars-232"]["p_obs"], pde_conv["ars-232"]["p_obs"]
    o343, p343 = ode_conv["ars-343"]["p_obs"], pde_conv["ars-343"]["p_obs"]
    okc4, pkc4 = ode_conv["kc-ark-4"]["p_obs"], pde_conv["kc-ark-4"]["p_obs"]
    print(
        f"[3.2 {backend}] PASS: "
        f"ars-232=(ODE {o232:.3f}, PDE {p232:.3f}), "
        f"ars-343=(ODE {o343:.3f}, PDE {p343:.3f}), "
        f"kc-ark-4=(ODE {okc4:.3f}, PDE {pkc4:.3f})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
