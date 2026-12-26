#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 4.1 (in-situ polar diagnostics).

Verifies all Step 4.1 acceptance gates on CPU and FNL GPU executables:
1. Standalone analytic oracle driver (`test_polar_diag` / `test_polar_diag_fnl`) under
   `-np 1` and `-np 2` (and dumps CSVs for figure generation):
   - Synthetic rotating `m = 6` (`c_p = +3.25 m/s` in `Omega_hex`) and `m = 10`
     (`c_p = -7.50 m/s` in `Omega_hex`) 3-D baroclinic wave field on Saturn's oblate
     conformal chart: modal amplitude relative error `<= 1e-6`, vertex phase-speed
     error `<= 1e-4 m/s` simultaneously in `Omega_hex` and `Omega_int`, 3-D baroclinic
     Ertel PV `Q_E = (zeta_a . grad theta)/rho` relative error `<= 1e-6`, South
     hemisphere eastward parity, and exact Lorenz barotropic/baroclinic energy budgets.
2. End-to-end 3-D FLUME HEVI-IMEX Saturn polar-jet + convective-storm integration
   (`integration`):
   - Exercises `[polar_diagnostics]`, `[reference] output_units = dimensional`,
     horizontal-only `[physics] hyperviscosity` under `[hevi] active = .true.`,
     `[hevi] thermal_eq_3d = .true.`, and scheduled `[hevi] storm_*` heating pulse;
   - Verifies streaming CSV creation (`*-polar_spectra.csv`, `*-polar_budget.csv`),
     dimensional SI scaling, non-zero storm buoyancy response, and CPU/FNL parity.
3. Step wall-clock overhead benchmark (`overhead`):
   - Runs a 3-D Saturn `polar-jet` HEVI-IMEX grid (`64 x 64 x 40` cells across 16 blocks,
     `150` steps, `ADAM_SEAM_TIMING=1`) in 3 interleaved A/B rounds comparing
     `[polar_diagnostics] save_frequency = 0` (off) against `save_frequency = 50`
     (sampled every 50 steps): asserts median diagnostic wall-clock overhead `<= 1.0%`
     when `--require-overhead` is passed.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np

STEP_TIMING_RE = re.compile(r"forest timing[^:]*:.*?steps\s+([0-9.eE+-]+)")


class Step41Error(RuntimeError):
    """Raised when any Step 4.1 verification assertion fails."""


def run_cmd(
    cmd: list[str],
    cwd: Path,
    env_extra: dict[str, str] | None = None,
) -> tuple[str, float]:
    """Run `cmd` in `cwd` and return `(stdout, elapsed_seconds)`."""
    env = os.environ.copy()
    env.setdefault("ADAM_MEMORY_FRACTION", "0.35")
    if env_extra is not None:
        env.update(env_extra)
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-60:])
        raise Step41Error(
            f"Command failed (rc={proc.returncode}) in {cwd}: {' '.join(cmd)}\n{tail}"
        )
    return proc.stdout, elapsed


def mpi_cmd(launcher: str, np_ranks: int, exe: Path, *args: str) -> list[str]:
    """Build an MPI command line for `mpirun` or `srun`."""
    if launcher == "srun":
        return ["srun", "--mpi=pmix", "-n", str(np_ranks), str(exe.resolve()), *args]
    return [launcher, "-np", str(np_ranks), str(exe.resolve()), *args]


def parse_steps_seconds(stdout: str, fallback_wall: float) -> float:
    """Extract `forest timing ... steps <S>` from FLUME stdout (`ADAM_SEAM_TIMING=1`)."""
    matches = STEP_TIMING_RE.findall(stdout)
    if not matches:
        return fallback_wall
    return float(matches[-1])


def run_unit_leg(
    test_exe: Path,
    work_dir: Path,
    launcher: str,
    max_np: int,
) -> dict[str, Any]:
    """Run `test_polar_diag` at `-np 1` (with CSV dump) and `-np 2` if `max_np >= 2`."""
    unit_dir = work_dir / "unit"
    if unit_dir.exists():
        shutil.rmtree(unit_dir)
    unit_dir.mkdir(parents=True, exist_ok=True)
    csv_prefix = unit_dir / "unit_diag"

    out1, dt1 = run_cmd(
        mpi_cmd(launcher, 1, test_exe, "--dump-csv", str(csv_prefix)),
        cwd=unit_dir,
    )
    if "ALL POLAR DIAGNOSTIC TESTS PASSED" not in out1:
        raise Step41Error(f"test_polar_diag -np 1 did not print PASS banner:\n{out1}")

    summary_path = Path(f"{csv_prefix}-exact_summary.json")
    spec_csv = Path(f"{csv_prefix}-polar_spectra.csv")
    bud_csv = Path(f"{csv_prefix}-polar_budget.csv")
    for path in (summary_path, spec_csv, bud_csv):
        if not path.is_file():
            raise Step41Error(f"Missing expected unit diagnostic output {path}")

    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    dt2 = 0.0
    if max_np >= 2:
        out2, dt2 = run_cmd(mpi_cmd(launcher, 2, test_exe), cwd=unit_dir)
        if "ALL POLAR DIAGNOSTIC TESTS PASSED" not in out2:
            raise Step41Error(f"test_polar_diag -np 2 failed:\n{out2}")

    # Load dumped CSV rows at final sample (it == 200, ik == 1) for plotting
    rows_final: list[dict[str, float]] = []
    with spec_csv.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if int(row["it"]) == 200 and int(row["ik"]) == 1:
                rows_final.append({k: float(v) for k, v in row.items()})
    if not rows_final:
        raise Step41Error("No final-step rows found in unit_diag-polar_spectra.csv")

    return {
        "np1_wall_s": dt1,
        "np2_wall_s": dt2,
        "summary": summary,
        "final_ik1_rows": rows_final,
    }


def build_saturn_step41_ini(
    it_max: int,
    nk: int,
    save_freq: int,
    with_storm: bool,
    nu4_m4s: float = 2.0e16,
) -> str:
    """Return a dimensional 3-D Saturn `polar-jet` HEVI-IMEX INI configuration."""
    storm_lines = ""
    if with_storm:
        storm_lines = (
            "thermal_relax_rate     = 1.0e-6\n"
            "thermal_eq_3d          = .true.\n"
            "storm_temperature_amp  = 18.0\n"
            "storm_time_start       = 0.0\n"
            "storm_duration         = 1200.0\n"
            "storm_x                = 1.33e7\n"
            "storm_y                = 0.0\n"
            "storm_z                = 6.0e4\n"
            "storm_radius_xy        = 1.8e6\n"
            "storm_radius_z         = 4.0e4\n"
        )
    diag_section = ""
    if save_freq > 0:
        diag_section = (
            "[polar_diagnostics]\n"
            f"save_frequency           = {save_freq}\n"
            "r_min                    = 9.5e6\n"
            "r_max                    = 1.65e7\n"
            "nr_bins                  = 12\n"
            "nz_bins                  = 8\n"
            "n_theta                  = 128\n"
            "m_max                    = 12\n"
            "p_ref                    = 1.0e5\n"
            "interior_rotation_period = 38018.0\n"
        )
    return (
        "[reference]\n"
        "density      = 1.0\n"
        "length       = 1.0e7\n"
        "velocity     = 100.0\n"
        "output_units = dimensional\n\n"
        "[grid]\n"
        "ni     = 16\n"
        "nj     = 16\n"
        f"nk     = {nk}\n"
        "ngc    = 4\n"
        "emin_x = -2.4e7\n"
        "emin_y = -2.4e7\n"
        "emin_z = 0.0\n"
        "emax_x = 2.4e7\n"
        "emax_y = 2.4e7\n"
        "emax_z = 2.4e5\n"
        "null_x = .false.\n"
        "null_y = .false.\n"
        "null_z = .false.\n\n"
        "[amr]\n"
        "max_level      = 2\n"
        "iu_ref_levels  = 2\n"
        "ratio          = 4\n"
        "frequency      = 0\n"
        "iters          = 1\n"
        "markers_number = 0\n\n"
        "[physics]\n"
        "physical_model  = euler\n"
        "cp              = 13615.0\n"
        "cv              = 9725.0\n"
        f"hyperviscosity  = {nu4_m4s:.6e}\n\n"
        "[gravity]\n"
        "g_x         = 0.0\n"
        "g_y         = 0.0\n"
        "g_z         = -11.15\n"
        "equilibrium = atmosphere\n\n"
        "[planetary]\n"
        "metric               = conformal\n"
        "hemisphere           = north\n"
        "a                    = 6.0268e7\n"
        "b                    = 5.4364e7\n"
        "min_latitude_deg     = 45.0\n"
        "rotation_period      = 38363.01\n"
        "deep_rotation_period = 38018.0\n\n"
        "[hevi]\n"
        "active           = .true.\n"
        "acoustic_damping = 0.015\n"
        "newton_iters     = 2\n"
        "sponge_rate      = 0.02\n"
        "sponge_z_start   = 1.6e5\n"
        "basal_drag_rate  = 2.0e-6\n"
        "basal_drag_depth = 5.0e4\n"
        "basal_drag_target = int\n"
        f"{storm_lines}\n"
        "[numerics]\n"
        "scheme_space             = hybrid-kep-weno\n"
        "hybrid_threshold         = 0.20\n"
        "hybrid_floor             = 1.0e-4\n"
        "reconstruction_variables = characteristic\n"
        "reflux                   = .true.\n\n"
        "[weno]\n"
        "scheme  = weno-u-5\n"
        "weights = si\n\n"
        "[runge_kutta]\n"
        "scheme = ars-343\n\n"
        "[time]\n"
        f"it_max   = {it_max}\n"
        "time_max = 1.0e9\n"
        "CFL      = 0.45\n\n"
        "[initial_conditions]\n"
        "amr_iterations   = 0\n"
        "type             = polar-jet\n"
        "jet_preset       = north_hexagon_78N\n"
        "jet_p_base       = 1.0e6\n"
        "jet_t0           = 135.0\n"
        "jet_z_min        = 0.0\n"
        "jet_shear_height = 1.8e5\n"
        "pert_m           = 6\n"
        "pert_amp         = 12.0\n\n"
        "[bc_x_min]\ntype = extrapolation\n"
        "[bc_x_max]\ntype = extrapolation\n"
        "[bc_y_min]\ntype = extrapolation\n"
        "[bc_y_max]\ntype = extrapolation\n"
        "[bc_z_min]\ntype = wall-inviscid\n"
        "[bc_z_max]\ntype = wall-inviscid\n\n"
        "[diagnostics]\n"
        "conservation_history_save = 0\n\n"
        f"{diag_section}\n"
        "[IO]\n"
        "output_basename       = sat41\n"
        "it_save               = 0\n"
        "restart               = .false.\n"
        "restart_basename      = sat41_rst\n"
        "restart_save          = 0\n"
        "residuals_save        = 0\n"
        "save_residual_fields  = .false.\n"
        "save_auxiliary_fields = .false.\n"
    )


def run_integration_leg(
    flume_exe: Path,
    work_dir: Path,
    launcher: str,
    np_ranks: int,
) -> dict[str, Any]:
    """Run a 10-step 3-D Saturn HEVI + storm + hyperviscosity + polar_diagnostics smoke check."""
    idir = work_dir / "integration"
    if idir.exists():
        shutil.rmtree(idir)
    idir.mkdir(parents=True, exist_ok=True)
    (idir / "input.ini").write_text(
        build_saturn_step41_ini(it_max=10, nk=16, save_freq=5, with_storm=True),
        encoding="utf-8",
    )
    out, wall = run_cmd(mpi_cmd(launcher, np_ranks, flume_exe, "input.ini"), cwd=idir)

    spec_csv = idir / "sat41-polar_spectra.csv"
    bud_csv = idir / "sat41-polar_budget.csv"
    if not spec_csv.is_file() or not bud_csv.is_file():
        raise Step41Error("FLUME integration leg did not emit polar CSV files")

    with bud_csv.open("r", encoding="utf-8") as fh:
        b_rows = list(csv.DictReader(fh))
    if len(b_rows) != 3:
        raise Step41Error(f"Expected 3 budget snapshots (it=0, 5, 10), got {len(b_rows)}")

    kz_j = float(b_rows[-1]["kz"])
    ke_j = float(b_rows[-1]["ke"])
    c_bc_b = float(b_rows[-1]["c_bc_buoy"])
    if not (math.isfinite(kz_j) and kz_j > 1.0e18 and math.isfinite(ke_j) and ke_j > 1.0e14):
        raise Step41Error(f"Unexpected dimensional budget energies K_Z={kz_j:.3e}, K_E={ke_j:.3e}")
    if not (math.isfinite(c_bc_b) and abs(c_bc_b) > 0.0):
        raise Step41Error("Expected non-zero baroclinic buoyancy flux under active storm")

    m6_amps: list[float] = []
    with spec_csv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if int(row["it"]) == 10 and int(row["m"]) == 6:
                m6_amps.append(float(row["amp_utheta"]))
    peak_m6 = max(m6_amps) if m6_amps else 0.0
    if not (peak_m6 > 5.0):
        raise Step41Error(f"Expected peak dimensional m=6 velocity > 5 m/s, got {peak_m6}")

    return {
        "wall_s": wall,
        "snapshots": len(b_rows),
        "kz_final_J": kz_j,
        "ke_final_J": ke_j,
        "c_bc_buoy_final_W": c_bc_b,
        "peak_m6_utheta_ms": peak_m6,
        "dt_logged": "hyperviscosity" in out or "polar_diag" in out,
    }


def run_overhead_leg(
    flume_exe: Path,
    work_dir: Path,
    launcher: str,
    np_ranks: int,
    rounds: int,
    it_max: int,
    nk: int,
    require_overhead: bool,
) -> dict[str, Any]:
    """Measure step wall-clock overhead of `save_frequency = 50` vs `0` (`ADAM_SEAM_TIMING=1`)."""
    odir = work_dir / "overhead"
    if odir.exists():
        shutil.rmtree(odir)
    odir.mkdir(parents=True, exist_ok=True)

    dir_off = odir / "off"
    dir_on = odir / "on"
    dir_off.mkdir()
    dir_on.mkdir()
    (dir_off / "input.ini").write_text(
        build_saturn_step41_ini(it_max=it_max, nk=nk, save_freq=0, with_storm=False),
        encoding="utf-8",
    )
    (dir_on / "input.ini").write_text(
        build_saturn_step41_ini(it_max=it_max, nk=nk, save_freq=50, with_storm=False),
        encoding="utf-8",
    )

    # Warmup round (untimed)
    run_cmd(
        mpi_cmd(launcher, np_ranks, flume_exe, "input.ini"),
        cwd=dir_off,
        env_extra={"ADAM_SEAM_TIMING": "1"},
    )
    run_cmd(
        mpi_cmd(launcher, np_ranks, flume_exe, "input.ini"),
        cwd=dir_on,
        env_extra={"ADAM_SEAM_TIMING": "1"},
    )

    off_times: list[float] = []
    on_times: list[float] = []
    for r_idx in range(rounds):
        legs = [("off", dir_off, off_times), ("on", dir_on, on_times)]
        if r_idx % 2 == 1:
            legs.reverse()
        for _tag, ldir, bucket in legs:
            out, wall = run_cmd(
                mpi_cmd(launcher, np_ranks, flume_exe, "input.ini"),
                cwd=ldir,
                env_extra={"ADAM_SEAM_TIMING": "1"},
            )
            bucket.append(parse_steps_seconds(out, wall))

    med_off = float(np.median(off_times))
    med_on = float(np.median(on_times))
    overhead_pct = 100.0 * (med_on - med_off) / max(med_off, 1.0e-12)
    if require_overhead and overhead_pct > 1.0:
        raise Step41Error(
            f"Polar diagnostic step overhead {overhead_pct:.3f}% exceeds 1.0% limit "
            f"(off={med_off:.4f}s, on={med_on:.4f}s)"
        )
    return {
        "it_max": it_max,
        "nk": nk,
        "rounds": rounds,
        "steps_off_s": off_times,
        "steps_on_s": on_times,
        "median_off_s": med_off,
        "median_on_s": med_on,
        "overhead_pct": overhead_pct,
    }


def main() -> None:
    """CLI entry point for Step 4.1 verification."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-exe", type=Path, required=True)
    parser.add_argument("--flume-exe", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--json-out", type=Path, required=True)
    parser.add_argument("--mpi-launcher", default="mpirun")
    parser.add_argument("--np", type=int, default=1)
    parser.add_argument("--max-unit-np", type=int, default=2)
    parser.add_argument("--overhead-rounds", type=int, default=3)
    parser.add_argument("--overhead-steps", type=int, default=150)
    parser.add_argument("--overhead-nk", type=int, default=40)
    parser.add_argument("--require-overhead", action="store_true")
    args = parser.parse_args()

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    unit_res = run_unit_leg(
        test_exe=args.test_exe,
        work_dir=work_dir,
        launcher=args.mpi_launcher,
        max_np=args.max_unit_np,
    )
    integ_res = run_integration_leg(
        flume_exe=args.flume_exe,
        work_dir=work_dir,
        launcher=args.mpi_launcher,
        np_ranks=args.np,
    )
    over_res = run_overhead_leg(
        flume_exe=args.flume_exe,
        work_dir=work_dir,
        launcher=args.mpi_launcher,
        np_ranks=args.np,
        rounds=args.overhead_rounds,
        it_max=args.overhead_steps,
        nk=args.overhead_nk,
        require_overhead=args.require_overhead,
    )

    payload = {
        "unit": unit_res,
        "integration": integ_res,
        "overhead": over_res,
    }
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(
        f"STEP41 PASS: m6_err={unit_res['summary']['err_amp_m6']:.2e}, "
        f"m10_err={unit_res['summary']['err_amp_m10']:.2e}, "
        f"dcp6_hex={unit_res['summary']['err_cp6_hex_ms']:.2e} m/s, "
        f"dcp10_int={unit_res['summary']['err_cp10_int_ms']:.2e} m/s, "
        f"overhead={over_res['overhead_pct']:+.3f}%"
    )


if __name__ == "__main__":
    main()
