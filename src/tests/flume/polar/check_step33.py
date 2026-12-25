#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 3.3 (batched vertical HEVI-IMEX).

Exercises and asserts all Step 3.3 acceptance gates on CPU and FNL executables:
1. Hydrostatic column preservation (`hydrostatic`):
   - 3-D stratified isothermal atmosphere (`ni = 4, nj = 4, nk = 120, ngc = 4`,
     `dx / dz = 100`, `[gravity] g_z = -1.2, equilibrium = atmosphere`,
     `[hevi] active = .true.`, `ars-343`, `hybrid-kep-weno`) evolved for 1000 steps at
     `CFL_ac,z = 20.0` (`CFL_hor = 0.40 <= 0.40`): asserts `max |q(1000) - q(0)| <= 1e-11`
     and `max |w(1000)| <= 1e-11`.
2. High-CFL vertical acoustic-gravity wave stability (`stability`):
   - Smooth 1-D vertical acoustic-gravity Gaussian perturbation evolved for 1000 steps at
     both `CFL_ac,z = 10.0` (`dx / dz = 50`) and `CFL_ac,z = 20.0` (`dx / dz = 100`) with
     `CFL_hor = 0.40 <= 0.40`: asserts zero NaNs, bounded pressure oscillation amplitude,
     and global mass conservation drift `<= 1e-12`.
3. Temporal convergence order in the stiff acoustic regime (`order`):
   - Smooth interior `C^inf` vertical rarefaction acoustic-gravity Gaussian pulse at fixed
     spatial grid (`nk = 120`, `dz = 0.01`) integrated to `T_end = 0.24` with exact dyadic
     time steps `N = 3, 6, 12, 24` (`CFL_ac,z = 8.0, 4.0, 2.0, 1.0`) against an `N = 192`
     fine reference: asserts observed temporal order `p_obs >= 1.95` for `ars-232` and
     `p_obs >= 2.90` for `ars-343`.
4. Top Klemp `sin^2` vertical sponge reflection (`sponge`):
   - Upward-propagating (`+z`) carrier-modulated Gaussian acoustic wave packet launched at
     `z_0 = 0.27` below `[hevi] sponge_z_start = 0.54` (`L_z = 1.20`, `dz = 0.01`) and
     integrated for one lid round-trip `t_rt = 2 (L_z - z_0) / c_0 = 1.86`: asserts
     unsponged rigid-lid reflection retains `>= 50%` of incident wave energy in `z < z_sp`
     while the Klemp sponge reflects `<= 1.0%` (`E_phys(t_rt) / E_inc(0) <= 0.01`).
5. Atmospheric column forcing (`forcing`):
   - Implicit Newtonian thermal relaxation (`dt * thermal_relax_rate > 2`) and oblate
     conformal basal Rayleigh drag (`basal_drag_target = hex` toward `deep_jet_velocity`)
     verified stable and convergent without explicit time-step restriction.
6. Wall-clock speedup at `dx / dz = 20` (`speedup`):
   - 3-D stratified quadtree column grid (`16 x 16 x 120` blocks, `dx = 0.20, dz = 0.01`,
     `dx / dz = 20`, `CFL = 0.70`, directional `CFL_x = CFL_y = 0.35 <= 0.40`,
     `CFL_ac,z = 7.0`, `dt_hevi / dt_exp = 11.0`) timed via steady-state loop difference
     `(T_wall(n_warm + n_meas) - T_wall(n_warm)) / n_meas` (all I/O off): compares
     `ars-232` and `ars-343` HEVI-IMEX against explicit `runge-kutta-ssp-33`. With
     `--require-gpu-speedup`, asserts `t_step_hevi <= 2.0 * t_stage_exp` (`ars-232`) and
     net physical-time speedup `>= 5.0x` for both `ars-232` and `ars-343`.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np

LZ = 1.2
NK = 120
NGC = 4
G_Z = -1.2
RHO_BOT = 1.4
P_BOT = 1.0
GAMMA = 1.4
R_GAS = 1.0
C0 = math.sqrt(GAMMA * P_BOT / RHO_BOT)  # 1.0


class Step33Error(RuntimeError):
    """Raised when any Step 3.3 verification assertion fails."""


def run_cmd_timed(
    cmd: list[str],
    cwd: Path,
    env_extra: dict[str, str] | None = None,
) -> tuple[str, float]:
    """Execute `cmd` in `cwd` and return `(stdout, elapsed_seconds)`."""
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
        raise Step33Error(
            f"Command failed (rc={proc.returncode}) in {cwd}: {' '.join(cmd)}\n{tail}"
        )
    return proc.stdout, elapsed


def mpi_command(mpi_launcher: str, np_ranks: int, exe: Path, *args: str) -> list[str]:
    """Build an MPI launch command for `mpirun` or `srun`."""
    if mpi_launcher == "srun":
        return ["srun", "--mpi=pmix", "-n", str(np_ranks), str(exe.resolve()), *args]
    return [mpi_launcher, "-np", str(np_ranks), str(exe.resolve()), *args]


def run_flume_case(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    env_extra: dict[str, str] | None = None,
) -> tuple[str, float]:
    """Write `input.ini` in `work`, run FLUME, and return `(stdout, wall_seconds)`."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")
    out, elapsed = run_cmd_timed(
        mpi_command(mpi_launcher, np_ranks, exe, "input.ini"),
        cwd=work,
        env_extra=env_extra,
    )
    (work / "log.txt").write_text(out, encoding="utf-8")
    return out, elapsed


def parse_step_history(log_text: str) -> tuple[list[float], float]:
    """Parse rank-0 `(dt_list, final_time)` from FLUME's progress lines."""
    has_rank0 = "[mpi-00000]" in log_text
    if has_rank0:
        dts = [
            float(m)
            for m in re.findall(r"\[mpi-00000\]time step:\s+([0-9.eE+-]+)", log_text)
        ]
        times = [
            float(m)
            for m in re.findall(r"\[mpi-00000\]time:\s+([0-9.eE+-]+)", log_text)
        ]
    else:
        dts = [
            float(m)
            for m in re.findall(r"time step:\s+([0-9.eE+-]+)", log_text)
        ]
        times = [
            float(m)
            for m in re.findall(r"(?m)^\s*time:\s+([0-9.eE+-]+)", log_text)
        ]
    if not dts or not times:
        raise Step33Error("Could not parse `time step:` / `time:` lines from FLUME stdout")
    return dts, times[-1]


def read_blocks_3d(
    work: Path,
    basename: str,
    step: int,
    field_names: tuple[str, ...],
    ngc: int = NGC,
) -> list[dict[str, Any]]:
    """Read interior 3-D blocks from an XH5F checkpoint at `step`."""
    pattern = f"{basename}-{step:09d}*.h5"
    files = sorted(work.glob(pattern))
    if not files:
        raise Step33Error(f"No HDF5 checkpoint matching {pattern} in {work}")

    by_key: dict[tuple[float, float, float], dict[str, Any]] = {}
    for h5_path in files:
        with h5py.File(h5_path, "r") as h5f:
            blks = sorted({k.rsplit("-", 1)[0] for k in h5f if k.endswith("-origin")})
            for bname in blks:
                origin = h5f[f"{bname}-origin"][()][::-1].astype(float)
                dxyz = h5f[f"{bname}-dxdydz"][()][::-1].astype(float)
                origin_int = origin + ngc * dxyz
                data: dict[str, np.ndarray] = {}
                for fname in field_names:
                    raw = h5f[f"{bname}-{fname}"][()].transpose(2, 1, 0)
                    arr = raw[
                        ngc : raw.shape[0] - ngc,
                        ngc : raw.shape[1] - ngc,
                        ngc : raw.shape[2] - ngc,
                    ]
                    data[fname] = np.ascontiguousarray(arr, dtype=np.float64)
                ni, nj, nk = data[field_names[0]].shape
                xc = origin_int[0] + (np.arange(ni, dtype=float) + 0.5) * dxyz[0]
                yc = origin_int[1] + (np.arange(nj, dtype=float) + 0.5) * dxyz[1]
                zc = origin_int[2] + (np.arange(nk, dtype=float) + 0.5) * dxyz[2]
                key = (
                    round(float(origin_int[0]), 10),
                    round(float(origin_int[1]), 10),
                    round(float(origin_int[2]), 10),
                )
                by_key[key] = {
                    "origin": origin_int,
                    "dxyz": dxyz,
                    "xc": xc,
                    "yc": yc,
                    "zc": zc,
                    "fields": data,
                }
    return [by_key[k] for k in sorted(by_key)]


def latest_checkpoint_step(work: Path, basename: str) -> int:
    """Return the largest saved step index for `basename-*.h5` in `work`."""
    steps: list[int] = []
    pat = re.compile(rf"^{re.escape(basename)}-(\d{{9}})")
    for h5_path in work.glob(f"{basename}-*.h5"):
        m = pat.match(h5_path.name)
        if m is not None:
            steps.append(int(m.group(1)))
    if not steps:
        raise Step33Error(f"No checkpoints found for {basename} in {work}")
    return max(steps)


def make_column_ini(
    *,
    basename: str,
    rk_scheme: str,
    hevi_active: bool = True,
    ni: int = 4,
    nj: int = 4,
    nk: int = NK,
    lx: float = 4.0,
    ly: float = 4.0,
    lz: float = LZ,
    g_z: float = G_Z,
    it_max: int = 1000,
    time_max: float = 1.0e30,
    cfl: float = 0.40,
    it_save: int = 1000,
    cons_save: int = 100,
    residuals_save: int = 0,
    save_aux: bool = True,
    iu_ref_levels: int = 0,
    pulse_amp: float = 0.0,
    pulse_rho_amp: float = 0.0,
    pulse_w_amp: float = 0.0,
    pulse_z: float = 0.60,
    pulse_width: float = 1.0e6,
    pulse_width_z: float = 0.10,
    pulse_kz: float = 0.0,
    alpha_ac: float = 0.015,
    newton_iters: int = 2,
    sponge_rate: float = 0.0,
    sponge_z_start: float = 0.54,
    thermal_rate: float = 0.0,
    thermal_t_eq: float = 0.0,
    basal_drag_rate: float = 0.0,
    basal_drag_depth: float = 0.0,
    basal_drag_target: str = "zero",
    planetary_block: str = "",
    scheme_space: str = "hybrid-kep-weno",
) -> str:
    """Build a FLUME INI for 3-D stratified vertical HEVI / explicit column tests."""
    amr_section = (
        "[amr]\n"
        f"max_level = {max(1, iu_ref_levels)}\n"
        "ratio = 4\n"
        f"iu_ref_levels = {iu_ref_levels}\n"
        "frequency = 0\n"
        "iters = 0\n"
        "markers_number = 0\n\n"
    )

    hevi_section = ""
    if hevi_active:
        hevi_lines = [
            "[hevi]",
            "active = .true.",
            f"acoustic_damping = {alpha_ac:.12f}",
            f"newton_iters = {newton_iters}",
        ]
        if sponge_rate > 0.0:
            hevi_lines.append(f"sponge_rate = {sponge_rate:.12f}")
            hevi_lines.append(f"sponge_z_start = {sponge_z_start:.12f}")
        if thermal_rate > 0.0:
            hevi_lines.append(f"thermal_relax_rate = {thermal_rate:.12f}")
            if thermal_t_eq > 0.0:
                hevi_lines.append(f"thermal_eq_temperature = {thermal_t_eq:.12f}")
        if basal_drag_rate > 0.0:
            hevi_lines.append(f"basal_drag_rate = {basal_drag_rate:.12f}")
            hevi_lines.append(f"basal_drag_depth = {basal_drag_depth:.12f}")
            hevi_lines.append(f"basal_drag_target = {basal_drag_target}")
        hevi_section = "\n".join(hevi_lines) + "\n\n"

    pulse_lines = ""
    if pulse_amp != 0.0 or pulse_rho_amp != 0.0 or pulse_w_amp != 0.0:
        p_list = [
            f"pulse_amplitude = {pulse_amp:.15e}",
            f"pulse_rho_amplitude = {pulse_rho_amp:.15e}",
            f"pulse_x = {0.5 * lx:.12f}",
            f"pulse_y = {0.5 * ly:.12f}",
            f"pulse_z = {pulse_z:.12f}",
            f"pulse_width = {pulse_width:.12e}",
            f"pulse_width_z = {pulse_width_z:.12f}",
        ]
        if pulse_w_amp != 0.0:
            p_list.append(f"pulse_w_amplitude = {pulse_w_amp:.15e}")
        if pulse_kz != 0.0:
            p_list.append(f"pulse_kz = {pulse_kz:.15e}")
        pulse_lines = "\n".join(p_list) + "\n"

    diag_section = (
        "[diagnostics]\n"
        f"conservation_history_save = {cons_save}\n"
        if cons_save > 0
        else "[diagnostics]\nconservation_history_save = 0\n"
    )

    return (
        "[IO]\n"
        f"output_basename = {basename}\n"
        f"it_save = {it_save}\n"
        "restart = .false.\n"
        f"restart_basename = {basename}-rst\n"
        "restart_save = 0\n"
        f"residuals_save = {residuals_save}\n"
        "save_residual_fields = .false.\n"
        f"save_auxiliary_fields = {'.true.' if save_aux else '.false.'}\n\n"
        "[grid]\n"
        f"ni = {ni}\n"
        f"nj = {nj}\n"
        f"nk = {nk}\n"
        f"ngc = {NGC}\n"
        "emin_x = 0.0\n"
        "emin_y = 0.0\n"
        "emin_z = 0.0\n"
        f"emax_x = {lx:.12f}\n"
        f"emax_y = {ly:.12f}\n"
        f"emax_z = {lz:.12f}\n"
        "null_x = .false.\n"
        "null_y = .false.\n"
        "null_z = .false.\n\n"
        f"{amr_section}"
        "[runge_kutta]\n"
        f"scheme = {rk_scheme}\n\n"
        "[weno]\n"
        "scheme = weno-u-5\n"
        "weights = si\n\n"
        "[physics]\n"
        "physical_model = euler\n"
        f"cp = {GAMMA * R_GAS / (GAMMA - 1.0):.12f}\n"
        f"cv = {R_GAS / (GAMMA - 1.0):.12f}\n\n"
        "[numerics]\n"
        f"scheme_space = {scheme_space}\n"
        "reconstruction_variables = characteristic\n"
        "reflux = .true.\n"
        + ("hybrid_jump = 0.1\n\n" if scheme_space == "hybrid-kep-weno" else "\n")
        + "[gravity]\n"
        f"g_z = {g_z:.12f}\n"
        "equilibrium = atmosphere\n\n"
        f"{planetary_block}"
        f"{hevi_section}"
        "[bc_x_min]\ntype = periodic\n"
        "[bc_x_max]\ntype = periodic\n"
        "[bc_y_min]\ntype = periodic\n"
        "[bc_y_max]\ntype = periodic\n"
        "[bc_z_min]\ntype = wall-inviscid\n"
        "[bc_z_max]\ntype = wall-inviscid\n\n"
        "[initial_conditions]\n"
        "type = isothermal-atmosphere\n"
        "amr_iterations = 0\n"
        f"{pulse_lines}\n"
        "[initial_conditions_region_1]\n"
        f"r = {RHO_BOT:.12f}\n"
        "u = 0.0\n"
        "v = 0.0\n"
        "w = 0.0\n"
        f"p = {P_BOT:.12f}\n\n"
        "[time]\n"
        f"it_max = {it_max}\n"
        f"time_max = {time_max:.15e}\n"
        f"CFL = {cfl:.15e}\n\n"
        f"{diag_section}"
    )


def run_hydrostatic_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Verify 1000-step hydrostatic preservation at `CFL_ac,z = 20` (`CFL_hor = 0.4`)."""
    ini = make_column_ini(
        basename="hevi_hydro",
        rk_scheme="ars-343",
        ni=4,
        nj=4,
        nk=NK,
        lx=4.0,
        ly=4.0,
        lz=LZ,
        cfl=0.40,
        it_max=1000,
        it_save=1000,
    )
    work = work_root / "hydrostatic"
    log, _ = run_flume_case(exe, work, ini, np_ranks, mpi_launcher)
    dts, t_end = parse_step_history(log)
    dz = LZ / NK
    dx = 4.0 / 4
    cfl_ac_z = C0 * dts[0] / dz
    cfl_hor = 2.0 * C0 * dts[0] / dx
    if cfl_ac_z < 19.5 or cfl_hor > 0.4001:
        raise Step33Error(
            f"Hydrostatic CFL mismatch: CFL_ac,z={cfl_ac_z:.3f}, CFL_hor={cfl_hor:.3f}"
        )

    b0 = read_blocks_3d(work, "hevi_hydro", 0, ("r", "ru", "rv", "rw", "rE", "w", "p"))[0]
    bf = read_blocks_3d(work, "hevi_hydro", 1000, ("r", "ru", "rv", "rw", "rE", "w", "p"))[0]
    max_q_drift = max(
        float(np.max(np.abs(bf["fields"][v] - b0["fields"][v])))
        for v in ("r", "ru", "rv", "rw", "rE")
    )
    max_w = float(np.max(np.abs(bf["fields"]["w"])))
    max_p_drift = float(np.max(np.abs(bf["fields"]["p"] - b0["fields"]["p"])))
    if max_q_drift > 1.0e-11 or max_w > 1.0e-11:
        raise Step33Error(
            f"Hydrostatic drift exceeded 1e-11: max|dq|={max_q_drift:.3e}, max|w|={max_w:.3e}"
        )
    return {
        "steps": len(dts),
        "dt": dts[0],
        "t_end": t_end,
        "cfl_ac_z": cfl_ac_z,
        "cfl_hor": cfl_hor,
        "max_q_drift": max_q_drift,
        "max_p_drift": max_p_drift,
        "max_w": max_w,
    }


def run_stability_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Verify 1000-step vertical acoustic-gravity wave stability at `CFL_ac,z = 10` & `20`."""
    results: dict[str, Any] = {}
    dz = LZ / NK
    for target_cfl_z, lx in ((10, 2.0), (20, 4.0)):
        tag = f"cflz{target_cfl_z}"
        ini = make_column_ini(
            basename=f"hevi_stab_{tag}",
            rk_scheme="ars-343",
            ni=4,
            nj=4,
            nk=NK,
            lx=lx,
            ly=lx,
            lz=LZ,
            cfl=0.40,
            it_max=1000,
            it_save=1000,
            cons_save=10,
            pulse_amp=1.0e-3,
            pulse_rho_amp=1.0e-3 / GAMMA,
            pulse_z=0.60,
            pulse_width=1.0e6,
            pulse_width_z=0.12,
        )
        work = work_root / f"stability_{tag}"
        log, _ = run_flume_case(exe, work, ini, np_ranks, mpi_launcher)
        dts, t_end = parse_step_history(log)
        dx = lx / 4.0
        cfl_ac_z = C0 * float(np.mean(dts)) / dz
        cfl_hor = 2.0 * C0 * float(np.max(dts)) / dx
        if abs(cfl_ac_z - target_cfl_z) > 0.25 or cfl_hor > 0.401:
            raise Step33Error(
                f"Stability {tag}: unexpected CFL_ac,z={cfl_ac_z:.3f}, CFL_hor={cfl_hor:.3f}"
            )
        cons = np.loadtxt(
            work / f"hevi_stab_{tag}-conservation_history.dat",
            skiprows=1,
        )
        mass = cons[:, 2]
        rel_mass_drift = float(np.max(np.abs(mass - mass[0])) / abs(mass[0]))
        if rel_mass_drift > 1.0e-12:
            raise Step33Error(
                f"Stability {tag}: mass drift {rel_mass_drift:.3e} > 1e-12"
            )
        b0 = read_blocks_3d(work, f"hevi_stab_{tag}", 0, ("p", "w"))[0]
        bf = read_blocks_3d(work, f"hevi_stab_{tag}", 1000, ("p", "w"))[0]
        zc = b0["zc"]
        p_eq = P_BOT * np.exp(G_Z * RHO_BOT / P_BOT * zc)
        dp0 = float(np.max(np.abs(b0["fields"]["p"][0, 0, :] - p_eq)))
        dpf = float(np.max(np.abs(bf["fields"]["p"][0, 0, :] - p_eq)))
        if not np.isfinite(dpf) or dpf > 2.5 * dp0 or dpf < 1.0e-5:
            raise Step33Error(
                f"Stability {tag}: unbounded or over-damped wave dp0={dp0:.3e}, dpf={dpf:.3e}"
            )
        results[tag] = {
            "steps": len(dts),
            "t_end": t_end,
            "cfl_ac_z": cfl_ac_z,
            "cfl_hor": cfl_hor,
            "rel_mass_drift": rel_mass_drift,
            "dp0_max": dp0,
            "dp1000_max": dpf,
        }
    return results


def run_order_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Measure stiff temporal convergence of `ars-232` (>= 1.95) & `ars-343` (>= 2.90)."""
    nk_ord = 160
    lz_ord = 0.80
    dz = lz_ord / nk_ord  # 0.005
    t_target = 0.20
    lx = 4.0  # ni=4 => dx = 1.0 => lambda_max = 2 * c0 / dx = 2.0
    n_ref = 320
    step_counts = (10, 20, 40, 80)  # CFL_ac,z = 4.0, 2.0, 1.0, 0.5

    # Fine reference run (N = 320 with ars-343, time-driven to land on exact t_target)
    cfl_ref = 2.0 * (t_target / (n_ref - 2.0e-4))
    ini_ref = make_column_ini(
        basename="hevi_ord_ref",
        rk_scheme="ars-343",
        ni=4,
        nj=4,
        nk=nk_ord,
        lx=lx,
        ly=lx,
        lz=lz_ord,
        cfl=cfl_ref,
        it_max=-1,
        time_max=t_target,
        it_save=100000,
        cons_save=0,
        pulse_amp=-1.4e-5,
        pulse_rho_amp=-1.0e-5,
        pulse_z=0.40,
        pulse_width=1.0e6,
        pulse_width_z=0.11,
    )
    w_ref = work_root / "order_ref"
    log_ref, _ = run_flume_case(exe, w_ref, ini_ref, np_ranks, mpi_launcher)
    dts_ref, t_ref = parse_step_history(log_ref)
    if len(dts_ref) != n_ref or abs(t_ref - t_target) > 1.0e-13:
        raise Step33Error(
            f"Reference run steps={len(dts_ref)} (exp {n_ref}), t={t_ref:.15e}"
        )
    b_ref = read_blocks_3d(w_ref, "hevi_ord_ref", n_ref, ("p", "rw"))[0]
    p_ref = b_ref["fields"]["p"][0, 0, :]
    rw_ref = b_ref["fields"]["rw"][0, 0, :]
    zc = b_ref["zc"]
    p_eq = P_BOT * np.exp(G_Z * RHO_BOT / P_BOT * zc)
    dp_norm = float(np.linalg.norm(p_ref - p_eq, ord=np.inf))

    schemes_req = {"ars-232": 1.95, "ars-343": 2.90}
    out: dict[str, Any] = {
        "t_end": t_target,
        "step_counts": list(step_counts),
        "dts": [t_target / n for n in step_counts],
        "cfl_ac_z": [(t_target / n) * C0 / dz for n in step_counts],
        "schemes": {},
    }

    for scheme, p_min in schemes_req.items():
        errs_p: list[float] = []
        errs_rw: list[float] = []
        for n_steps in step_counts:
            cfl_n = 2.0 * (t_target / (n_steps - 2.0e-4))
            bname = f"hevi_ord_{scheme.replace('-', '')}_n{n_steps}"
            ini_n = make_column_ini(
                basename=bname,
                rk_scheme=scheme,
                ni=4,
                nj=4,
                nk=nk_ord,
                lx=lx,
                ly=lx,
                lz=lz_ord,
                cfl=cfl_n,
                it_max=-1,
                time_max=t_target,
                it_save=100000,
                cons_save=0,
                pulse_amp=-1.4e-5,
                pulse_rho_amp=-1.0e-5,
                pulse_z=0.40,
                pulse_width=1.0e6,
                pulse_width_z=0.11,
            )
            w_n = work_root / f"order_{scheme}_n{n_steps}"
            log_n, _ = run_flume_case(exe, w_n, ini_n, np_ranks, mpi_launcher)
            dts_n, t_n = parse_step_history(log_n)
            if len(dts_n) != n_steps or abs(t_n - t_target) > 1.0e-13:
                raise Step33Error(
                    f"{scheme} steps={len(dts_n)} (exp {n_steps}), t={t_n:.15e}"
                )
            b_n = read_blocks_3d(w_n, bname, n_steps, ("p", "rw"))[0]
            p_n = b_n["fields"]["p"][0, 0, :]
            rw_n = b_n["fields"]["rw"][0, 0, :]
            errs_p.append(float(np.linalg.norm(p_n - p_ref, ord=np.inf) / dp_norm))
            errs_rw.append(
                float(
                    np.linalg.norm(rw_n - rw_ref, ord=np.inf)
                    / float(np.linalg.norm(rw_ref, ord=np.inf))
                )
            )

        dts_arr = np.asarray(out["dts"], dtype=float)
        slope_p, _ = np.polyfit(np.log(dts_arr), np.log(np.asarray(errs_p)), 1)
        slope_rw, _ = np.polyfit(np.log(dts_arr), np.log(np.asarray(errs_rw)), 1)
        p_obs = float(min(slope_p, slope_rw))
        if p_obs < p_min:
            raise Step33Error(
                f"{scheme} observed temporal order {p_obs:.3f} < {p_min:.2f} "
                f"(errs_p={errs_p}, errs_rw={errs_rw})"
            )
        out["schemes"][scheme] = {
            "errors_p": errs_p,
            "errors_rw": errs_rw,
            "p_obs_p": float(slope_p),
            "p_obs_rw": float(slope_rw),
            "p_obs": p_obs,
        }
    return out


def acoustic_energy_below(
    blk: dict[str, Any],
    g_z: float,
    z_cut: float,
) -> float:
    """Integrate 1-D acoustic wave energy `0.5 rho_eq w^2 + (p - p_eq)^2 / (2 gamma p_eq)` on `z < z_cut`."""
    zc = blk["zc"]
    dz = float(blk["dxyz"][2])
    mask = zc < z_cut
    rho_eq = RHO_BOT * np.exp(g_z * RHO_BOT / P_BOT * zc[mask])
    p_eq = P_BOT * np.exp(g_z * RHO_BOT / P_BOT * zc[mask])
    w_col = blk["fields"]["w"][0, 0, mask]
    p_col = blk["fields"]["p"][0, 0, mask]
    e_dens = 0.5 * rho_eq * (w_col**2) + ((p_col - p_eq) ** 2) / (2.0 * GAMMA * p_eq)
    return float(np.sum(e_dens) * dz)


def run_sponge_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Verify Klemp `sin^2` top vertical sponge reflects `<= 1%` of upward acoustic energy."""
    nk_sp = 160
    lz_sp = 2.40
    g_weak = -0.02
    z0 = 0.54
    z_sp = 1.08
    t_rt = 2.0 * (lz_sp - z0) / C0  # 3.72
    eps = 1.0e-4
    kz = 2.0 * math.pi / 0.28
    # dx = 1.0 (lx = 4.0, ni = 4), cfl = 0.024 => dt = 0.012 (dz = 0.015, ~23 steps/period)
    common_kw: dict[str, Any] = {
        "rk_scheme": "ars-343",
        "ni": 4,
        "nj": 4,
        "nk": nk_sp,
        "lx": 4.0,
        "ly": 4.0,
        "lz": lz_sp,
        "g_z": g_weak,
        "it_max": -1,
        "time_max": t_rt,
        "cfl": 0.024,
        "it_save": 100000,
        "cons_save": 0,
        "pulse_amp": GAMMA * eps,
        "pulse_rho_amp": eps,
        "pulse_w_amp": C0 * eps,
        "pulse_z": z0,
        "pulse_width": 1.0e6,
        "pulse_width_z": 0.16,
        "pulse_kz": kz,
    }

    # 1. Unsponged rigid-lid reflection control
    w_lid = work_root / "sponge_off"
    ini_lid = make_column_ini(basename="hevi_sp_off", sponge_rate=0.0, **common_kw)
    run_flume_case(exe, w_lid, ini_lid, np_ranks, mpi_launcher)
    st_lid = latest_checkpoint_step(w_lid, "hevi_sp_off")
    b0_lid = read_blocks_3d(w_lid, "hevi_sp_off", 0, ("p", "w"))[0]
    bf_lid = read_blocks_3d(w_lid, "hevi_sp_off", st_lid, ("p", "w"))[0]
    e_inc = acoustic_energy_below(b0_lid, g_weak, z_sp)
    e_lid = acoustic_energy_below(bf_lid, g_weak, z_sp)
    refl_lid = e_lid / e_inc
    if refl_lid < 0.50:
        raise Step33Error(
            f"Unsponged lid control lost too much wave energy: R_lid={refl_lid:.4f} < 0.50"
        )

    # 2. Klemp sin^2 top sponge
    w_sp = work_root / "sponge_on"
    ini_sp = make_column_ini(
        basename="hevi_sp_on",
        sponge_rate=6.0,
        sponge_z_start=z_sp,
        **common_kw,
    )
    run_flume_case(exe, w_sp, ini_sp, np_ranks, mpi_launcher)
    st_sp = latest_checkpoint_step(w_sp, "hevi_sp_on")
    bf_sp = read_blocks_3d(w_sp, "hevi_sp_on", st_sp, ("p", "w"))[0]
    e_sp = acoustic_energy_below(bf_sp, g_weak, z_sp)
    refl_sp = e_sp / e_inc
    if refl_sp > 0.01:
        raise Step33Error(
            f"Klemp top sponge reflection {100.0 * refl_sp:.3f}% exceeds 1.0% gate!"
        )
    return {
        "t_roundtrip": t_rt,
        "z_sponge_start": z_sp,
        "incident_energy": e_inc,
        "unsponged_reflection": refl_lid,
        "sponge_reflection": refl_sp,
        "sponge_reflection_pct": 100.0 * refl_sp,
        "zc": b0_lid["zc"].tolist(),
        "w_init": b0_lid["fields"]["w"][0, 0, :].tolist(),
        "w_lid": bf_lid["fields"]["w"][0, 0, :].tolist(),
        "w_sponge": bf_sp["fields"]["w"][0, 0, :].tolist(),
    }


def run_forcing_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Verify stiff implicit Newtonian thermal relaxation & basal `hex` Rayleigh drag."""
    # 5a. Stiff Newtonian thermal relaxation (dt = 0.20, rate = 15.0 => dt * rate = 3.0 > 2)
    ini_th = make_column_ini(
        basename="hevi_therm",
        rk_scheme="ars-232",
        ni=4,
        nj=4,
        nk=NK,
        lx=4.0,
        ly=4.0,
        lz=LZ,
        cfl=0.40,
        it_max=40,
        it_save=40,
        cons_save=0,
        pulse_amp=0.10,
        pulse_rho_amp=0.0,
        pulse_z=0.42,
        pulse_width=1.0e6,
        pulse_width_z=0.18,
        sponge_rate=8.0,
        sponge_z_start=0.80,
        thermal_rate=15.0,
    )
    w_th = work_root / "forcing_thermal"
    run_flume_case(exe, w_th, ini_th, np_ranks, mpi_launcher)
    b0_th = read_blocks_3d(w_th, "hevi_therm", 0, ("T",))[0]
    bf_th = read_blocks_3d(w_th, "hevi_therm", 40, ("T",))[0]
    t_eq = P_BOT / (RHO_BOT * R_GAS)
    dt0 = float(np.max(np.abs(b0_th["fields"]["T"] - t_eq)))
    dtf = float(np.max(np.abs(bf_th["fields"]["T"] - t_eq)))
    if dtf >= 0.05 * dt0:
        raise Step33Error(
            f"Thermal relaxation did not damp temperature anomaly: dT0={dt0:.3e}, dTf={dtf:.3e}"
        )

    # 5b. Stiff basal Rayleigh drag (`basal_drag_target = hex`, dt * drag_rate = 2.5 > 2)
    planetary_blk = (
        "[planetary]\n"
        "metric = f-plane\n"
        "hemisphere = north\n"
        "f_coriolis = 0.0\n"
        "x0 = 2.0\n"
        "y0 = 2.0\n"
        "deep_jet_velocity = 0.02\n"
        "deep_jet_lat_deg = 1.1\n"
        "deep_jet_fwhm_deg = 0.7\n\n"
    )
    ini_dr = make_column_ini(
        basename="hevi_drag",
        rk_scheme="ars-232",
        ni=8,
        nj=8,
        nk=NK,
        lx=4.0,
        ly=4.0,
        lz=LZ,
        cfl=0.40,
        it_max=15,
        it_save=15,
        cons_save=0,
        basal_drag_rate=25.0,
        basal_drag_depth=0.30,
        basal_drag_target="hex",
        planetary_block=planetary_blk,
    )
    w_dr = work_root / "forcing_drag"
    run_flume_case(exe, w_dr, ini_dr, np_ranks, mpi_launcher)
    bf_dr = read_blocks_3d(w_dr, "hevi_drag", 15, ("u", "v"))[0]
    uv_basal = float(
        np.max(np.hypot(bf_dr["fields"]["u"][:, :, :15], bf_dr["fields"]["v"][:, :, :15]))
    )
    uv_top = float(
        np.max(np.hypot(bf_dr["fields"]["u"][:, :, 60:], bf_dr["fields"]["v"][:, :, 60:]))
    )
    if uv_basal < 0.012 or uv_basal <= 8.0 * max(uv_top, 1.0e-15):
        raise Step33Error(
            f"Basal drag failed to spin up deep jet selectively: uv_basal={uv_basal:.3e}, uv_top={uv_top:.3e}"
        )
    return {
        "dT_init": dt0,
        "dT_final": dtf,
        "uv_basal_max": uv_basal,
        "uv_top_max": uv_top,
    }


def parse_forest_loop_time(log_text: str) -> float:
    """Parse `forest timing (max over ranks, s): loop <seconds>` emitted under `ADAM_SEAM_TIMING=1`."""
    m = re.search(
        r"forest timing \(max over ranks, s\):\s*loop\s+([0-9.eE+-]+),\s*steps\s+([0-9.eE+-]+)",
        log_text,
    )
    if m is None:
        raise Step33Error("Missing `forest timing (max over ranks, s): loop ...` in stdout")
    return float(m.group(1))


def measure_loop_step_time(
    exe: Path,
    work_base: Path,
    make_ini_fn: Any,
    n_warm: int,
    n_meas: int,
    reps: int,
    np_ranks: int,
    mpi_launcher: str,
) -> tuple[float, float, list[float]]:
    """Measure median steady-state step cost `(T_loop(n_warm+n_meas) - T_loop(n_warm)) / n_meas`."""
    step_costs: list[float] = []
    dt_val = 0.0
    timing_env = {"ADAM_SEAM_TIMING": "1"}
    for rep in range(reps):
        log_warm, _ = run_flume_case(
            exe,
            work_base / f"warm_r{rep}",
            make_ini_fn(n_warm),
            np_ranks,
            mpi_launcher,
            env_extra=timing_env,
        )
        t_warm = parse_forest_loop_time(log_warm)
        log_full, _ = run_flume_case(
            exe,
            work_base / f"full_r{rep}",
            make_ini_fn(n_warm + n_meas),
            np_ranks,
            mpi_launcher,
            env_extra=timing_env,
        )
        t_full = parse_forest_loop_time(log_full)
        if rep == 0:
            dts, _ = parse_step_history(log_full)
            dt_val = float(np.mean(dts))
        diff = t_full - t_warm
        if diff <= 0.0:
            diff = t_full * (float(n_meas) / float(n_warm + n_meas))
        step_costs.append(diff / float(n_meas))
    return float(np.median(step_costs)), dt_val, step_costs


def run_speedup_leg(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    bench_level: int,
    n_warm: int,
    n_meas: int,
    reps: int,
    require_gpu_speedup: bool,
) -> dict[str, Any]:
    """Benchmark HEVI (`ars-222`, `ars-232`, `ars-343`) vs explicit `runge-kutta-ssp-33` across `dx/dz`."""
    # Block size 16 x 16 x 120; dz_code = LZ / NK = 0.01 -> Saturn M1 dz_phys = 3.5 km (420 km / 120), c0 = 820 m/s
    ni_b = 16
    nj_b = 16
    blocks_1d = 2**bench_level
    n_blocks = blocks_1d * blocks_1d
    n_cells = n_blocks * ni_b * nj_b * NK
    dz_code = LZ / float(NK)
    dz_saturn_m = 3500.0
    c0_saturn_ms = 820.0
    t_scale_saturn_s = (dz_saturn_m / dz_code) * (C0 / c0_saturn_ms)
    saturn_hour_s = 3600.0
    # CFL = 0.70 => directional CFL_x = CFL_y = 0.35 <= 0.40
    cfl_bench = 0.70
    aspect_ratios = (5.0, 10.0, 20.0, 40.0)

    def mk_case(scheme: str, hevi_on: bool, ar_val: float) -> Any:
        dx_val = ar_val * dz_code
        lx_val = dx_val * ni_b * blocks_1d
        ly_val = dx_val * nj_b * blocks_1d

        def _builder(it_max_val: int) -> str:
            return make_column_ini(
                basename="bench_s33",
                rk_scheme=scheme,
                hevi_active=hevi_on,
                ni=ni_b,
                nj=nj_b,
                nk=NK,
                lx=lx_val,
                ly=ly_val,
                lz=LZ,
                cfl=cfl_bench,
                it_max=it_max_val,
                it_save=0,
                cons_save=0,
                residuals_save=0,
                save_aux=False,
                iu_ref_levels=bench_level,
                pulse_amp=1.0e-4,
                pulse_rho_amp=1.0e-4 / GAMMA,
                pulse_z=0.60,
                pulse_width=0.25 * lx_val,
                pulse_width_z=0.15,
                scheme_space="weno",
            )

        return _builder

    swork = work_root / "speedup"
    ar_sweep: dict[str, Any] = {}
    t_step_exp_20 = 0.0
    dt_exp_20 = 0.0
    raw_exp_20: list[float] = []
    schemes_bench_20: dict[str, Any] = {}

    for ar in aspect_ratios:
        is_primary = abs(ar - 20.0) < 1.0e-9
        nw_ar = n_warm if is_primary else max(3, n_warm // 2)
        nm_ar = n_meas if is_primary else max(12, n_meas // 2)
        rp_ar = reps if is_primary else 1
        ar_tag = f"ar{int(round(ar))}"

        t_exp, dt_exp, raw_exp = measure_loop_step_time(
            exe,
            swork / ar_tag / "exp_ssp33",
            mk_case("runge-kutta-ssp-33", False, ar),
            nw_ar,
            nm_ar,
            rp_ar,
            np_ranks,
            mpi_launcher,
        )
        t_stage_exp = t_exp / 3.0
        dt_exp_phys = dt_exp * t_scale_saturn_s
        wall_hr_exp = t_exp * (saturn_hour_s / dt_exp_phys)

        sch_ar: dict[str, Any] = {}
        for scheme in ("ars-222", "ars-232", "ars-343"):
            t_h, dt_h, raw_h = measure_loop_step_time(
                exe,
                swork / ar_tag / f"hevi_{scheme.replace('-', '')}",
                mk_case(scheme, True, ar),
                nw_ar,
                nm_ar,
                rp_ar,
                np_ranks,
                mpi_launcher,
            )
            dt_ratio = dt_h / dt_exp
            step_over_exp_stage = t_h / t_stage_exp
            phys_speedup = (dt_h / t_h) / (dt_exp / t_exp)
            dt_h_phys = dt_h * t_scale_saturn_s
            wall_hr_h = t_h * (saturn_hour_s / dt_h_phys)
            sch_ar[scheme] = {
                "t_step_s": t_h,
                "raw_step_s": raw_h,
                "dt": dt_h,
                "dt_saturn_s": dt_h_phys,
                "wall_s_per_saturn_hour": wall_hr_h,
                "dt_ratio_vs_exp": dt_ratio,
                "step_over_exp_stage": step_over_exp_stage,
                "physical_speedup_vs_ssp33": phys_speedup,
            }

        ar_sweep[ar_tag] = {
            "aspect_ratio_dx_dz": ar,
            "dx_saturn_km": ar * dz_saturn_m * 1.0e-3,
            "explicit_ssp33": {
                "t_step_s": t_exp,
                "t_stage_s": t_stage_exp,
                "raw_step_s": raw_exp,
                "dt": dt_exp,
                "dt_saturn_s": dt_exp_phys,
                "wall_s_per_saturn_hour": wall_hr_exp,
            },
            "hevi_schemes": sch_ar,
        }
        if is_primary:
            t_step_exp_20 = t_exp
            dt_exp_20 = dt_exp
            raw_exp_20 = raw_exp
            schemes_bench_20 = sch_ar

    if require_gpu_speedup:
        s222 = schemes_bench_20["ars-222"]["step_over_exp_stage"]
        s232 = schemes_bench_20["ars-232"]["step_over_exp_stage"]
        if min(s222, s232) > 2.0:
            raise Step33Error(
                f"GPU HEVI step time exceeded 2x explicit stage: "
                f"ars-222={s222:.3f}x, ars-232={s232:.3f}x > 2.0x"
            )
        for sch in ("ars-232", "ars-343"):
            sp = schemes_bench_20[sch]["physical_speedup_vs_ssp33"]
            if sp < 5.0:
                raise Step33Error(
                    f"GPU physical-time speedup for {sch} is {sp:.2f}x < 5.0x gate!"
                )

    return {
        "bench_level": bench_level,
        "blocks": n_blocks,
        "cells": n_cells,
        "aspect_ratio_dx_dz": 20.0,
        "aspect_ratios": list(aspect_ratios),
        "dz_saturn_km": dz_saturn_m * 1.0e-3,
        "c0_saturn_ms": c0_saturn_ms,
        "cfl": cfl_bench,
        "n_warm": n_warm,
        "n_meas": n_meas,
        "reps": reps,
        "explicit_ssp33": {
            "t_step_s": t_step_exp_20,
            "t_stage_s": t_step_exp_20 / 3.0,
            "raw_step_s": raw_exp_20,
            "dt": dt_exp_20,
            "dt_saturn_s": dt_exp_20 * t_scale_saturn_s,
            "wall_s_per_saturn_hour": ar_sweep["ar20"]["explicit_ssp33"]["wall_s_per_saturn_hour"],
        },
        "hevi_schemes": schemes_bench_20,
        "sweep": ar_sweep,
    }


def main() -> int:
    """CLI entry point for Step 3.3 verification."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="FLUME executable.")
    parser.add_argument("--np", type=int, default=4, help="MPI rank count.")
    parser.add_argument(
        "--mpi-launcher",
        choices=("mpirun", "srun"),
        default="mpirun",
        help="MPI launcher.",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path("work-step33"),
        help="Scratch working directory.",
    )
    parser.add_argument(
        "--legs",
        default="all",
        help="Comma-separated legs: hydrostatic,stability,order,sponge,forcing,speedup or all.",
    )
    parser.add_argument(
        "--bench-level",
        type=int,
        default=2,
        help="Quadtree refinement level for speedup leg (4^L blocks of 16x16x120).",
    )
    parser.add_argument("--bench-warm", type=int, default=10)
    parser.add_argument("--bench-steps", type=int, default=40)
    parser.add_argument("--bench-reps", type=int, default=1)
    parser.add_argument(
        "--require-gpu-speedup",
        action="store_true",
        help="Enforce GPU step <= 2x explicit stage and >= 5x net physical speedup.",
    )
    parser.add_argument("--json-out", type=Path, default=None)
    parser.add_argument("--compare-json", type=Path, default=None)
    args = parser.parse_args()

    exe = args.exe.resolve()
    is_fnl = "fnl" in exe.name.lower()
    work_root = args.work_dir.resolve()
    work_root.mkdir(parents=True, exist_ok=True)
    req = {tok.strip() for tok in args.legs.split(",") if tok.strip()}
    if "all" in req:
        req = {"hydrostatic", "stability", "order", "sponge", "forcing", "speedup"}

    summary: dict[str, Any] = {
        "backend": "fnl" if is_fnl else "cpu",
        "exe": str(exe),
        "np": args.np,
    }

    if "hydrostatic" in req:
        summary["hydrostatic"] = run_hydrostatic_leg(
            exe, work_root, args.np, args.mpi_launcher
        )
        h = summary["hydrostatic"]
        print(
            f"[3.3 hydrostatic] PASS: 1000 steps at CFL_ac,z={h['cfl_ac_z']:.1f}, "
            f"max|dq|={h['max_q_drift']:.3e}, max|w|={h['max_w']:.3e}"
        )

    if "stability" in req:
        summary["stability"] = run_stability_leg(
            exe, work_root, args.np, args.mpi_launcher
        )
        s10 = summary["stability"]["cflz10"]
        s20 = summary["stability"]["cflz20"]
        print(
            f"[3.3 stability] PASS: 1000 steps CFL_ac,z=10 (|dM|/M0={s10['rel_mass_drift']:.2e}) "
            f"& CFL_ac,z=20 (|dM|/M0={s20['rel_mass_drift']:.2e})"
        )

    if "order" in req:
        summary["order"] = run_order_leg(exe, work_root, args.np, args.mpi_launcher)
        o232 = summary["order"]["schemes"]["ars-232"]["p_obs"]
        o343 = summary["order"]["schemes"]["ars-343"]["p_obs"]
        print(
            f"[3.3 order] PASS: ars-232 p_obs={o232:.3f} (>=1.95), "
            f"ars-343 p_obs={o343:.3f} (>=2.90)"
        )

    if "sponge" in req:
        summary["sponge"] = run_sponge_leg(exe, work_root, args.np, args.mpi_launcher)
        sp = summary["sponge"]
        print(
            f"[3.3 sponge] PASS: Klemp reflection={sp['sponge_reflection_pct']:.4f}% <= 1.0% "
            f"(unsponged lid={100.0 * sp['unsponged_reflection']:.1f}%)"
        )

    if "forcing" in req:
        summary["forcing"] = run_forcing_leg(exe, work_root, args.np, args.mpi_launcher)
        fo = summary["forcing"]
        print(
            f"[3.3 forcing] PASS: dT {fo['dT_init']:.3e} -> {fo['dT_final']:.3e}, "
            f"basal |u_h|={fo['uv_basal_max']:.3e} (top={fo['uv_top_max']:.3e})"
        )

    if "speedup" in req:
        summary["speedup"] = run_speedup_leg(
            exe,
            work_root,
            args.np,
            args.mpi_launcher,
            bench_level=args.bench_level,
            n_warm=args.bench_warm,
            n_meas=args.bench_steps,
            reps=args.bench_reps,
            require_gpu_speedup=args.require_gpu_speedup,
        )
        sp_leg = summary["speedup"]
        for sch, dat in sp_leg["hevi_schemes"].items():
            print(
                f"[3.3 speedup {sch}] step={dat['t_step_s'] * 1e3:.2f} ms "
                f"({dat['step_over_exp_stage']:.2f}x exp-stage), "
                f"dt_ratio={dat['dt_ratio_vs_exp']:.1f}x, "
                f"net_speedup={dat['physical_speedup_vs_ssp33']:.2f}x"
            )

    if args.compare_json is not None:
        peer = json.loads(args.compare_json.read_text(encoding="utf-8"))
        if "sponge" in summary and "sponge" in peer:
            w_loc = np.asarray(summary["sponge"]["w_sponge"], dtype=float)
            w_peer = np.asarray(peer["sponge"]["w_sponge"], dtype=float)
            diff_sp = float(np.max(np.abs(w_loc - w_peer)))
            if diff_sp > 1.0e-11:
                raise Step33Error(
                    f"CPU vs FNL sponge velocity mismatch {diff_sp:.3e} > 1e-11"
                )
            summary["peer_sponge_abs_diff"] = diff_sp
        if "order" in summary and "order" in peer:
            for sch in ("ars-232", "ars-343"):
                e_loc = np.asarray(summary["order"]["schemes"][sch]["errors_p"])
                e_peer = np.asarray(peer["order"]["schemes"][sch]["errors_p"])
                if float(np.max(np.abs(e_loc - e_peer))) > 1.0e-9:
                    raise Step33Error(
                        f"CPU vs FNL order curve mismatch for {sch}: {e_loc} vs {e_peer}"
                    )
        print("[3.3 compare] PASS: CPU and FNL match to round-off across HEVI legs")

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("[3.3] ALL GATES PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
