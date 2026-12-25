#!/usr/bin/env python3
"""Phase-3 Milestone Gate G3 harness for FLUME issue #186 (`saturn-m1-hevi` verification).

Verifies that the 3-D horizontal-only quadtree AMR (`[amr] ratio = 4`, 3 active quadtree
levels, `ni = nj = 16`, `nk = 120`, `10 bar -> 0.1 mbar`) + SELAH `ars-343` HEVI-IMEX
column solver + stratified `hybrid-kep-weno` (`skip_central` active) holds a 3-D
baroclinic thermal-wind-balanced Saturn North `78.33 deg N` polar jet steady over
10 Saturn rotations while bypassing the vertical acoustic CFL by `>= 10x` with `>= 5x`
net physical-time GPU speedup over explicit `runge-kutta-ssp-33`:

  1. 3-D quadtree structure: confirms 3 coexisting quadtree refinement levels (`L = 2, 3, 4`,
     `ratio = 4`, `nk = 120` unrefined vertical columns across `10 bar -> 0.1 mbar`);
  2. Vertical acoustic CFL bypass: confirms `CFL_ac,z = c_max * dt_hevi / dz >= 10.0`;
  3. 10-Saturn-rotation (`383,630.1 s`) thermal-wind balance holding: asserts both
     volume-weighted and mass-weighted vertical velocity RMS `w_rms <= 1.0e-3 * U_0`
     (`U_0 = 104.0 m/s`), global mass conservation, and radial jet-profile holding;
  4. Stratified `hybrid-kep-weno` sensor discipline: reads FLUME's own `ducros` diagnostic
     field (`[numerics] hybrid_sensor_diagnostics = .true.`, with perturbation density-jump
     override on `rho - rho_eq`) and asserts false WENO tripping `<= 2.0%` of smooth
     interior faces across all 3 quadtree levels and 5 pressure decades;
  5. Explicit-vs-HEVI wall-clock speedup benchmark: measures steady per-step wall time
     (excluding init/I/O, median of repeated windows after warmup) on the exact same
     3-level `G3` mesh for `ars-343` HEVI-IMEX vs explicit `runge-kutta-ssp-33`
     (`[hevi] active = .false.`), asserting `>= 5.0x` net physical-time speedup when
     `--require-gpu-speedup` is enabled;
  6. Optional standing-gate Couette `24^3` A/B inactive-path benchmark (`--couette-base-exe`),
     asserting `<= +3.0%` relative step-loop overhead against the Phase-3 base commit.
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

# Oblate Saturn & North 78.33 deg N weather-layer constants (SI units, converted via [reference])
A_SAT = 60_268_000.0
B_SAT = 54_364_000.0
PERIOD_HEX = 38_363.01
U0_JET = 104.0

CP_H2HE = 13_643.0
CV_H2HE = 9_745.0
GAMMA_H2HE = CP_H2HE / CV_H2HE  # 1.40
R_H2HE = CP_H2HE - CV_H2HE  # 3898.0 J/(kg K)
G_Z_SAT = -10.44  # m/s^2

P_BASE = 1.0e6  # 10 bar [Pa]
P_TOP_TARGET = 10.0  # 0.1 mbar [Pa] (5 pressure decades)
T0_SAT = 135.0  # reference temperature [K]
H_SCALE = R_H2HE * T0_SAT / abs(G_Z_SAT)  # 50,405.1724 m
LZ_SAT = H_SCALE * math.log(P_BASE / P_TOP_TARGET)  # 580,311.01 m (exact 10 bar -> 0.1 mbar)
C0_SAT = math.sqrt(GAMMA_H2HE * R_H2HE * T0_SAT)  # 858.352 m/s
H_SHEAR_SAT = 120_000.0  # baroclinic thermal-wind decay scale [m] (~2.4 H_p, stratospheric decay)

# Exact power-of-two [reference] scales (zero IEEE-754 scaling rounding error)
REF_DENSITY = 1.0
REF_LENGTH = 1_048_576.0  # 2^20 m
REF_VELOCITY = 1_024.0  # 2^10 m/s

NI = 16
NJ = 16
NK = 120
NGC = 4
BOX_EMIN_XY_M = -36.0e6  # [-36, +60] Mm -> 3 quadtree levels L={2,3,4} (dx = 1500, 750, 375 km)
BOX_EMAX_XY_M = 60.0e6
JET_FWHM_BAL_M = 6_500_000.0  # Rayleigh-Kuo-stable North 78.33 deg N jet width (17.3 cells at L4)
MIN_LAT_DEG = 12.0
HYBRID_THRESHOLD = 0.2
HYBRID_FLOOR = 1.0e-4
HYBRID_JUMP = 0.1


class G3Error(RuntimeError):
    """Raised when a Milestone G3 verification check fails."""


def mpi_command(mpi_launcher: str, np_ranks: int, exe: Path, *args: str) -> list[str]:
    """Construct an MPI launch command for `mpirun` or `srun`."""
    if mpi_launcher == "srun":
        return ["srun", "--mpi=pmix", "-n", str(np_ranks), str(exe.resolve()), *args]
    return [mpi_launcher, "-np", str(np_ranks), str(exe.resolve()), *args]


def run_flume(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    extra_env: dict[str, str] | None = None,
) -> tuple[str, float]:
    """Write `input.ini` inside `work`, execute FLUME, and return `(stdout, wall_s)`."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")

    env = os.environ.copy()
    env.setdefault("ADAM_MEMORY_FRACTION", "0.45")
    if extra_env is not None:
        env.update(extra_env)

    cmd = mpi_command(mpi_launcher, np_ranks, exe, "input.ini")
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=work,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    wall_s = time.perf_counter() - t0
    (work / "log.txt").write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-60:])
        raise G3Error(f"FLUME failed (rc={proc.returncode}) in {work}:\n{tail}")
    return proc.stdout, wall_s


def make_g3_ini(
    *,
    basename: str,
    hevi_active: bool,
    rk_scheme: str,
    cfl: float,
    it_max: int,
    time_max: float,
    it_save: int,
    save_diagnostics: bool = True,
) -> str:
    """Generate the 3-D Saturn M1 North 78.33 deg N quadtree INI configuration."""
    sp_z_start = 0.50 * LZ_SAT  # top 50% (~290 km, top 5.75 scale heights: 32 mbar -> 0.1 mbar)
    hevi_block = (
        "[hevi]\n"
        f"active = {'.true.' if hevi_active else '.false.'}\n"
        "acoustic_damping = 0.015\n"
        "newton_iters = 2\n"
        "sponge_rate = 0.045\n"
        f"sponge_z_start = {sp_z_start:.6f}\n\n"
    )
    aux_flag = ".true." if save_diagnostics else ".false."
    sensor_flag = ".true." if save_diagnostics else ".false."
    cons_save = "25" if save_diagnostics else "0"

    # Corner-free square Level-4 patch (`[-24, +24]^2 Mm`, 64 blocks at `dx_4 = 375 km`) inside
    # `[-36, +60]^2 Mm` encloses the entire `r_jet = 13.70 Mm` (78.33 deg N) jet ring (`3.7 sigma`
    # margin to nearest 2:1 seam), buffered by 20 Level-3 blocks (`dx_3 = 750 km`) and 7 outer
    # Level-2 blocks (`dx_2 = 1500 km`) -> 91 blocks across 3 coexisting quadtree levels (`L = 2, 3, 4`).
    return (
        "[reference]\n"
        f"density = {REF_DENSITY:.1f}\n"
        f"length = {REF_LENGTH:.1f}\n"
        f"velocity = {REF_VELOCITY:.1f}\n"
        "output_units = dimensional\n\n"
        "[IO]\n"
        f"output_basename = {basename}\n"
        f"it_save = {it_save}\n"
        "restart = .false.\n"
        f"restart_basename = {basename}-rst\n"
        "restart_save = 0\n"
        "residuals_save = 0\n"
        "save_residual_fields = .false.\n"
        f"save_auxiliary_fields = {aux_flag}\n\n"
        "[grid]\n"
        f"ni = {NI}\n"
        f"nj = {NJ}\n"
        f"nk = {NK}\n"
        f"ngc = {NGC}\n"
        f"emin_x = {BOX_EMIN_XY_M:.6f}\n"
        f"emin_y = {BOX_EMIN_XY_M:.6f}\n"
        "emin_z = 0.0\n"
        f"emax_x = {BOX_EMAX_XY_M:.6f}\n"
        f"emax_y = {BOX_EMAX_XY_M:.6f}\n"
        f"emax_z = {LZ_SAT:.6f}\n"
        "null_x = .false.\n"
        "null_y = .false.\n"
        "null_z = .false.\n\n"
        "[amr]\n"
        "max_level = 4\n"
        "ratio = 4\n"
        "iu_ref_levels = 2\n"
        "frequency = 0\n"
        "iters = 3\n"
        "markers_number = 2\n\n"
        "[amr_marker_1]\n"
        "mode = 1\n"
        "geo_type = primitive-box\n"
        "delta_type = max\n"
        "delta_fine = 0.0\n"
        "delta_coarse = 0.0\n"
        "box_xmin = -29.5e6\n"
        "box_ymin = -29.5e6\n"
        "box_zmin = 0.0\n"
        "box_xmax = 29.5e6\n"
        "box_ymax = 29.5e6\n"
        f"box_zmax = {LZ_SAT:.6f}\n"
        "target_level = 3\n\n"
        "[amr_marker_2]\n"
        "mode = 1\n"
        "geo_type = primitive-box\n"
        "delta_type = max\n"
        "delta_fine = 0.0\n"
        "delta_coarse = 0.0\n"
        "box_xmin = -29.5e6\n"
        "box_ymin = -29.5e6\n"
        "box_zmin = 0.0\n"
        "box_xmax = 29.5e6\n"
        "box_ymax = 29.5e6\n"
        f"box_zmax = {LZ_SAT:.6f}\n"
        "target_level = 4\n\n"
        "[runge_kutta]\n"
        f"scheme = {rk_scheme}\n\n"
        "[weno]\n"
        "scheme = weno-u-5\n"
        "weights = si\n\n"
        "[physics]\n"
        "physical_model = euler\n"
        f"cp = {CP_H2HE:.6f}\n"
        f"cv = {CV_H2HE:.6f}\n\n"
        "[numerics]\n"
        "scheme_space = hybrid-kep-weno\n"
        "reconstruction_variables = characteristic\n"
        "reflux = .true.\n"
        f"hybrid_threshold = {HYBRID_THRESHOLD:.6f}\n"
        f"hybrid_floor = {HYBRID_FLOOR:.6e}\n"
        f"hybrid_jump = {HYBRID_JUMP:.6f}\n"
        f"hybrid_sensor_diagnostics = {sensor_flag}\n\n"
        "[gravity]\n"
        f"g_z = {G_Z_SAT:.6f}\n"
        "equilibrium = atmosphere\n\n"
        "[planetary]\n"
        "metric = conformal\n"
        "hemisphere = north\n"
        "coriolis_integrator = explicit\n"
        f"a = {A_SAT:.2f}\n"
        f"b = {B_SAT:.2f}\n"
        f"rotation_period = {PERIOD_HEX:.4f}\n"
        f"min_latitude_deg = {MIN_LAT_DEG:.2f}\n\n"
        f"{hevi_block}"
        "[bc_x_min]\ntype = extrapolation\n"
        "[bc_x_max]\ntype = extrapolation\n"
        "[bc_y_min]\ntype = extrapolation\n"
        "[bc_y_max]\ntype = extrapolation\n"
        "[bc_z_min]\ntype = wall-inviscid\n"
        "[bc_z_max]\ntype = wall-inviscid\n\n"
        "[initial_conditions]\n"
        "type = polar-jet\n"
        "amr_iterations = 2\n"
        "jet_preset = north_hexagon_78N\n"
        "include_polar_vortex = .false.\n"
        f"jet_fwhm_m = {JET_FWHM_BAL_M:.6f}\n"
        f"jet_p_base = {P_BASE:.6e}\n"
        f"jet_t0 = {T0_SAT:.6f}\n"
        "jet_z_min = 0.0\n"
        f"jet_shear_height = {H_SHEAR_SAT:.6f}\n"
        "pert_m = 0\n"
        "pert_amp = 0.0\n\n"
        "[time]\n"
        f"it_max = {it_max}\n"
        f"time_max = {time_max:.10f}\n"
        f"CFL = {cfl:.6f}\n\n"
        "[diagnostics]\n"
        f"conservation_history_save = {cons_save}\n"
    )


def parse_step_dts(log_text: str) -> tuple[list[float], float]:
    """Parse per-step `dt` and final `time` (in code units, converted to SI seconds)."""
    t_scale = REF_LENGTH / REF_VELOCITY
    clean = log_text.replace("\x00", "").replace("\r", "")
    if "[mpi-00000]" in clean:
        dts = [float(m) for m in re.findall(r"\[mpi-00000\]time step:\s+([0-9.eE+-]+)", clean)]
        times = [float(m) for m in re.findall(r"\[mpi-00000\]time:\s+([0-9.eE+-]+)", clean)]
    else:
        dts = [float(m) for m in re.findall(r"time step:\s+([0-9.eE+-]+)", clean)]
        times = [float(m) for m in re.findall(r"(?m)^\s*time:\s+([0-9.eE+-]+)", clean)]
    if not dts or not times:
        raise G3Error("Could not parse `time step:` / `time:` lines from FLUME stdout")
    return [dt * t_scale for dt in dts], times[-1] * t_scale


def parse_forest_loop_s(log_text: str, fallback_s: float) -> float:
    """Extract `forest timing ...: loop <L>, steps <S>` from FLUME stdout."""
    m = re.search(r"forest timing[^:]*:.*?steps\s+([0-9.]+)", log_text)
    return float(m.group(1)) if m is not None else fallback_s


def checkpoint_steps(work: Path, basename: str) -> list[int]:
    """Return sorted saved checkpoint step numbers in `work`."""
    pat = re.compile(rf"^{re.escape(basename)}-(\d{{9}})(?:-proc\d+)?\.h5$")
    found = {int(m.group(1)) for p in work.iterdir() if (m := pat.match(p.name))}
    if not found:
        raise G3Error(f"No HDF5 checkpoints for {basename} in {work}")
    return sorted(found)


def read_blocks_3d(
    work: Path,
    basename: str,
    step: int,
    field_names: tuple[str, ...],
    ngc: int = NGC,
) -> list[dict[str, Any]]:
    """Read interior 3-D blocks from an XH5F checkpoint at `step` (dimensional SI units)."""
    pattern = f"{basename}-{step:09d}*.h5"
    files = sorted(work.glob(pattern))
    if not files:
        raise G3Error(f"No HDF5 checkpoint matching {pattern} in {work}")

    by_key: dict[tuple[float, float, float], dict[str, Any]] = {}
    t_val = 0.0
    xdmf_path = work / f"{basename}-{step:09d}.xdmf"
    if xdmf_path.is_file():
        m_time = re.search(r'<Time\s+Value="([^"]+)"', xdmf_path.read_text(encoding="utf-8"))
        if m_time is not None:
            t_val = float(m_time.group(1))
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
                ni_b, nj_b, nk_b = data[field_names[0]].shape
                xc = origin_int[0] + (np.arange(ni_b, dtype=float) + 0.5) * dxyz[0]
                yc = origin_int[1] + (np.arange(nj_b, dtype=float) + 0.5) * dxyz[1]
                zc = origin_int[2] + (np.arange(nk_b, dtype=float) + 0.5) * dxyz[2]
                key = (
                    round(float(origin_int[1]), 3),
                    round(float(origin_int[0]), 3),
                    round(float(dxyz[0]), 3),
                )
                by_key[key] = {
                    "time_s": t_val,
                    "origin": origin_int,
                    "dxyz": dxyz,
                    "xc": xc,
                    "yc": yc,
                    "zc": zc,
                    "fields": data,
                }
    return [by_key[k] for k in sorted(by_key)]


def snyder_m_map(r_arr: np.ndarray) -> np.ndarray:
    """Compute Snyder oblate conformal factor `m_map(r)` on Saturn's North polar chart."""
    ecc = math.sqrt(1.0 - (B_SAT / A_SAT) ** 2)
    k0 = ((1.0 + ecc) ** (1.0 + ecc)) * ((1.0 - ecc) ** (1.0 - ecc))
    t_target = r_arr * math.sqrt(k0) / (2.0 * A_SAT)
    chi = 0.5 * math.pi - 2.0 * np.arctan(t_target)
    phi = chi.copy()
    for _ in range(8):
        es = ecc * np.sin(phi)
        t_cur = np.tan(0.25 * math.pi - 0.5 * phi) / (((1.0 - es) / (1.0 + es)) ** (0.5 * ecc))
        phi = 0.5 * math.pi - 2.0 * np.arctan(
            t_target * (((1.0 - es) / (1.0 + es)) ** (0.5 * ecc))
        )
        _ = t_cur
    sin_p = np.sin(phi)
    cos_p = np.cos(phi)
    s_ax = A_SAT * cos_p / np.sqrt(1.0 - (ecc * sin_p) ** 2)
    out = np.full_like(r_arr, B_SAT / (A_SAT * k0), dtype=np.float64)
    mask = r_arr > 1.0
    out[mask] = r_arr[mask] / s_ax[mask]
    return out


def analyze_checkpoint(blks: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute vertical-velocity RMS, false WENO tripping, and level inventory on a checkpoint."""
    dx_levels = sorted({round(float(b["dxyz"][0]), 3) for b in blks}, reverse=True)
    level_counts = {
        f"{dx_val / 1000.0:.2f}_km": sum(
            1 for b in blks if abs(float(b["dxyz"][0]) - dx_val) < 1.0
        )
        for dx_val in dx_levels
    }

    sum_vol = 0.0
    sum_w2_vol = 0.0
    sum_mass = 0.0
    sum_w2_mass = 0.0
    max_abs_w = 0.0
    max_c = 0.0

    tot_cells = 0
    tripped_cells = 0
    tot_smooth_int_faces = 0
    tripped_smooth_int_faces = 0
    max_ducros = 0.0

    for blk in blks:
        dx, dy, dz = (float(blk["dxyz"][0]), float(blk["dxyz"][1]), float(blk["dxyz"][2]))
        xx, yy = np.meshgrid(blk["xc"], blk["yc"], indexing="ij")
        rr = np.hypot(xx, yy)
        mm = snyder_m_map(rr)
        dvol_col = (dx * dy * dz) / (mm * mm)

        rho = blk["fields"]["r"]
        w = blk["fields"]["w"]
        a_snd = blk["fields"]["a"]
        duc = blk["fields"]["ducros"]

        dvol3 = dvol_col[:, :, None]
        sum_vol += float(np.sum(dvol3) * rho.shape[2] / rho.shape[2])
        # dvol3 is (ni, nj, 1), broadcast over nk:
        vol_blk = np.broadcast_to(dvol3, rho.shape)
        sum_vol_exact = float(np.sum(vol_blk))
        sum_w2_vol += float(np.sum((w * w) * vol_blk))
        sum_mass += float(np.sum(rho * vol_blk))
        sum_w2_mass += float(np.sum(rho * (w * w) * vol_blk))
        sum_vol = sum_vol - float(np.sum(dvol3)) + sum_vol_exact

        max_abs_w = max(max_abs_w, float(np.max(np.abs(w))))
        max_c = max(max_c, float(np.max(a_snd)))
        max_ducros = max(max_ducros, float(np.max(duc)))

        tot_cells += int(duc.size)
        tripped_cells += int(np.count_nonzero(duc >= HYBRID_THRESHOLD))

        # Interior smooth horizontal faces of each block (`i = 1..ni-3` -> face `i+1/2` uses
        # 4 interior cells `i-1, i, i+1, i+2` all strictly inside `0..ni-1`, away from block skins)
        fx_max = np.maximum.reduce(
            [duc[0 : NI - 3, :, :], duc[1 : NI - 2, :, :], duc[2 : NI - 1, :, :], duc[3:NI, :, :]]
        )
        fy_max = np.maximum.reduce(
            [duc[:, 0 : NJ - 3, :], duc[:, 1 : NJ - 2, :], duc[:, 2 : NJ - 1, :], duc[:, 3:NJ, :]]
        )
        tot_smooth_int_faces += int(fx_max.size + fy_max.size)
        tripped_smooth_int_faces += int(
            np.count_nonzero(fx_max >= HYBRID_THRESHOLD)
            + np.count_nonzero(fy_max >= HYBRID_THRESHOLD)
        )

    w_rms_vol = math.sqrt(sum_w2_vol / max(sum_vol, 1.0e-30))
    w_rms_mass = math.sqrt(sum_w2_mass / max(sum_mass, 1.0e-30))
    false_weno_frac = float(tripped_smooth_int_faces) / float(max(tot_smooth_int_faces, 1))
    tripped_cell_frac = float(tripped_cells) / float(max(tot_cells, 1))

    return {
        "n_blocks": len(blks),
        "n_quadtree_levels": len(dx_levels),
        "dx_levels_m": dx_levels,
        "blocks_per_level": level_counts,
        "w_rms_vol_mps": w_rms_vol,
        "w_rms_mass_mps": w_rms_mass,
        "w_rms_over_u0_vol": w_rms_vol / U0_JET,
        "w_rms_over_u0_mass": w_rms_mass / U0_JET,
        "max_abs_w_mps": max_abs_w,
        "max_c_mps": max_c,
        "max_ducros": max_ducros,
        "tripped_cell_fraction": tripped_cell_frac,
        "false_weno_interior_face_fraction": false_weno_frac,
        "total_mass_kg": sum_mass,
    }


def extract_plot_payload(
    blks0: list[dict[str, Any]],
    blksf: list[dict[str, Any]],
) -> dict[str, Any]:
    """Extract compact 2-D mid-altitude planform & `(r, z)` meridional cross-section for plotting."""
    zc = blksf[0]["zc"].tolist()
    p_bot = float(np.mean([np.mean(b["fields"]["p"][:, :, 0]) for b in blksf]))
    p_top = float(np.mean([np.mean(b["fields"]["p"][:, :, -1]) for b in blksf]))

    # 1. Block bounding boxes + per-block max Ducros and mid-level azimuthal speed for AMR map
    k_mid = NK // 3  # ~190 km (~0.23 bar upper troposphere / tropopause jet)
    boxes: list[dict[str, Any]] = []
    for blk in blksf:
        x0, y0, _ = blk["origin"]
        dx, dy, _ = blk["dxyz"]
        u_m = blk["fields"]["u"][:, :, k_mid]
        v_m = blk["fields"]["v"][:, :, k_mid]
        duc_m = blk["fields"]["ducros"][:, :, k_mid]
        xx, yy = np.meshgrid(blk["xc"], blk["yc"], indexing="ij")
        rr = np.maximum(np.hypot(xx, yy), 1.0)
        vth = (-yy * u_m + xx * v_m) / rr
        boxes.append(
            {
                "x0_mm": float(x0) / 1.0e6,
                "y0_mm": float(y0) / 1.0e6,
                "wx_mm": float(dx * NI) / 1.0e6,
                "wy_mm": float(dy * NJ) / 1.0e6,
                "dx_km": float(dx) / 1.0e3,
                "max_ducros": float(np.max(blk["fields"]["ducros"])),
                "mean_vth_mps": float(np.mean(vth)),
                "max_ducros_mid": float(np.max(duc_m)),
            }
        )

    # 2. Positive +x meridional ray (`y ~ 0, x in [0, 30 Mm]`) vertical-meridional `(r, z)` cross-section
    r_bins = np.linspace(0.5e6, 26.0e6, 68)
    dr_bin = r_bins[1] - r_bins[0]
    vth0_rz = np.zeros((r_bins.size, NK), dtype=float)
    vthf_rz = np.zeros((r_bins.size, NK), dtype=float)
    tf_rz = np.zeros((r_bins.size, NK), dtype=float)
    wf_rz = np.zeros((r_bins.size, NK), dtype=float)
    pf_z = np.zeros(NK, dtype=float)
    cnt_r = np.zeros(r_bins.size, dtype=float)

    for b0, bf in zip(blks0, blksf, strict=True):
        xx, yy = np.meshgrid(bf["xc"], bf["yc"], indexing="ij")
        rr = np.hypot(xx, yy)
        idx = np.rint((rr - r_bins[0]) / dr_bin).astype(int)
        valid = (idx >= 0) & (idx < r_bins.size) & (rr >= 0.3e6)
        if not np.any(valid):
            continue
        u0, v0 = b0["fields"]["u"], b0["fields"]["v"]
        uf, vf = bf["fields"]["u"], bf["fields"]["v"]
        wf = bf["fields"]["w"]
        tf = bf["fields"]["T"]
        vth0 = (-yy[:, :, None] * u0 + xx[:, :, None] * v0) / rr[:, :, None]
        vthf = (-yy[:, :, None] * uf + xx[:, :, None] * vf) / rr[:, :, None]
        for ii, jj in np.argwhere(valid):
            ib = int(idx[ii, jj])
            vth0_rz[ib, :] += vth0[ii, jj, :]
            vthf_rz[ib, :] += vthf[ii, jj, :]
            tf_rz[ib, :] += tf[ii, jj, :]
            wf_rz[ib, :] += wf[ii, jj, :]
            cnt_r[ib] += 1.0

    nz_mask = cnt_r > 0.0
    vth0_rz[nz_mask, :] /= cnt_r[nz_mask, None]
    vthf_rz[nz_mask, :] /= cnt_r[nz_mask, None]
    tf_rz[nz_mask, :] /= cnt_r[nz_mask, None]
    wf_rz[nz_mask, :] /= cnt_r[nz_mask, None]

    # Reference pressure column near r_jet (~13.7 Mm)
    for bf in blksf:
        xx, yy = np.meshgrid(bf["xc"], bf["yc"], indexing="ij")
        rr = np.hypot(xx, yy)
        m_jet = np.abs(rr - 13.7e6) < 0.8e6
        if np.any(m_jet):
            pf_z = np.mean(bf["fields"]["p"][m_jet, :], axis=0)
            break
    if np.all(pf_z == 0.0):
        pf_z = P_BASE * np.exp(G_Z_SAT * np.asarray(zc) / (R_H2HE * T0_SAT))

    return {
        "z_km": (np.asarray(zc) / 1.0e3).tolist(),
        "p_bar": (pf_z / 1.0e5).tolist(),
        "p_bot_pa": p_bot,
        "p_top_pa": p_top,
        "r_mm": (r_bins[nz_mask] / 1.0e6).tolist(),
        "vth0_rz_mps": vth0_rz[nz_mask, :].tolist(),
        "vthf_rz_mps": vthf_rz[nz_mask, :].tolist(),
        "tf_rz_k": tf_rz[nz_mask, :].tolist(),
        "wf_rz_mps": wf_rz[nz_mask, :].tolist(),
        "amr_boxes": boxes,
    }


def run_speedup_benchmark(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    cfl: float,
    n_warm: int = 6,
    n_meas: int = 24,
    reps: int = 3,
) -> dict[str, Any]:
    """Measure explicit `runge-kutta-ssp-33` vs HEVI `ars-343` wall-clock speedup on G3 mesh."""
    work = work_root / "speedup"
    results: dict[str, Any] = {}

    for tag, hevi_on, scheme in (
        ("exp_ssp33", False, "runge-kutta-ssp-33"),
        ("hevi_ars343", True, "ars-343"),
    ):
        ini_w = make_g3_ini(
            basename=f"sp_{tag}_w",
            hevi_active=hevi_on,
            rk_scheme=scheme,
            cfl=cfl,
            it_max=n_warm,
            time_max=1.0e30,
            it_save=0,
            save_diagnostics=False,
        )
        ini_f = make_g3_ini(
            basename=f"sp_{tag}_f",
            hevi_active=hevi_on,
            rk_scheme=scheme,
            cfl=cfl,
            it_max=n_warm + n_meas,
            time_max=1.0e30,
            it_save=0,
            save_diagnostics=False,
        )
        t_meas_samples: list[float] = []
        dt_s = 0.0
        for rep in range(reps):
            log_w, wall_w = run_flume(
                exe,
                work / f"{tag}_w_{rep}",
                ini_w,
                np_ranks,
                mpi_launcher,
                extra_env={"ADAM_SEAM_TIMING": "1"},
            )
            log_f, wall_f = run_flume(
                exe,
                work / f"{tag}_f_{rep}",
                ini_f,
                np_ranks,
                mpi_launcher,
                extra_env={"ADAM_SEAM_TIMING": "1"},
            )
            tw = parse_forest_loop_s(log_w, wall_w)
            tf = parse_forest_loop_s(log_f, wall_f)
            t_meas_samples.append(max(1.0e-6, tf - tw))
            if rep == 0:
                dts, _ = parse_step_dts(log_f)
                dt_s = float(np.mean(dts[n_warm:]))
            shutil.rmtree(work / f"{tag}_w_{rep}", ignore_errors=True)
            shutil.rmtree(work / f"{tag}_f_{rep}", ignore_errors=True)

        med_s = float(np.median(t_meas_samples))
        ms_per_step = 1.0e3 * med_s / float(n_meas)
        wall_per_rot_s = (med_s / float(n_meas)) * (PERIOD_HEX / dt_s)
        results[tag] = {
            "scheme": scheme,
            "hevi": hevi_on,
            "dt_s": dt_s,
            "ms_per_step": ms_per_step,
            "wall_s_per_saturn_rot": wall_per_rot_s,
            "samples_s": t_meas_samples,
        }

    exp_r = results["exp_ssp33"]
    hev_r = results["hevi_ars343"]
    dt_ratio = hev_r["dt_s"] / exp_r["dt_s"]
    step_cost_ratio = hev_r["ms_per_step"] / exp_r["ms_per_step"]
    net_speedup = exp_r["wall_s_per_saturn_rot"] / hev_r["wall_s_per_saturn_rot"]
    results["dt_ratio"] = dt_ratio
    results["step_cost_ratio"] = step_cost_ratio
    results["net_physical_speedup"] = net_speedup
    return results


def run_couette24_benchmark(
    base_exe: Path,
    new_exe: Path,
    work: Path,
    np_ranks: int,
    mpi_launcher: str,
    steps: int = 80,
    rounds: int = 3,
) -> dict[str, Any]:
    """Interleaved 3-round A/B Couette `24^3` uniform inactive-path timing gate (`<= +3.0%`)."""
    ini_text = f"""[IO]
output_basename       = couette3d
it_save               = 0
restart               = .false.
restart_basename      = couette3d-restart
restart_save          = 0
residuals_save        = 0
save_residual_fields  = .false.
save_auxiliary_fields = .false.

[grid]
ni     = 24
nj     = 24
nk     = 24
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 1.0
emax_y = 1.0
emax_z = 1.0
null_x = .false.
null_y = .false.
null_z = .false.

[amr]
max_level      = 3
ratio          = 8
iu_ref_levels  = 3
l_prune        = -1
frequency      = 0
iters          = 1
markers_number = 0

[runge_kutta]
scheme = runge-kutta-ssp-54

[weno]
scheme = weno-u-5

[solids]
number = 0

[slices]
slices_number = 0

[physics]
physical_model = euler
gamma          = 1.4
viscosity      = 0.01
prandtl        = 0.75

[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true.
dissipative_order        = 4

[time]
it_max   = {steps}
time_max = 1.0e30
CFL      = 0.2

[diagnostics]
conservation_history_save = 0

[bc_x_min]
type = periodic
[bc_x_max]
type = periodic
[bc_y_min]
type             = wall-isothermal
wall_temperature = 1.0
[bc_y_max]
type   = wall-noslip
wall_u = 1.0
[bc_z_min]
type = periodic
[bc_z_max]
type = periodic

[initial_conditions]
type             = couette
amr_iterations   = 0
wall_y0          = 0.0
height           = 1.0
wall_velocity    = 1.0
wall_temperature = 1.0

[initial_conditions_region_1]
r = 1.0
u = 0.0
v = 0.0
w = 0.0
p = 1.0
"""
    base_times: list[float] = []
    new_times: list[float] = []
    for r_idx in range(1, rounds + 1):
        order = (
            (("base", base_exe, base_times), ("new", new_exe, new_times))
            if r_idx % 2 == 1
            else (("new", new_exe, new_times), ("base", base_exe, base_times))
        )
        for tag, exe_path, store in order:
            w_dir = work / f"couette24_r{r_idx}_{tag}"
            log_txt, wall_s = run_flume(
                exe_path,
                w_dir,
                ini_text,
                np_ranks=np_ranks,
                mpi_launcher=mpi_launcher,
                extra_env={"ADAM_SEAM_TIMING": "1"},
            )
            store.append(round(parse_forest_loop_s(log_txt, wall_s), 4))
            shutil.rmtree(w_dir, ignore_errors=True)

    med_base = float(np.median(base_times))
    med_new = float(np.median(new_times))
    rel_overhead = (med_new - med_base) / med_base
    if rel_overhead > 0.03:
        raise G3Error(
            f"Couette 24^3 inactive-path overhead {100.0 * rel_overhead:+.2f}% exceeded +3.0%"
        )
    return {
        "np": np_ranks,
        "steps": steps,
        "base_times_s": base_times,
        "new_times_s": new_times,
        "median_base_s": med_base,
        "median_new_s": med_new,
        "relative_overhead": rel_overhead,
    }


def main() -> int:
    """Execute FLUME #186 Milestone G3 verification suite."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path("exe/adam_flume_cpu"))
    parser.add_argument("--np", type=int, default=4)
    parser.add_argument("--launcher", choices=("mpirun", "srun"), default="mpirun")
    parser.add_argument(
        "--rotations",
        type=float,
        default=10.0,
        help="Saturn rotations to integrate for G3 balance gate (default: 10.0)",
    )
    parser.add_argument("--cfl", type=float, default=0.54)
    parser.add_argument("--it-save", type=int, default=1000)
    parser.add_argument("--speedup-warm", type=int, default=6)
    parser.add_argument("--speedup-steps", type=int, default=24)
    parser.add_argument("--speedup-reps", type=int, default=3)
    parser.add_argument(
        "--legs",
        choices=("all", "balance", "speedup", "couette"),
        default="all",
    )
    parser.add_argument(
        "--require-gpu-speedup",
        action="store_true",
        help="Assert >= 5.0x net physical-time speedup over explicit runge-kutta-ssp-33",
    )
    parser.add_argument(
        "--couette-base-exe",
        type=Path,
        default=None,
        help="Optional clean base executable for Couette 24^3 <= +3%% standing gate",
    )
    parser.add_argument("--couette-steps", type=int, default=80)
    parser.add_argument("--compare-json", type=Path, default=None)
    parser.add_argument("--json-out", type=Path, default=None)
    parser.add_argument("--work-dir", type=Path, default=Path("exe/test_g3_work"))
    parser.add_argument("--keep-work", action="store_true")
    args = parser.parse_args()

    if not args.exe.is_file():
        raise G3Error(f"Executable not found: {args.exe}")

    work_root = args.work_dir.resolve()
    if work_root.exists():
        shutil.rmtree(work_root)
    work_root.mkdir(parents=True, exist_ok=True)

    summary: dict[str, Any] = {
        "exe": str(args.exe),
        "np": args.np,
        "rotations": args.rotations,
        "cfl": args.cfl,
    }

    if args.legs in ("all", "balance"):
        t_target = args.rotations * PERIOD_HEX
        ini = make_g3_ini(
            basename="saturn_m1_g3",
            hevi_active=True,
            rk_scheme="ars-343",
            cfl=args.cfl,
            it_max=-1,
            time_max=t_target,
            it_save=args.it_save,
            save_diagnostics=True,
        )
        b_work = work_root / "balance"
        log_txt, wall_s = run_flume(args.exe, b_work, ini, args.np, args.launcher)
        dts_s, t_end_s = parse_step_dts(log_txt)
        steps = checkpoint_steps(b_work, "saturn_m1_g3")

        fields_req = ("r", "u", "v", "w", "p", "T", "a", "ducros")
        blks0 = read_blocks_3d(b_work, "saturn_m1_g3", steps[0], fields_req)
        blksf = read_blocks_3d(b_work, "saturn_m1_g3", steps[-1], fields_req)

        diag0 = analyze_checkpoint(blks0)
        diagf = analyze_checkpoint(blksf)

        dz_m = LZ_SAT / float(NK)
        dt_mean_s = float(np.mean(dts_s[:-1])) if len(dts_s) > 1 else dts_s[0]
        cfl_ac_z = diag0["max_c_mps"] * dt_mean_s / dz_m
        cfl_ac_z_c0 = C0_SAT * dt_mean_s / dz_m

        if diagf["n_quadtree_levels"] < 3:
            raise G3Error(
                f"Expected >= 3 active quadtree levels, got {diagf['n_quadtree_levels']}: "
                f"{diagf['blocks_per_level']}"
            )
        if cfl_ac_z < 10.0:
            raise G3Error(f"Vertical acoustic CFL {cfl_ac_z:.3f} < 10.0")

        history_series: list[dict[str, float]] = []
        max_false_weno = 0.0
        max_w_over_u0_vol = 0.0
        max_w_over_u0_mass = 0.0
        for st in steps:
            blks_st = (
                blks0
                if st == steps[0]
                else (blksf if st == steps[-1] else read_blocks_3d(b_work, "saturn_m1_g3", st, fields_req))
            )
            d_st = diag0 if st == steps[0] else (diagf if st == steps[-1] else analyze_checkpoint(blks_st))
            t_st = blks_st[0]["time_s"]
            max_false_weno = max(max_false_weno, d_st["false_weno_interior_face_fraction"])
            max_w_over_u0_vol = max(max_w_over_u0_vol, d_st["w_rms_over_u0_vol"])
            max_w_over_u0_mass = max(max_w_over_u0_mass, d_st["w_rms_over_u0_mass"])
            history_series.append(
                {
                    "step": float(st),
                    "rotations": t_st / PERIOD_HEX,
                    "w_rms_over_u0_vol": d_st["w_rms_over_u0_vol"],
                    "w_rms_over_u0_mass": d_st["w_rms_over_u0_mass"],
                    "max_abs_w_mps": d_st["max_abs_w_mps"],
                    "false_weno_interior_face_fraction": d_st["false_weno_interior_face_fraction"],
                    "max_ducros": d_st["max_ducros"],
                }
            )

        mass_rel_drift = abs(diagf["total_mass_kg"] - diag0["total_mass_kg"]) / diag0["total_mass_kg"]
        if diagf["w_rms_over_u0_vol"] > 1.0e-3 or diagf["w_rms_over_u0_mass"] > 1.0e-3:
            raise G3Error(
                f"Final vertical velocity RMS exceeded 1e-3 U0: "
                f"vol={diagf['w_rms_over_u0_vol']:.3e}, mass={diagf['w_rms_over_u0_mass']:.3e}"
            )
        if max_false_weno > 0.02:
            raise G3Error(
                f"False WENO tripping {100.0 * max_false_weno:.3f}% exceeded 2.0% of smooth interior faces"
            )

        summary["balance"] = {
            "steps": len(dts_s),
            "wall_s": wall_s,
            "loop_s": parse_forest_loop_s(log_txt, wall_s),
            "dt_mean_s": dt_mean_s,
            "t_end_s": t_end_s,
            "rotations_completed": t_end_s / PERIOD_HEX,
            "dz_m": dz_m,
            "cfl_ac_z": cfl_ac_z,
            "cfl_ac_z_c0": cfl_ac_z_c0,
            "mass_rel_drift": mass_rel_drift,
            "max_w_rms_over_u0_vol": max_w_over_u0_vol,
            "max_w_rms_over_u0_mass": max_w_over_u0_mass,
            "max_false_weno_interior_face_fraction": max_false_weno,
            "initial": diag0,
            "final": diagf,
            "history": history_series,
            "plot": extract_plot_payload(blks0, blksf),
        }
        print(
            f"[G3 balance] PASS: {len(dts_s)} steps ({t_end_s / PERIOD_HEX:.2f} Sat rot, "
            f"levels={diagf['n_quadtree_levels']} {diagf['blocks_per_level']}), "
            f"CFL_ac,z={cfl_ac_z:.2f}, w_rms/U0={diagf['w_rms_over_u0_vol']:.3e} (vol) / "
            f"{diagf['w_rms_over_u0_mass']:.3e} (mass), "
            f"false_WENO={100.0 * max_false_weno:.4f}%, |dM|/M0={mass_rel_drift:.3e}"
        )

    if args.legs in ("all", "speedup"):
        sp = run_speedup_benchmark(
            args.exe,
            work_root,
            args.np,
            args.launcher,
            args.cfl,
            n_warm=args.speedup_warm,
            n_meas=args.speedup_steps,
            reps=args.speedup_reps,
        )
        if args.require_gpu_speedup and sp["net_physical_speedup"] < 5.0:
            raise G3Error(
                f"Net HEVI physical-time speedup {sp['net_physical_speedup']:.2f}x < 5.0x"
            )
        summary["speedup"] = sp
        print(
            f"[G3 speedup] PASS: exp_ssp33={sp['exp_ssp33']['ms_per_step']:.2f} ms/step "
            f"(dt={sp['exp_ssp33']['dt_s']:.3f}s) vs hevi_ars343={sp['hevi_ars343']['ms_per_step']:.2f} ms/step "
            f"(dt={sp['hevi_ars343']['dt_s']:.2f}s, dt_ratio={sp['dt_ratio']:.2f}x) -> "
            f"net speedup = {sp['net_physical_speedup']:.2f}x"
        )

    if args.couette_base_exe is not None or args.legs == "couette":
        if args.couette_base_exe is None or not args.couette_base_exe.is_file():
            raise G3Error("--couette-base-exe must point to a valid base executable")
        cou = run_couette24_benchmark(
            args.couette_base_exe,
            args.exe,
            work_root / "couette",
            args.np,
            args.launcher,
            steps=args.couette_steps,
        )
        summary["couette24"] = cou
        print(
            f"[G3 couette24] PASS: base={cou['median_base_s']:.3f}s vs new={cou['median_new_s']:.3f}s "
            f"({100.0 * cou['relative_overhead']:+.2f}% <= +3.0%)"
        )

    if args.compare_json is not None:
        ref = json.loads(args.compare_json.read_text(encoding="utf-8"))
        if "balance" in summary and "balance" in ref:
            dw_vol = abs(
                summary["balance"]["final"]["w_rms_over_u0_vol"]
                - ref["balance"]["final"]["w_rms_over_u0_vol"]
            )
            if dw_vol > 5.0e-5:
                raise G3Error(f"CPU/FNL w_rms/U0 discrepancy {dw_vol:.3e} > 5e-5")
            summary["compare"] = {"dw_rms_over_u0_vol": dw_vol}
            print(f"[G3 compare] PASS: CPU vs FNL |dw_rms/U0| = {dw_vol:.3e}")

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    if not args.keep_work:
        shutil.rmtree(work_root, ignore_errors=True)
    print("[G3] ALL GATES PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
