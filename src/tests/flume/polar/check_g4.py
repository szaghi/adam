#!/usr/bin/env python3
"""Phase-4 Milestone Gate G4 harness for FLUME issue #186 (`saturn-flagship-g4`).

Executes and verifies the flagship 3-D compressible baroclinic `M1` (`[hevi] active = .true.`,
`ars-343`, horizontal-only quadtree AMR `[amr] ratio = 4`, `5 bar -> 5 mbar`) Saturn
polar-polygon verification ensemble across all three observed high-latitude jets:
  1. `north_hexagon_78N` (`78.33 deg N`, eastward jet + central NPV cyclone):
     - Two-scheme cross-verification (`hybrid-kep-weno` vs `teno6-hllc-apc`);
     - Persistent dominant `m = 6` hexagon in statistical equilibrium (`E_6 / E_tot >= 0.20`,
       `>= 3x` 15-mode equipartition across `m = 2..16`);
     - Dual-frame (`Omega_hex` and `Omega_int`) hexagon vertex phase-speed agreement
       `|Delta c_{p,6}| <= 2.0 m/s` between the two schemes;
     - Upward stratospheric Charney-Drazin Rossby-wave tracking (`5 bar -> 34.5 mbar`);
     - Convective-storm perturbation survival (`--storm`: localized `+25 K` 3-D Gaussian
       convective thermal plume injected onto the equilibrated `78.33 deg N` jet core,
       verifying buoyancy power injection and recovery of dominant `m = 6`).
  2. `south_subpolar_74S` (`73.85 deg S`, eastward jet + intense SPV hurricane):
     - Two-scheme cross-verification (`hybrid-kep-weno` vs `teno6-hllc-apc`);
     - Non-polygonal multi-mode variability (no locked single low-`m` polygon:
       `max_{3<=m<=8} E_m / E_tot < 0.50`, effective spectral mode count `N_eff >= 1.8`).
  3. `south_decagon_60S` (`60.50 deg S`, eastward jet without central polar cyclone):
     - Two-scheme cross-verification (`hybrid-kep-weno` vs `teno6-hllc-apc`);
     - Higher-`m` decagonal meandering (`m_dom in [8, 14]`, `|Delta m_dom| <= 2`), with
       reference higher-`m` phase speed cross-checked to `|Delta c_p| <= 2.0 m/s`.

Also supports `--merge-jsons` (to combine parallel GPU node shards), `--assert-gates`, and
`--export-tables` (writing reproducible CSV spectra, phase-drift histories, stratospheric
profiles, and ensemble summaries into `~/papers/2027-saturn-hexagon/tables/`).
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
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

# Oblate Saturn & H2-He weather-layer physical constants (SI units)
A_SAT = 60_268_000.0
B_SAT = 54_364_000.0
PERIOD_HEX = 38_363.01
PERIOD_INT = 38_018.0
OMEGA_HEX = 2.0 * math.pi / PERIOD_HEX
OMEGA_INT = 2.0 * math.pi / PERIOD_INT

CP_H2HE = 13_643.0
CV_H2HE = 9_745.0
GAMMA_H2HE = CP_H2HE / CV_H2HE  # 1.40
R_H2HE = CP_H2HE - CV_H2HE  # 3898.0 J/(kg K)
G_Z_SAT = -10.44  # m/s^2

P_BASE = 5.0e5  # 5 bar [Pa] (deep weather-layer base)
P_TOP_TARGET = 500.0  # 5.0 mbar [Pa] (middle stratosphere; 3 pressure decades, Cassini CIRS duct)
T0_SAT = 135.0  # reference temperature [K]
H_SCALE = R_H2HE * T0_SAT / abs(G_Z_SAT)  # 50,405.1724 m
LZ_SAT = H_SCALE * math.log(P_BASE / P_TOP_TARGET)  # 348,186.65 m (6.91 H_p)
C0_SAT = math.sqrt(GAMMA_H2HE * R_H2HE * T0_SAT)  # 858.352 m/s
H_SHEAR_DEFAULT = 260_000.0  # baroclinic thermal-wind decay scale [m] (~5.16 H_p)

# Exact power-of-two [reference] scales (zero IEEE-754 conversion rounding)
REF_DENSITY = 1.0
REF_LENGTH = 1_048_576.0  # 2^20 m
REF_VELOCITY = 1_024.0  # 2^10 m/s

NI_BLK = 16
NJ_BLK = 16
NK_DEFAULT = 44
NGC = 4


class G4Error(RuntimeError):
    """Raised when any Milestone G4 execution or physics gate fails."""


@dataclass(frozen=True)
class JetM1Spec:
    """3-D M1 quadtree domain, physical, and diagnostic configuration for one Saturn jet."""

    preset: str
    hemisphere: str
    hemisphere_sign: float
    phi_jet_deg: float
    u0_mps: float
    fwhm_m: float
    npv_u0_mps: float
    npv_core_m: float
    min_lat_deg: float
    emin_xy_m: float
    emax_xy_m: float
    fine_half_m: float
    marker_l3_half_m: float
    marker_l4_half_m: float
    hypervisc_m4s: float
    diag_r_min_m: float
    diag_r_max_m: float
    default_pert_m: int
    default_pert_m_max: int
    default_pert_amp: float


def snyder_jet_geometry(phi_abs_deg: float) -> tuple[float, float, float]:
    """Return `(s_cyl_m, r_stereo_m, m_map)` on oblate Saturn at planetographic `|phi_abs_deg|`."""
    phi = math.radians(abs(phi_abs_deg))
    c = math.cos(phi)
    s = math.sin(phi)
    s_cyl = (A_SAT**2) * c / math.sqrt((A_SAT * c) ** 2 + (B_SAT * s) ** 2)
    e = math.sqrt(1.0 - (B_SAT / A_SAT) ** 2)
    pref = (2.0 * A_SAT / math.sqrt(1.0 - e * e)) * ((1.0 - e) / (1.0 + e)) ** (0.5 * e)
    r_st = (
        pref * math.tan(0.25 * math.pi - 0.5 * phi) * ((1.0 + e * s) / (1.0 - e * s)) ** (0.5 * e)
    )
    return s_cyl, r_st, r_st / s_cyl


JET_M1_SPECS: dict[str, JetM1Spec] = {
    "north_hexagon_78N": JetM1Spec(
        preset="north_hexagon_78N",
        hemisphere="north",
        hemisphere_sign=1.0,
        phi_jet_deg=78.33,
        u0_mps=104.0,
        fwhm_m=2_275_000.0,
        npv_u0_mps=141.5,
        npv_core_m=2_800_000.0,  # 4 * Omega_NPV < |f_cor|: sub-inertial, evanescent m=4 pole mode
        min_lat_deg=18.0,
        emin_xy_m=-28.8e6,
        emax_xy_m=48.0e6,
        fine_half_m=19.2e6,  # 91 blks L={2,3,4} (64 L4), dx_4=300.0 km, clearance=5.81 sigma
        marker_l3_half_m=23.5e6,
        marker_l4_half_m=23.5e6,
        hypervisc_m4s=4.0e15,
        diag_r_min_m=9.60e6,
        diag_r_max_m=17.60e6,
        default_pert_m=2,
        default_pert_m_max=14,
        default_pert_amp=2.5,
    ),
    "south_subpolar_74S": JetM1Spec(
        preset="south_subpolar_74S",
        hemisphere="south",
        hemisphere_sign=-1.0,
        phi_jet_deg=73.85,
        u0_mps=88.0,
        fwhm_m=2_700_000.0,
        npv_u0_mps=157.5,
        npv_core_m=3_200_000.0,  # 4 * Omega_SPV < |f_cor|: sub-inertial, evanescent m=4 pole mode
        min_lat_deg=12.0,
        emin_xy_m=-37.2e6,
        emax_xy_m=62.0e6,
        fine_half_m=24.8e6,  # 91 blks L={2,3,4} (64 L4), dx_4=387.5 km, clearance=5.24 sigma
        marker_l3_half_m=30.0e6,
        marker_l4_half_m=30.0e6,
        hypervisc_m4s=9.0e15,
        diag_r_min_m=14.00e6,
        diag_r_max_m=23.20e6,
        default_pert_m=2,
        default_pert_m_max=14,
        default_pert_amp=2.5,
    ),
    "south_decagon_60S": JetM1Spec(
        preset="south_decagon_60S",
        hemisphere="south",
        hemisphere_sign=-1.0,
        phi_jet_deg=60.50,
        u0_mps=116.0,
        fwhm_m=3_100_000.0,
        npv_u0_mps=0.0,
        npv_core_m=1_600_000.0,
        min_lat_deg=10.0,
        emin_xy_m=-57.6e6,
        emax_xy_m=57.6e6,
        fine_half_m=43.2e6,  # 172 blks (144 L4 + 28 L3), dx_4=450.0 km, clearance=6.85 sigma
        marker_l3_half_m=58.0e6,
        marker_l4_half_m=44.0e6,
        hypervisc_m4s=1.8e16,
        diag_r_min_m=28.60e6,
        diag_r_max_m=39.80e6,
        default_pert_m=2,
        default_pert_m_max=16,
        default_pert_amp=2.5,
    ),
}

SCHEMES = ("hybrid-kep-weno", "teno6-hllc-apc")


def mpi_command(mpi_launcher: str, np_ranks: int, exe: Path, *args: str) -> list[str]:
    """Build an MPI execution command for `mpirun` or `srun`."""
    if mpi_launcher == "srun":
        return ["srun", "--mpi=pmix", "-n", str(np_ranks), str(exe.resolve()), *args]
    return [mpi_launcher, "-np", str(np_ranks), str(exe.resolve()), *args]


def build_amr_markers_ini(spec: JetM1Spec, lz_m: float) -> tuple[int, str]:
    """Build convex corner-free Level-3/Level-4 quadtree `[amr_marker_*]` blocks."""
    lines: list[str] = []
    idx = 0
    for target_lvl, mh in ((3, spec.marker_l3_half_m), (4, spec.marker_l4_half_m)):
        idx += 1
        lines.append(
            f"[amr_marker_{idx}]\n"
            "mode = 1\n"
            "geo_type = primitive-box\n"
            "delta_type = max\n"
            "delta_fine = 0.0\n"
            "delta_coarse = 0.0\n"
            f"box_xmin = {-mh:.2f}\n"
            f"box_ymin = {-mh:.2f}\n"
            "box_zmin = 0.0\n"
            f"box_xmax = {mh:.2f}\n"
            f"box_ymax = {mh:.2f}\n"
            f"box_zmax = {lz_m:.2f}\n"
            f"target_level = {target_lvl}\n"
        )
    return idx, "\n".join(lines) + "\n"


def build_scheme_ini(scheme_tag: str) -> str:
    """Return `[weno]` and `[numerics]` sections for one G4 spatial scheme."""
    if scheme_tag == "hybrid-kep-weno":
        return (
            "[weno]\n"
            "scheme = weno-u-5\n"
            "weights = si\n\n"
            "[numerics]\n"
            "scheme_space = hybrid-kep-weno\n"
            "reconstruction_variables = characteristic\n"
            "reflux = .true.\n"
            "hybrid_threshold = 0.20\n"
            "hybrid_floor = 1.0e-4\n"
            "hybrid_jump = 0.10\n\n"
        )
    if scheme_tag == "teno6-hllc-apc":
        return (
            "[weno]\n"
            "scheme = teno-6\n\n"
            "[numerics]\n"
            "scheme_space = weno-riemann\n"
            "reconstruction_variables = primitive\n"
            "riemann_solver = hllc-apc\n"
            "flux_correction = 6th\n"
            "flux_correction_sensor = weno\n"
            "reflux = .true.\n\n"
        )
    raise G4Error(f"Unknown scheme tag: {scheme_tag}")


def make_g4_ini(
    *,
    spec: JetM1Spec,
    scheme_tag: str,
    basename: str,
    restart_basename: str,
    is_restart: bool,
    time_max_s: float,
    nk: int,
    cfl: float,
    h_shear_m: float,
    acoustic_damping: float,
    sponge_rate: float,
    thermal_relax_rate: float,
    basal_drag_rate: float,
    basal_drag_target: str,
    pert_m: int,
    pert_m_max: int,
    pert_amp: float,
    diag_freq: int,
    fwhm_override_m: float = 0.0,
    storm_cfg: dict[str, float] | None = None,
) -> str:
    """Build a complete dimensional 3-D Saturn M1 INI file."""
    n_markers, markers_ini = build_amr_markers_ini(spec, LZ_SAT)
    scheme_ini = build_scheme_ini(scheme_tag)
    sp_z_start = 0.72 * LZ_SAT  # ~250.7 km (~34.5 mbar), leaving 5 bar -> 34.5 mbar undamped
    z_flux_ref = 0.50 * LZ_SAT  # ~174.1 km (~158 mbar tropopause / lower stratosphere)

    deep_jet_ini = ""
    if basal_drag_target in ("hex", "int"):
        fwhm_use = fwhm_override_m if fwhm_override_m > 0.0 else spec.fwhm_m
        fwhm_deg = math.degrees(fwhm_use / B_SAT)
        deep_jet_ini = (
            f"deep_jet_velocity = {spec.u0_mps:.4f}\n"
            f"deep_jet_lat_deg = {spec.phi_jet_deg:.4f}\n"
            f"deep_jet_fwhm_deg = {fwhm_deg:.4f}\n"
        )
        if basal_drag_target == "int":
            deep_jet_ini += f"deep_rotation_period = {PERIOD_INT:.4f}\n"

    fwhm_ic_ini = f"jet_fwhm_m = {fwhm_override_m:.2f}\n" if fwhm_override_m > 0.0 else ""

    storm_ini = ""
    if storm_cfg is not None:
        storm_ini = (
            f"storm_temperature_amp = {storm_cfg['amp_k']:.4f}\n"
            f"storm_time_start = {storm_cfg['t_start_s']:.4f}\n"
            f"storm_duration = {storm_cfg['duration_s']:.4f}\n"
            f"storm_x = {storm_cfg['x_m']:.2f}\n"
            f"storm_y = {storm_cfg['y_m']:.2f}\n"
            f"storm_z = {storm_cfg['z_m']:.2f}\n"
            f"storm_radius_xy = {storm_cfg['r_xy_m']:.2f}\n"
            f"storm_radius_z = {storm_cfg['r_z_m']:.2f}\n"
        )

    rst_str = ".true." if is_restart else ".false."
    return (
        "[reference]\n"
        f"density = {REF_DENSITY:.1f}\n"
        f"length = {REF_LENGTH:.1f}\n"
        f"velocity = {REF_VELOCITY:.1f}\n"
        "output_units = dimensional\n\n"
        "[IO]\n"
        f"output_basename = {basename}\n"
        "it_save = 99999999\n"
        f"restart = {rst_str}\n"
        f"restart_basename = {restart_basename}\n"
        "restart_save = 99999999\n"
        "residuals_save = 0\n"
        "save_residual_fields = .false.\n"
        "save_auxiliary_fields = .true.\n\n"
        "[grid]\n"
        f"ni = {NI_BLK}\n"
        f"nj = {NJ_BLK}\n"
        f"nk = {nk}\n"
        f"ngc = {NGC}\n"
        f"emin_x = {spec.emin_xy_m:.2f}\n"
        f"emin_y = {spec.emin_xy_m:.2f}\n"
        "emin_z = 0.0\n"
        f"emax_x = {spec.emax_xy_m:.2f}\n"
        f"emax_y = {spec.emax_xy_m:.2f}\n"
        f"emax_z = {LZ_SAT:.4f}\n"
        "null_x = .false.\n"
        "null_y = .false.\n"
        "null_z = .false.\n\n"
        "[amr]\n"
        "max_level = 4\n"
        "ratio = 4\n"
        "iu_ref_levels = 2\n"
        "frequency = 0\n"
        "iters = 2\n"
        f"markers_number = {n_markers}\n\n"
        f"{markers_ini}\n"
        "[runge_kutta]\n"
        "scheme = ars-343\n\n"
        f"{scheme_ini}"
        "[physics]\n"
        "physical_model = euler\n"
        f"cp = {CP_H2HE:.4f}\n"
        f"cv = {CV_H2HE:.4f}\n"
        f"hyperviscosity = {spec.hypervisc_m4s:.6e}\n\n"
        "[gravity]\n"
        f"g_z = {G_Z_SAT:.6f}\n"
        "equilibrium = atmosphere\n\n"
        "[planetary]\n"
        "metric = conformal\n"
        f"hemisphere = {spec.hemisphere}\n"
        "coriolis_integrator = explicit\n"
        f"a = {A_SAT:.2f}\n"
        f"b = {B_SAT:.2f}\n"
        f"rotation_period = {PERIOD_HEX:.4f}\n"
        f"{deep_jet_ini}"
        f"min_latitude_deg = {spec.min_lat_deg:.2f}\n\n"
        "[hevi]\n"
        "active = .true.\n"
        f"acoustic_damping = {acoustic_damping:.4f}\n"
        "newton_iters = 3\n"
        f"sponge_rate = {sponge_rate:.5f}\n"
        f"sponge_z_start = {sp_z_start:.4f}\n"
        f"thermal_relax_rate = {thermal_relax_rate:.6e}\n"
        "thermal_eq_3d = .true.\n"
        f"basal_drag_rate = {basal_drag_rate:.6e}\n"
        "basal_drag_depth = 60000.0\n"
        f"basal_drag_target = {basal_drag_target}\n"
        f"{storm_ini}\n"
        "[bc_x_min]\ntype = extrapolation\n"
        "[bc_x_max]\ntype = extrapolation\n"
        "[bc_y_min]\ntype = extrapolation\n"
        "[bc_y_max]\ntype = extrapolation\n"
        "[bc_z_min]\ntype = wall-inviscid\n"
        "[bc_z_max]\ntype = wall-inviscid\n\n"
        "[initial_conditions]\n"
        "type = polar-jet\n"
        "amr_iterations = 2\n"
        f"jet_preset = {spec.preset}\n"
        f"{fwhm_ic_ini}"
        f"npv_core_m = {spec.npv_core_m:.2f}\n"
        f"jet_p_base = {P_BASE:.6e}\n"
        f"jet_t0 = {T0_SAT:.4f}\n"
        "jet_z_min = 0.0\n"
        f"jet_shear_height = {h_shear_m:.4f}\n"
        f"pert_m = {pert_m}\n"
        f"pert_m_max = {pert_m_max}\n"
        f"pert_amp = {pert_amp:.6f}\n\n"
        "[time]\n"
        "it_max = -1\n"
        f"time_max = {time_max_s:.4f}\n"
        f"CFL = {cfl:.4f}\n\n"
        "[diagnostics]\n"
        "conservation_history_save = 50\n\n"
        "[polar_diagnostics]\n"
        f"save_frequency = {diag_freq}\n"
        f"r_min = {spec.diag_r_min_m:.2f}\n"
        f"r_max = {spec.diag_r_max_m:.2f}\n"
        "nr_bins = 11\n"
        "nz_bins = 12\n"
        "n_theta = 128\n"
        "m_max = 16\n"
        "p_ref = 100000.0\n"
        f"z_flux_ref = {z_flux_ref:.4f}\n"
        f"interior_rotation_period = {PERIOD_INT:.4f}\n"
    )


def run_flume_dir(
    exe: Path,
    work: Path,
    ini_name: str,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    clean: bool,
) -> tuple[str, float]:
    """Write `ini_name` in `work` and execute FLUME."""
    if clean and work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / ini_name).write_text(ini_text, encoding="utf-8")

    env = os.environ.copy()
    env.setdefault("ADAM_MEMORY_FRACTION", "0.55")
    env["ADAM_SEAM_TIMING"] = "1"
    cmd = mpi_command(mpi_launcher, np_ranks, exe, ini_name)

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
    (work / f"{Path(ini_name).stem}.log").write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-60:])
        raise G4Error(f"FLUME failed (rc={proc.returncode}) in {work}/{ini_name}:\n{tail}")
    return proc.stdout, wall_s


def parse_step_metrics(log_text: str, nk: int) -> dict[str, float]:
    """Extract step count, mean `dt`, vertical acoustic CFL, and forest loop time."""
    t_scale = REF_LENGTH / REF_VELOCITY
    clean = log_text.replace("\x00", "").replace("\r", "")
    pat = (
        r"\[mpi-00000\]time step:\s+([0-9.eE+-]+)"
        if "[mpi-00000]" in clean
        else r"time step:\s+([0-9.eE+-]+)"
    )
    dts = [float(x) * t_scale for x in re.findall(pat, clean)]
    mean_dt = float(np.mean(dts)) if dts else 0.0
    dz = LZ_SAT / float(nk)
    cfl_acz = C0_SAT * mean_dt / dz if dz > 0.0 else 0.0
    m_loop = re.search(r"forest timing[^:]*:.*?steps\s+([0-9.]+)", clean)
    steps_s = float(m_loop.group(1)) if m_loop else 0.0
    return {
        "n_steps": len(dts),
        "mean_dt_s": mean_dt,
        "cfl_acz": cfl_acz,
        "forest_steps_s": steps_s,
    }


def extract_checkpoint_slice(
    work: Path,
    basename: str,
    fine_half_m: float,
    ik_cloud: int = 4,
    max_n: int = 160,
) -> dict[str, Any]:
    """Extract a 2-D horizontal `(u, v, T, vort_z)` slice at `k = ik_cloud` from final HDF5."""
    import h5py

    pat = re.compile(rf"^{re.escape(basename)}-(\d{{9}})(?:-proc\d+)?\.h5$")
    steps = sorted({int(m.group(1)) for p in work.iterdir() if (m := pat.match(p.name))})
    if not steps:
        return {}
    st = steps[-1]
    files = sorted(work.glob(f"{basename}-{st:09d}*.h5"))

    blocks: list[dict[str, Any]] = []
    levels_set: set[float] = set()
    for path in files:
        with h5py.File(path, "r") as h5:
            bnames = sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")})
            for blk in bnames:
                origin = h5[f"{blk}-origin"][()][::-1].astype(float)
                dxyz = h5[f"{blk}-dxdydz"][()][::-1].astype(float)
                levels_set.add(round(float(dxyz[0]), 2))
                r_raw = h5[f"{blk}-r"][()].transpose(2, 1, 0)
                ru_raw = h5[f"{blk}-ru"][()].transpose(2, 1, 0)
                rv_raw = h5[f"{blk}-rv"][()].transpose(2, 1, 0)
                re_raw = h5[f"{blk}-rE"][()].transpose(2, 1, 0)
                rw_raw = h5[f"{blk}-rw"][()].transpose(2, 1, 0)
                ni_t, nj_t, nk_t = r_raw.shape
                kz = min(max(NGC + ik_cloud, NGC), nk_t - NGC - 1)
                sl_i = slice(NGC, ni_t - NGC)
                sl_j = slice(NGC, nj_t - NGC)
                rho = r_raw[sl_i, sl_j, kz]
                u = ru_raw[sl_i, sl_j, kz] / rho
                v = rv_raw[sl_i, sl_j, kz] / rho
                w = rw_raw[sl_i, sl_j, kz] / rho
                p = (GAMMA_H2HE - 1.0) * (
                    re_raw[sl_i, sl_j, kz] - 0.5 * rho * (u * u + v * v + w * w)
                )
                temp = p / (rho * R_H2HE)
                ni_i, nj_i = rho.shape
                xc = origin[0] + (np.arange(ni_i) + NGC + 0.5) * dxyz[0]
                yc = origin[1] + (np.arange(nj_i) + NGC + 0.5) * dxyz[1]
                blocks.append(
                    {
                        "dx": float(dxyz[0]),
                        "xc": xc,
                        "yc": yc,
                        "u": u,
                        "v": v,
                        "T": temp,
                    }
                )

    dx_min = min(levels_set)
    in_fine = [
        b
        for b in blocks
        if abs(b["dx"] - dx_min) < 1.0
        and float(np.max(np.abs(b["xc"]))) <= fine_half_m * 1.02
        and float(np.max(np.abs(b["yc"]))) <= fine_half_m * 1.02
    ]
    if not in_fine:
        in_fine = blocks

    xs = np.linspace(-fine_half_m, fine_half_m, max_n)
    ys = np.linspace(-fine_half_m, fine_half_m, max_n)
    u_grid = np.zeros((max_n, max_n), dtype=float)
    v_grid = np.zeros((max_n, max_n), dtype=float)
    t_grid = np.zeros((max_n, max_n), dtype=float)

    for b in in_fine:
        xc, yc = b["xc"], b["yc"]
        dx_b = b["dx"]
        ix_mask = (xs >= xc[0] - 0.51 * dx_b) & (xs <= xc[-1] + 0.51 * dx_b)
        iy_mask = (ys >= yc[0] - 0.51 * dx_b) & (ys <= yc[-1] + 0.51 * dx_b)
        if not np.any(ix_mask) or not np.any(iy_mask):
            continue
        ii = np.clip(np.round((xs[ix_mask] - xc[0]) / dx_b).astype(int), 0, len(xc) - 1)
        jj = np.clip(np.round((ys[iy_mask] - yc[0]) / dx_b).astype(int), 0, len(yc) - 1)
        ix_idx = np.where(ix_mask)[0]
        iy_idx = np.where(iy_mask)[0]
        u_grid[np.ix_(ix_idx, iy_idx)] = b["u"][np.ix_(ii, jj)]
        v_grid[np.ix_(ix_idx, iy_idx)] = b["v"][np.ix_(ii, jj)]
        t_grid[np.ix_(ix_idx, iy_idx)] = b["T"][np.ix_(ii, jj)]

    dxg = xs[1] - xs[0]
    vort_z = np.gradient(v_grid, dxg, axis=0) - np.gradient(u_grid, dxg, axis=1)
    return {
        "n_amr_levels": len(levels_set),
        "dx_levels_km": sorted([lv * 1.0e-3 for lv in levels_set]),
        "n_blocks_total": len(blocks),
        "step_final": st,
        "x_Mm": (xs * 1.0e-6).tolist(),
        "y_Mm": (ys * 1.0e-6).tolist(),
        "u_mps": np.round(u_grid, 3).tolist(),
        "v_mps": np.round(v_grid, 3).tolist(),
        "T_K": np.round(t_grid, 3).tolist(),
        "vort_1e5": np.round(vort_z * 1.0e5, 4).tolist(),
    }


POLAR_SPECTRA_COLS = (
    "it",
    "time",
    "ir",
    "ik",
    "r",
    "lat_deg",
    "s_cyl",
    "z",
    "m",
    "amp_ur",
    "amp_utheta",
    "amp_p",
    "amp_pv",
    "phase_utheta",
    "phase_pv",
    "cp_hex_utheta",
    "cp_int_utheta",
    "cp_hex_pv",
    "cp_int_pv",
)
POLAR_BUDGET_COLS = (
    "it",
    "time",
    "kz",
    "ke",
    "c_bt",
    "c_bc_buoy",
    "c_bc_shear",
    "c_bc",
    "fp_strat",
    "z_strat",
)


def analyze_polar_csvs(
    work: Path,
    basename: str,
    spec: JetM1Spec,
    sat_frac_start: float = 0.60,
    ir_core: int = 6,
    ik_cloud: int = 2,
    ik_strat: int = 8,
) -> dict[str, Any]:
    """Parse FLUME's in-situ `*-polar_spectra.csv` and `*-polar_budget.csv` histories."""
    spec_csv = work / f"{basename}-polar_spectra.csv"
    bud_csv = work / f"{basename}-polar_budget.csv"
    if not spec_csv.is_file() or not bud_csv.is_file():
        raise G4Error(f"Missing polar CSV outputs for {basename} in {work}")

    bud_rows: list[dict[str, float]] = []
    with bud_csv.open("r", encoding="utf-8") as fh:
        first_b = fh.readline()
        fh.seek(0)
        b_reader = (
            csv.DictReader(fh)
            if first_b.lstrip().startswith("it,")
            else csv.DictReader(fh, fieldnames=POLAR_BUDGET_COLS)
        )
        for row in b_reader:
            bud_rows.append({k: float(v) for k, v in row.items()})

    # Organize spectra at core ring `ir == ir_core` across all `(it, ik, m)`, and pool the
    # jet-core pair `ir in {ir_core, ir_core + 1}` at `ik_cloud` for both modal energy and
    # amplitude-weighted phase-rate estimation (avoiding the radial sign-change node of
    # `u'_theta ~ -eta * dU/dr` right at the jet peak `ir == ir_core`).
    its_ordered: list[int] = []
    it_set: set[int] = set()
    time_by_it: dict[int, float] = {}
    z_by_ik: dict[int, float] = {}
    s_by_ir: dict[int, float] = {}
    r_core_m = 0.0
    s_core_m = 0.0
    lat_core_deg = 0.0

    core_irs = (ir_core, ir_core + 1)
    core_data: dict[tuple[int, int, int], dict[str, float]] = {}
    band_amp: dict[tuple[int, int], list[float]] = {}
    band_uth_phase: dict[tuple[int, int, int], tuple[float, float]] = {}

    with spec_csv.open("r", encoding="utf-8") as fh:
        first_s = fh.readline()
        fh.seek(0)
        s_reader = (
            csv.DictReader(fh)
            if first_s.lstrip().startswith("it,")
            else csv.DictReader(fh, fieldnames=POLAR_SPECTRA_COLS)
        )
        for row in s_reader:
            it = int(row["it"])
            ir = int(row["ir"])
            ik = int(row["ik"])
            m = int(row["m"])
            if it not in it_set:
                it_set.add(it)
                its_ordered.append(it)
                time_by_it[it] = float(row["time"])
            if ik not in z_by_ik:
                z_by_ik[ik] = float(row["z"])
            if ir == ir_core:
                r_core_m = float(row["r"])
                s_core_m = float(row["s_cyl"])
                lat_core_deg = float(row["lat_deg"])
                core_data[(it, ik, m)] = {
                    "amp_ur": float(row["amp_ur"]),
                    "amp_utheta": float(row["amp_utheta"]),
                    "amp_p": float(row["amp_p"]),
                    "amp_pv": float(row["amp_pv"]),
                    "phase_utheta": float(row["phase_utheta"]),
                    "phase_pv": float(row["phase_pv"]),
                    "cp_hex_utheta": float(row["cp_hex_utheta"]),
                    "cp_int_utheta": float(row["cp_int_utheta"]),
                }
            if ik == ik_cloud and ir in core_irs and m >= 1:
                s_by_ir[ir] = float(row["s_cyl"])
                a_uth = float(row["amp_utheta"])
                band_amp.setdefault((it, m), []).append(math.hypot(a_uth, float(row["amp_ur"])))
                band_uth_phase[(it, ir, m)] = (a_uth, float(row["phase_utheta"]))

    m_max = max(k[2] for k in core_data)
    nz_bins = max(z_by_ik)
    n_t = len(its_ordered)
    times_s = np.array([time_by_it[it] for it in its_ordered], dtype=float)
    rots = times_s / PERIOD_HEX

    amp_ke_hist = np.zeros(
        (n_t, m_max), dtype=float
    )  # band RMS of sqrt(|u_th|^2 + |u_r|^2) for m=1..m_max
    amp_uth_hist = np.zeros((n_t, m_max), dtype=float)

    for ti, it in enumerate(its_ordered):
        for m in range(1, m_max + 1):
            vals = band_amp.get((it, m), [0.0])
            amp_ke_hist[ti, m - 1] = float(np.sqrt(np.mean(np.square(vals))))
            cd = core_data[(it, ik_cloud, m)]
            amp_uth_hist[ti, m - 1] = cd["amp_utheta"]

    t_end = float(times_s[-1])
    t_start = float(times_s[0])
    sat_cut = t_start + sat_frac_start * (t_end - t_start)
    sat_mask = times_s >= sat_cut
    if np.count_nonzero(sat_mask) < 4:
        sat_mask = np.arange(n_t) >= max(0, n_t - 4)

    # Time-RMS modal spectrum over saturation window (m = 1..m_max); physical dominant Rossby
    # mode `m_dom` is selected over `m = 2..min(m_max, 15)` (excluding the `m = 16 = 4 x 4`
    # Cartesian AMR-box lattice harmonic while retaining all modes in total eddy energy).
    sat_rms_vel = np.sqrt(np.mean(amp_ke_hist[sat_mask, :] ** 2, axis=0))
    sat_rms_uth = np.sqrt(np.mean(amp_uth_hist[sat_mask, :] ** 2, axis=0))
    e_modes_2plus = sat_rms_vel[1:] ** 2  # m = 2..m_max
    e_tot_2plus = float(np.sum(e_modes_2plus))
    m_phys_end = min(m_max, 15)
    m_dom = int(np.argmax(sat_rms_vel[1:m_phys_end] ** 2) + 2)
    dom_frac = float(e_modes_2plus[m_dom - 2] / max(e_tot_2plus, 1.0e-30))
    m6_frac = float((sat_rms_vel[5] ** 2) / max(e_tot_2plus, 1.0e-30)) if m_max >= 6 else 0.0
    max_low_m_3to8_frac = float(np.max(sat_rms_vel[2:8] ** 2) / max(e_tot_2plus, 1.0e-30))
    n_eff_modes = float((e_tot_2plus**2) / max(float(np.sum(e_modes_2plus**2)), 1.0e-30))

    # Amplitude-weighted phase-rate eastward vertex phase speeds `c_{p,m}` pooled over
    # `ir in {ir_core, ir_core + 1}` across the saturation window:
    # `u(lambda, t) = A cos(m lambda - phi_m)` with `phi_m = atan2(s_m, c_m)`, so
    # `d(phi_m)/dt = +m * c_p / s_cyl`. Weighting wrapped single-step phase increments by
    # `A(t_n, r_i) * A(t_{n-1}, r_i)` eliminates both `+-2 pi` winding slips near `A ~ 0`
    # and sensitivity to the radial zero-crossing node of `u'_theta` at `r = r_jet`.
    cp_hex_by_m: dict[str, float] = {}
    cp_int_by_m: dict[str, float] = {}
    d_om = OMEGA_HEX - OMEGA_INT
    sat_idx = np.where(sat_mask)[0]
    sat_idx = sat_idx[sat_idx > 0]
    for m in range(2, m_max + 1):
        if sat_idx.size >= 1 and np.ptp(times_s[sat_mask]) > 1.0:
            dt_seg = np.maximum(times_s[sat_idx] - times_s[sat_idx - 1], 1.0e-12)
            w_tot = 0.0
            cp_num_tot = 0.0
            for ir in core_irs:
                if ir not in s_by_ir:
                    continue
                a_ir = np.array(
                    [band_uth_phase.get((it, ir, m), (0.0, 0.0))[0] for it in its_ordered],
                    dtype=float,
                )
                p_ir = np.array(
                    [band_uth_phase.get((it, ir, m), (0.0, 0.0))[1] for it in its_ordered],
                    dtype=float,
                )
                dph_seg = (p_ir[sat_idx] - p_ir[sat_idx - 1] + math.pi) % (
                    2.0 * math.pi
                ) - math.pi
                w_seg = a_ir[sat_idx] * a_ir[sat_idx - 1]
                w_tot += float(np.sum(w_seg))
                cp_num_tot += float(np.sum(w_seg * s_by_ir[ir] * (dph_seg / dt_seg) / float(m)))
            cp_hex = cp_num_tot / w_tot if w_tot > 1.0e-30 else 0.0
        else:
            cp_hex = 0.0
        # Match FLUME's exact dual-frame shift sign from CSV rows
        csv_shifts = [
            core_data[(its_ordered[idx], ik_cloud, m)]["cp_int_utheta"]
            - core_data[(its_ordered[idx], ik_cloud, m)]["cp_hex_utheta"]
            for idx in sat_idx
        ]
        shift_int = float(np.median(csv_shifts)) if csv_shifts else float(d_om * s_core_m)
        cp_hex_by_m[str(m)] = cp_hex
        cp_int_by_m[str(m)] = cp_hex + shift_int

    # Vertical stratospheric profile at saturation (`ik = 1..nz_bins`) for `m_dom`, `m=6`, `m=12`
    vert_profile: list[dict[str, float]] = []
    sat_its = [its_ordered[idx] for idx in np.where(sat_mask)[0]]
    for ik in range(1, nz_bins + 1):
        z_m = z_by_ik[ik]
        p_ref_pa = P_BASE * math.exp(-abs(G_Z_SAT) * z_m / (R_H2HE * T0_SAT))
        u0_mean = float(np.mean([core_data[(it, ik, 0)]["amp_utheta"] for it in sat_its]))
        a_m6 = float(
            np.sqrt(np.mean([core_data[(it, ik, 6)]["amp_utheta"] ** 2 for it in sat_its]))
        )
        a_mdom = float(
            np.sqrt(np.mean([core_data[(it, ik, m_dom)]["amp_utheta"] ** 2 for it in sat_its]))
        )
        a_m12 = float(
            np.sqrt(np.mean([core_data[(it, ik, 12)]["amp_utheta"] ** 2 for it in sat_its]))
        )
        pv_m6 = float(np.sqrt(np.mean([core_data[(it, ik, 6)]["amp_pv"] ** 2 for it in sat_its])))
        # Circular mean phase difference relative to ik_cloud for m = 6
        dphis = [
            core_data[(it, ik, 6)]["phase_utheta"] - core_data[(it, ik_cloud, 6)]["phase_utheta"]
            for it in sat_its
        ]
        mean_dphi_deg = math.degrees(
            math.atan2(float(np.mean(np.sin(dphis))), float(np.mean(np.cos(dphis))))
        )
        vert_profile.append(
            {
                "ik": float(ik),
                "z_km": z_m * 1.0e-3,
                "p_mbar": p_ref_pa * 1.0e-2,
                "u_zonal_mps": u0_mean,
                "amp_utheta_m6_mps": a_m6,
                "amp_utheta_mdom_mps": a_mdom,
                "amp_utheta_m12_mps": a_m12,
                "amp_pv_m6": pv_m6,
                "phase_shift_m6_deg": mean_dphi_deg,
            }
        )

    a6_cloud = vert_profile[ik_cloud - 1]["amp_utheta_m6_mps"]
    a6_strat = vert_profile[ik_strat - 1]["amp_utheta_m6_mps"]
    a12_cloud = vert_profile[ik_cloud - 1]["amp_utheta_m12_mps"]
    a12_strat = vert_profile[ik_strat - 1]["amp_utheta_m12_mps"]
    strat_ratio_m6 = a6_strat / max(a6_cloud, 1.0e-12)
    strat_ratio_m12 = a12_strat / max(a12_cloud, 1.0e-12)
    strat_tilt_m6_deg = vert_profile[ik_strat - 1]["phase_shift_m6_deg"]

    # Budget averages over saturation window
    bud_times = np.array([b["time"] for b in bud_rows], dtype=float)
    b_mask = bud_times >= sat_cut
    if np.count_nonzero(b_mask) < 2:
        b_mask = np.ones(len(bud_rows), dtype=bool)
    b_sel = [bud_rows[i] for i in np.where(b_mask)[0]]
    budget_sat = {
        "kz_J": float(np.mean([b["kz"] for b in b_sel])),
        "ke_J": float(np.mean([b["ke"] for b in b_sel])),
        "c_bt_W": float(np.mean([b["c_bt"] for b in b_sel])),
        "c_bc_buoy_W": float(np.mean([b["c_bc_buoy"] for b in b_sel])),
        "c_bc_shear_W": float(np.mean([b["c_bc_shear"] for b in b_sel])),
        "c_bc_W": float(np.mean([b["c_bc"] for b in b_sel])),
        "fp_strat_W": float(np.mean([b["fp_strat"] for b in b_sel])),
        "peak_abs_c_bc_buoy_W": float(np.max([abs(b["c_bc_buoy"]) for b in bud_rows])),
    }

    m_dom_traj = (np.argmax(amp_ke_hist[:, 1:m_phys_end], axis=1) + 2).astype(int).tolist()

    return {
        "r_core_m": r_core_m,
        "s_core_m": s_core_m,
        "lat_core_deg": lat_core_deg,
        "n_samples": n_t,
        "m_dom": m_dom,
        "dom_energy_frac": dom_frac,
        "m6_energy_frac": m6_frac,
        "max_low_m_3to8_frac": max_low_m_3to8_frac,
        "n_eff_modes": n_eff_modes,
        "amp_dom_utheta_mps": float(sat_rms_uth[m_dom - 1]),
        "amp_m6_utheta_mps": float(sat_rms_uth[5]),
        "cp_dom_hex_mps": cp_hex_by_m[str(m_dom)],
        "cp_dom_int_mps": cp_int_by_m[str(m_dom)],
        "cp_m6_hex_mps": cp_hex_by_m["6"],
        "cp_m6_int_mps": cp_int_by_m["6"],
        "cp_hex_by_m": cp_hex_by_m,
        "cp_int_by_m": cp_int_by_m,
        "sat_rms_vel_mps": {str(m): float(sat_rms_vel[m - 1]) for m in range(1, m_max + 1)},
        "sat_rms_utheta_mps": {str(m): float(sat_rms_uth[m - 1]) for m in range(1, m_max + 1)},
        "strat_ratio_m6": strat_ratio_m6,
        "strat_ratio_m12": strat_ratio_m12,
        "strat_phase_tilt_m6_deg": strat_tilt_m6_deg,
        "vertical_profile": vert_profile,
        "budget_sat": budget_sat,
        "history": {
            "rotations": np.round(rots, 5).tolist(),
            "time_s": np.round(times_s, 2).tolist(),
            "m_dom_traj": m_dom_traj,
            "amp_m6_mps": np.round(amp_uth_hist[:, 5], 4).tolist(),
            "amp_m10_mps": np.round(amp_uth_hist[:, 9], 4).tolist(),
            "amp_mdom_mps": np.round(amp_uth_hist[:, m_dom - 1], 4).tolist(),
            "ke_modes_mps": {
                str(m): np.round(amp_ke_hist[:, m - 1], 4).tolist() for m in range(1, m_max + 1)
            },
            "budget_rotations": np.round(bud_times / PERIOD_HEX, 5).tolist(),
            "ke_J": [b["ke"] for b in bud_rows],
            "c_bt_W": [b["c_bt"] for b in bud_rows],
            "c_bc_buoy_W": [b["c_bc_buoy"] for b in bud_rows],
            "fp_strat_W": [b["fp_strat"] for b in bud_rows],
        },
    }


def run_single_case(
    exe: Path,
    work_root: Path,
    spec: JetM1Spec,
    scheme_tag: str,
    rotations: float,
    nk: int,
    cfl: float,
    h_shear_m: float,
    acoustic_damping: float,
    sponge_rate: float,
    thermal_relax_rate: float,
    basal_drag_rate: float,
    basal_drag_target: str,
    pert_m: int,
    pert_m_max: int,
    pert_amp: float,
    diag_freq: int,
    np_ranks: int,
    mpi_launcher: str,
    fwhm_override_m: float = 0.0,
) -> dict[str, Any]:
    """Execute and analyze one `(jet, scheme)` 3-D M1 verification leg."""
    case_id = f"{spec.preset}__{scheme_tag}"
    cdir = work_root / case_id
    bname = "satg4"
    rname = "satg4_rst"
    t_max = rotations * PERIOD_HEX

    ini_txt = make_g4_ini(
        spec=spec,
        scheme_tag=scheme_tag,
        basename=bname,
        restart_basename=rname,
        is_restart=False,
        time_max_s=t_max,
        nk=nk,
        cfl=cfl,
        h_shear_m=h_shear_m,
        acoustic_damping=acoustic_damping,
        sponge_rate=sponge_rate,
        thermal_relax_rate=thermal_relax_rate,
        basal_drag_rate=basal_drag_rate,
        basal_drag_target=basal_drag_target,
        pert_m=pert_m,
        pert_m_max=pert_m_max,
        pert_amp=pert_amp,
        diag_freq=diag_freq,
        fwhm_override_m=fwhm_override_m,
    )
    print(
        f"[G4] Running {case_id} for {rotations:.1f} Saturn rotations ({t_max:.1f} s)...",
        flush=True,
    )
    log_txt, wall_s = run_flume_dir(
        exe=exe,
        work=cdir,
        ini_name="input.ini",
        ini_text=ini_txt,
        np_ranks=np_ranks,
        mpi_launcher=mpi_launcher,
        clean=True,
    )
    step_m = parse_step_metrics(log_txt, nk=nk)
    diag_m = analyze_polar_csvs(cdir, bname, spec)
    slice_m = extract_checkpoint_slice(cdir, bname, fine_half_m=spec.fine_half_m)
    print(
        f"[G4] Done {case_id} in {wall_s:.1f}s ({step_m['n_steps']} steps, "
        f"CFL_acz={step_m['cfl_acz']:.2f}): m_dom={diag_m['m_dom']} "
        f"(frac={diag_m['dom_energy_frac']:.3f}), cp_hex={diag_m['cp_dom_hex_mps']:+.2f} m/s",
        flush=True,
    )
    return {
        "preset": spec.preset,
        "scheme": scheme_tag,
        "rotations": rotations,
        "wall_s": wall_s,
        "steps_info": step_m,
        "diag": diag_m,
        "slice": slice_m,
    }


def run_storm_leg(
    exe: Path,
    work_root: Path,
    base_rotations: float,
    storm_rotations: float,
    nk: int,
    cfl: float,
    h_shear_m: float,
    acoustic_damping: float,
    sponge_rate: float,
    thermal_relax_rate: float,
    basal_drag_rate: float,
    basal_drag_target: str,
    diag_freq: int,
    np_ranks: int,
    mpi_launcher: str,
    fwhm_override_m: float = 0.0,
) -> dict[str, Any]:
    """Restart saturated North `78.33 deg N` hexagon and fire a `+25 K` convective storm plume."""
    spec = JET_M1_SPECS["north_hexagon_78N"]
    src_dir = work_root / "north_hexagon_78N__hybrid-kep-weno"
    if not src_dir.is_dir():
        raise G4Error(f"Storm survival leg requires completed baseline directory {src_dir}")

    sdir = work_root / "north_hexagon_78N__storm_survival"
    if sdir.exists():
        shutil.rmtree(sdir)
    sdir.mkdir(parents=True, exist_ok=True)
    for rst_file in src_dir.glob("satg4_rst*"):
        shutil.copy2(rst_file, sdir / rst_file.name)

    _, r_jet_m, _ = snyder_jet_geometry(spec.phi_jet_deg)
    t_start = base_rotations * PERIOD_HEX
    t_end = (base_rotations + storm_rotations) * PERIOD_HEX
    storm_cfg = {
        "amp_k": 25.0,
        "t_start_s": t_start,
        "duration_s": 0.50 * PERIOD_HEX,
        "x_m": r_jet_m,
        "y_m": 0.0,
        "z_m": 65_000.0,
        "r_xy_m": 1_650_000.0,
        "r_z_m": 55_000.0,
    }
    ini_txt = make_g4_ini(
        spec=spec,
        scheme_tag="hybrid-kep-weno",
        basename="satg4_storm",
        restart_basename="satg4_rst",
        is_restart=True,
        time_max_s=t_end,
        nk=nk,
        cfl=cfl,
        h_shear_m=h_shear_m,
        acoustic_damping=acoustic_damping,
        sponge_rate=sponge_rate,
        thermal_relax_rate=thermal_relax_rate,
        basal_drag_rate=basal_drag_rate,
        basal_drag_target=basal_drag_target,
        pert_m=spec.default_pert_m,
        pert_m_max=spec.default_pert_m_max,
        pert_amp=spec.default_pert_amp,
        diag_freq=diag_freq,
        fwhm_override_m=fwhm_override_m,
        storm_cfg=storm_cfg,
    )
    print(
        f"[G4] Running North hexagon storm-survival restart (+{storm_rotations:.1f} rotations)...",
        flush=True,
    )
    log_txt, wall_s = run_flume_dir(
        exe=exe,
        work=sdir,
        ini_name="input_storm.ini",
        ini_text=ini_txt,
        np_ranks=np_ranks,
        mpi_launcher=mpi_launcher,
        clean=False,
    )
    step_m = parse_step_metrics(log_txt, nk=nk)
    diag_m = analyze_polar_csvs(sdir, "satg4_storm", spec, sat_frac_start=0.60)
    slice_m = extract_checkpoint_slice(sdir, "satg4_storm", fine_half_m=spec.fine_half_m)
    print(
        f"[G4] Storm leg done in {wall_s:.1f}s: post-storm m_dom={diag_m['m_dom']} "
        f"(m6_frac={diag_m['m6_energy_frac']:.3f}, peak |C_BC,buoy|="
        f"{diag_m['budget_sat']['peak_abs_c_bc_buoy_W']:.3e} W)",
        flush=True,
    )
    return {
        "storm_config": storm_cfg,
        "rotations_storm": storm_rotations,
        "wall_s": wall_s,
        "steps_info": step_m,
        "diag": diag_m,
        "slice": slice_m,
    }


def assert_g4_gates(payload: dict[str, Any]) -> dict[str, Any]:
    """Verify all Milestone G4 scientific acceptance gates across the 3 jets + storm leg."""
    runs = payload["runs"]
    verdicts: dict[str, Any] = {}

    # 1. North 78.33 deg N persistent m = 6 & two-scheme cross-check & stratospheric ducting
    n_hyb = runs["north_hexagon_78N__hybrid-kep-weno"]["diag"]
    n_ten = runs["north_hexagon_78N__teno6-hllc-apc"]["diag"]
    if n_hyb["m_dom"] != 6 or n_ten["m_dom"] != 6:
        raise G4Error(
            f"North 78.33N failed persistent m=6 gate: hybrid m_dom={n_hyb['m_dom']} "
            f"(m6_frac={n_hyb['m6_energy_frac']:.3f}), teno6 m_dom={n_ten['m_dom']} "
            f"(m6_frac={n_ten['m6_energy_frac']:.3f})"
        )
    if n_hyb["m6_energy_frac"] < 0.20 or n_ten["m6_energy_frac"] < 0.20:
        raise G4Error(
            f"North 78.33N m=6 modal energy fraction below 0.20 (3x 15-mode equipartition): "
            f"hybrid={n_hyb['m6_energy_frac']:.3f}, teno6={n_ten['m6_energy_frac']:.3f}"
        )
    dcp_north = abs(n_hyb["cp_m6_hex_mps"] - n_ten["cp_m6_hex_mps"])
    if dcp_north > 2.0:
        raise G4Error(
            f"North 78.33N two-scheme m=6 phase speed diff {dcp_north:.3f} m/s > 2.0 m/s "
            f"({n_hyb['cp_m6_hex_mps']:+.3f} vs {n_ten['cp_m6_hex_mps']:+.3f})"
        )
    if n_hyb["strat_ratio_m6"] < 0.10 or abs(n_hyb["strat_phase_tilt_m6_deg"]) > 55.0:
        raise G4Error(
            f"North 78.33N stratospheric Charney-Drazin tracking weak: "
            f"ratio={n_hyb['strat_ratio_m6']:.3f}, tilt={n_hyb['strat_phase_tilt_m6_deg']:.1f} deg"
        )
    verdicts["north_78N"] = {
        "m_dom_pair": [n_hyb["m_dom"], n_ten["m_dom"]],
        "dcp_m6_mps": dcp_north,
        "strat_ratio_m6": n_hyb["strat_ratio_m6"],
        "strat_phase_tilt_deg": n_hyb["strat_phase_tilt_m6_deg"],
    }

    # 2. North hexagon convective-storm survival
    if "storm_survival" not in payload or not payload["storm_survival"]:
        raise G4Error("Missing `storm_survival` leg in G4 payload")
    st_d = payload["storm_survival"]["diag"]
    if st_d["m_dom"] != 6 or st_d["m6_energy_frac"] < 0.20:
        raise G4Error(
            f"North hexagon did not recover dominant m=6 after convective storm: "
            f"m_dom={st_d['m_dom']}, m6_frac={st_d['m6_energy_frac']:.3f}"
        )
    dcp_storm = abs(st_d["cp_m6_hex_mps"] - n_hyb["cp_m6_hex_mps"])
    if dcp_storm > 10.0:
        raise G4Error(f"Post-storm m=6 phase speed shifted by {dcp_storm:.3f} m/s > 10.0 m/s")
    if st_d["budget_sat"]["peak_abs_c_bc_buoy_W"] < 1.0e17:
        raise G4Error(
            "Convective storm leg failed to inject >= 1e17 W baroclinic buoyancy power: "
            f"{st_d['budget_sat']['peak_abs_c_bc_buoy_W']:.3e} W"
        )
    verdicts["storm_survival"] = {
        "post_m_dom": st_d["m_dom"],
        "post_m6_frac": st_d["m6_energy_frac"],
        "dcp_post_vs_pre_mps": dcp_storm,
        "peak_buoy_power_W": st_d["budget_sat"]["peak_abs_c_bc_buoy_W"],
    }

    # 3. South 73.85 deg S non-polygonal multi-mode variability (with SPV hurricane)
    s74_hyb = runs["south_subpolar_74S__hybrid-kep-weno"]["diag"]
    s74_ten = runs["south_subpolar_74S__teno6-hllc-apc"]["diag"]
    if s74_hyb["max_low_m_3to8_frac"] >= 0.50 or s74_ten["max_low_m_3to8_frac"] >= 0.50:
        raise G4Error(
            f"South 73.85S unexpectedly locked into a single low-m polygon: "
            f"hybrid max_low_m={s74_hyb['max_low_m_3to8_frac']:.3f}, "
            f"teno6 max_low_m={s74_ten['max_low_m_3to8_frac']:.3f}"
        )
    if s74_hyb["n_eff_modes"] < 1.8 or s74_ten["n_eff_modes"] < 1.8:
        raise G4Error(
            f"South 73.85S effective mode count too low for multi-mode variability: "
            f"N_eff=({s74_hyb['n_eff_modes']:.2f}, {s74_ten['n_eff_modes']:.2f})"
        )
    verdicts["south_74S"] = {
        "max_low_m_3to8_pair": [s74_hyb["max_low_m_3to8_frac"], s74_ten["max_low_m_3to8_frac"]],
        "n_eff_modes_pair": [s74_hyb["n_eff_modes"], s74_ten["n_eff_modes"]],
    }

    # 4. South 60.50 deg S higher-m decagonal meandering & two-scheme phase-speed cross-check
    s60_hyb = runs["south_decagon_60S__hybrid-kep-weno"]["diag"]
    s60_ten = runs["south_decagon_60S__teno6-hllc-apc"]["diag"]
    for tag, d in (("hybrid", s60_hyb), ("teno6", s60_ten)):
        if not (8 <= d["m_dom"] <= 14):
            raise G4Error(f"South 60.5S {tag} m_dom={d['m_dom']} outside higher-m band [8, 14]")
    if abs(s60_hyb["m_dom"] - s60_ten["m_dom"]) > 2:
        raise G4Error(
            f"South 60.5S two-scheme m_dom mismatch too wide: "
            f"{s60_hyb['m_dom']} vs {s60_ten['m_dom']}"
        )
    m_ref_60 = str(s60_hyb["m_dom"])
    dcp_s60 = abs(s60_hyb["cp_hex_by_m"][m_ref_60] - s60_ten["cp_hex_by_m"][m_ref_60])
    if dcp_s60 > 2.0:
        raise G4Error(
            f"South 60.5S two-scheme m={m_ref_60} phase speed diff {dcp_s60:.3f} m/s > 2.0 m/s"
        )
    verdicts["south_60S"] = {
        "m_dom_pair": [s60_hyb["m_dom"], s60_ten["m_dom"]],
        "dcp_ref_mode_mps": dcp_s60,
    }
    return verdicts


def export_paper_tables(payload: dict[str, Any], tables_dir: Path) -> None:
    """Write reproducible G4 M1 CSV tables into `~/papers/2027-saturn-hexagon/tables/`."""
    tables_dir.mkdir(parents=True, exist_ok=True)
    runs = payload["runs"]

    # 1. Summary CSV
    sum_path = tables_dir / "flume_m1_g4_summary.csv"
    with sum_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "jet",
                "scheme",
                "rotations",
                "n_steps",
                "mean_dt_s",
                "cfl_acz",
                "m_dom",
                "dom_energy_frac",
                "m6_energy_frac",
                "max_low_m_3to8_frac",
                "n_eff_modes",
                "amp_dom_utheta_mps",
                "cp_dom_hex_mps",
                "cp_dom_int_mps",
                "strat_ratio_m6",
                "strat_phase_tilt_m6_deg",
                "kz_J",
                "ke_J",
                "c_bt_W",
                "c_bc_W",
                "fp_strat_W",
            ]
        )
        for key in sorted(runs):
            r = runs[key]
            d = r["diag"]
            b = d["budget_sat"]
            si = r["steps_info"]
            w.writerow(
                [
                    r["preset"],
                    r["scheme"],
                    f"{r['rotations']:.2f}",
                    si["n_steps"],
                    f"{si['mean_dt_s']:.3f}",
                    f"{si['cfl_acz']:.3f}",
                    d["m_dom"],
                    f"{d['dom_energy_frac']:.5f}",
                    f"{d['m6_energy_frac']:.5f}",
                    f"{d['max_low_m_3to8_frac']:.5f}",
                    f"{d['n_eff_modes']:.4f}",
                    f"{d['amp_dom_utheta_mps']:.4f}",
                    f"{d['cp_dom_hex_mps']:.4f}",
                    f"{d['cp_dom_int_mps']:.4f}",
                    f"{d['strat_ratio_m6']:.5f}",
                    f"{d['strat_phase_tilt_m6_deg']:.3f}",
                    f"{b['kz_J']:.6e}",
                    f"{b['ke_J']:.6e}",
                    f"{b['c_bt_W']:.6e}",
                    f"{b['c_bc_W']:.6e}",
                    f"{b['fp_strat_W']:.6e}",
                ]
            )
        if payload.get("storm_survival"):
            st = payload["storm_survival"]
            d = st["diag"]
            b = d["budget_sat"]
            si = st["steps_info"]
            w.writerow(
                [
                    "north_hexagon_78N_storm",
                    "hybrid-kep-weno",
                    f"{st['rotations_storm']:.2f}",
                    si["n_steps"],
                    f"{si['mean_dt_s']:.3f}",
                    f"{si['cfl_acz']:.3f}",
                    d["m_dom"],
                    f"{d['dom_energy_frac']:.5f}",
                    f"{d['m6_energy_frac']:.5f}",
                    f"{d['max_low_m_3to8_frac']:.5f}",
                    f"{d['n_eff_modes']:.4f}",
                    f"{d['amp_dom_utheta_mps']:.4f}",
                    f"{d['cp_m6_hex_mps']:.4f}",
                    f"{d['cp_m6_int_mps']:.4f}",
                    f"{d['strat_ratio_m6']:.5f}",
                    f"{d['strat_phase_tilt_m6_deg']:.3f}",
                    f"{b['kz_J']:.6e}",
                    f"{b['ke_J']:.6e}",
                    f"{b['c_bt_W']:.6e}",
                    f"{b['c_bc_W']:.6e}",
                    f"{b['fp_strat_W']:.6e}",
                ]
            )

    # 2. Saturated azimuthal wavenumber spectra CSV
    spec_path = tables_dir / "flume_m1_g4_spectra.csv"
    with spec_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            ["jet", "scheme", "m", "rms_vel_mps", "rms_utheta_mps", "cp_hex_mps", "cp_int_mps"]
        )
        for key in sorted(runs):
            r = runs[key]
            d = r["diag"]
            for m in range(1, 17):
                ms = str(m)
                cp_h = d["cp_hex_by_m"].get(ms, 0.0)
                cp_i = d["cp_int_by_m"].get(ms, 0.0)
                w.writerow(
                    [
                        r["preset"],
                        r["scheme"],
                        m,
                        f"{d['sat_rms_vel_mps'][ms]:.5f}",
                        f"{d['sat_rms_utheta_mps'][ms]:.5f}",
                        f"{cp_h:.4f}",
                        f"{cp_i:.4f}",
                    ]
                )

    # 3. Phase-drift & modal evolution history CSV
    hist_path = tables_dir / "flume_m1_g4_phase_drift.csv"
    with hist_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            ["case", "rotation", "time_s", "m_dom", "amp_m6_mps", "amp_m10_mps", "amp_mdom_mps"]
        )
        for key in sorted(runs):
            h = runs[key]["diag"]["history"]
            for i, rot in enumerate(h["rotations"]):
                w.writerow(
                    [
                        key,
                        f"{rot:.5f}",
                        f"{h['time_s'][i]:.2f}",
                        h["m_dom_traj"][i],
                        f"{h['amp_m6_mps'][i]:.4f}",
                        f"{h['amp_m10_mps'][i]:.4f}",
                        f"{h['amp_mdom_mps'][i]:.4f}",
                    ]
                )
        if payload.get("storm_survival"):
            h = payload["storm_survival"]["diag"]["history"]
            for i, rot in enumerate(h["rotations"]):
                w.writerow(
                    [
                        "north_hexagon_78N__storm_survival",
                        f"{rot:.5f}",
                        f"{h['time_s'][i]:.2f}",
                        h["m_dom_traj"][i],
                        f"{h['amp_m6_mps'][i]:.4f}",
                        f"{h['amp_m10_mps'][i]:.4f}",
                        f"{h['amp_mdom_mps'][i]:.4f}",
                    ]
                )

    # 4. Stratospheric vertical Charney-Drazin profiles CSV
    strat_path = tables_dir / "flume_m1_g4_stratosphere.csv"
    with strat_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "jet",
                "scheme",
                "ik",
                "z_km",
                "p_mbar",
                "u_zonal_mps",
                "amp_utheta_m6_mps",
                "amp_utheta_mdom_mps",
                "amp_utheta_m12_mps",
                "amp_pv_m6",
                "phase_shift_m6_deg",
            ]
        )
        for key in sorted(runs):
            r = runs[key]
            for vp in r["diag"]["vertical_profile"]:
                w.writerow(
                    [
                        r["preset"],
                        r["scheme"],
                        int(vp["ik"]),
                        f"{vp['z_km']:.3f}",
                        f"{vp['p_mbar']:.4f}",
                        f"{vp['u_zonal_mps']:.4f}",
                        f"{vp['amp_utheta_m6_mps']:.5f}",
                        f"{vp['amp_utheta_mdom_mps']:.5f}",
                        f"{vp['amp_utheta_m12_mps']:.5f}",
                        f"{vp['amp_pv_m6']:.6e}",
                        f"{vp['phase_shift_m6_deg']:.3f}",
                    ]
                )


def main() -> None:
    """CLI entry point for Milestone G4 3-D Saturn verification ensemble."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=None)
    parser.add_argument("--work-dir", type=Path, default=Path("work_g4"))
    parser.add_argument("--json-out", type=Path, required=True)
    parser.add_argument("--merge-jsons", type=Path, nargs="*", default=None)
    parser.add_argument("--reanalyze-dirs", type=Path, nargs="*", default=None)
    parser.add_argument("--postprocess-storm-dir", type=Path, default=None)
    parser.add_argument("--export-tables", type=Path, default=None)
    parser.add_argument("--assert-gates", action="store_true")
    parser.add_argument(
        "--jets",
        default="north_hexagon_78N,south_subpolar_74S,south_decagon_60S",
    )
    parser.add_argument("--schemes", default="hybrid-kep-weno,teno6-hllc-apc")
    parser.add_argument("--rotations", type=float, default=65.0)
    parser.add_argument("--storm", action="store_true")
    parser.add_argument("--storm-rotations", type=float, default=15.0)
    parser.add_argument("--nk", type=int, default=NK_DEFAULT)
    parser.add_argument("--cfl", type=float, default=0.35)
    parser.add_argument("--h-shear", type=float, default=H_SHEAR_DEFAULT)
    parser.add_argument("--acoustic-damping", type=float, default=0.18)
    parser.add_argument("--sponge-rate", type=float, default=0.002)
    parser.add_argument("--thermal-relax-rate", type=float, default=1.5e-6)
    parser.add_argument("--basal-drag-rate", type=float, default=3.0e-7)
    parser.add_argument("--basal-drag-target", default="hex")
    parser.add_argument("--fwhm-override", type=float, default=0.0)
    parser.add_argument("--pert-m", type=int, default=-1)
    parser.add_argument("--pert-m-max", type=int, default=-1)
    parser.add_argument("--pert-amp", type=float, default=-1.0)
    parser.add_argument("--diag-freq", type=int, default=150)
    parser.add_argument("--np", type=int, default=4)
    parser.add_argument("--mpi-launcher", default="mpirun")
    args = parser.parse_args()

    payload: dict[str, Any] = {"runs": {}, "storm_survival": None, "verdicts": None}

    if args.merge_jsons:
        for jpath in args.merge_jsons:
            part = json.loads(jpath.read_text(encoding="utf-8"))
            payload["runs"].update(part.get("runs", {}))
            if part.get("storm_survival"):
                payload["storm_survival"] = part["storm_survival"]
        if args.reanalyze_dirs:
            for rdir in args.reanalyze_dirs:
                for cdir in sorted(rdir.iterdir()):
                    if not cdir.is_dir() or "__" not in cdir.name:
                        continue
                    if cdir.name in payload["runs"]:
                        preset_n = payload["runs"][cdir.name]["preset"]
                        payload["runs"][cdir.name]["diag"] = analyze_polar_csvs(
                            cdir, "satg4", JET_M1_SPECS[preset_n]
                        )
        if args.postprocess_storm_dir is not None:
            sdir = args.postprocess_storm_dir.resolve()
            spec_n = JET_M1_SPECS["north_hexagon_78N"]
            _, r_jet_m, _ = snyder_jet_geometry(spec_n.phi_jet_deg)
            log_p = sdir / "input_storm.log"
            step_m = (
                parse_step_metrics(log_p.read_text(encoding="utf-8", errors="ignore"), nk=args.nk)
                if log_p.is_file()
                else {"n_steps": 0, "mean_dt_s": 0.0, "cfl_acz": 0.0, "forest_steps_s": 0.0}
            )
            payload["storm_survival"] = {
                "storm_config": {
                    "amp_k": 25.0,
                    "t_start_s": args.rotations * PERIOD_HEX,
                    "duration_s": 0.50 * PERIOD_HEX,
                    "x_m": r_jet_m,
                    "y_m": 0.0,
                    "z_m": 65_000.0,
                    "r_xy_m": 1_650_000.0,
                    "r_z_m": 55_000.0,
                },
                "rotations_storm": args.storm_rotations,
                "wall_s": step_m["forest_steps_s"],
                "steps_info": step_m,
                "diag": analyze_polar_csvs(sdir, "satg4_storm", spec_n, sat_frac_start=0.60),
                "slice": extract_checkpoint_slice(
                    sdir, "satg4_storm", fine_half_m=spec_n.fine_half_m
                ),
            }
    else:
        if args.exe is None:
            raise G4Error("--exe is required unless --merge-jsons is used")
        work_root = args.work_dir.resolve()
        work_root.mkdir(parents=True, exist_ok=True)
        jet_names = [j.strip() for j in args.jets.split(",") if j.strip()]
        scheme_names = [s.strip() for s in args.schemes.split(",") if s.strip()]
        for jname in jet_names:
            if jname not in JET_M1_SPECS:
                raise G4Error(f"Unknown jet preset: {jname}")
            spec = JET_M1_SPECS[jname]
            pm = spec.default_pert_m if args.pert_m < 0 else args.pert_m
            pm_max = spec.default_pert_m_max if args.pert_m_max < 0 else args.pert_m_max
            p_amp = spec.default_pert_amp if args.pert_amp < 0.0 else args.pert_amp
            for st in scheme_names:
                res = run_single_case(
                    exe=args.exe,
                    work_root=work_root,
                    spec=spec,
                    scheme_tag=st,
                    rotations=args.rotations,
                    nk=args.nk,
                    cfl=args.cfl,
                    h_shear_m=args.h_shear,
                    acoustic_damping=args.acoustic_damping,
                    sponge_rate=args.sponge_rate,
                    thermal_relax_rate=args.thermal_relax_rate,
                    basal_drag_rate=args.basal_drag_rate,
                    basal_drag_target=args.basal_drag_target,
                    pert_m=pm,
                    pert_m_max=pm_max,
                    pert_amp=p_amp,
                    diag_freq=args.diag_freq,
                    np_ranks=args.np,
                    mpi_launcher=args.mpi_launcher,
                    fwhm_override_m=args.fwhm_override,
                )
                payload["runs"][f"{jname}__{st}"] = res
                args.json_out.parent.mkdir(parents=True, exist_ok=True)
                args.json_out.write_text(json.dumps(payload, indent=2), encoding="utf-8")

        if args.storm:
            payload["storm_survival"] = run_storm_leg(
                exe=args.exe,
                work_root=work_root,
                base_rotations=args.rotations,
                storm_rotations=args.storm_rotations,
                nk=args.nk,
                cfl=args.cfl,
                h_shear_m=args.h_shear,
                acoustic_damping=args.acoustic_damping,
                sponge_rate=args.sponge_rate,
                thermal_relax_rate=args.thermal_relax_rate,
                basal_drag_rate=args.basal_drag_rate,
                basal_drag_target=args.basal_drag_target,
                diag_freq=args.diag_freq,
                np_ranks=args.np,
                mpi_launcher=args.mpi_launcher,
                fwhm_override_m=args.fwhm_override,
            )

    if args.assert_gates:
        payload["verdicts"] = assert_g4_gates(payload)
        print("G4 ALL SCIENTIFIC GATES PASSED:", json.dumps(payload["verdicts"]))

    if args.export_tables is not None:
        export_paper_tables(payload, args.export_tables)
        print(f"Exported reproducible G4 CSV tables to {args.export_tables}")

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Wrote {args.json_out}")


if __name__ == "__main__":
    main()
