#!/usr/bin/env python3
"""Phase-2 Milestone Gate G2 harness for FLUME issue #186 (`saturn-m0-rsw` verification).

Executes the two Milestone-G2 physics sub-gates and optional Couette 24^3 timing gate:
  1. Sub-gate G2-L (`linear`): single-mode oblate 1.5-layer RSW barotropic instability growth rates
     at `c_gw = 1024.0 m/s` (`H_0 = 10 km`, `[eos] sound_speed = 1024 / sqrt(2) m/s`,
     `deep_rotation_period = 38018.0 s`) measured over >= 3 e-foldings for:
       - `north_hexagon_78N` (`78.33 deg N`, `m = 6`)
       - `south_decagon_60S` (`60.50 deg S`, `m = 10`)
     on both `scheme_space = rsw-ec6` and low-dissipation `scheme_space = weno-riemann`
     (`teno-6 + hllc`, `reconstruction_variables = characteristic`, `weights = si`,
     `flux_correction = 6th`, `flux_correction_sensor = weno`), asserting
     `|gamma_m - gamma_m^T2| / gamma_m^T2 <= 2%` against the spectral Chebyshev
     linear-stability solver `saturn_hexagon.linear_stability`.
  2. Sub-gate G2-NL (`nonlinear`): 100-Saturn-rotation (`3,836,301.0 s`, `44.40 Earth days`)
     broad-spectrum (`pert_m = 2`, `pert_m_max = 20`) nonlinear spin-ups across all three Saturn
     high-latitude jets (`north_hexagon_78N`, `south_decagon_60S`, `south_subpolar_74S`) on both
     `rsw-ec6` and `TENO6 + HLLC`, asserting two-scheme agreement on saturated dominant azimuthal
     wavenumber `m_sat` (or lack of coherent low-`m` polygon at `73.85 deg S`) and System-III mean
     phase drift speed `|Delta c_p| <= 1.5 m/s`.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

A_SAT = 60_268_000.0
B_SAT = 54_364_000.0
PERIOD_HEX = 38_363.01
PERIOD_INT = 38_018.0
OMEGA_HEX = 2.0 * math.pi / PERIOD_HEX
OMEGA_INT = 2.0 * math.pi / PERIOD_INT
DAY_S = 86_400.0

H0_LIN = 10_000.0
CGW_LIN = 1024.0
CS_EOS_1024 = CGW_LIN / math.sqrt(2.0)

# T2 spectral Chebyshev linear-stability reference values from `saturn_hexagon.linear_stability`
# (`N = 128`, `c_gw = 1024.0 m/s`, `deep_rotation_period = 38018.0 s`, `ell_ref_m = ell_jet`).
# Verified dynamically whenever `saturn_hexagon` is available on `sys.path` or `--saturn-src`.
T2_LINEAR_ORACLE: dict[str, dict[str, Any]] = {
    "north_hexagon_78N": {
        "m_target": 6,
        "gamma_per_day": 0.78188475,
        "gamma_per_s": 9.04959201e-06,
        "cp_east_sys3_mps": 30.7310,
        "spectrum_gamma_per_day": {
            "2": 0.00000,
            "3": 0.03842,
            "4": 0.29666,
            "5": 0.55825,
            "6": 0.78188,
            "7": 0.93179,
            "8": 1.00802,
            "9": 1.03651,
            "10": 1.03966,
            "11": 1.02180,
            "12": 0.97865,
            "13": 0.90567,
            "14": 0.79954,
            "15": 0.65702,
            "16": 0.47300,
            "17": 0.23309,
            "18": 0.00000,
        },
    },
    "south_decagon_60S": {
        "m_target": 10,
        "gamma_per_day": 0.56303554,
        "gamma_per_s": 6.51661505e-06,
        "cp_east_sys3_mps": 33.1030,
        "spectrum_gamma_per_day": {
            "5": 0.00000,
            "6": 0.06818,
            "7": 0.20737,
            "8": 0.34118,
            "9": 0.46061,
            "10": 0.56304,
            "11": 0.64778,
            "12": 0.71494,
            "13": 0.76473,
            "14": 0.79725,
            "15": 0.81239,
            "16": 0.81001,
            "17": 0.78998,
            "18": 0.75215,
            "19": 0.69635,
            "20": 0.62238,
        },
    },
    "south_subpolar_74S": {
        "m_target": 11,
        "gamma_per_day": 0.71356164,
        "gamma_per_s": 8.25881528e-06,
        "cp_east_sys3_mps": 34.1565,
        "spectrum_gamma_per_day": {
            "4": 0.00000,
            "5": 0.09540,
            "6": 0.26431,
            "7": 0.42264,
            "8": 0.55359,
            "9": 0.64673,
            "10": 0.69913,
            "11": 0.71344,
            "12": 0.69395,
            "13": 0.64431,
            "14": 0.56663,
            "15": 0.46113,
            "16": 0.32513,
            "17": 0.14693,
            "18": 0.00000,
        },
    },
}


@dataclass(frozen=True)
class JetCaseSpec:
    """Geometric and physical configuration for one Saturn high-latitude jet preset."""

    preset: str
    hemisphere: str
    hemisphere_sign: float
    phi_jet_deg: float
    u0_mps: float
    fwhm_m: float
    min_lat_deg: float
    half_box_m: float
    sponge_r_in_m: float
    sponge_r_out_m: float
    hypervisc_lin: float
    hypervisc_nl: float
    ni_lin: int
    rotations_lin: float
    fit_rot_lo: float
    fit_rot_hi: float
    cgw_nl_mps: float
    min_lat_lin_deg: float | None = None
    half_box_lin_m: float | None = None
    sponge_r_in_lin_m: float | None = None
    sponge_r_out_lin_m: float | None = None


JET_SPECS: dict[str, JetCaseSpec] = {
    "north_hexagon_78N": JetCaseSpec(
        preset="north_hexagon_78N",
        hemisphere="north",
        hemisphere_sign=1.0,
        phi_jet_deg=78.33,
        u0_mps=104.0,
        fwhm_m=2_275_000.0,
        min_lat_deg=52.0,
        half_box_m=2.5e7,
        sponge_r_in_m=2.05e7,
        sponge_r_out_m=2.38e7,
        hypervisc_lin=3.0e14,
        hypervisc_nl=3.0e15,
        ni_lin=80,
        rotations_lin=15.5,
        fit_rot_lo=5.0,
        fit_rot_hi=14.5,
        cgw_nl_mps=560.0,
    ),
    "south_decagon_60S": JetCaseSpec(
        preset="south_decagon_60S",
        hemisphere="south",
        hemisphere_sign=-1.0,
        phi_jet_deg=60.50,
        u0_mps=116.0,
        fwhm_m=3_100_000.0,
        min_lat_deg=22.0,
        half_box_m=4.55e7,
        sponge_r_in_m=4.02e7,
        sponge_r_out_m=4.38e7,
        hypervisc_lin=1.0e15,
        hypervisc_nl=3.0e16,
        ni_lin=96,
        rotations_lin=20.5,
        fit_rot_lo=5.5,
        fit_rot_hi=19.5,
        cgw_nl_mps=720.0,
        min_lat_lin_deg=20.0,
        half_box_lin_m=5.0e7,
        sponge_r_in_lin_m=4.48e7,
        sponge_r_out_lin_m=4.88e7,
    ),
    "south_subpolar_74S": JetCaseSpec(
        preset="south_subpolar_74S",
        hemisphere="south",
        hemisphere_sign=-1.0,
        phi_jet_deg=73.85,
        u0_mps=88.0,
        fwhm_m=2_700_000.0,
        min_lat_deg=46.0,
        half_box_m=3.0e7,
        sponge_r_in_m=2.55e7,
        sponge_r_out_m=2.86e7,
        hypervisc_lin=5.0e14,
        hypervisc_nl=6.0e15,
        ni_lin=80,
        rotations_lin=16.0,
        fit_rot_lo=5.0,
        fit_rot_hi=15.0,
        cgw_nl_mps=620.0,
    ),
}


def snyder_jet_geometry(phi_abs_deg: float) -> tuple[float, float, float]:
    """Return `(s_jet, r_jet, m_map_jet)` on oblate Saturn at planetographic `|phi_abs_deg|`."""
    phi = math.radians(abs(phi_abs_deg))
    c = math.cos(phi)
    s = math.sin(phi)
    s_jet = (A_SAT**2) * c / math.sqrt((A_SAT * c) ** 2 + (B_SAT * s) ** 2)
    e = math.sqrt(1.0 - (B_SAT / A_SAT) ** 2)
    pref = (2.0 * A_SAT / math.sqrt(1.0 - e * e)) * ((1.0 - e) / (1.0 + e)) ** (0.5 * e)
    r_jet = (
        pref * math.tan(0.25 * math.pi - 0.5 * phi) * ((1.0 + e * s) / (1.0 - e * s)) ** (0.5 * e)
    )
    m_map = r_jet / s_jet
    return s_jet, r_jet, m_map


def verify_t2_oracle_if_available(saturn_src: Path | None) -> bool:
    """Cross-check embedded T2 constants against `saturn_hexagon.linear_stability` when present."""
    if saturn_src is not None and saturn_src.exists():
        sys.path.insert(0, str(saturn_src))
    try:
        from saturn_hexagon.linear_stability import (  # type: ignore[import-not-found]
            build_balanced_jet_state,
            chebyshev_lobatto_grid,
            solve_rsw_normal_modes,
        )
        from saturn_hexagon.planet import (  # type: ignore[import-not-found]
            PolarMeridianTable,
            SaturnEllipsoid,
        )
        from saturn_hexagon.profiles import (  # type: ignore[import-not-found]
            NORTH_HEXAGON_78N,
            SOUTH_DECAGON_60S,
            SOUTH_SUBPOLAR_74S,
            make_jet_and_deep_profiles,
        )
    except ImportError:
        return False

    planet = SaturnEllipsoid()
    meridian = PolarMeridianTable.build(planet)
    for name, prof in (
        ("north_hexagon_78N", NORTH_HEXAGON_78N),
        ("south_decagon_60S", SOUTH_DECAGON_60S),
        ("south_subpolar_74S", SOUTH_SUBPOLAR_74S),
    ):
        ref = T2_LINEAR_ORACLE[name]
        ell, diff1 = chebyshev_lobatto_grid(prof.ell_domain_min_m, prof.ell_domain_max_m, 129)
        u_zonal_fn, u_deep_fn, ell_jet, s_jet = make_jet_and_deep_profiles(
            prof,
            meridian,
            planet.omega_hex,
            deep_frame="int",
        )
        st = build_balanced_jet_state(
            ell,
            diff1,
            meridian,
            u_zonal_fn,
            u_deep_fn,
            planet.omega_hex,
            c_gravity_mps=CGW_LIN,
            h_ref_m=H0_LIN,
            ell_ref_m=ell_jet,
        )
        lead, _ = solve_rsw_normal_modes(st, diff1, int(ref["m_target"]), s_jet, planet=planet)
        live_gamma_day = float(lead.growth_rate * DAY_S)
        rel_err = abs(live_gamma_day - float(ref["gamma_per_day"])) / float(ref["gamma_per_day"])
        if rel_err > 1.0e-4:
            raise AssertionError(
                f"Embedded T2 constant mismatch for {name}: "
                f"live={live_gamma_day:.8f} vs embedded={ref['gamma_per_day']:.8f}"
            )
    return True


def make_m0_ini(
    basename: str,
    spec: JetCaseSpec,
    scheme_tag: str,
    ni: int,
    time_max: float,
    it_save: int,
    pert_m: int,
    pert_m_max: int,
    pert_amp: float,
    hyperviscosity: float,
    c_gw: float = CGW_LIN,
    h0: float = H0_LIN,
    cfl: float = 0.45,
    use_lin_domain: bool = False,
) -> str:
    """Build a FLUME M0 INI for `scheme_tag` in `{'rsw-ec6', 'teno6-hllc', 'teno6-apc'}`."""
    cs_eos = c_gw / math.sqrt(2.0)
    min_lat = (
        spec.min_lat_lin_deg
        if (use_lin_domain and spec.min_lat_lin_deg is not None)
        else spec.min_lat_deg
    )
    half_box = (
        spec.half_box_lin_m
        if (use_lin_domain and spec.half_box_lin_m is not None)
        else spec.half_box_m
    )
    sp_in = (
        spec.sponge_r_in_lin_m
        if (use_lin_domain and spec.sponge_r_in_lin_m is not None)
        else spec.sponge_r_in_m
    )
    sp_out = (
        spec.sponge_r_out_lin_m
        if (use_lin_domain and spec.sponge_r_out_lin_m is not None)
        else spec.sponge_r_out_m
    )
    if scheme_tag == "rsw-ec6":
        weno_block = """[weno]
scheme  = weno-u-5
weights = si"""
        numerics_block = """[numerics]
scheme_space = rsw-ec6
reflux       = .true."""
    elif scheme_tag == "teno6-hllc":
        weno_block = """[weno]
scheme  = teno-6
weights = si"""
        numerics_block = """[numerics]
scheme_space             = weno-riemann
reconstruction_variables = characteristic
riemann_solver           = hllc
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true."""
    elif scheme_tag == "teno6-apc":
        weno_block = """[weno]
scheme = teno-6"""
        numerics_block = """[numerics]
scheme_space             = weno-riemann
reconstruction_variables = primitive
riemann_solver           = hllc-apc
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true."""
    else:
        raise ValueError(f"Unknown scheme_tag: {scheme_tag}")

    return f"""[IO]
output_basename       = {basename}
it_save               = {it_save}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 200
save_auxiliary_fields = .false.

[grid]
ni     = {ni}
nj     = {ni}
nk     = 1
ngc    = 3
emin_x = {-half_box:.8e}
emin_y = {-half_box:.8e}
emin_z =  0.0
emax_x =  {half_box:.8e}
emax_y =  {half_box:.8e}
emax_z =  1.0
null_z = .true.

[amr]
max_level     = 2
ratio         = 4
iu_ref_levels = 2

[runge_kutta]
scheme = runge-kutta-ssp-33

{weno_block}

[physics]
physical_model  = euler
passive_scalars = 1
hyperviscosity  = {hyperviscosity:.8e}

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = {cs_eos:.12f}
reference_density = {h0:.8e}

[planetary]
metric               = conformal
hemisphere           = {spec.hemisphere}
coriolis_integrator  = explicit
a                    = {A_SAT:.8e}
b                    = {B_SAT:.8e}
rotation_period      = {PERIOD_HEX:.8f}
deep_rotation_period = {PERIOD_INT:.8f}
min_latitude_deg     = {min_lat:.4f}
sponge_radius        = {sp_in:.8e}
sponge_outer_radius  = {sp_out:.8e}
sponge_rate          = 2.0e-4

{numerics_block}

[bc_x_min]
type = wall-inviscid
[bc_x_max]
type = wall-inviscid
[bc_y_min]
type = wall-inviscid
[bc_y_max]
type = wall-inviscid
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = polar-jet
amr_iterations = 0
jet_preset     = {spec.preset}
jet_h0         = {h0:.8e}
pert_m         = {pert_m}
pert_m_max     = {pert_m_max}
pert_amp       = {pert_amp:.8f}
init_pv_tracer = .true.

[time]
it_max   = -1
time_max = {time_max:.8e}
CFL      = {cfl:.4f}

[diagnostics]
conservation_history_save = 200
"""


def run_flume(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    extra_env: dict[str, str] | None = None,
) -> tuple[str, float]:
    """Write `input.ini` inside `work`, execute FLUME, and return `(stdout_stderr, wall_s)`."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")

    env = os.environ.copy()
    if extra_env:
        env.update(extra_env)

    if mpi_launcher == "srun":
        cmd = [
            "srun",
            "--mpi=pmix",
            "-n",
            str(np_ranks),
            str(exe.resolve()),
            "input.ini",
        ]
    else:
        cmd = [mpi_launcher, "-np", str(np_ranks), str(exe.resolve()), "input.ini"]

    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True, check=False)
    wall_s = time.perf_counter() - t0
    log_text = proc.stdout + "\n" + proc.stderr
    (work / "run.log").write_text(log_text, encoding="utf-8")
    if proc.returncode != 0:
        tail = "\n".join(log_text.splitlines()[-40:])
        raise RuntimeError(f"FLUME failed in {work} (rc={proc.returncode}):\n{tail}")
    return log_text, wall_s


def checkpoint_steps(work: Path, basename: str) -> list[int]:
    """Return sorted checkpoint step indices in `work`."""
    files = list(work.glob(f"{basename}-*-proc*.h5"))
    return sorted({int(f.name.split("-")[-2]) for f in files})


def step_time_map(work: Path, basename: str) -> dict[int, float]:
    """Map checkpoint iteration numbers to simulation time [s]."""
    times: dict[int, float] = {0: 0.0}
    for suffix in ("conservation_history.dat", "residuals.dat"):
        p = work / f"{basename}-{suffix}"
        if p.exists():
            for line in p.read_text(encoding="utf-8").splitlines()[1:]:
                parts = line.split()
                if len(parts) >= 2:
                    times[int(parts[0])] = float(parts[1])
    time_re = re.compile(r'<Time\s+Value="([^"]+)"')
    for xdmf in sorted(work.glob(f"{basename}-*.xdmf")):
        st = int(xdmf.stem.split("-")[-1])
        if st not in times:
            m = time_re.search(xdmf.read_text(encoding="utf-8"))
            if m is not None:
                times[st] = float(m.group(1))
    return times


def read_conservation_history(work: Path, basename: str) -> dict[str, np.ndarray]:
    """Parse `<basename>-conservation_history.dat` into column arrays."""
    path = work / f"{basename}-conservation_history.dat"
    lines = path.read_text(encoding="utf-8").splitlines()
    names = [tok.strip('"') for tok in lines[0].split("=", 1)[1].split()]
    rows = [[float(v) for v in line.split()] for line in lines[1:] if line.strip()]
    arr = np.asarray(rows, dtype=float)
    return {name: arr[:, idx] for idx, name in enumerate(names)}


def read_blocks(
    work: Path,
    basename: str,
    step: int,
    fields: tuple[str, ...],
    ngc: int = 3,
) -> dict[tuple[float, ...], dict[str, Any]]:
    """Read interior 2-D block arrays and cell coordinates for one checkpoint."""
    out: dict[tuple[float, ...], dict[str, Any]] = {}
    pattern = f"{basename}-{step:09d}-proc*.h5"
    for path in sorted(work.glob(pattern)):
        with h5py.File(path, "r") as h5:
            blks = sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")})
            for blk in blks:
                origin = h5[f"{blk}-origin"][()][::-1].astype(float)
                dxyz = h5[f"{blk}-dxdydz"][()][::-1].astype(float)
                key = tuple(np.round(origin, 8))
                entry: dict[str, Any] = {"origin": origin, "dxyz": dxyz}
                for name in fields:
                    ds_name = f"{blk}-{name}"
                    if ds_name not in h5:
                        continue
                    raw = h5[ds_name][()].transpose(2, 1, 0)
                    kz = ngc if raw.shape[2] > 2 * ngc else 0
                    entry[name] = raw[ngc : raw.shape[0] - ngc, ngc : raw.shape[1] - ngc, kz]
                shape_int = entry[fields[0]].shape
                ix = origin[0] + (np.arange(shape_int[0]) + ngc + 0.5) * dxyz[0]
                iy = origin[1] + (np.arange(shape_int[1]) + ngc + 0.5) * dxyz[1]
                entry["x"], entry["y"] = np.meshgrid(ix, iy, indexing="ij")
                out[key] = entry
    if not out:
        raise RuntimeError(f"No HDF5 blocks found for {pattern} in {work}")
    return out


def stitch_snapshot_2d(
    blks: dict[tuple[float, ...], dict[str, Any]], max_n: int = 160
) -> dict[str, Any]:
    """Assemble and downsample a uniform 2-D `(H, u, v, PV)` field for plotting."""
    all_x = sorted({round(float(v), 3) for b in blks.values() for v in b["x"][:, 0]})
    all_y = sorted({round(float(v), 3) for b in blks.values() for v in b["y"][0, :]})
    nx_tot = len(all_x)
    ny_tot = len(all_y)
    dx_g = all_x[1] - all_x[0]
    dy_g = all_y[1] - all_y[0]
    x_min = all_x[0]
    y_min = all_y[0]
    pv_2d = np.zeros((nx_tot, ny_tot), dtype=float)
    h_2d = np.zeros((nx_tot, ny_tot), dtype=float)
    u_2d = np.zeros((nx_tot, ny_tot), dtype=float)
    v_2d = np.zeros((nx_tot, ny_tot), dtype=float)
    for b in blks.values():
        i0 = round((float(b["x"][0, 0]) - x_min) / dx_g)
        j0 = round((float(b["y"][0, 0]) - y_min) / dy_g)
        ni_b, nj_b = b["r"].shape
        h_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["r"]
        u_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["ru"] / b["r"]
        v_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["rv"] / b["r"]
        pv_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = (b["rs1"] / b["r"]) * 1.0e9
    stride = max(1, nx_tot // max_n)
    return {
        "x_Mm": (np.asarray(all_x[::stride]) * 1.0e-6).tolist(),
        "y_Mm": (np.asarray(all_y[::stride]) * 1.0e-6).tolist(),
        "pv_1e9": pv_2d[::stride, ::stride].tolist(),
        "h_km": (h_2d[::stride, ::stride] * 1.0e-3).tolist(),
        "u_mps": u_2d[::stride, ::stride].tolist(),
        "v_mps": v_2d[::stride, ::stride].tolist(),
    }


def analyze_linear_run(
    work: Path,
    basename: str,
    spec: JetCaseSpec,
    m_mode: int,
    wall_s: float,
) -> dict[str, Any]:
    """Fit exponential growth rate `gamma_m` and System-III phase speed over >= 3 e-foldings."""
    s_jet, r_jet, m_map_jet = snyder_jet_geometry(spec.phi_jet_deg)
    band_half = 1.0 * m_map_jet * spec.fwhm_m
    r_in = max(1.0e6, r_jet - band_half)
    r_out = r_jet + band_half

    steps = checkpoint_steps(work, basename)
    tmap = step_time_map(work, basename)
    hist = read_conservation_history(work, basename)
    drift_h = float(np.max(np.abs(hist["int_r"] - hist["int_r"][0])) / abs(hist["int_r"][0]))

    times_s: list[float] = []
    rots: list[float] = []
    amp_urm: list[float] = []
    cm_list: list[complex] = []

    ring_mask: np.ndarray | None = None
    xr: np.ndarray = np.empty(0)
    yr: np.ndarray = np.empty(0)
    rr: np.ndarray = np.empty(0)
    exp_m: np.ndarray = np.empty(0, dtype=np.complex128)

    for st in steps:
        blks = read_blocks(work, basename, st, ("r", "ru", "rv"))
        if ring_mask is None:
            xs = np.concatenate([b["x"].ravel() for b in blks.values()])
            ys = np.concatenate([b["y"].ravel() for b in blks.values()])
            rs = np.hypot(xs, ys)
            ring_mask = (rs >= r_in) & (rs <= r_out)
            xr = xs[ring_mask]
            yr = ys[ring_mask]
            rr = rs[ring_mask]
            th = np.arctan2(yr, xr)
            exp_m = np.exp(-1j * float(m_mode) * th)

        us = np.concatenate([(b["ru"] / b["r"]).ravel() for b in blks.values()])[ring_mask]
        vs = np.concatenate([(b["rv"] / b["r"]).ravel() for b in blks.values()])[ring_mask]
        ur = (us * xr + vs * yr) / rr
        cm_val = complex(2.0 * np.mean(ur * exp_m))

        t_cur = tmap[st]
        times_s.append(t_cur)
        rots.append(t_cur / PERIOD_HEX)
        amp_urm.append(abs(cm_val))
        cm_list.append(cm_val)

    t_arr = np.asarray(times_s, dtype=float)
    rot_arr = np.asarray(rots, dtype=float)
    amp_arr = np.asarray(amp_urm, dtype=float)
    theta_m_rad = -np.unwrap(np.angle(np.asarray(cm_list, dtype=np.complex128))) / float(m_mode)

    fmask = (rot_arr >= spec.fit_rot_lo) & (rot_arr <= spec.fit_rot_hi)
    if np.count_nonzero(fmask) < 5:
        raise RuntimeError(
            f"Too few checkpoints ({np.count_nonzero(fmask)}) in linear fit window "
            f"[{spec.fit_rot_lo}, {spec.fit_rot_hi}] for {basename}"
        )

    slope_gamma, intercept_gamma = np.polyfit(t_arr[fmask], np.log(amp_arr[fmask]), 1)
    omega_phase, _ = np.polyfit(t_arr[fmask], theta_m_rad[fmask], 1)
    # Eastward phase speed in System III (`Omega_hex` frame):
    # `hemisphere_sign = +1` (north, CCW = east) or `-1` (south, CW = east).
    cp_east_sys3_mps = float(spec.hemisphere_sign * s_jet * omega_phase)
    e_foldings = float(math.log(amp_arr[fmask][-1] / max(amp_arr[fmask][0], 1.0e-30)))

    ref = T2_LINEAR_ORACLE[spec.preset]
    gamma_per_day = float(slope_gamma * DAY_S)
    gamma_rel_err = abs(gamma_per_day - float(ref["gamma_per_day"])) / float(ref["gamma_per_day"])
    cp_err_mps = cp_east_sys3_mps - float(ref["cp_east_sys3_mps"])

    return {
        "preset": spec.preset,
        "m_mode": m_mode,
        "steps": steps[-1],
        "wall_s": wall_s,
        "s_jet_m": s_jet,
        "r_jet_m": r_jet,
        "gamma_per_s": float(slope_gamma),
        "gamma_per_day": gamma_per_day,
        "gamma_fit_intercept": float(intercept_gamma),
        "gamma_t2_per_day": float(ref["gamma_per_day"]),
        "gamma_rel_err": gamma_rel_err,
        "e_foldings_fit": e_foldings,
        "amp_fit_start_mps": float(amp_arr[fmask][0]),
        "amp_fit_end_mps": float(amp_arr[fmask][-1]),
        "cp_east_sys3_mps": cp_east_sys3_mps,
        "cp_t2_east_sys3_mps": float(ref["cp_east_sys3_mps"]),
        "cp_err_mps": cp_err_mps,
        "drift_h": drift_h,
        "rotations": rot_arr.tolist(),
        "time_s": t_arr.tolist(),
        "amp_urm_mps": amp_arr.tolist(),
    }


def analyze_nonlinear_run(
    work: Path,
    basename: str,
    spec: JetCaseSpec,
    rotations_total: float,
    wall_s: float,
    m_max_diag: int = 20,
) -> dict[str, Any]:
    """Analyze 100-rotation broad-spectrum modal evolution, coarsening, and phase drift."""
    s_jet, r_jet, m_map_jet = snyder_jet_geometry(spec.phi_jet_deg)
    band_half = 1.0 * m_map_jet * spec.fwhm_m
    r_in = max(1.0e6, r_jet - band_half)
    r_out = r_jet + band_half

    steps = checkpoint_steps(work, basename)
    tmap = step_time_map(work, basename)
    hist = read_conservation_history(work, basename)
    drift_h = float(np.max(np.abs(hist["int_r"] - hist["int_r"][0])) / abs(hist["int_r"][0]))
    drift_pv = float(np.max(np.abs(hist["int_rs1"] - hist["int_rs1"][0])) / abs(hist["int_rs1"][0]))

    n_steps = len(steps)
    times_s = np.zeros(n_steps, dtype=float)
    rots = np.zeros(n_steps, dtype=float)
    cm_hist = np.zeros((n_steps, m_max_diag), dtype=np.complex128)

    ring_mask: np.ndarray | None = None
    xr: np.ndarray = np.empty(0)
    yr: np.ndarray = np.empty(0)
    rr: np.ndarray = np.empty(0)
    exp_modes: np.ndarray = np.empty((0, 0), dtype=np.complex128)
    final_blks: dict[tuple[float, ...], dict[str, Any]] = {}

    for idx_s, st in enumerate(steps):
        fields = ("r", "ru", "rv", "rs1") if st == steps[-1] else ("r", "ru", "rv")
        blks = read_blocks(work, basename, st, fields)
        if st == steps[-1]:
            final_blks = blks
        if ring_mask is None:
            xs = np.concatenate([b["x"].ravel() for b in blks.values()])
            ys = np.concatenate([b["y"].ravel() for b in blks.values()])
            rs = np.hypot(xs, ys)
            ring_mask = (rs >= r_in) & (rs <= r_out)
            xr = xs[ring_mask]
            yr = ys[ring_mask]
            rr = rs[ring_mask]
            th = np.arctan2(yr, xr)
            m_vec = np.arange(1, m_max_diag + 1, dtype=float)[:, None]
            exp_modes = np.exp(-1j * m_vec * th[None, :])

        us = np.concatenate([(b["ru"] / b["r"]).ravel() for b in blks.values()])[ring_mask]
        vs = np.concatenate([(b["rv"] / b["r"]).ravel() for b in blks.values()])[ring_mask]
        ur = (us * xr + vs * yr) / rr
        cm_hist[idx_s, :] = 2.0 * (exp_modes @ ur) / float(ur.size)
        times_s[idx_s] = tmap[st]
        rots[idx_s] = times_s[idx_s] / PERIOD_HEX

    amp_hist = np.abs(cm_hist)

    # Check maximum checkpoint interval to verify alias-free phase unwrapping
    max_drot = float(np.max(np.diff(rots))) if n_steps > 1 else 0.0

    # Early linear emergence window (`[6, 15]` rotations, or `[0.15, 0.35] * rotations_total`)
    lin_lo = min(6.0, 0.15 * rotations_total)
    lin_hi = min(15.0, 0.35 * rotations_total)
    lin_mask = (rots >= lin_lo) & (rots <= lin_hi)
    if np.count_nonzero(lin_mask) < 2:
        lin_mask = slice(1, max(2, n_steps // 3))
    lin_rms = np.sqrt(np.mean(amp_hist[lin_mask, :] ** 2, axis=0))
    m_early_dom = int(np.argmax(lin_rms[1:]) + 2)

    # Late quasi-steady saturation window (`[0.75 * T_end, T_end]`, i.e. `[75, 100]` rotations)
    sat_lo = 0.75 * rotations_total
    sat_mask = rots >= sat_lo
    if np.count_nonzero(sat_mask) < 4:
        sat_mask = rots >= 0.5 * rotations_total
    sat_rms = np.sqrt(np.mean(amp_hist[sat_mask, :] ** 2, axis=0))
    m_sat = int(np.argmax(sat_rms[1:]) + 2)
    total_modal_energy = float(np.sum(sat_rms**2))
    dom_energy_fraction = float((sat_rms[m_sat - 1] ** 2) / max(total_modal_energy, 1.0e-30))
    low_m_polygon_fraction = float(
        np.sum(sat_rms[2:8] ** 2) / max(total_modal_energy, 1.0e-30)
    )  # m in {3..8}

    # Unwrapped System-III eastward phase speed for every mode m = 2..m_max_diag over sat_mask
    cp_by_mode: dict[str, float] = {}
    for m_idx in range(2, m_max_diag + 1):
        theta_m = -np.unwrap(np.angle(cm_hist[:, m_idx - 1])) / float(m_idx)
        omega_m, _ = np.polyfit(times_s[sat_mask], theta_m[sat_mask], 1)
        cp_by_mode[str(m_idx)] = float(spec.hemisphere_sign * s_jet * omega_m)

    # Instantaneous dominant mode trajectory `m_dom(t)` for m >= 2
    m_dom_traj = (np.argmax(amp_hist[:, 1:], axis=1) + 2).astype(int).tolist()

    return {
        "preset": spec.preset,
        "steps": steps[-1],
        "wall_s": wall_s,
        "n_checkpoints": n_steps,
        "max_checkpoint_drot": max_drot,
        "s_jet_m": s_jet,
        "r_jet_m": r_jet,
        "drift_h": drift_h,
        "drift_pv": drift_pv,
        "m_early_dom": m_early_dom,
        "m_sat": m_sat,
        "amp_sat_dom_mps": float(sat_rms[m_sat - 1]),
        "dom_energy_fraction": dom_energy_fraction,
        "low_m_3to8_energy_fraction": low_m_polygon_fraction,
        "cp_sat_dom_east_sys3_mps": cp_by_mode[str(m_sat)],
        "cp_by_mode_east_sys3_mps": cp_by_mode,
        "early_rms_spectrum_mps": {str(m): float(lin_rms[m - 1]) for m in range(1, m_max_diag + 1)},
        "sat_rms_spectrum_mps": {str(m): float(sat_rms[m - 1]) for m in range(1, m_max_diag + 1)},
        "rotations": rots.tolist(),
        "m_dom_traj": m_dom_traj,
        "amp_modes_mps": {str(m): amp_hist[:, m - 1].tolist() for m in range(1, m_max_diag + 1)},
        "snapshot_end": stitch_snapshot_2d(final_blks, max_n=160),
    }


def run_couette24_benchmark(
    base_exe: Path,
    new_exe: Path,
    work: Path,
    np_ranks: int,
    mpi_launcher: str,
    steps: int,
    rounds: int = 3,
) -> dict[str, Any]:
    """Run interleaved 3-round A/B Couette 24^3 uniform step-loop timing benchmark."""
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
    loop_re = re.compile(r"forest timing:.*?steps\s+([0-9.]+)\s*s")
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
            m = loop_re.search(log_txt)
            t_meas = float(m.group(1)) if m is not None else wall_s
            store.append(round(t_meas, 4))
            shutil.rmtree(w_dir, ignore_errors=True)

    med_base = float(np.median(base_times))
    med_new = float(np.median(new_times))
    rel_overhead = (med_new - med_base) / med_base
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
    """Execute FLUME #186 Milestone G2 verification suite."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--exe", type=Path, default=Path("exe/adam_flume_fnl"), help="FLUME executable"
    )
    parser.add_argument("--np", type=int, default=1, help="MPI rank count")
    parser.add_argument(
        "--launcher", choices=("mpirun", "srun"), default="mpirun", help="MPI launcher"
    )
    parser.add_argument(
        "--legs",
        choices=("all", "linear", "nonlinear", "couette"),
        default="all",
        help="which sub-gates to execute",
    )
    parser.add_argument(
        "--schemes",
        type=str,
        default="rsw-ec6,teno6-hllc",
        help="comma-separated spatial schemes for G2",
    )
    parser.add_argument(
        "--presets",
        type=str,
        default="north_hexagon_78N,south_decagon_60S,south_subpolar_74S",
        help="comma-separated jet presets for nonlinear leg",
    )
    parser.add_argument(
        "--rotations-nl",
        type=float,
        default=100.0,
        help="Saturn rotations for nonlinear spin-up (default: 100.0)",
    )
    parser.add_argument(
        "--ni-nl",
        type=int,
        default=64,
        help="cells per block per axis at level 2 for nonlinear spin-up (64 -> 256x256)",
    )
    parser.add_argument(
        "--cgw-nl",
        type=float,
        default=None,
        help="optional uniform override for shallow-water gravity-wave speed [m/s] in G2-NL",
    )
    parser.add_argument(
        "--h0-nl",
        type=float,
        default=30_000.0,
        help="reference layer thickness H_0 [m] for nonlinear coarsening runs",
    )
    parser.add_argument(
        "--pert-amp-nl",
        type=float,
        default=0.5,
        help="broad-spectrum seed amplitude [m/s] for nonlinear spin-up",
    )
    parser.add_argument(
        "--hypervisc-scale-nl",
        type=float,
        default=1.0,
        help="multiplier on preset nonlinear hyperviscosity",
    )
    parser.add_argument(
        "--saturn-src",
        type=Path,
        default=Path("/home/stefano/papers/2027-saturn-hexagon/src"),
        help="optional path to `saturn_hexagon` Python package for dynamic T2 verification",
    )
    parser.add_argument(
        "--couette-base-exe",
        type=Path,
        default=None,
        help="optional base executable for Couette 24^3 A/B overhead gate",
    )
    parser.add_argument(
        "--couette-steps",
        type=int,
        default=80,
        help="time steps for Couette 24^3 A/B overhead gate",
    )
    parser.add_argument(
        "--no-assert",
        action="store_true",
        help="report diagnostics without failing on physics thresholds (pilot mode)",
    )
    parser.add_argument(
        "--work",
        type=Path,
        default=Path("/tmp/flume-g2-saturn-m0"),
        help="scratch directory",
    )
    parser.add_argument("--json-out", type=Path, default=None, help="JSON summary output path")
    parser.add_argument(
        "--compare-json",
        type=Path,
        default=None,
        help="optional cross-backend reference JSON (e.g. FNL vs CPU)",
    )
    parser.add_argument(
        "--keep-work", action="store_true", help="retain per-run HDF5 scratch directories"
    )
    args = parser.parse_args()

    if not args.exe.exists():
        raise FileNotFoundError(f"Executable not found: {args.exe}")

    schemes = [s.strip() for s in args.schemes.split(",") if s.strip()]
    nl_presets = [p.strip() for p in args.presets.split(",") if p.strip()]
    live_t2_checked = verify_t2_oracle_if_available(args.saturn_src)

    print(
        f"== FLUME #186 Milestone G2 ({args.exe}, np={args.np}, legs={args.legs}, "
        f"schemes={schemes}, live_T2={live_t2_checked}) ==",
        flush=True,
    )

    failures: list[str] = []
    linear_results: dict[str, dict[str, Any]] = {}
    if args.legs in ("all", "linear"):
        for preset_name in ("north_hexagon_78N", "south_decagon_60S"):
            spec = JET_SPECS[preset_name]
            m_target = int(T2_LINEAR_ORACLE[preset_name]["m_target"])
            linear_results[preset_name] = {}
            for sch in schemes:
                tag = f"lin_{preset_name}_{sch.replace('-', '_')}"
                w_dir = args.work / tag
                tmax = spec.rotations_lin * PERIOD_HEX
                # Save ~every 0.25-0.35 Saturn rotations for crisp linear fit
                hbox_lin = (
                    spec.half_box_lin_m if spec.half_box_lin_m is not None else spec.half_box_m
                )
                dx_est = (2.0 * hbox_lin) / (4.0 * spec.ni_lin)
                dt_est = 0.45 * dx_est / (1.35 * (CGW_LIN + spec.u0_mps))
                it_save = max(50, round(0.30 * PERIOD_HEX / dt_est))
                ini_txt = make_m0_ini(
                    basename="g2lin",
                    spec=spec,
                    scheme_tag=sch,
                    ni=spec.ni_lin,
                    time_max=tmax,
                    it_save=it_save,
                    pert_m=m_target,
                    pert_m_max=0,
                    pert_amp=0.015,
                    hyperviscosity=spec.hypervisc_lin,
                    c_gw=CGW_LIN,
                    h0=H0_LIN,
                    use_lin_domain=True,
                )
                _, wall_s = run_flume(
                    args.exe,
                    w_dir,
                    ini_txt,
                    np_ranks=args.np,
                    mpi_launcher=args.launcher,
                )
                res = analyze_linear_run(w_dir, "g2lin", spec=spec, m_mode=m_target, wall_s=wall_s)
                linear_results[preset_name][sch] = res
                if not args.keep_work:
                    shutil.rmtree(w_dir, ignore_errors=True)
                print(
                    f"  [G2-L {preset_name} {sch:9s}] m={m_target:2d}, "
                    f"steps={res['steps']:5d} ({wall_s:5.1f}s), "
                    f"gamma={res['gamma_per_day']:.5f}/day vs "
                    f"T2={res['gamma_t2_per_day']:.5f}/day "
                    f"(err={100.0 * res['gamma_rel_err']:.2f}% <= 2.00%, "
                    f"e-fold={res['e_foldings_fit']:.2f}), "
                    f"c_p={res['cp_east_sys3_mps']:+.2f} m/s "
                    f"(T2={res['cp_t2_east_sys3_mps']:+.2f} m/s)",
                    flush=True,
                )
                if not args.no_assert:
                    if res["e_foldings_fit"] < 2.95:
                        failures.append(
                            f"{preset_name} {sch} covered only "
                            f"{res['e_foldings_fit']:.2f} < 3 e-foldings"
                        )
                    if res["gamma_rel_err"] > 0.02:
                        failures.append(
                            f"{preset_name} {sch} linear growth error "
                            f"{100.0 * res['gamma_rel_err']:.2f}% > 2.0%"
                        )

    nonlinear_results: dict[str, dict[str, Any]] = {}
    scheme_comparisons_nl: dict[str, dict[str, Any]] = {}
    if args.legs in ("all", "nonlinear"):
        for preset_name in nl_presets:
            spec = JET_SPECS[preset_name]
            cgw_nl_case = float(args.cgw_nl) if args.cgw_nl is not None else spec.cgw_nl_mps
            nonlinear_results[preset_name] = {}
            for sch in schemes:
                tag = f"nl_{preset_name}_{sch.replace('-', '_')}"
                w_dir = args.work / tag
                tmax = args.rotations_nl * PERIOD_HEX
                # Save every ~1.0 Saturn rotation (`<= 1.25 T_Sat`) to avoid phase-unwrap aliasing
                dx_est = (2.0 * spec.half_box_m) / (4.0 * args.ni_nl)
                dt_est = 0.45 * dx_est / (1.35 * (cgw_nl_case + spec.u0_mps + 160.0))
                it_save = max(100, round(0.95 * PERIOD_HEX / dt_est))
                ini_txt = make_m0_ini(
                    basename="g2nl",
                    spec=spec,
                    scheme_tag=sch,
                    ni=args.ni_nl,
                    time_max=tmax,
                    it_save=it_save,
                    pert_m=2,
                    pert_m_max=20,
                    pert_amp=args.pert_amp_nl,
                    hyperviscosity=spec.hypervisc_nl * args.hypervisc_scale_nl,
                    c_gw=cgw_nl_case,
                    h0=args.h0_nl,
                )
                _, wall_s = run_flume(
                    args.exe,
                    w_dir,
                    ini_txt,
                    np_ranks=args.np,
                    mpi_launcher=args.launcher,
                )
                res = analyze_nonlinear_run(
                    w_dir,
                    "g2nl",
                    spec=spec,
                    rotations_total=args.rotations_nl,
                    wall_s=wall_s,
                )
                res["cgw_nl_mps"] = cgw_nl_case
                nonlinear_results[preset_name][sch] = res
                if not args.keep_work:
                    shutil.rmtree(w_dir, ignore_errors=True)
                top3 = sorted(
                    ((int(k), v) for k, v in res["sat_rms_spectrum_mps"].items() if int(k) >= 2),
                    key=lambda kv: kv[1],
                    reverse=True,
                )[:3]
                top3_str = ", ".join(f"m={m}:{a:.2f}" for m, a in top3)
                print(
                    f"  [G2-NL {preset_name:18s} {sch:10s}] c_gw={cgw_nl_case:5.1f}, "
                    f"steps={res['steps']:6d} ({wall_s:5.1f}s, "
                    f"n_chk={res['n_checkpoints']}, max_drot={res['max_checkpoint_drot']:.2f}), "
                    f"m_early={res['m_early_dom']:2d} -> m_sat={res['m_sat']:2d} "
                    f"(dom_E={100.0 * res['dom_energy_fraction']:.1f}%, [{top3_str}]), "
                    f"c_p(SysIII)={res['cp_sat_dom_east_sys3_mps']:+.2f} m/s",
                    flush=True,
                )

            wriem_sch = (
                "teno6-hllc"
                if "teno6-hllc" in nonlinear_results[preset_name]
                else ("teno6-apc" if "teno6-apc" in nonlinear_results[preset_name] else None)
            )
            if "rsw-ec6" in nonlinear_results[preset_name] and wriem_sch is not None:
                r_ec = nonlinear_results[preset_name]["rsw-ec6"]
                r_te = nonlinear_results[preset_name][wriem_sch]
                m_ec = int(r_ec["m_sat"])
                m_te = int(r_te["m_sat"])
                cp_diff_dom = abs(
                    float(r_ec["cp_sat_dom_east_sys3_mps"])
                    - float(r_te["cp_sat_dom_east_sys3_mps"])
                )
                cp_diff_same_m = abs(
                    float(r_ec["cp_by_mode_east_sys3_mps"][str(m_ec)])
                    - float(r_te["cp_by_mode_east_sys3_mps"][str(m_ec)])
                )
                scheme_comparisons_nl[preset_name] = {
                    "weno_riemann_scheme": wriem_sch,
                    "m_sat_rsw_ec6": m_ec,
                    "m_sat_teno6_hllc": m_te,
                    "cp_diff_dom_mps": cp_diff_dom,
                    "cp_diff_at_m_ec6_mps": cp_diff_same_m,
                }
                print(
                    f"  [G2-NL cmp {preset_name:18s}] "
                    f"m_sat(rsw-ec6,{wriem_sch})=({m_ec}, {m_te}), "
                    f"|Delta c_p|={cp_diff_dom:.3f} m/s "
                    f"(same-m={cp_diff_same_m:.3f} m/s, <= 1.500 m/s)",
                    flush=True,
                )
                if not args.no_assert:
                    if preset_name in ("north_hexagon_78N", "south_decagon_60S"):
                        if m_ec != m_te:
                            failures.append(
                                f"{preset_name}: saturated dominant wavenumber mismatch "
                                f"rsw-ec6={m_ec} vs {wriem_sch}={m_te}"
                            )
                        if cp_diff_dom > 1.5:
                            failures.append(
                                f"{preset_name}: scheme phase-speed difference "
                                f"{cp_diff_dom:.3f} m/s > 1.5 m/s"
                            )
                    elif preset_name == "south_subpolar_74S":
                        # At 73.85S (SPV control), assert neither scheme locks into a coherent
                        # low-m (m <= 8) polygon and their mean drift agrees within 1.5 m/s.
                        if (m_ec <= 8 and float(r_ec["dom_energy_fraction"]) > 0.50) or (
                            m_te <= 8 and float(r_te["dom_energy_fraction"]) > 0.50
                        ):
                            failures.append(
                                "south_subpolar_74S unexpectedly locked into a low-m polygon: "
                                f"ec6=(m={m_ec}, E={r_ec['dom_energy_fraction']:.2f}), "
                                f"teno6=(m={m_te}, E={r_te['dom_energy_fraction']:.2f})"
                            )
                        if cp_diff_same_m > 1.5:
                            failures.append(
                                f"south_subpolar_74S: scheme phase-speed difference "
                                f"{cp_diff_same_m:.3f} m/s > 1.5 m/s"
                            )

    couette_bench: dict[str, Any] | None = None
    if args.couette_base_exe is not None or args.legs == "couette":
        if args.couette_base_exe is None or not args.couette_base_exe.exists():
            raise FileNotFoundError(
                f"--couette-base-exe required and must exist: {args.couette_base_exe}"
            )
        couette_bench = run_couette24_benchmark(
            base_exe=args.couette_base_exe,
            new_exe=args.exe,
            work=args.work / "couette24",
            np_ranks=args.np,
            mpi_launcher=args.launcher,
            steps=args.couette_steps,
        )
        print(
            f"  [Couette 24^3 np={args.np}] base={couette_bench['median_base_s']:.4f}s "
            f"({couette_bench['base_times_s']}), new={couette_bench['median_new_s']:.4f}s "
            f"({couette_bench['new_times_s']}), "
            f"overhead={100.0 * couette_bench['relative_overhead']:+.2f}% (<= +3.00%)",
            flush=True,
        )
        if not args.no_assert and couette_bench["relative_overhead"] > 0.03:
            ovh_pct = 100.0 * couette_bench["relative_overhead"]
            failures.append(f"Couette 24^3 overhead {ovh_pct:+.2f}% > +3.00%")

    backend_cmp: dict[str, Any] | None = None
    if args.compare_json is not None:
        ref_data = json.loads(args.compare_json.read_text(encoding="utf-8"))
        backend_cmp = {"linear": {}, "nonlinear": {}}
        for preset_name, sch_map in linear_results.items():
            if preset_name in ref_data.get("linear", {}):
                backend_cmp["linear"][preset_name] = {}
                for sch, res in sch_map.items():
                    if sch in ref_data["linear"][preset_name]:
                        r_ref = ref_data["linear"][preset_name][sch]
                        g_diff = abs(res["gamma_per_day"] - r_ref["gamma_per_day"]) / abs(
                            r_ref["gamma_per_day"]
                        )
                        cp_diff = abs(res["cp_east_sys3_mps"] - r_ref["cp_east_sys3_mps"])
                        backend_cmp["linear"][preset_name][sch] = {
                            "gamma_rel_diff": g_diff,
                            "cp_abs_diff_mps": cp_diff,
                        }
                        if not args.no_assert and (g_diff > 5.0e-3 or cp_diff > 0.1):
                            failures.append(
                                f"CPU/FNL linear mismatch on {preset_name} {sch}: "
                                f"d_gamma={g_diff:.3e}, d_cp={cp_diff:.3e}"
                            )
        for preset_name, sch_map in nonlinear_results.items():
            if preset_name in ref_data.get("nonlinear", {}):
                backend_cmp["nonlinear"][preset_name] = {}
                for sch, res in sch_map.items():
                    if sch in ref_data["nonlinear"][preset_name]:
                        r_ref = ref_data["nonlinear"][preset_name][sch]
                        cp_diff = abs(
                            res["cp_sat_dom_east_sys3_mps"] - r_ref["cp_sat_dom_east_sys3_mps"]
                        )
                        backend_cmp["nonlinear"][preset_name][sch] = {
                            "m_sat_this": res["m_sat"],
                            "m_sat_ref": r_ref["m_sat"],
                            "cp_abs_diff_mps": cp_diff,
                        }

    summary: dict[str, Any] = {
        "exe": str(args.exe),
        "np": args.np,
        "legs": args.legs,
        "schemes": schemes,
        "rotations_nl": args.rotations_nl,
        "grid_nl": 4 * args.ni_nl,
        "cgw_lin_mps": CGW_LIN,
        "h0_lin_m": H0_LIN,
        "cgw_nl_mps": args.cgw_nl,
        "cgw_nl_by_preset_mps": {
            p: (float(args.cgw_nl) if args.cgw_nl is not None else JET_SPECS[p].cgw_nl_mps)
            for p in nl_presets
        },
        "h0_nl_m": args.h0_nl,
        "live_t2_oracle_verified": live_t2_checked,
        "t2_linear_oracle": T2_LINEAR_ORACLE,
        "linear": linear_results,
        "nonlinear": nonlinear_results,
        "nonlinear_scheme_comparison": scheme_comparisons_nl,
        "couette24_benchmark": couette_bench,
        "backend_comparison": backend_cmp,
        "gate_passed": len(failures) == 0,
        "failures": failures,
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"  wrote G2 summary JSON: {args.json_out}", flush=True)

    if not args.keep_work and args.work.exists():
        shutil.rmtree(args.work, ignore_errors=True)
    if failures:
        raise AssertionError(
            "Milestone G2 gate assertion(s) failed:\n  - " + "\n  - ".join(failures)
        )
    print("== Milestone G2 gate: COMPLETED SUCCESSFULLY ==", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
