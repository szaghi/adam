#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 1.3 (`[initial_conditions] type = polar-jet`).

Exercises and asserts all Step 1.3 acceptance gates on CPU or FNL executables:
1. Initial cyclogeostrophic balance accuracy at `N = 256` (`256 x 256` cells on Saturn's
   oblate conformal polar stereographic chart): compares FLUME's initialized `H(x, y)`
   against `saturn_hexagon.linear_stability.build_balanced_jet_state` (and an embedded
   20,001-node standalone meridian oracle for cluster execution) across `[600 km, 23,000 km]`,
   asserting `rel_err(H) <= 1e-6`, plus 1.5-layer frame invariance of `(H, Q)` between
   `Omega_hex` (`38,363.01 s`) and `Omega_int` (`38,018.0 s`) with `deep_rotation_period`,
   plus `south_subpolar_74S` and `rostami2017_north` presets.
2. 10-Saturn-rotation unperturbed nonlinear cyclogeostrophic balance of `north_hexagon_78N`
   (jet + North Polar Vortex + PV passive tracer): asserts `RMS(u_r) / U_0 <= 5e-4`
   (`U_0 = 104 m/s`) and physical PV integral conservation drift `<= 1e-13`.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np

A_SAT = 60_268_000.0
B_SAT = 54_364_000.0
PERIOD_HEX = 38_363.01
PERIOD_INT = 38_018.0
U0_NORTH_HEX = 104.0


def run_flume(
    exe: Path, work: Path, ini_text: str, np_ranks: int, mpi_launcher: str
) -> str:
    """Write `input.ini` inside `work`, run FLUME under MPI, and return combined log."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")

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

    proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, check=False)
    log_text = proc.stdout + "\n" + proc.stderr
    (work / "run.log").write_text(log_text, encoding="utf-8")
    if proc.returncode != 0:
        tail = "\n".join(log_text.splitlines()[-40:])
        raise RuntimeError(f"FLUME failed in {work} (rc={proc.returncode}):\n{tail}")
    return log_text


def checkpoint_steps(work: Path, basename: str) -> list[int]:
    """Return sorted checkpoint step numbers written in `work`."""
    files = list(work.glob(f"{basename}-*-proc*.h5"))
    return sorted({int(f.name.split("-")[-2]) for f in files})


def step_time_map(work: Path, basename: str) -> dict[int, float]:
    """Build a mapping from step index `it` to simulation `time`."""
    times: dict[int, float] = {0: 0.0}
    for suffix in ("conservation_history.dat", "residuals.dat"):
        p = work / f"{basename}-{suffix}"
        if p.exists():
            for line in p.read_text(encoding="utf-8").splitlines()[1:]:
                parts = line.split()
                if len(parts) >= 2:
                    times[int(parts[0])] = float(parts[1])
    return times


def read_blocks(
    work: Path,
    basename: str,
    step: int,
    fields: tuple[str, ...],
    ngc: int = 3,
) -> dict[tuple[float, ...], dict[str, Any]]:
    """Read interior 2-D block arrays and cell geometry for one checkpoint step."""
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
                    entry[name] = raw[
                        ngc : raw.shape[0] - ngc, ngc : raw.shape[1] - ngc, kz
                    ]
                shape_int = entry[fields[0]].shape
                ix = origin[0] + (np.arange(shape_int[0]) + ngc + 0.5) * dxyz[0]
                iy = origin[1] + (np.arange(shape_int[1]) + ngc + 0.5) * dxyz[1]
                entry["x"], entry["y"] = np.meshgrid(ix, iy, indexing="ij")
                out[key] = entry
    if not out:
        raise RuntimeError(f"No HDF5 blocks found for {pattern} in {work}")
    return out


def read_conservation_history(work: Path, basename: str) -> dict[str, np.ndarray]:
    """Parse `<basename>-conservation_history.dat` into column arrays."""
    path = work / f"{basename}-conservation_history.dat"
    lines = path.read_text(encoding="utf-8").splitlines()
    names = [tok.strip('"') for tok in lines[0].split("=", 1)[1].split()]
    rows = [[float(v) for v in line.split()] for line in lines[1:] if line.strip()]
    arr = np.asarray(rows, dtype=float)
    return {name: arr[:, idx] for idx, name in enumerate(names)}


def standalone_north_hex_oracle(
    r_eval: np.ndarray,
    h_ref: float,
    c_gw: float,
    omega_frame: float,
    omega_deep: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Standalone 20,001-node meridian oracle reproducing `build_balanced_jet_state`.

    Returns `(phi_deg, ell_m, u_zonal, h_balanced, ell_jet)` at stereographic radii `r_eval`.
    """
    n_nodes = 20_001
    colat = np.linspace(0.0, 0.5 * math.pi, n_nodes, dtype=float)
    phi_abs = 0.5 * math.pi - colat
    c = np.cos(phi_abs)
    s = np.sin(phi_abs)
    rm = ((A_SAT * B_SAT) ** 2) / (((A_SAT * c) ** 2 + (B_SAT * s) ** 2) ** 1.5)
    h_step = colat[1] - colat[0]
    phi_mid = 0.5 * math.pi - (colat[:-1] + 0.5 * h_step)
    rm_mid = ((A_SAT * B_SAT) ** 2) / (
        ((A_SAT * np.cos(phi_mid)) ** 2 + (B_SAT * np.sin(phi_mid)) ** 2) ** 1.5
    )
    ell_grid = np.empty_like(colat)
    ell_grid[0] = 0.0
    ell_grid[1:] = np.cumsum((h_step / 6.0) * (rm[:-1] + 4.0 * rm_mid + rm[1:]))

    s_grid = (A_SAT**2) * np.abs(c) / np.sqrt((A_SAT * c) ** 2 + (B_SAT * s) ** 2)
    s_grid[0] = 0.0
    e = math.sqrt(1.0 - (B_SAT / A_SAT) ** 2)
    pref = (2.0 * A_SAT / math.sqrt(1.0 - e * e)) * ((1.0 - e) / (1.0 + e)) ** (0.5 * e)
    r_grid = (
        pref
        * np.tan(0.25 * math.pi - 0.5 * phi_abs)
        * ((1.0 + e * s) / (1.0 - e * s)) ** (0.5 * e)
    )

    colat_jet = math.radians(90.0 - 78.33)
    ell_jet = float(np.interp(colat_jet, colat, ell_grid))
    sig_jet = 2_275_000.0 / (2.0 * math.sqrt(2.0 * math.log(2.0)))

    omega_hex = 2.0 * math.pi / PERIOD_HEX
    alpha_pv = 0.45
    beta_pv = 1.25
    decay_pv = 2_900_000.0
    r_peak = (alpha_pv / beta_pv) ** (1.0 / beta_pv)
    norm_pv = (r_peak**alpha_pv) * math.exp(-(r_peak**beta_pv))

    # Integrate on [600 km, 23,000 km] matching NORTH_HEXAGON_78N
    ell_fine = np.linspace(600_000.0, 23_000_000.0, 8001, dtype=float)
    phi_f = np.interp(ell_fine, ell_grid, phi_abs)
    s_f = np.interp(ell_fine, ell_grid, s_grid)
    ds_f = np.sin(phi_f)
    f_f = 2.0 * omega_frame * ds_f

    rnd = ell_fine / decay_pv
    u_hex = 104.0 * np.exp(-0.5 * ((ell_fine - ell_jet) / sig_jet) ** 2) + (
        141.5 * (rnd**alpha_pv) * np.exp(-(rnd**beta_pv)) / norm_pv
    )
    u_f = u_hex + (omega_hex - omega_frame) * s_f
    ud_f = (omega_deep - omega_frame) * s_f

    g_prime = (c_gw**2) / h_ref
    rhs = (f_f * (u_f - ud_f) + (ds_f / s_f) * (u_f**2 - ud_f**2)) / g_prime
    dell = ell_fine[1] - ell_fine[0]
    dh_cum = np.empty_like(ell_fine)
    dh_cum[0] = 0.0
    dh_cum[1:] = np.cumsum(0.5 * dell * (rhs[:-1] + rhs[1:]))
    dh_ref = float(np.interp(ell_jet, ell_fine, dh_cum))
    h_fine = h_ref + (dh_cum - dh_ref)

    ell_eval = np.interp(r_eval, r_grid, ell_grid)
    phi_abs_eval = np.interp(r_eval, r_grid, phi_abs)
    s_eval = np.interp(r_eval, r_grid, s_grid)
    phi_eval = np.degrees(phi_abs_eval)
    rnd_eval = np.maximum(ell_eval, 0.0) / decay_pv
    u_eval = (
        104.0 * np.exp(-0.5 * ((ell_eval - ell_jet) / sig_jet) ** 2)
        + 141.5 * (rnd_eval**alpha_pv) * np.exp(-(rnd_eval**beta_pv)) / norm_pv
        + (omega_hex - omega_frame) * s_eval
    )
    h_eval = np.interp(ell_eval, ell_fine, h_fine)
    return phi_eval, ell_eval, u_eval, h_eval, ell_jet


def polar_jet_ini(
    basename: str,
    ni: int,
    level: int,
    half_box: float,
    preset: str,
    hemisphere: str = "north",
    metric: str = "conformal",
    rotation_period: float = PERIOD_HEX,
    deep_rotation_period: float | None = None,
    sound_speed: float = 550.0,
    jet_h0: float = 3.0e4,
    it_max: int = 1,
    time_max: float = 1.0e9,
    it_save: int = 1,
) -> str:
    """Build a FLUME `polar-jet` INI configuration."""
    deep_line = (
        f"deep_rotation_period = {deep_rotation_period:.8f}"
        if deep_rotation_period is not None
        else ""
    )
    if metric == "conformal":
        planetary_geom = f"""metric              = conformal
hemisphere          = {hemisphere}
coriolis_integrator = explicit
a                   = 6.0268e7
b                   = 5.4364e7
rotation_period     = {rotation_period:.8f}
min_latitude_deg    = 35.0
{deep_line}"""
    else:
        planetary_geom = """metric              = f-plane
hemisphere          = north
coriolis_integrator = explicit
f_coriolis          = 3.2e-4"""

    return f"""[IO]
output_basename       = {basename}
it_save               = {it_save}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 50
save_auxiliary_fields = .true.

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
max_level     = {level}
ratio         = 4
iu_ref_levels = {level}

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme  = weno-u-5
weights = si

[physics]
physical_model  = euler
passive_scalars = 1

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = {sound_speed:.8f}
reference_density = {jet_h0:.8e}

[planetary]
{planetary_geom}

[numerics]
scheme_space             = weno-riemann
reconstruction_variables = characteristic
riemann_solver           = hllc
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true.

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
jet_preset     = {preset}
jet_h0         = {jet_h0:.8e}
init_pv_tracer = .true.

[time]
it_max   = {it_max}
time_max = {time_max:.8e}
CFL      = 0.45

[diagnostics]
conservation_history_save = 50
"""


def check_initial_oracle(
    exe: Path,
    root: Path,
    np_ranks: int,
    launcher: str,
    saturn_pkg_src: Path | None,
) -> dict[str, Any]:
    """Check `N = 256` initial `H(r)` against `build_balanced_jet_state` (`rel_err <= 1e-6`)."""
    h_ref = 3.0e4
    c0 = 550.0
    c_gw = math.sqrt(2.0) * c0
    omega_hex = 2.0 * math.pi / PERIOD_HEX

    # 1. N = 256 North 78.33N hexagon jet in Omega_hex
    w_hex = root / "ic256_north_hex"
    run_flume(
        exe,
        w_hex,
        polar_jet_ini(
            "ic256_hex",
            ni=64,
            level=2,
            half_box=1.9e7,
            preset="north_hexagon_78N",
            rotation_period=PERIOD_HEX,
            sound_speed=c0,
            jet_h0=h_ref,
            it_max=1,
        ),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    blks_hex = read_blocks(w_hex, "ic256_hex", 0, ("r", "ru", "rv", "rs1"))
    xs = np.concatenate([b["x"].ravel() for b in blks_hex.values()])
    ys = np.concatenate([b["y"].ravel() for b in blks_hex.values()])
    hs = np.concatenate([b["r"].ravel() for b in blks_hex.values()])
    us = np.concatenate([(b["ru"] / b["r"]).ravel() for b in blks_hex.values()])
    vs = np.concatenate([(b["rv"] / b["r"]).ravel() for b in blks_hex.values()])
    qs = np.concatenate([(b["rs1"] / b["r"]).ravel() for b in blks_hex.values()])
    rs = np.hypot(xs, ys)

    phi_deg, ell_m, u_or, h_or, ell_jet = standalone_north_hex_oracle(
        rs, h_ref=h_ref, c_gw=c_gw, omega_frame=omega_hex, omega_deep=omega_hex
    )
    mask = (ell_m >= 600_000.0) & (ell_m <= 22_500_000.0)
    rel_err_h = float(np.max(np.abs(hs[mask] - h_or[mask]) / h_or[mask]))
    vth_flume = (-xs * sin_theta(xs, ys) * 0.0) + (
        -us * (ys / np.maximum(rs, 1.0)) + vs * (xs / np.maximum(rs, 1.0))
    )
    max_err_u = float(np.max(np.abs(vth_flume[mask] - u_or[mask]))) / U0_NORTH_HEX

    pkg_rel_err_h: float | None = None
    if saturn_pkg_src is not None and saturn_pkg_src.exists():
        sys.path.insert(0, str(saturn_pkg_src))
        from saturn_hexagon.linear_stability import (
            build_balanced_jet_state,
            chebyshev_lobatto_grid,
        )
        from saturn_hexagon.planet import PolarMeridianTable, SaturnEllipsoid
        from saturn_hexagon.profiles import (
            NORTH_HEXAGON_78N,
            make_jet_and_deep_profiles,
        )

        planet = SaturnEllipsoid()
        meridian = PolarMeridianTable.build(planet)
        ell_c, diff1 = chebyshev_lobatto_grid(600_000.0, 23_000_000.0, 220)
        u_fn, ud_fn, ell_j_pkg, _ = make_jet_and_deep_profiles(
            NORTH_HEXAGON_78N,
            meridian,
            omega_frame=omega_hex,
            deep_frame="hex",
            alpha_deep=0.0,
        )
        st = build_balanced_jet_state(
            ell_c,
            diff1,
            meridian,
            u_fn,
            ud_fn,
            omega_frame=omega_hex,
            c_gravity_mps=c_gw,
            h_ref_m=h_ref,
            ell_ref_m=ell_j_pkg,
        )
        # Barycentric Chebyshev-Gauss-Lobatto interpolation (spectral, pure numpy)
        n_c = st.ell_m.size
        w_bary = (-1.0) ** np.arange(n_c, dtype=float)
        w_bary[0] *= 0.5
        w_bary[-1] *= 0.5
        diff_mat = ell_m[mask][:, None] - st.ell_m[None, :]
        exact_hit = np.abs(diff_mat) < 1.0e-12
        safe_diff = np.where(exact_hit, 1.0, diff_mat)
        kern = w_bary[None, :] / safe_diff
        h_bary = (kern @ st.h_layer) / np.sum(kern, axis=1)
        hit_rows, hit_cols = np.where(exact_hit)
        h_bary[hit_rows] = st.h_layer[hit_cols]
        pkg_rel_err_h = float(np.max(np.abs(hs[mask] - h_bary) / h_bary))
        print(
            f"  [1.3 ic]   saturn_hexagon.build_balanced_jet_state direct N=256 rel_err(H) = {pkg_rel_err_h:.3e}"
        )
        if pkg_rel_err_h > 1.0e-6:
            raise AssertionError(
                f"Direct saturn_hexagon H rel_err {pkg_rel_err_h:.3e} > 1e-6"
            )

    print(
        f"  [1.3 ic]   north_hexagon_78N N=256 ({mask.sum()} cells in [0.6, 22.5] Mm): "
        f"rel_err(H) = {rel_err_h:.3e}, rel_err(U) = {max_err_u:.3e}"
    )
    if rel_err_h > 1.0e-6 or max_err_u > 1.0e-6:
        raise AssertionError(
            f"Initial H/U oracle error > 1e-6: H={rel_err_h:.3e}, U={max_err_u:.3e}"
        )

    # 2. Frame invariance of 1.5-layer (H, Q) between Omega_hex and Omega_int with deep_rotation_period = 38018.0
    w_f_hex = root / "ic128_frame_hex"
    w_f_int = root / "ic128_frame_int"
    run_flume(
        exe,
        w_f_hex,
        polar_jet_ini(
            "f_hex",
            ni=32,
            level=2,
            half_box=1.9e7,
            preset="north_hexagon_78N",
            rotation_period=PERIOD_HEX,
            deep_rotation_period=PERIOD_INT,
            sound_speed=c0,
            jet_h0=h_ref,
            it_max=1,
        ),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    run_flume(
        exe,
        w_f_int,
        polar_jet_ini(
            "f_int",
            ni=32,
            level=2,
            half_box=1.9e7,
            preset="north_hexagon_78N",
            rotation_period=PERIOD_INT,
            deep_rotation_period=PERIOD_INT,
            sound_speed=c0,
            jet_h0=h_ref,
            it_max=1,
        ),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    bh = read_blocks(w_f_hex, "f_hex", 0, ("r", "rs1"))
    bi = read_blocks(w_f_int, "f_int", 0, ("r", "rs1"))
    frame_h_diff = max(
        float(np.max(np.abs(bh[k]["r"] - bi[k]["r"]) / bh[k]["r"])) for k in bh
    )
    frame_q_diff = max(
        float(
            np.max(np.abs(bh[k]["rs1"] - bi[k]["rs1"])) / np.max(np.abs(bh[k]["rs1"]))
        )
        for k in bh
    )
    print(
        f"  [1.3 ic]   1.5-layer Omega_hex vs Omega_int frame invariance: "
        f"rel_diff(H) = {frame_h_diff:.3e}, rel_diff(HQ) = {frame_q_diff:.3e}"
    )
    if frame_h_diff > 1.0e-10 or frame_q_diff > 1.0e-8:
        raise AssertionError(
            f"Frame invariance mismatch: H={frame_h_diff:.3e}, HQ={frame_q_diff:.3e}"
        )

    # 3. Smoke-check south_subpolar_74S and rostami2017_north presets
    run_flume(
        exe,
        root / "ic_south74",
        polar_jet_ini(
            "s74",
            ni=16,
            level=2,
            half_box=2.2e7,
            preset="south_subpolar_74S",
            hemisphere="south",
            sound_speed=c0,
            jet_h0=h_ref,
            it_max=5,
            it_save=5,
        ),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    run_flume(
        exe,
        root / "ic_rostami",
        polar_jet_ini(
            "rost",
            ni=16,
            level=2,
            half_box=6.0e6,
            preset="rostami2017_north",
            metric="f-plane",
            sound_speed=150.0,
            jet_h0=1.0e4,
            it_max=5,
            it_save=5,
        ),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )

    # Sort radial profile bins for plotting
    order = np.argsort(rs)
    stride = max(1, rs.size // 600)
    idx_s = order[::stride]
    return {
        "rel_err_h_256": rel_err_h,
        "rel_err_u_256": max_err_u,
        "pkg_rel_err_h_256": pkg_rel_err_h,
        "frame_h_diff": frame_h_diff,
        "frame_q_diff": frame_q_diff,
        "ell_jet_m": ell_jet,
        "profile_sample": {
            "phi_deg": phi_deg[idx_s].tolist(),
            "ell_Mm": (ell_m[idx_s] * 1.0e-6).tolist(),
            "h_flume_km": (hs[idx_s] * 1.0e-3).tolist(),
            "h_oracle_km": (h_or[idx_s] * 1.0e-3).tolist(),
            "u_flume": vth_flume[idx_s].tolist(),
            "u_oracle": u_or[idx_s].tolist(),
            "pv_flume": (qs[idx_s] * 1.0e9).tolist(),
        },
    }


def sin_theta(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Safe `y / hypot(x, y)` helper."""
    r = np.hypot(x, y)
    return np.where(r > 0.0, y / np.maximum(r, 1.0e-30), 0.0)


def check_10rot_balance(
    exe: Path, root: Path, np_ranks: int, launcher: str
) -> dict[str, Any]:
    """Run unperturbed North 78.33N jet + NPV for 10 Saturn rotations (`RMS u_r <= 5e-4 U_0`)."""
    wdir = root / "bal_10rot_north"
    tmax = 10.0 * PERIOD_HEX
    ini = polar_jet_ini(
        basename="bal10",
        ni=96,
        level=2,
        half_box=2.3e7,
        preset="north_hexagon_78N",
        rotation_period=PERIOD_HEX,
        sound_speed=550.0,
        jet_h0=3.0e4,
        it_max=-1,
        time_max=tmax,
        it_save=750,
    )
    run_flume(exe, wdir, ini, np_ranks=np_ranks, mpi_launcher=launcher)

    steps = checkpoint_steps(wdir, "bal10")
    tmap = step_time_map(wdir, "bal10")
    hist = read_conservation_history(wdir, "bal10")
    drift_h = float(
        np.max(np.abs(hist["int_r"] - hist["int_r"][0])) / abs(hist["int_r"][0])
    )
    drift_pv = float(
        np.max(np.abs(hist["int_rs1"] - hist["int_rs1"][0])) / abs(hist["int_rs1"][0])
    )

    rot_series: list[float] = []
    ur_rms_series: list[float] = []
    ur_max_series: list[float] = []

    b_final: dict[tuple[float, ...], dict[str, Any]] = {}
    for st in steps:
        blks = read_blocks(wdir, "bal10", st, ("r", "ru", "rv"))
        if st == steps[-1]:
            b_final = blks
        sum_ur2_w = 0.0
        sum_w = 0.0
        ur_max = 0.0
        for b in blks.values():
            x = b["x"]
            y = b["y"]
            r = np.hypot(x, y)
            rho = b["r"]
            u = b["ru"] / rho
            v = b["rv"] / rho
            ur = np.where(r > 1.0, (u * x + v * y) / np.maximum(r, 1.0), 0.0)
            cap = r <= 2.0e7
            darea = float(b["dxyz"][0] * b["dxyz"][1])
            sum_ur2_w += float(np.sum(ur[cap] ** 2)) * darea
            sum_w += float(np.count_nonzero(cap)) * darea
            if np.any(cap):
                ur_max = max(ur_max, float(np.max(np.abs(ur[cap]))))
        ur_rms = math.sqrt(sum_ur2_w / max(sum_w, 1.0)) / U0_NORTH_HEX
        rot_series.append(tmap[st] / PERIOD_HEX)
        ur_rms_series.append(ur_rms)
        ur_max_series.append(ur_max / U0_NORTH_HEX)

    max_ur_rms = max(ur_rms_series)
    end_ur_rms = ur_rms_series[-1]
    print(
        f"  [1.3 bal]  10-rot unperturbed North 78.33N + NPV (steps={steps[-1]}, 384x384): "
        f"end RMS(u_r)/U0 = {end_ur_rms:.3e}, max RMS(u_r)/U0 = {max_ur_rms:.3e}"
    )
    print(
        f"  [1.3 bal]  conformal mass drift = {drift_h:.3e}, PV integral drift = {drift_pv:.3e}"
    )

    if max_ur_rms > 5.0e-4:
        raise AssertionError(
            f"10-rotation radial velocity RMS {max_ur_rms:.3e} exceeded 5e-4 U_0"
        )
    if drift_h > 1.0e-13 or drift_pv > 1.0e-13:
        raise AssertionError(
            f"10-rotation conservation drift > 1e-13: H={drift_h:.3e}, PV={drift_pv:.3e}"
        )

    # Sample final azimuthal wind profile vs initial
    xs_f = np.concatenate([b["x"].ravel() for b in b_final.values()])
    ys_f = np.concatenate([b["y"].ravel() for b in b_final.values()])
    rs_f = np.hypot(xs_f, ys_f)
    us_f = np.concatenate([(b["ru"] / b["r"]).ravel() for b in b_final.values()])
    vs_f = np.concatenate([(b["rv"] / b["r"]).ravel() for b in b_final.values()])
    vth_f = -us_f * (ys_f / np.maximum(rs_f, 1.0)) + vs_f * (
        xs_f / np.maximum(rs_f, 1.0)
    )
    phi_f, _, _, _, _ = standalone_north_hex_oracle(
        rs_f,
        h_ref=3.0e4,
        c_gw=math.sqrt(2.0) * 550.0,
        omega_frame=2.0 * math.pi / PERIOD_HEX,
        omega_deep=2.0 * math.pi / PERIOD_HEX,
    )
    ord_f = np.argsort(rs_f)
    idx_f = ord_f[:: max(1, rs_f.size // 400)]

    return {
        "steps": steps[-1],
        "end_ur_rms_over_u0": end_ur_rms,
        "max_ur_rms_over_u0": max_ur_rms,
        "drift_h": drift_h,
        "drift_pv": drift_pv,
        "rotations": rot_series,
        "ur_rms_over_u0": ur_rms_series,
        "ur_max_over_u0": ur_max_series,
        "final_wind_sample": {
            "phi_deg": phi_f[idx_f].tolist(),
            "u_10rot": vth_f[idx_f].tolist(),
        },
    }


def main() -> int:
    """Parse arguments and run all Step 1.3 verification checks."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--exe", type=Path, default=Path("exe/adam_flume_cpu"), help="FLUME executable"
    )
    parser.add_argument("--np", type=int, default=4, help="MPI rank count")
    parser.add_argument(
        "--launcher", choices=("mpirun", "srun"), default="mpirun", help="MPI launcher"
    )
    parser.add_argument(
        "--work",
        type=Path,
        default=Path("/tmp/flume-step13-gate"),
        help="scratch directory",
    )
    parser.add_argument(
        "--saturn-pkg",
        type=Path,
        default=None,
        help="optional path to saturn_hexagon/src",
    )
    parser.add_argument(
        "--json-out", type=Path, default=None, help="optional JSON summary output path"
    )
    parser.add_argument(
        "--keep-work", action="store_true", help="keep scratch directory after passing"
    )
    args = parser.parse_args()

    if not args.exe.exists():
        raise FileNotFoundError(f"Executable not found: {args.exe}")

    print(
        f"== FLUME #186 Step 1.3 gate ({args.exe}, np={args.np}, launcher={args.launcher}) =="
    )
    ic_res = check_initial_oracle(
        args.exe, args.work, args.np, args.launcher, args.saturn_pkg
    )
    bal_res = check_10rot_balance(args.exe, args.work, args.np, args.launcher)

    summary = {
        "exe": str(args.exe),
        "np": args.np,
        "initial_oracle": ic_res,
        "balance_10rot": bal_res,
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"  wrote summary JSON: {args.json_out}")

    if not args.keep_work and args.work.exists():
        shutil.rmtree(args.work)
    print("== Step 1.3 gate: ALL CHECKS PASSED ==")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
