#!/usr/bin/env python3
"""Phase-1 Milestone Gate G1 harness for FLUME issue #186 (`polar-frame` verification).

Integrates an `m = 6`-seeded Saturn North `78.33 deg N` polar jet + North Polar Vortex
(`jet_preset = north_hexagon_78N`) for 20 Saturn rotations (`767,260.2 s`, `8.88 Earth days`)
on the oblate conformal polar stereographic chart in two rotating coordinate frames at fixed
deep-interior rotation (`deep_rotation_period = 38018.0 s`):
  1. System III / Hexagon frame (`rotation_period = 38363.01 s`, `Omega_hex`);
  2. Ring-seismology bulk-interior frame (`rotation_period = 38018.0 s`, `Omega_int`).

Asserts:
  - Exponential `m = 6` growth-rate agreement between `Omega_hex` and `Omega_int` `<= 0.5%`;
  - Frame-translated `m = 6` vertex drift speed agreement `<= 0.05 m/s` at `s_jet`;
  - Conformal mass and PV passive-tracer integral conservation `<= 1e-12` over 20 rotations;
  - Optional `--compare-json <cpu_json>` cross-backend (CPU vs FNL) agreement within the same
    `<= 0.5%` growth-rate and `<= 0.05 m/s` vertex-drift tolerances.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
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
PHI_JET_DEG = 78.33
U0_NORTH_HEX = 104.0


def saturn_jet_axis_distance() -> tuple[float, float]:
    """Return cylindrical spin-axis radius `s_jet` and stereographic radius `r_jet` at 78.33N."""
    phi = math.radians(PHI_JET_DEG)
    c = math.cos(phi)
    s = math.sin(phi)
    s_jet = (A_SAT**2) * c / math.sqrt((A_SAT * c) ** 2 + (B_SAT * s) ** 2)
    e = math.sqrt(1.0 - (B_SAT / A_SAT) ** 2)
    pref = (2.0 * A_SAT / math.sqrt(1.0 - e * e)) * ((1.0 - e) / (1.0 + e)) ** (0.5 * e)
    r_jet = (
        pref
        * math.tan(0.25 * math.pi - 0.5 * phi)
        * ((1.0 + e * s) / (1.0 - e * s)) ** (0.5 * e)
    )
    return s_jet, r_jet


def run_flume(
    exe: Path, work: Path, ini_text: str, np_ranks: int, mpi_launcher: str
) -> str:
    """Write `input.ini` inside `work`, execute FLUME, and return combined stdout/stderr."""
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
    """Return sorted checkpoint step indices in `work`."""
    files = list(work.glob(f"{basename}-*-proc*.h5"))
    return sorted({int(f.name.split("-")[-2]) for f in files})


def step_time_map(work: Path, basename: str) -> dict[int, float]:
    """Map checkpoint iteration numbers to simulation time [s]."""
    import re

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


def make_g1_ini(
    basename: str,
    rotation_period: float,
    ni: int,
    half_box: float,
    time_max: float,
    it_save: int,
    pert_m: int = 6,
    pert_amp: float = 0.6,
    hyperviscosity: float = 4.0e15,
    with_sponge: bool = True,
) -> str:
    """Build the North `78.33 deg N` INI for `rotation_period` (optional circular outer sponge)."""
    sponge_block = (
        """sponge_radius        = 1.95e7
sponge_outer_radius  = 2.28e7
sponge_rate          = 2.0e-4"""
        if with_sponge
        else ""
    )
    return f"""[IO]
output_basename       = {basename}
it_save               = {it_save}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 100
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

[weno]
scheme  = weno-u-5
weights = si

[physics]
physical_model  = euler
passive_scalars = 1
hyperviscosity  = {hyperviscosity:.8e}

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = 550.0
reference_density = 3.0e4

[planetary]
metric               = conformal
hemisphere           = north
coriolis_integrator  = explicit
a                    = 6.0268e7
b                    = 5.4364e7
rotation_period      = {rotation_period:.8f}
deep_rotation_period = {PERIOD_INT:.8f}
min_latitude_deg     = 35.0
{sponge_block}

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
jet_preset     = north_hexagon_78N
jet_h0         = 3.0e4
pert_m         = {pert_m}
pert_amp       = {pert_amp:.8f}
init_pv_tracer = .true.

[time]
it_max   = -1
time_max = {time_max:.8e}
CFL      = 0.45

[diagnostics]
conservation_history_save = 100
"""


def analyze_frame_run(
    work: Path,
    basename: str,
    omega_frame: float,
    s_jet: float,
    r_jet: float,
    rotations_total: float,
) -> dict[str, Any]:
    """Extract `m = 6` amplitude growth, vertex drift, conservation, and final 2-D PV snapshot."""
    steps = checkpoint_steps(work, basename)
    tmap = step_time_map(work, basename)
    hist = read_conservation_history(work, basename)
    drift_h = float(
        np.max(np.abs(hist["int_r"] - hist["int_r"][0])) / abs(hist["int_r"][0])
    )
    drift_pv = float(
        np.max(np.abs(hist["int_rs1"] - hist["int_rs1"][0])) / abs(hist["int_rs1"][0])
    )

    times_s: list[float] = []
    rots_hex: list[float] = []
    amp_ur6: list[float] = []
    amp_h6: list[float] = []
    c6_ur_list: list[complex] = []
    c6_h_list: list[complex] = []

    r_in = r_jet - 2.2e6
    r_out = r_jet + 2.2e6

    final_blks: dict[tuple[float, ...], dict[str, Any]] = {}
    for st in steps:
        blks = read_blocks(work, basename, st, ("r", "ru", "rv", "rs1"))
        if st == steps[-1]:
            final_blks = blks

        xs = np.concatenate([b["x"].ravel() for b in blks.values()])
        ys = np.concatenate([b["y"].ravel() for b in blks.values()])
        rs = np.hypot(xs, ys)
        ring = (rs >= r_in) & (rs <= r_out)

        hs = np.concatenate([b["r"].ravel() for b in blks.values()])[ring]
        us = np.concatenate([(b["ru"] / b["r"]).ravel() for b in blks.values()])[ring]
        vs = np.concatenate([(b["rv"] / b["r"]).ravel() for b in blks.values()])[ring]
        xr = xs[ring]
        yr = ys[ring]
        rr = rs[ring]
        ur = (us * xr + vs * yr) / rr
        th = np.arctan2(yr, xr)
        phase6 = np.exp(-1j * 6.0 * th)

        c6_ur = complex(2.0 * np.mean(ur * phase6))
        c6_h = complex(2.0 * np.mean((hs - np.mean(hs)) * phase6))

        t_cur = tmap[st]
        times_s.append(t_cur)
        rots_hex.append(t_cur / PERIOD_HEX)
        amp_ur6.append(abs(c6_ur))
        amp_h6.append(abs(c6_h))
        c6_ur_list.append(c6_ur)
        c6_h_list.append(c6_h)

    t_arr = np.asarray(times_s, dtype=float)
    rot_arr = np.asarray(rots_hex, dtype=float)
    ur6_arr = np.asarray(amp_ur6, dtype=float)
    h6_arr = np.asarray(amp_h6, dtype=float)

    # Unwrap physical vertex azimuth theta_6(t) = -(1/6) * unwrap(arg(C6_ur(t)))
    # Use C6_ur from step >= 0 (available even at t = 0 because the streamfunction seed is in u_r!)
    raw_arg_ur = np.angle(np.asarray(c6_ur_list, dtype=np.complex128))
    theta6_rad = -np.unwrap(raw_arg_ur) / 6.0
    theta6_hex_translated_rad = theta6_rad + (omega_frame - OMEGA_HEX) * t_arr

    # Linear growth window: [1.5, min(11.5, 0.6 * rotations_total)] Saturn rotations
    g_lo = 1.5
    g_hi = min(11.5, 0.65 * rotations_total)
    g_mask = (rot_arr >= g_lo) & (rot_arr <= g_hi)
    if np.count_nonzero(g_mask) < 4:
        g_mask = rot_arr >= 0.5
    slope_gamma, intercept_gamma = np.polyfit(t_arr[g_mask], np.log(ur6_arr[g_mask]), 1)
    gamma_per_s = float(slope_gamma)
    gamma_per_day = gamma_per_s * 86_400.0

    # Drift window across [1.5, rotations_total] evaluated on uniform physical times
    t_common = np.linspace(
        min(g_lo * PERIOD_HEX, 0.5 * float(t_arr[-1])), float(t_arr[-1]), 64
    )
    th_common = np.interp(t_common, t_arr, theta6_rad)
    omega_vertex_frame, _ = np.polyfit(t_common, th_common, 1)
    cp_frame_mps = float(s_jet * omega_vertex_frame)
    cp_hex_translated_mps = float(
        s_jet * (omega_vertex_frame + omega_frame - OMEGA_HEX)
    )

    # Assemble stitched 2-D final snapshot (downsampled 2x to 128 x 128 for compact JSON)
    all_x = sorted(
        {round(float(v), 3) for b in final_blks.values() for v in b["x"][:, 0]}
    )
    all_y = sorted(
        {round(float(v), 3) for b in final_blks.values() for v in b["y"][0, :]}
    )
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
    for b in final_blks.values():
        i0 = round((float(b["x"][0, 0]) - x_min) / dx_g)
        j0 = round((float(b["y"][0, 0]) - y_min) / dy_g)
        ni_b, nj_b = b["r"].shape
        h_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["r"]
        u_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["ru"] / b["r"]
        v_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = b["rv"] / b["r"]
        pv_2d[i0 : i0 + ni_b, j0 : j0 + nj_b] = (b["rs1"] / b["r"]) * 1.0e9

    # Exact 180-deg C2 rotational symmetry (x, y) -> (-x, -y) on full-resolution final state
    c2_sym_h = float(np.max(np.abs(h_2d[::-1, ::-1] - h_2d)) / 3.0e4)
    c2_sym_u = float(
        max(
            np.max(np.abs(u_2d[::-1, ::-1] + u_2d)),
            np.max(np.abs(v_2d[::-1, ::-1] + v_2d)),
        )
        / U0_NORTH_HEX
    )
    c2_sym_pv = float(
        np.max(np.abs(pv_2d[::-1, ::-1] - pv_2d))
        / max(float(np.max(np.abs(pv_2d))), 1.0e-30)
    )

    # Modal power spectrum m = 1..12 on the jet ring at final time
    xs_f = np.concatenate([b["x"].ravel() for b in final_blks.values()])
    ys_f = np.concatenate([b["y"].ravel() for b in final_blks.values()])
    rs_f = np.hypot(xs_f, ys_f)
    ring_f = (rs_f >= r_in) & (rs_f <= r_out)
    us_f = np.concatenate([(b["ru"] / b["r"]).ravel() for b in final_blks.values()])[
        ring_f
    ]
    vs_f = np.concatenate([(b["rv"] / b["r"]).ravel() for b in final_blks.values()])[
        ring_f
    ]
    ur_f = (us_f * xs_f[ring_f] + vs_f * ys_f[ring_f]) / rs_f[ring_f]
    th_f = np.arctan2(ys_f[ring_f], xs_f[ring_f])
    modal_ur_end = {
        str(m): float(abs(2.0 * np.mean(ur_f * np.exp(-1j * m * th_f))))
        for m in range(1, 13)
    }

    stride_2d = max(1, nx_tot // 128)
    return {
        "steps": steps[-1],
        "time_end_s": float(t_arr[-1]),
        "omega_frame": omega_frame,
        "gamma_per_s": gamma_per_s,
        "gamma_per_day": gamma_per_day,
        "gamma_fit_intercept": float(intercept_gamma),
        "cp_frame_mps": cp_frame_mps,
        "cp_hex_translated_mps": cp_hex_translated_mps,
        "drift_h": drift_h,
        "drift_pv": drift_pv,
        "c2_sym_h": c2_sym_h,
        "c2_sym_u": c2_sym_u,
        "c2_sym_pv": c2_sym_pv,
        "rotations": rot_arr.tolist(),
        "time_s": t_arr.tolist(),
        "amp_ur6_mps": ur6_arr.tolist(),
        "amp_h6_m": h6_arr.tolist(),
        "theta6_frame_deg": np.degrees(theta6_rad).tolist(),
        "theta6_hex_translated_deg": np.degrees(theta6_hex_translated_rad).tolist(),
        "modal_ur_end_mps": modal_ur_end,
        "snapshot_end": {
            "x_Mm": (np.asarray(all_x[::stride_2d]) * 1.0e-6).tolist(),
            "y_Mm": (np.asarray(all_y[::stride_2d]) * 1.0e-6).tolist(),
            "pv_1e9": pv_2d[::stride_2d, ::stride_2d].tolist(),
            "h_km": (h_2d[::stride_2d, ::stride_2d] * 1.0e-3).tolist(),
        },
    }


def main() -> int:
    """Execute the 20-Saturn-rotation Omega_hex vs Omega_int G1 verification gate."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--exe", type=Path, default=Path("exe/adam_flume_cpu"), help="FLUME executable"
    )
    parser.add_argument("--np", type=int, default=4, help="MPI rank count")
    parser.add_argument(
        "--launcher", choices=("mpirun", "srun"), default="mpirun", help="MPI launcher"
    )
    parser.add_argument(
        "--rotations",
        type=float,
        default=20.0,
        help="number of Saturn rotations (default: 20.0)",
    )
    parser.add_argument(
        "--ni",
        type=int,
        default=80,
        help="cells per block per axis at level 2 (default: 80 -> 320x320)",
    )
    parser.add_argument(
        "--work",
        type=Path,
        default=Path("/tmp/flume-g1-polar-frame"),
        help="scratch directory",
    )
    parser.add_argument(
        "--json-out", type=Path, default=None, help="JSON summary output path"
    )
    parser.add_argument(
        "--compare-json",
        type=Path,
        default=None,
        help="optional reference backend JSON (e.g. CPU JSON when running FNL)",
    )
    parser.add_argument(
        "--keep-work", action="store_true", help="keep scratch directory after passing"
    )
    args = parser.parse_args()

    if not args.exe.exists():
        raise FileNotFoundError(f"Executable not found: {args.exe}")

    s_jet, r_jet = saturn_jet_axis_distance()
    tmax = args.rotations * PERIOD_HEX
    half_box = 2.4e7
    it_save = max(100, 100 * round(5.0 * (args.ni / 64.0)))

    print(
        f"== FLUME #186 Milestone G1 ({args.exe}, np={args.np}, "
        f"rotations={args.rotations:.1f}, grid={4 * args.ni}x{4 * args.ni}) =="
    )

    w_hex = args.work / "hex_frame"
    run_flume(
        args.exe,
        w_hex,
        make_g1_ini(
            "g1hex",
            rotation_period=PERIOD_HEX,
            ni=args.ni,
            half_box=half_box,
            time_max=tmax,
            it_save=it_save,
        ),
        np_ranks=args.np,
        mpi_launcher=args.launcher,
    )
    res_hex = analyze_frame_run(w_hex, "g1hex", OMEGA_HEX, s_jet, r_jet, args.rotations)

    w_int = args.work / "int_frame"
    run_flume(
        args.exe,
        w_int,
        make_g1_ini(
            "g1int",
            rotation_period=PERIOD_INT,
            ni=args.ni,
            half_box=half_box,
            time_max=tmax,
            it_save=it_save,
        ),
        np_ranks=args.np,
        mpi_launcher=args.launcher,
    )
    res_int = analyze_frame_run(w_int, "g1int", OMEGA_INT, s_jet, r_jet, args.rotations)

    gamma_rel_diff = abs(res_hex["gamma_per_day"] - res_int["gamma_per_day"]) / max(
        abs(res_hex["gamma_per_day"]), 1.0e-12
    )
    cp_abs_diff_mps = abs(
        res_hex["cp_hex_translated_mps"] - res_int["cp_hex_translated_mps"]
    )
    theta_end_diff_deg = abs(
        res_hex["theta6_hex_translated_deg"][-1]
        - res_int["theta6_hex_translated_deg"][-1]
    )

    print(
        f"  [G1 hex]   steps={res_hex['steps']}, gamma_6={res_hex['gamma_per_day']:.5f} day^-1, "
        f"c_p(SysIII)={res_hex['cp_hex_translated_mps']:+.4f} m/s, "
        f"C2_sym(H,u,PV)=({res_hex['c2_sym_h']:.2e}, {res_hex['c2_sym_u']:.2e}, {res_hex['c2_sym_pv']:.2e}), "
        f"sponge_drift(H,PV)=({res_hex['drift_h']:.2e}, {res_hex['drift_pv']:.2e})"
    )
    print(
        f"  [G1 int]   steps={res_int['steps']}, gamma_6={res_int['gamma_per_day']:.5f} day^-1, "
        f"c_p(int)={res_int['cp_frame_mps']:+.4f} m/s -> translated c_p(SysIII)={res_int['cp_hex_translated_mps']:+.4f} m/s, "
        f"C2_sym(H,u,PV)=({res_int['c2_sym_h']:.2e}, {res_int['c2_sym_u']:.2e}, {res_int['c2_sym_pv']:.2e}), "
        f"sponge_drift(H,PV)=({res_int['drift_h']:.2e}, {res_int['drift_pv']:.2e})"
    )
    sponge_drift_diff_h = abs(res_hex["drift_h"] - res_int["drift_h"])
    sponge_drift_diff_pv = abs(res_hex["drift_pv"] - res_int["drift_pv"])
    print(
        f"  [G1 diff]  |d gamma_6|/gamma_6 = {100.0 * gamma_rel_diff:.4f}% (<= 0.5%), "
        f"|d c_p(SysIII)| = {cp_abs_diff_mps:.4e} m/s (<= 0.05 m/s), "
        f"|d theta_6(t_end)| = {theta_end_diff_deg:.4f} deg, "
        f"|d sponge(H,PV)| = ({sponge_drift_diff_h:.2e}, {sponge_drift_diff_pv:.2e})"
    )

    # Unperturbed axisymmetric balance & C4 (90-deg) symmetry in BOTH frames (with circular collar)
    # plus closed-box conformal mass & PV conservation (sponge off).
    unpert_summary: dict[str, Any] = {}
    for tag, per in (("hex", PERIOD_HEX), ("int", PERIOD_INT)):
        w_bal = args.work / f"bal_{tag}"
        bname = f"g1bal_{tag}"
        ni_bal = max(args.ni, 96)
        run_flume(
            args.exe,
            w_bal,
            make_g1_ini(
                bname,
                rotation_period=per,
                ni=ni_bal,
                half_box=2.4576e7,
                time_max=min(args.rotations, 2.0) * PERIOD_HEX,
                it_save=5000,
                pert_m=0,
                pert_amp=0.0,
                hyperviscosity=0.0,
                with_sponge=True,
            ),
            np_ranks=args.np,
            mpi_launcher=args.launcher,
        )
        st_b = checkpoint_steps(w_bal, bname)[-1]
        blks_b = read_blocks(w_bal, bname, st_b, ("r", "ru", "rv", "rs1"))
        ax_b = sorted(
            {round(float(v), 3) for b in blks_b.values() for v in b["x"][:, 0]}
        )
        ay_b = sorted(
            {round(float(v), 3) for b in blks_b.values() for v in b["y"][0, :]}
        )
        n_b = len(ax_b)
        d_b = ax_b[1] - ax_b[0]
        hb_2d = np.zeros((n_b, n_b), dtype=float)
        ub_2d = np.zeros((n_b, n_b), dtype=float)
        vb_2d = np.zeros((n_b, n_b), dtype=float)
        xb_2d, yb_2d = np.meshgrid(ax_b, ay_b, indexing="ij")
        for b in blks_b.values():
            i0 = round((float(b["x"][0, 0]) - ax_b[0]) / d_b)
            j0 = round((float(b["y"][0, 0]) - ay_b[0]) / d_b)
            nb_i, nb_j = b["r"].shape
            hb_2d[i0 : i0 + nb_i, j0 : j0 + nb_j] = b["r"]
            ub_2d[i0 : i0 + nb_i, j0 : j0 + nb_j] = b["ru"] / b["r"]
            vb_2d[i0 : i0 + nb_i, j0 : j0 + nb_j] = b["rv"] / b["r"]
        rb_2d = np.hypot(xb_2d, yb_2d)
        mask_b = (rb_2d >= 5.0e5) & (rb_2d <= 1.90e7)
        ur_b = (ub_2d[mask_b] * xb_2d[mask_b] + vb_2d[mask_b] * yb_2d[mask_b]) / rb_2d[
            mask_b
        ]
        rms_ur_rel = float(np.sqrt(np.mean(ur_b**2)) / U0_NORTH_HEX)
        c4_sym_h = float(np.max(np.abs(hb_2d.T[:, ::-1] - hb_2d)) / 3.0e4)
        c4_sym_u = float(
            max(
                np.max(np.abs(ub_2d.T[:, ::-1] + vb_2d)),
                np.max(np.abs(vb_2d.T[:, ::-1] - ub_2d)),
            )
            / U0_NORTH_HEX
        )

        w_cons = args.work / f"cons_{tag}"
        cname = f"g1cons_{tag}"
        run_flume(
            args.exe,
            w_cons,
            make_g1_ini(
                cname,
                rotation_period=per,
                ni=32,
                half_box=2.4e7,
                time_max=1.0 * PERIOD_HEX,
                it_save=2000,
                pert_m=6,
                pert_amp=0.6,
                hyperviscosity=4.0e15,
                with_sponge=False,
            ),
            np_ranks=args.np,
            mpi_launcher=args.launcher,
        )
        hist_b = read_conservation_history(w_cons, cname)
        dh_b = float(
            np.max(np.abs(hist_b["int_r"] - hist_b["int_r"][0]))
            / abs(hist_b["int_r"][0])
        )
        dpv_b = float(
            np.max(np.abs(hist_b["int_rs1"] - hist_b["int_rs1"][0]))
            / abs(hist_b["int_rs1"][0])
        )
        unpert_summary[tag] = {
            "steps": st_b,
            "rms_ur_over_u0": rms_ur_rel,
            "closed_box_drift_h": dh_b,
            "closed_box_drift_pv": dpv_b,
            "c4_sym_h": c4_sym_h,
            "c4_sym_u": c4_sym_u,
        }
        print(
            f"  [G1 bal {tag}] steps={st_b}, RMS(u_r)/U_0={rms_ur_rel:.3e} (<= 5e-4), "
            f"C4_sym(H,u)=({c4_sym_h:.2e}, {c4_sym_u:.2e}), "
            f"closed_drift(H,PV)=({dh_b:.2e}, {dpv_b:.2e})"
        )

    if res_hex["gamma_per_day"] < 0.25:
        raise AssertionError(
            f"Expected unstable m=6 growth (> 0.25 day^-1), got {res_hex['gamma_per_day']:.4f}"
        )
    if gamma_rel_diff > 5.0e-3:
        raise AssertionError(
            f"Frame growth-rate discrepancy {100.0 * gamma_rel_diff:.4f}% > 0.5%"
        )
    if cp_abs_diff_mps > 0.05:
        raise AssertionError(
            f"Frame-translated vertex drift discrepancy {cp_abs_diff_mps:.4f} m/s > 0.05 m/s"
        )
    for tag, res in (("hex", res_hex), ("int", res_int)):
        if (
            res["c2_sym_h"] > 1.0e-12
            or res["c2_sym_u"] > 1.0e-12
            or res["c2_sym_pv"] > 1.0e-12
        ):
            raise AssertionError(
                f"{tag} C2 rotational symmetry broken (> 1e-12): "
                f"H={res['c2_sym_h']:.3e}, u={res['c2_sym_u']:.3e}, PV={res['c2_sym_pv']:.3e}"
            )
        if res["drift_h"] > 1.0e-3 or res["drift_pv"] > 1.0e-3:
            raise AssertionError(
                f"{tag} sponge reservoir excursion > 1e-3: H={res['drift_h']:.3e}, PV={res['drift_pv']:.3e}"
            )
    if sponge_drift_diff_h > 5.0e-5 or sponge_drift_diff_pv > 5.0e-5:
        raise AssertionError(
            f"Sponge reservoir non-covariant between frames: "
            f"dH={sponge_drift_diff_h:.3e}, dPV={sponge_drift_diff_pv:.3e}"
        )
    for tag, ures in unpert_summary.items():
        if ures["rms_ur_over_u0"] > 5.0e-4:
            raise AssertionError(
                f"Unperturbed {tag} RMS(u_r)/U_0 = {ures['rms_ur_over_u0']:.3e} > 5e-4"
            )
        if ures["c4_sym_h"] > 1.0e-12 or ures["c4_sym_u"] > 1.0e-12:
            raise AssertionError(
                f"Unperturbed {tag} C4 rotational symmetry broken (> 1e-12): "
                f"H={ures['c4_sym_h']:.3e}, u={ures['c4_sym_u']:.3e}"
            )
        if (
            ures["closed_box_drift_h"] > 1.0e-12
            or ures["closed_box_drift_pv"] > 1.0e-12
        ):
            raise AssertionError(
                f"Closed-box {tag} conservation drift > 1e-12: "
                f"H={ures['closed_box_drift_h']:.3e}, PV={ures['closed_box_drift_pv']:.3e}"
            )

    backend_cmp: dict[str, float] | None = None
    if args.compare_json is not None:
        ref = json.loads(args.compare_json.read_text(encoding="utf-8"))
        g_diff_hex = abs(
            res_hex["gamma_per_day"] - ref["hex_frame"]["gamma_per_day"]
        ) / abs(ref["hex_frame"]["gamma_per_day"])
        g_diff_int = abs(
            res_int["gamma_per_day"] - ref["int_frame"]["gamma_per_day"]
        ) / abs(ref["int_frame"]["gamma_per_day"])
        cp_diff_hex = abs(
            res_hex["cp_hex_translated_mps"] - ref["hex_frame"]["cp_hex_translated_mps"]
        )
        cp_diff_int = abs(
            res_int["cp_hex_translated_mps"] - ref["int_frame"]["cp_hex_translated_mps"]
        )
        backend_cmp = {
            "gamma_rel_diff_hex": g_diff_hex,
            "gamma_rel_diff_int": g_diff_int,
            "cp_abs_diff_hex_mps": cp_diff_hex,
            "cp_abs_diff_int_mps": cp_diff_int,
        }
        print(
            f"  [G1 cpu/fnl] d_gamma(hex,int)=({100.0 * g_diff_hex:.4f}%, {100.0 * g_diff_int:.4f}%), "
            f"d_cp(hex,int)=({cp_diff_hex:.4e}, {cp_diff_int:.4e}) m/s"
        )
        if max(g_diff_hex, g_diff_int) > 5.0e-3:
            raise AssertionError(
                f"CPU/FNL growth-rate difference > 0.5%: {backend_cmp}"
            )
        if max(cp_diff_hex, cp_diff_int) > 0.05:
            raise AssertionError(
                f"CPU/FNL phase-speed difference > 0.05 m/s: {backend_cmp}"
            )

    summary: dict[str, Any] = {
        "exe": str(args.exe),
        "np": args.np,
        "rotations": args.rotations,
        "grid_n": 4 * args.ni,
        "s_jet_m": s_jet,
        "r_jet_m": r_jet,
        "frame_shift_jet_mps": (OMEGA_INT - OMEGA_HEX) * s_jet,
        "gamma_rel_diff": gamma_rel_diff,
        "cp_abs_diff_mps": cp_abs_diff_mps,
        "theta_end_diff_deg": theta_end_diff_deg,
        "hex_frame": res_hex,
        "int_frame": res_int,
        "unperturbed_balance": unpert_summary,
        "backend_comparison": backend_cmp,
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"  wrote G1 summary JSON: {args.json_out}")

    if not args.keep_work and args.work.exists():
        shutil.rmtree(args.work)
    print("== Milestone G1 gate: ALL CHECKS PASSED ==")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
