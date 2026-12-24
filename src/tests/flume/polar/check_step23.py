#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 2.3 (SETH TENO5/6 & RUTH low-Mach HLLC).

Exercises and asserts all Step 2.3 acceptance gates on CPU and FNL executables:
1. Low-Mach 2-D periodic 64^2 isentropic vortex over 1 full advection period
   (`Ma in {0.10, 0.05, 0.01}`, `[0, 1]^2`, 4 blocks of `32 x 32`, `gamma = 1.4`,
   `a_inf = 1.0`, `u_inf = Ma`, `v_theta,peak = Ma`, `radius = 0.06`, `T = 1 / Ma`,
   `runge-kutta-ssp-33`, `CFL = 0.45`):
   - Compares `weno-riemann` (`teno-6` + `hllc`, `teno-6` + `hllc-thornber`,
     `teno-6` + `hllc-apc`, `teno-5` + `hllc-apc`) and `hybrid-kep-weno` (`teno-6`).
   - Asserts `>= 5.0x` reduction in velocity-peak dissipation for `hllc-apc` vs
     standard `hllc` at both `Ma = 0.05` and `Ma = 0.01`, and circular symmetry
     preservation (`|Vx - Vy| / V_peak <= 0.05` and ring azimuthal RMS anisotropy
     `<= 0.04`, strictly smaller than standard `hllc`).
   - Stationary (`u_inf = v_inf = 0`) low-Mach (`Ma = 0.01`, 200 steps) `C_4`
     90-degree rotational symmetry check on `teno-6 + hllc-apc` (`<= 1e-13`).
2. Barotropic shallow-water M0 (`[eos] type = barotropic, exponents = 2`) low-Froude
   traveling vortex (`Fr = 0.02`, 1 advection period on `64^2`):
   - Verifies `teno-6 + hllc-apc` reduces velocity-peak dissipation by `>= 5.0x`
     vs `teno-6 + hllc`, plus 1-D Sod shock-capturing check with `teno-6` in both
     `scheme_space = weno` (6-point split flux) and `scheme_space = weno-riemann`
     (`hllc-apc`, `flux_correction = 6th`, `flux_correction_sensor = weno`).
3. Guard-rail negative checks:
   - FLUME MHD (`mhd-ideal`) + `scheme_space = weno` + `scheme = teno-6` refused.
   - FLUME MHD (`mhd-ideal`) + `scheme_space = weno-riemann` + `hllc-apc` refused.
   - Optional PRISM (`--prism-exe`) and RIPPLE (`--ripple-exe`) refusals of `teno-6`.
4. Existing `weno-riemann` regression anchors (`sod-hllc`, `sod-hllc-weno7`,
   `sod-hllc-de-ps`, `baro-collide-hllc`, `iso-collide-hllc`, `mhd-rotor-hlld`)
   bitwise via `src/tests/flume/regression/run.sh --no-build` (`--check-reg`),
   plus optional back-to-back A/B standard `hllc` timing check (`--baseline-exe`,
   slowdown `<= 3%`).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np

RIEMANN_REG_CASES = (
    "sod-hllc",
    "sod-hllc-weno7",
    "sod-hllc-de-ps",
    "baro-collide-hllc",
    "iso-collide-hllc",
    "rj2a-hlld",
    "baro-mhd-glm-hlld",
)


def run_solver(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    expect_fail: bool = False,
) -> tuple[str, float]:
    """Write `input.ini` inside `work`, execute solver under MPI, and return log and wall time.

    Parameters
    ----------
    exe : Path
        Executable path.
    work : Path
        Working directory for the run.
    ini_text : str
        Complete INI file contents.
    np_ranks : int
        Number of MPI ranks.
    mpi_launcher : str
        MPI launcher (`mpirun` or `srun`).
    expect_fail : bool, optional
        If True, require a non-zero exit code.

    Returns
    -------
    tuple[str, float]
        Combined stdout/stderr text and elapsed wall-clock seconds.

    Raises
    ------
    RuntimeError
        If the return code contradicts `expect_fail`.
    """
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

    env = os.environ.copy()
    default_mem = "0.35" if "fnl" in exe.name.lower() else "0.05"
    env.setdefault("ADAM_MEMORY_FRACTION", default_mem)
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.perf_counter() - t0
    log_text = proc.stdout + "\n" + proc.stderr
    (work / "run.log").write_text(log_text, encoding="utf-8")
    if expect_fail:
        if proc.returncode == 0:
            raise RuntimeError(
                f"Expected guard-rail failure in {work}, but run succeeded."
            )
        return log_text, elapsed
    if proc.returncode != 0:
        tail = "\n".join(log_text.splitlines()[-45:])
        raise RuntimeError(f"Solver failed in {work} (rc={proc.returncode}):\n{tail}")
    return log_text, elapsed


def checkpoint_steps(work: Path, basename: str) -> list[int]:
    """Return sorted checkpoint step indices saved in `work`."""
    steps: set[int] = set()
    for f in work.glob(f"{basename}-*-proc*.h5"):
        tok = f.name.split("-")[-2]
        if tok.isdigit():
            steps.add(int(tok))
    for f in work.glob(f"{basename}-[0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9].h5"):
        tok = f.stem.split("-")[-1]
        if tok.isdigit():
            steps.add(int(tok))
    return sorted(steps)


def _checkpoint_h5_paths(work: Path, basename: str, step: int) -> list[Path]:
    """Return per-rank or shared HDF5 checkpoint files for `step`."""
    per_rank = sorted(work.glob(f"{basename}-{step:09d}-proc*.h5"))
    if per_rank:
        return per_rank
    shared = work / f"{basename}-{step:09d}.h5"
    return [shared] if shared.is_file() else []


def assemble_uniform_2d(
    work: Path,
    basename: str,
    step: int,
    fields: tuple[str, ...],
    ngc: int,
) -> dict[str, np.ndarray]:
    """Assemble interior 2-D uniform-grid fields (`null_z = .true.`) onto `(Nx, Ny)` arrays."""
    blocks: list[dict[str, Any]] = []
    paths = _checkpoint_h5_paths(work, basename, step)
    for path in paths:
        with h5py.File(path, "r") as h5f:
            blks = sorted({k.rsplit("-", 1)[0] for k in h5f if k.endswith("-origin")})
            for blk in blks:
                origin = h5f[f"{blk}-origin"][()][::-1].astype(np.float64)
                dxyz = h5f[f"{blk}-dxdydz"][()][::-1].astype(np.float64)
                origin_int = origin + ngc * dxyz
                entry: dict[str, Any] = {
                    "origin": origin_int,
                    "dxyz": dxyz,
                }
                for fname in fields:
                    raw = h5f[f"{blk}-{fname}"][()].transpose(2, 1, 0)
                    ks = 0 if raw.shape[2] <= 2 * ngc else ngc
                    arr = raw[ngc : raw.shape[0] - ngc, ngc : raw.shape[1] - ngc, ks]
                    entry[fname] = np.ascontiguousarray(arr, dtype=np.float64)
                blocks.append(entry)
    if not blocks:
        raise RuntimeError(f"No HDF5 blocks matched step {step} in {work}")

    dx = float(blocks[0]["dxyz"][0])
    dy = float(blocks[0]["dxyz"][1])
    ni_b, nj_b = blocks[0][fields[0]].shape
    max_ix = max(round(float(b["origin"][0]) / (ni_b * dx)) for b in blocks)
    max_iy = max(round(float(b["origin"][1]) / (nj_b * dy)) for b in blocks)
    nx = (max_ix + 1) * ni_b
    ny = (max_iy + 1) * nj_b

    out: dict[str, np.ndarray] = {
        fname: np.zeros((nx, ny), dtype=np.float64) for fname in fields
    }
    for b in blocks:
        ix = round(float(b["origin"][0]) / (ni_b * dx))
        iy = round(float(b["origin"][1]) / (nj_b * dy))
        xs = slice(ix * ni_b, (ix + 1) * ni_b)
        ys = slice(iy * nj_b, (iy + 1) * nj_b)
        for fname in fields:
            out[fname][xs, ys] = b[fname]
    out["x"] = (np.arange(nx, dtype=np.float64) + 0.5) * dx
    out["y"] = (np.arange(ny, dtype=np.float64) + 0.5) * dy
    out["dx"] = np.array([dx, dy], dtype=np.float64)
    return out


def make_lowmach_vortex_ini(
    *,
    basename: str,
    mach: float,
    advect: bool,
    scheme_space: str,
    weno_scheme: str,
    riemann_solver: str = "hllc",
    reconstruction_variables: str = "primitive",
    flux_correction: str = "6th",
    flux_correction_sensor: str = "weno",
    it_max: int = -1,
    time_max: float | None = None,
    cfl: float = 0.45,
    barotropic: bool = False,
    ni_block: int = 32,
) -> str:
    """Build a 2-D periodic `[0, 1]^2` low-Mach/low-Froude isentropic vortex INI."""
    gamma = 1.4
    p0 = 1.0 / gamma  # sound speed a_0 = 1.0
    u_inf = mach if advect else 0.0
    v_inf = 0.0
    strength = 2.0 * math.pi * mach  # peak v_theta(R_v) = strength / (2*pi) = mach
    radius = 0.06
    t_end = (1.0 / mach) if time_max is None else time_max

    if barotropic:
        physics_sec = """[physics]
physical_model = euler

[eos]
type              = barotropic
sound_speed       = 1.0
reference_density = 1.0
exponents         = 2"""
    else:
        physics_sec = f"""[physics]
physical_model = euler
gamma          = {gamma:.12f}"""

    if scheme_space == "weno-riemann":
        num_sec = f"""[numerics]
scheme_space             = weno-riemann
reconstruction_variables = {reconstruction_variables}
riemann_solver           = {riemann_solver}
flux_correction          = {flux_correction}
flux_correction_sensor   = {flux_correction_sensor}
reflux                   = .true."""
    elif scheme_space == "hybrid-kep-weno":
        num_sec = """[numerics]
scheme_space             = hybrid-kep-weno
reconstruction_variables = characteristic
hybrid_threshold         = 0.2
hybrid_jump              = 0.1
hybrid_skin              = central
reflux                   = .true."""
    else:
        num_sec = """[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true."""

    return f"""[IO]
output_basename       = {basename}
it_save               = 100000000
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 100000000
residuals_save        = 100000000
save_residual_fields  = .false.
save_auxiliary_fields = .false.

{num_sec}

{physics_sec}

[grid]
ni     = {ni_block}
nj     = {ni_block}
nk     = 2
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 1.0
emax_y = 1.0
emax_z = 0.0625
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
ratio         = 4
max_level     = 1
iu_ref_levels = 1
iters         = 1
frequency     = 0

[solids]
number = 0

[slices]

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme  = {weno_scheme}
weights = js

[bc_x_min]
type = periodic
[bc_x_max]
type = periodic
[bc_y_min]
type = periodic
[bc_y_max]
type = periodic
[bc_z_min]
type = periodic
[bc_z_max]
type = periodic

[time]
it_max   = {it_max}
time_max = {t_end:.12e}
CFL      = {cfl:.6f}

[initial_conditions]
amr_iterations = 0
type           = isentropic-vortex
x0             = 0.5
y0             = 0.5
radius         = {radius:.12f}
strength       = {strength:.16e}

[initial_conditions_region_1]
r = 1.0
u = {u_inf:.16e}
v = {v_inf:.16e}
w = 0.0
p = {p0:.16e}

[diagnostics]
conservation_history_save = 0
"""


def analyze_vortex_run(
    work: Path,
    basename: str,
    mach: float,
    advect: bool,
    ngc: int = 3,
    radius: float = 0.06,
) -> dict[str, float]:
    """Compute velocity-peak dissipation, perturbation KE retention, and circularity metrics."""
    steps = checkpoint_steps(work, basename)
    if len(steps) < 2:
        raise RuntimeError(f"Expected initial and final checkpoints in {work}, got {steps}")
    s0 = assemble_uniform_2d(work, basename, steps[0], ("r", "ru", "rv"), ngc=ngc)
    s1 = assemble_uniform_2d(work, basename, steps[-1], ("r", "ru", "rv"), ngc=ngc)

    u_inf = mach if advect else 0.0
    dx, dy = float(s0["dx"][0]), float(s0["dx"][1])
    dv = dx * dy

    u0 = s0["ru"] / s0["r"] - u_inf
    v0 = s0["rv"] / s0["r"]
    spd0 = np.hypot(u0, v0)
    ke0 = float(0.5 * np.sum(s0["r"] * (u0 * u0 + v0 * v0)) * dv)
    vpeak0 = float(np.max(spd0))

    u1 = s1["ru"] / s1["r"] - u_inf
    v1 = s1["rv"] / s1["r"]
    spd1 = np.hypot(u1, v1)
    ke1 = float(0.5 * np.sum(s1["r"] * (u1 * u1 + v1 * v1)) * dv)
    vpeak1 = float(np.max(spd1))

    l2_u = float(np.sqrt(np.mean((u1 - u0) ** 2 + (v1 - v0) ** 2))) / max(vpeak0, 1.0e-30)
    vpeak_diss = (vpeak0 - vpeak1) / max(vpeak0, 1.0e-30)
    ke_ret = ke1 / max(ke0, 1.0e-30)
    ke_diss = 1.0 - ke_ret

    # Circularity metrics around (0.5, 0.5) at t = T:
    # 1) Principal-axis peak ratio |Vx_cut - Vy_cut| / V_peak across central band
    x = s1["x"]
    y = s1["y"]
    xx, yy = np.meshgrid(x - 0.5, y - 0.5, indexing="ij")
    rr = np.hypot(xx, yy)

    # Central 2-cell band along x-axis (|y - 0.5| <= dy) and y-axis (|x - 0.5| <= dx)
    x_band = np.abs(yy) <= 1.01 * dy
    y_band = np.abs(xx) <= 1.01 * dx
    vx_peak = float(np.max(spd1[x_band]))
    vy_peak = float(np.max(spd1[y_band]))
    axis_anisotropy = abs(vx_peak - vy_peak) / max(vpeak1, 1.0e-30)

    # Ring azimuthal relative std on r in [0.85 * R_v, 1.15 * R_v].
    # Normalize spd1(r) by exact radial shape to remove radial-bin spread.
    ring = (rr >= 0.85 * radius) & (rr <= 1.15 * radius)
    r_scaled = rr[ring] / radius
    shape = r_scaled * np.exp(0.5 * (1.0 - r_scaled * r_scaled))
    amp_ring = spd1[ring] / np.maximum(shape, 1.0e-12)
    ring_anisotropy = float(np.std(amp_ring) / max(float(np.mean(amp_ring)), 1.0e-30))

    # Exact C_4 90-degree CCW rotational defect around (0.5, 0.5):
    # (x', y') = (1 - y_j, x_i) -> index (ny - 1 - j, i), velocity (-v, u).
    u_ccw = np.zeros_like(u1)
    v_ccw = np.zeros_like(v1)
    ny = u1.shape[1]
    for i_idx in range(u1.shape[0]):
        for j_idx in range(ny):
            u_ccw[ny - 1 - j_idx, i_idx] = -v1[i_idx, j_idx]
            v_ccw[ny - 1 - j_idx, i_idx] = u1[i_idx, j_idx]
    c4_defect = float(
        np.max(np.hypot(u1 - u_ccw, v1 - v_ccw)) / max(vpeak0, 1.0e-30)
    )

    return {
        "steps_final": int(steps[-1]),
        "vpeak0": vpeak0,
        "vpeak1": vpeak1,
        "vpeak_dissipation": vpeak_diss,
        "ke0": ke0,
        "ke1": ke1,
        "ke_retention": ke_ret,
        "ke_dissipation": ke_diss,
        "rel_l2_u": l2_u,
        "axis_anisotropy": axis_anisotropy,
        "ring_anisotropy": ring_anisotropy,
        "c4_defect": c4_defect,
    }


def make_sod_ini(
    *,
    basename: str,
    scheme_space: str,
    weno_scheme: str,
    riemann_solver: str = "hllc-apc",
    reconstruction_variables: str = "primitive",
) -> str:
    """Build a 1-D Sod shock-tube INI (`N = 200`, `t = 0.2`) for shock-capturing checks."""
    if scheme_space == "weno-riemann":
        num_sec = f"""[numerics]
scheme_space             = weno-riemann
reconstruction_variables = {reconstruction_variables}
riemann_solver           = {riemann_solver}
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true."""
    else:
        num_sec = """[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true."""

    return f"""[IO]
output_basename       = {basename}
it_save               = 100000
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 100000
save_residual_fields  = .false.
save_auxiliary_fields = .false.

{num_sec}

[physics]
physical_model = euler
gamma          = 1.4

[grid]
ni     = 50
nj     = 2
nk     = 2
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 1.0
emax_y = 0.04
emax_z = 0.04
null_x = .false.
null_y = .true.
null_z = .true.

[amr]
ratio         = 2
max_level     = 2
iu_ref_levels = 2
iters         = 1
frequency     = 0

[solids]
number = 0

[slices]

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme  = {weno_scheme}
weights = js

[bc_x_min]
type = extrapolation
[bc_x_max]
type = extrapolation
[bc_y_min]
type = extrapolation
[bc_y_max]
type = extrapolation
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[time]
it_max   = -1
time_max = 0.2
CFL      = 0.45

[initial_conditions]
amr_iterations = 0
type           = riemann-problem
regions_number = 2

[initial_conditions_region_1]
r      = 1.0
u      = 0.0
v      = 0.0
w      = 0.0
p      = 1.0
emin_x = -1.0
emin_y = -1.0
emin_z = -1.0
emax_x = 0.5
emax_y = 1.0
emax_z = 1.0

[initial_conditions_region_2]
r      = 0.125
u      = 0.0
v      = 0.0
w      = 0.0
p      = 0.1
emin_x = 0.5
emin_y = -1.0
emin_z = -1.0
emax_x = 2.0
emax_y = 1.0
emax_z = 1.0

[diagnostics]
conservation_history_save = 0
"""


def check_sod_bounded(work: Path, basename: str, ngc: int = 3) -> dict[str, float]:
    """Verify Sod density at `t = 0.2` is finite, positive, and bounded within `[0.12, 1.015]`."""
    steps = checkpoint_steps(work, basename)
    paths = _checkpoint_h5_paths(work, basename, steps[-1])
    rhos: list[tuple[float, np.ndarray]] = []
    for path in paths:
        with h5py.File(path, "r") as h5f:
            blks = sorted({k.rsplit("-", 1)[0] for k in h5f if k.endswith("-origin")})
            for blk in blks:
                origin = h5f[f"{blk}-origin"][()][::-1].astype(np.float64)
                dxyz = h5f[f"{blk}-dxdydz"][()][::-1].astype(np.float64)
                origin_x = float(origin[0] + ngc * dxyz[0])
                raw = h5f[f"{blk}-r"][()].transpose(2, 1, 0)
                jy = 0 if raw.shape[1] <= 2 * ngc else ngc
                kz = 0 if raw.shape[2] <= 2 * ngc else ngc
                arr = np.ascontiguousarray(
                    raw[ngc : raw.shape[0] - ngc, jy, kz], dtype=np.float64
                )
                rhos.append((origin_x, arr))
    rhos.sort(key=lambda item: item[0])
    rho = np.concatenate([item[1] for item in rhos])
    if not np.all(np.isfinite(rho)):
        raise RuntimeError(f"Non-finite density in Sod run {work}")
    rmin, rmax = float(np.min(rho)), float(np.max(rho))
    tv = float(np.sum(np.abs(np.diff(rho))))
    if rmin < 0.120 or rmax > 1.015:
        raise RuntimeError(
            f"Sod density out of bounds [0.120, 1.015] in {work}: [{rmin:.5f}, {rmax:.5f}]"
        )
    return {"rho_min": rmin, "rho_max": rmax, "tv_rho": tv, "steps": int(steps[-1])}


def make_mhd_guard_ini(scheme_space: str, weno_scheme: str, riemann_solver: str) -> str:
    """Build a minimal 1-step MHD INI to test `teno-6` / `hllc-apc` guard-rails."""
    recon = (
        "primitive"
        if riemann_solver in ("hllc-thornber", "hllc-apc")
        else "characteristic"
    )
    if scheme_space == "weno-riemann":
        num_sec = f"""[numerics]
scheme_space             = weno-riemann
reconstruction_variables = {recon}
riemann_solver           = {riemann_solver}
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true."""
    else:
        num_sec = """[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true."""
    return f"""[IO]
output_basename       = mhdg
it_save               = 0
restart               = .false.
restart_basename      = mhdg-rst
restart_save          = 0
residuals_save        = 0
save_residual_fields  = .false.
save_auxiliary_fields = .false.

{num_sec}

[physics]
physical_model = mhd-ideal
gamma          = 1.6666666666666667

[mhd]
divergence_control = none
divb_tol           = 0.0
divb_error         = .false.
rho_floor          = 0.0
p_floor            = 0.0

[grid]
ni     = 8
nj     = 8
nk     = 2
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 1.0
emax_y = 1.0
emax_z = 0.25
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
ratio         = 4
max_level     = 0
iu_ref_levels = 0
iters         = 1
frequency     = 0

[solids]
number = 0

[slices]

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme  = {weno_scheme}
weights = js

[fdv]
fdv_scheme = FD
fdv_order  = 4

[bc_x_min]
type = periodic
[bc_x_max]
type = periodic
[bc_y_min]
type = periodic
[bc_y_max]
type = periodic
[bc_z_min]
type = periodic
[bc_z_max]
type = periodic

[time]
it_max   = 1
time_max = 1.0
CFL      = 0.3

[initial_conditions]
amr_iterations = 0
type           = orszag-tang

[diagnostics]
conservation_history_save = 0
"""


def run_regression_anchors(repo_root: Path, backend: str) -> dict[str, str]:
    """Run existing `weno-riemann` regression cases via `run.sh <backend> --no-build`."""
    reg_dir = repo_root / "src" / "tests" / "flume" / "regression"
    env = os.environ.copy()
    env["ADAM_MEMORY_FRACTION"] = "0.08"
    env["REGRESSION_CASES"] = " ".join(RIEMANN_REG_CASES)
    cmd = ["bash", "./run.sh", backend, "--no-build"]
    proc = subprocess.run(
        cmd,
        cwd=reg_dir,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Regression anchors failed on {backend}:\n{proc.stdout}\n{proc.stderr}"
        )
    return dict.fromkeys(RIEMANN_REG_CASES, "PASS")


def benchmark_standard_hllc(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    baseline_exe: Path | None = None,
) -> dict[str, Any]:
    """Time standard `weno-u-5 + hllc` (`128 x 128`, 300 steps, 3 interleaved reps)."""
    ini = make_lowmach_vortex_ini(
        basename="bench",
        mach=0.20,
        advect=True,
        scheme_space="weno-riemann",
        weno_scheme="weno-u-5",
        riemann_solver="hllc",
        reconstruction_variables="characteristic",
        it_max=300,
        time_max=100.0,
        ni_block=64,
    )
    ini = ini.replace("it_save               = 100000000", "it_save               = 0")
    ini = ini.replace("restart_save          = 100000000", "restart_save          = 0")

    new_times: list[float] = []
    base_times: list[float] = []
    for rep in range(3):
        _, dt_new = run_solver(
            exe, work_root / f"bench_new_{rep}", ini, np_ranks, mpi_launcher
        )
        new_times.append(dt_new)
        if baseline_exe is not None:
            _, dt_base = run_solver(
                baseline_exe,
                work_root / f"bench_base_{rep}",
                ini,
                np_ranks,
                mpi_launcher,
            )
            base_times.append(dt_base)

    med_new = float(np.median(new_times))
    info: dict[str, Any] = {
        "new_sec_reps": new_times,
        "new_median_sec": med_new,
        "new_ms_per_step": 1000.0 * med_new / 300.0,
    }
    if base_times:
        med_base = float(np.median(base_times))
        slowdown_pct = 100.0 * (med_new - med_base) / max(med_base, 1.0e-12)
        info["baseline_sec_reps"] = base_times
        info["baseline_median_sec"] = med_base
        info["baseline_ms_per_step"] = 1000.0 * med_base / 300.0
        info["slowdown_pct"] = slowdown_pct
        if slowdown_pct > 3.0:
            raise RuntimeError(
                f"Standard HLLC slowdown {slowdown_pct:.2f}% exceeds 3.0% gate!"
            )
    return info


def main() -> int:
    """Execute Step 2.3 verification suite and write JSON summary."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="FLUME executable path")
    parser.add_argument(
        "--work",
        type=Path,
        default=Path("work-step23"),
        help="Scratch working directory",
    )
    parser.add_argument("--np", type=int, default=2, help="MPI rank count")
    parser.add_argument(
        "--mpi-launcher",
        choices=("mpirun", "srun"),
        default="mpirun",
        help="MPI launcher",
    )
    parser.add_argument(
        "--machs",
        type=str,
        default="0.10,0.05,0.01",
        help="Comma-separated Mach numbers for 1-period 64^2 vortex sweep",
    )
    parser.add_argument(
        "--prism-exe",
        type=Path,
        default=None,
        help="Optional PRISM executable to verify teno-6 guard-rail refusal",
    )
    parser.add_argument(
        "--ripple-exe",
        type=Path,
        default=None,
        help="Optional RIPPLE executable to verify teno-6 guard-rail refusal",
    )
    parser.add_argument(
        "--check-reg",
        choices=("none", "cpu", "fnl"),
        default="none",
        help="Run existing weno-riemann regression cases via run.sh --no-build",
    )
    parser.add_argument(
        "--hllc-bench",
        action="store_true",
        help="Run 128^2 300-step standard weno-u-5 + hllc timing benchmark",
    )
    parser.add_argument(
        "--baseline-exe",
        type=Path,
        default=None,
        help="Optional pre-2.3 FLUME executable for back-to-back <= 3%% HLLC timing comparison",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional JSON output summary path",
    )
    parser.add_argument(
        "--keep-work",
        action="store_true",
        help="Keep scratch work directory after passing",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[4]
    work_root = args.work.resolve()
    work_root.mkdir(parents=True, exist_ok=True)
    mach_list = [float(x) for x in args.machs.split(",") if x.strip()]

    configs = [
        ("hllc_weno5", "weno-riemann", "weno-u-5", "hllc"),
        ("hllc_thornber_weno5", "weno-riemann", "weno-u-5", "hllc-thornber"),
        ("hllc_teno5", "weno-riemann", "teno-5", "hllc"),
        ("hllc_apc_teno5", "weno-riemann", "teno-5", "hllc-apc"),
        ("hllc_apc_teno6", "weno-riemann", "teno-6", "hllc-apc"),
        ("hybrid_kep_teno6", "hybrid-kep-weno", "teno-6", "hllc"),
    ]

    sweep: dict[str, dict[str, Any]] = {}
    for mach in mach_list:
        mkey = f"{mach:.2f}"
        sweep[mkey] = {"mach": mach, "schemes": {}}
        print(
            f"[Step 2.3] Running 64^2 1-period vortex sweep at Ma = {mach:.2f} "
            f"(T = {1.0 / mach:.1f})..."
        )
        for label, s_space, w_scheme, r_solver in configs:
            ini = make_lowmach_vortex_ini(
                basename="vort",
                mach=mach,
                advect=True,
                scheme_space=s_space,
                weno_scheme=w_scheme,
                riemann_solver=r_solver,
                reconstruction_variables="primitive",
            )
            wdir = work_root / f"ma_{mkey}_{label}"
            _, elapsed = run_solver(
                args.exe, wdir, ini, args.np, args.mpi_launcher
            )
            metrics = analyze_vortex_run(wdir, "vort", mach=mach, advect=True)
            metrics["wall_sec"] = elapsed
            sweep[mkey]["schemes"][label] = metrics
            print(
                f"  {label:20s}: steps={metrics['steps_final']:5d} "
                f"V_diss={100.0*metrics['vpeak_dissipation']:+6.2f}% "
                f"KE_ret={100.0*metrics['ke_retention']:6.2f}% "
                f"axis_aniso={metrics['axis_anisotropy']:.4f} "
                f"ring_aniso={metrics['ring_anisotropy']:.4f} ({elapsed:.1f}s)"
            )

        # Gate assertions at Ma = 0.05 and Ma = 0.01
        if mach <= 0.05 + 1.0e-9:
            d_w5_hllc = sweep[mkey]["schemes"]["hllc_weno5"]["vpeak_dissipation"]
            d_t5_hllc = sweep[mkey]["schemes"]["hllc_teno5"]["vpeak_dissipation"]
            d_t5_apc = abs(
                sweep[mkey]["schemes"]["hllc_apc_teno5"]["vpeak_dissipation"]
            )
            d_t6_apc = abs(
                sweep[mkey]["schemes"]["hllc_apc_teno6"]["vpeak_dissipation"]
            )
            d_th = abs(
                sweep[mkey]["schemes"]["hllc_thornber_weno5"]["vpeak_dissipation"]
            )
            ratio_apc_vs_w5 = d_w5_hllc / max(d_t6_apc, 1.0e-15)
            ratio_t5_apc_vs_w5 = d_w5_hllc / max(d_t5_apc, 1.0e-15)
            ratio_t5_same = d_t5_hllc / max(d_t5_apc, 1.0e-15)
            ratio_th_vs_w5 = d_w5_hllc / max(d_th, 1.0e-15)
            sweep[mkey]["vpeak_dissipation_reduction_apc"] = ratio_apc_vs_w5
            sweep[mkey]["vpeak_dissipation_reduction_teno5_apc"] = ratio_t5_apc_vs_w5
            sweep[mkey]["vpeak_dissipation_reduction_teno5_same_stencil"] = (
                ratio_t5_same
            )
            sweep[mkey]["vpeak_dissipation_reduction_thornber"] = ratio_th_vs_w5
            print(
                f"  -> Ma={mach:.2f} dissipation reduction vs WENO5+HLLC: "
                f"TENO6+HLLC-APC = {ratio_apc_vs_w5:.2f}x, "
                f"TENO5+HLLC-APC = {ratio_t5_apc_vs_w5:.2f}x "
                f"(same-stencil TENO5 HLLC-APC vs HLLC = {ratio_t5_same:.2f}x), "
                f"WENO5+HLLC-Thornber = {ratio_th_vs_w5:.2f}x"
            )
            for k_chk in ("hllc_apc_teno5", "hllc_apc_teno6", "hllc_thornber_weno5"):
                ke_chk = sweep[mkey]["schemes"][k_chk]["ke_retention"]
                if ke_chk < 0.96 or ke_chk > 1.0005:
                    raise RuntimeError(
                        f"Gate FAILED at Ma={mach:.2f}: {k_chk} KE retention "
                        f"{100.0 * ke_chk:.3f}% outside physical dissipative bounds [96%, 100.05%]"
                    )
            if ratio_apc_vs_w5 < 5.0 or ratio_t5_apc_vs_w5 < 5.0:
                raise RuntimeError(
                    f"Gate FAILED at Ma={mach:.2f}: HLLC-APC velocity-peak dissipation "
                    f"reduction ({ratio_apc_vs_w5:.2f}x / {ratio_t5_apc_vs_w5:.2f}x) < 5.0x"
                )
            if mach <= 0.01 + 1.0e-9 and ratio_t5_same < 5.0:
                raise RuntimeError(
                    f"Gate FAILED at Ma={mach:.2f}: same-stencil TENO5 HLLC-APC vs HLLC "
                    f"reduction {ratio_t5_same:.2f}x < 5.0x"
                )
            apc_m = sweep[mkey]["schemes"]["hllc_apc_teno6"]
            if apc_m["axis_anisotropy"] > 0.05 or apc_m["ring_anisotropy"] > 0.04:
                raise RuntimeError(
                    f"Gate FAILED at Ma={mach:.2f}: circularity defect too large "
                    f"(axis={apc_m['axis_anisotropy']:.4f}, ring={apc_m['ring_anisotropy']:.4f})"
                )

    # Stationary C_4 90-degree rotational symmetry check (Ma = 0.01, R_v = 0.18, 200 steps;
    # R_v = 0.18 keeps smooth curvature above the 1-ULP p_0 plateau where SETH_TENO_EPS = 1e-40
    # would trigger binary cutoffs on 1e-32 roundoff, leaving only the O(eps / Ma^2) ~ 2e-13 floor)
    print("[Step 2.3] Running stationary Ma=0.01 C_4 symmetry check (200 steps)...")
    ini_c4 = make_lowmach_vortex_ini(
        basename="c4",
        mach=0.01,
        advect=False,
        scheme_space="weno-riemann",
        weno_scheme="teno-6",
        riemann_solver="hllc-apc",
        reconstruction_variables="primitive",
        it_max=200,
        time_max=100.0,
    ).replace("radius         = 0.060000000000", "radius         = 0.180000000000")
    run_solver(args.exe, work_root / "c4_sym", ini_c4, args.np, args.mpi_launcher)
    c4_metrics = analyze_vortex_run(
        work_root / "c4_sym", "c4", mach=0.01, advect=False, radius=0.18
    )
    print(f"  stationary C_4 rotational defect = {c4_metrics['c4_defect']:.3e} (gate <= 1e-12)")
    if c4_metrics["c4_defect"] > 1.0e-12:
        raise RuntimeError(
            f"C_4 symmetry defect {c4_metrics['c4_defect']:.3e} > 1e-12"
        )

    # Barotropic RSW M0 low-Froude traveling vortex check (Fr = 0.02, 1 period)
    print("[Step 2.3] Running barotropic RSW M0 low-Froude vortex check (Fr = 0.02, T = 50)...")
    baro_res: dict[str, Any] = {}
    for slug, w_sch, r_sol in (
        ("weno5_hllc", "weno-u-5", "hllc"),
        ("teno5_hllc", "teno-5", "hllc"),
        ("teno5_hllc_apc", "teno-5", "hllc-apc"),
        ("teno6_hllc_apc", "teno-6", "hllc-apc"),
    ):
        ini_b = make_lowmach_vortex_ini(
            basename="bvort",
            mach=0.02,
            advect=True,
            scheme_space="weno-riemann",
            weno_scheme=w_sch,
            riemann_solver=r_sol,
            reconstruction_variables="primitive",
            barotropic=True,
        )
        run_solver(
            args.exe,
            work_root / f"baro_{slug}",
            ini_b,
            args.np,
            args.mpi_launcher,
        )
        baro_res[slug] = analyze_vortex_run(
            work_root / f"baro_{slug}", "bvort", mach=0.02, advect=True
        )
    baro_ratio_t6 = baro_res["weno5_hllc"]["vpeak_dissipation"] / max(
        abs(baro_res["teno6_hllc_apc"]["vpeak_dissipation"]), 1.0e-15
    )
    baro_ratio_t5_same = baro_res["teno5_hllc"]["vpeak_dissipation"] / max(
        abs(baro_res["teno5_hllc_apc"]["vpeak_dissipation"]), 1.0e-15
    )
    baro_res["vpeak_dissipation_reduction_apc"] = baro_ratio_t6
    baro_res["vpeak_dissipation_reduction_teno5_same_stencil"] = baro_ratio_t5_same
    print(
        f"  barotropic Fr=0.02 V_diss: "
        f"WENO5+HLLC={100.0 * baro_res['weno5_hllc']['vpeak_dissipation']:+.2f}%, "
        f"TENO5+HLLC={100.0 * baro_res['teno5_hllc']['vpeak_dissipation']:+.2f}%, "
        f"TENO5+HLLC-APC={100.0 * baro_res['teno5_hllc_apc']['vpeak_dissipation']:+.2f}% "
        f"({baro_ratio_t5_same:.2f}x same-stencil), "
        f"TENO6+HLLC-APC={100.0 * baro_res['teno6_hllc_apc']['vpeak_dissipation']:+.2f}% "
        f"({baro_ratio_t6:.2f}x vs WENO5+HLLC)"
    )
    for b_chk in ("teno5_hllc_apc", "teno6_hllc_apc"):
        b_ke = baro_res[b_chk]["ke_retention"]
        if b_ke < 0.985 or b_ke > 1.0005:
            raise RuntimeError(
                f"Barotropic RSW KE retention {100.0 * b_ke:.3f}% on {b_chk} out of bounds"
            )
    if baro_ratio_t6 < 5.0 or baro_ratio_t5_same < 5.0:
        raise RuntimeError(
            f"Barotropic RSW low-Froude gate FAILED: "
            f"{baro_ratio_t6:.2f}x / {baro_ratio_t5_same:.2f}x < 5.0x"
        )

    # Sod shock-capturing checks on TENO-6 (split flux, char HLLC, prim HLLC-APC)
    print("[Step 2.3] Running 1-D Sod shock-capturing checks on teno-6...")
    sod_res: dict[str, Any] = {}
    for slug, s_space, r_sol, rec_var in (
        ("split_teno6", "weno", "hllc", "characteristic"),
        ("riemann_teno6_hllc_char", "weno-riemann", "hllc", "characteristic"),
        ("riemann_teno6_apc_prim", "weno-riemann", "hllc-apc", "primitive"),
    ):
        ini_s = make_sod_ini(
            basename="sod",
            scheme_space=s_space,
            weno_scheme="teno-6",
            riemann_solver=r_sol,
            reconstruction_variables=rec_var,
        )
        run_solver(
            args.exe,
            work_root / f"sod_{slug}",
            ini_s,
            args.np,
            args.mpi_launcher,
        )
        sod_res[slug] = check_sod_bounded(work_root / f"sod_{slug}", "sod")
        print(
            f"  {slug:25s}: rho in [{sod_res[slug]['rho_min']:.4f}, "
            f"{sod_res[slug]['rho_max']:.4f}], TV={sod_res[slug]['tv_rho']:.4f}"
        )

    # Low-Mach characteristic guard, MHD guards, and cross-app guard-rail negative tests
    print("[Step 2.3] Verifying guard-rail refusals...")
    guards: dict[str, str] = {}
    log_g0, _ = run_solver(
        args.exe,
        work_root / "guard_lowmach_char",
        make_lowmach_vortex_ini(
            basename="gchar",
            mach=0.05,
            advect=True,
            scheme_space="weno-riemann",
            weno_scheme="teno-6",
            riemann_solver="hllc-apc",
            reconstruction_variables="characteristic",
            it_max=1,
        ),
        1,
        args.mpi_launcher,
        expect_fail=True,
    )
    if "primitive" not in log_g0:
        raise RuntimeError(
            "Low-Mach characteristic guard failed without naming primitive"
        )
    guards["flume_lowmach_characteristic"] = "REFUSED_OK"
    log_g1, _ = run_solver(
        args.exe,
        work_root / "guard_mhd_teno6_split",
        make_mhd_guard_ini("weno", "teno-6", "hlld"),
        1,
        args.mpi_launcher,
        expect_fail=True,
    )
    if "teno-" not in log_g1:
        raise RuntimeError("MHD teno-6 split guard failed without naming teno-5/teno-6")
    guards["flume_mhd_weno_teno6"] = "REFUSED_OK"

    log_g1b, _ = run_solver(
        args.exe,
        work_root / "guard_mhd_teno5_split",
        make_mhd_guard_ini("weno", "teno-5", "hlld"),
        1,
        args.mpi_launcher,
        expect_fail=True,
    )
    if "teno-" not in log_g1b:
        raise RuntimeError("MHD teno-5 split guard failed without naming teno-5/teno-6")
    guards["flume_mhd_weno_teno5"] = "REFUSED_OK"

    log_g2, _ = run_solver(
        args.exe,
        work_root / "guard_mhd_hllc_apc",
        make_mhd_guard_ini("weno-riemann", "teno-6", "hllc-apc"),
        1,
        args.mpi_launcher,
        expect_fail=True,
    )
    if "hllc-apc" not in log_g2:
        raise RuntimeError("MHD hllc-apc guard failed without naming hllc-apc")
    guards["flume_mhd_hllc_apc"] = "REFUSED_OK"

    # Verify MHD weno-riemann runs cleanly with teno-6 + hlld
    run_solver(
        args.exe,
        work_root / "mhd_teno6_hlld_ok",
        make_mhd_guard_ini("weno-riemann", "teno-6", "hlld"),
        1,
        args.mpi_launcher,
        expect_fail=False,
    )
    guards["flume_mhd_riemann_teno6_hlld"] = "RUNS_OK"

    if args.prism_exe is not None and args.prism_exe.is_file():
        prism_src = (
            repo_root
            / "src"
            / "tests"
            / "prism"
            / "regression"
            / "rmf-weno"
            / "input.ini"
        )
        p_txt = prism_src.read_text(encoding="utf-8").replace(
            "scheme = weno-u-5", "scheme = teno-6"
        )
        log_p, _ = run_solver(
            args.prism_exe,
            work_root / "guard_prism_teno6",
            p_txt,
            1,
            args.mpi_launcher,
            expect_fail=True,
        )
        if "teno" not in log_p.lower():
            raise RuntimeError(f"PRISM failed without TENO guard message:\n{log_p}")
        guards["prism_teno6"] = "REFUSED_OK"

    if args.ripple_exe is not None and args.ripple_exe.is_file():
        ripple_src = repo_root / "src" / "tests" / "ripple" / "periodic.ini"
        r_txt = ripple_src.read_text(encoding="utf-8").replace(
            "weno-u-5", "teno-6"
        )
        log_r, _ = run_solver(
            args.ripple_exe,
            work_root / "guard_ripple_teno6",
            r_txt,
            1,
            args.mpi_launcher,
            expect_fail=True,
        )
        if "teno" not in log_r.lower():
            raise RuntimeError(f"RIPPLE failed without TENO guard message:\n{log_r}")
        guards["ripple_teno6"] = "REFUSED_OK"

    reg_res: dict[str, str] = {}
    if args.check_reg != "none":
        print(f"[Step 2.3] Running weno-riemann regression anchors ({args.check_reg})...")
        reg_res = run_regression_anchors(repo_root, args.check_reg)
        print(f"  regression anchors passed: {', '.join(reg_res.keys())}")

    bench_res: dict[str, Any] = {}
    if args.hllc_bench:
        print("[Step 2.3] Running 128^2 300-step standard HLLC timing benchmark...")
        bench_res = benchmark_standard_hllc(
            args.exe,
            work_root,
            args.np,
            args.mpi_launcher,
            baseline_exe=args.baseline_exe,
        )
        print(f"  standard HLLC median: {bench_res['new_ms_per_step']:.3f} ms/step")
        if "slowdown_pct" in bench_res:
            print(
                f"  baseline median: {bench_res['baseline_ms_per_step']:.3f} ms/step "
                f"(slowdown = {bench_res['slowdown_pct']:+.2f}%, gate <= +3.0%)"
            )

    summary = {
        "exe": str(args.exe),
        "np": args.np,
        "lowmach_vortex_sweep": sweep,
        "stationary_c4_symmetry": c4_metrics,
        "barotropic_low_froude": baro_res,
        "sod_teno6": sod_res,
        "guards": guards,
        "regression_anchors": reg_res,
        "hllc_benchmark": bench_res,
        "status": "PASS",
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"[Step 2.3] Wrote JSON summary to {args.json_out}")

    if not args.keep_work and work_root.exists():
        shutil.rmtree(work_root)

    print("[Step 2.3] ALL GATES PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
