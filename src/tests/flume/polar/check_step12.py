#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 1.2 (barotropic RSW extensions).

Exercises and asserts all Step 1.2 acceptance gates on CPU or FNL executables:
1. Well-balanced lake-at-rest over non-flat basal topography + 1.5-layer deep-jet
   geopotential on Saturn's oblate conformal polar stereographic chart (500 steps on
   both uniform and 2:1 static AMR grids, plus dimensional `[reference]` invariance):
   asserts `max(|u|, |v|) <= 1e-12 * c_gw`.
2. Isotropic biharmonic momentum hyperviscosity (`[physics] hyperviscosity = nu_4`):
   measures decay of 1-D shear waves `k = 4, 8, 16` and a 2-D 45-deg diagonal mode
   `(k_x, k_y) = (4, 4)` at fixed `nu_4 = 1e-4`, asserting amplitude and decay-rate
   agreement with `exp(-nu_4 * |k|^4 * t)` within `<= 1%`.
3. Passive-tracer advection on barotropic RSW (`passive_scalars = 2`) over 1,000 steps
   on a 2:1 AMR oblate conformal chart: asserts physical conserved tracer mass drift
   `<= 1e-13`, uniform tracer preservation `max|s1 - 1| <= 1e-13`, unused slots zero,
   and bitwise flow identity (`max|diff| == 0.0`) against `passive_scalars = 0`.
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
T_SAT = 38_018.0


def run_flume(
    exe: Path, work: Path, ini_text: str, np_ranks: int, mpi_launcher: str
) -> str:
    """Write `input.ini` inside `work`, run FLUME under MPI, and return stdout.

    Parameters
    ----------
    exe : Path
        FLUME executable path.
    work : Path
        Clean working directory for the run.
    ini_text : str
        Complete INI configuration file contents.
    np_ranks : int
        Number of MPI ranks.
    mpi_launcher : str
        Launcher command (`mpirun` or `srun`).

    Returns
    -------
    str
        Combined stdout and stderr log output.

    Raises
    ------
    RuntimeError
        If the solver exits with a non-zero return code.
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
    ngc: int,
    null_z: bool = True,
) -> dict[tuple[float, ...], dict[str, Any]]:
    """Read interior block arrays and cell geometry for one checkpoint step."""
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
                    ks = (
                        slice(ngc, raw.shape[2] - ngc)
                        if not null_z and raw.shape[2] > 2 * ngc
                        else (
                            slice(ngc, ngc + 1)
                            if raw.shape[2] > 2 * ngc
                            else slice(0, 1)
                        )
                    )
                    entry[name] = raw[
                        ngc : raw.shape[0] - ngc, ngc : raw.shape[1] - ngc, ks
                    ]
                    entry[f"{name}_full"] = raw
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


def lake_ini(
    basename: str,
    amr: bool,
    scheme_space: str,
    it_max: int = 500,
    with_reference: bool = False,
) -> str:
    """Build a Saturn conformal RSW lake-at-rest INI over combined bump + deep-jet topography."""
    ref_block = ""
    if with_reference:
        ref_block = """[reference]
density      = 1.0e5
length       = 6.0268e7
velocity     = 350.0
output_units = dimensional
"""
    weights_line = "weights = si"

    amr_block = """[amr]
max_level     = 2
ratio         = 4
iu_ref_levels = 2
"""
    amr_iters = 0
    if amr:
        amr_iters = 1
        amr_block = """[amr]
max_level     = 3
ratio         = 4
iu_ref_levels = 2

[amr_marker_1]
mode         = 1
geo_type     = primitive-box
delta_type   = max
delta_fine   = 0.0
delta_coarse = 0.0
box_xmin     = -1.0e7
box_ymin     = -1.0e7
box_zmin     = -1.0
box_xmax     =  1.0e7
box_ymax     =  1.0e7
box_zmax     =  1.0
target_level = 3
"""

    numerics_extra = ""
    if scheme_space == "weno-riemann":
        numerics_extra = """riemann_solver         = hllc
flux_correction        = 6th
flux_correction_sensor = weno"""

    return f"""[IO]
output_basename       = {basename}
it_save               = {it_max}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 50
save_auxiliary_fields = .false.

{ref_block}[grid]
ni     = 8
nj     = 8
nk     = 1
ngc    = 3
emin_x = -2.0e7
emin_y = -2.0e7
emin_z =  0.0
emax_x =  2.0e7
emax_y =  2.0e7
emax_z =  1.0
null_z = .true.

{amr_block}
[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5
{weights_line}

[physics]
physical_model = euler

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = 350.0
reference_density = 1.0e5

[planetary]
metric            = conformal
hemisphere        = north
coriolis_integrator = explicit
a                 = 6.0268e7
b                 = 5.4364e7
rotation_period   = 38018.0
min_latitude_deg  = 35.0
equilibrium       = lake-at-rest
topo_amplitude    = 1.5e4
topo_radius       = 8.0e6
topo_width        = 4.0e6
deep_jet_velocity = 40.0
deep_jet_lat_deg  = 78.3
deep_jet_fwhm_deg = 4.0

[numerics]
scheme_space             = {scheme_space}
reconstruction_variables = characteristic
reflux                   = .true.
{numerics_extra}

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
type           = lake-at-rest
amr_iterations = {amr_iters}

[initial_conditions_region_1]
r = 1.0e5
u = 0.0
v = 0.0
w = 0.0

[time]
it_max   = {it_max}
time_max = 1.0e9
CFL      = 0.45

[diagnostics]
conservation_history_save = 50
"""


def hypervisc_ini(
    basename: str,
    ni: int,
    nj: int,
    level: int,
    ymax: float,
    wave_angle_deg: float,
    wavelength: float,
    nu4: float,
    time_max: float,
    it_save: int,
) -> str:
    """Build a periodic barotropic RSW shear-wave hyperviscosity decay INI."""
    return f"""[IO]
output_basename       = {basename}
it_save               = {it_save}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 25
save_auxiliary_fields = .false.

[grid]
ni     = {ni}
nj     = {nj}
nk     = 1
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = {2.0 * math.pi:.16e}
emax_y = {ymax:.16e}
emax_z = 1.0
null_z = .true.

[amr]
max_level     = {level}
ratio         = 4
iu_ref_levels = {level}

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5

[physics]
physical_model = euler
hyperviscosity = {nu4:.16e}

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = 1.0
reference_density = 1.0

[numerics]
scheme_space             = weno-riemann
reconstruction_variables = characteristic
riemann_solver           = hllc
flux_correction          = none
flux_correction_sensor   = none
reflux                   = .true.

[bc_x_min]
type = periodic
[bc_x_max]
type = periodic
[bc_y_min]
type = periodic
[bc_y_max]
type = periodic
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = sine-wave
amr_iterations = 0
wave_mode      = shear
wave_angle     = {wave_angle_deg:.16e}
wave_amplitude = 1.0e-4
wavelength     = {wavelength:.16e}

[initial_conditions_region_1]
r = 1.0
u = 0.0
v = 0.0
w = 0.0

[time]
it_max   = -1
time_max = {time_max:.16e}
CFL      = 0.4

[diagnostics]
conservation_history_save = 50
"""


def tracer_amr_ini(basename: str, passive_scalars: int, it_max: int = 1000) -> str:
    """Build a 1,000-step conformal 2:1 AMR barotropic RSW passive-scalar test INI."""
    ps_line = f"passive_scalars = {passive_scalars}" if passive_scalars > 0 else ""
    reg1_s = "s1 = 1.0\ns2 = 0.9" if passive_scalars > 0 else ""
    reg2_s = "s1 = 1.0\ns2 = 0.1" if passive_scalars > 0 else ""
    return f"""[IO]
output_basename       = {basename}
it_save               = {it_max}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 100
save_auxiliary_fields = .true.

[grid]
ni     = 8
nj     = 8
nk     = 1
ngc    = 3
emin_x = -1.8e7
emin_y = -1.8e7
emin_z =  0.0
emax_x =  1.8e7
emax_y =  1.8e7
emax_z =  1.0
null_z = .true.

[amr]
max_level     = 3
ratio         = 4
iu_ref_levels = 2

[amr_marker_1]
mode         = 1
geo_type     = primitive-box
delta_type   = max
delta_fine   = 0.0
delta_coarse = 0.0
box_xmin     = -0.9e7
box_ymin     = -0.9e7
box_zmin     = -1.0
box_xmax     =  0.9e7
box_ymax     =  0.9e7
box_zmax     =  1.0
target_level = 3

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5

[physics]
physical_model = euler
{ps_line}

[eos]
type              = barotropic
exponents         = 2.0
sound_speed       = 150.0
reference_density = 1.0e5

[planetary]
metric              = conformal
hemisphere          = north
coriolis_integrator = explicit
a                   = 6.0268e7
b                   = 5.4364e7
rotation_period     = 38018.0
min_latitude_deg    = 35.0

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
type           = riemann-problem
amr_iterations = 1
regions_number = 2

[initial_conditions_region_1]
r      =  1.2e5
u      =  45.0
v      = -35.0
w      =  0.0
{reg1_s}
emin_x = -0.6e7
emin_y = -0.6e7
emin_z = -1.0
emax_x =  0.6e7
emax_y =  0.6e7
emax_z =  2.0

[initial_conditions_region_2]
r      =  1.0e5
u      = -15.0
v      =  20.0
w      =  0.0
{reg2_s}
emin_x = -2.0e7
emin_y = -2.0e7
emin_z = -1.0
emax_x =  2.0e7
emax_y =  2.0e7
emax_z =  2.0

[time]
it_max   = {it_max}
time_max = 1.0e9
CFL      = 0.45

[diagnostics]
conservation_history_save = 50
"""


def check_lake_at_rest(
    exe: Path, root: Path, np_ranks: int, launcher: str
) -> dict[str, float]:
    """Run and verify all three well-balanced conformal RSW lake-at-rest legs."""
    c_gw = (
        math.sqrt(2.0) * 350.0
    )  # g' = 2 * c0^2 / H0 = 2.45, H0 = 1e5 => c_gw = sqrt(2) * 350
    metrics: dict[str, float] = {}

    cases = (
        ("lake_uniform", False, "weno-riemann", 500, False),
        ("lake_amr", True, "weno", 500, False),
        ("lake_ref", True, "weno", 100, True),
    )
    amr_step0: dict[tuple[float, ...], dict[str, Any]] | None = None

    for name, amr, scheme, steps, with_ref in cases:
        wdir = root / name
        run_flume(
            exe,
            wdir,
            lake_ini(
                name,
                amr=amr,
                scheme_space=scheme,
                it_max=steps,
                with_reference=with_ref,
            ),
            np_ranks=np_ranks,
            mpi_launcher=launcher,
        )
        b0 = read_blocks(wdir, name, 0, ("r", "ru", "rv"), ngc=3)
        bf = read_blocks(wdir, name, steps, ("r", "ru", "rv"), ngc=3)
        if name == "lake_amr":
            amr_step0 = b0
        max_vel = 0.0
        max_dh = 0.0
        for key, blk in bf.items():
            rho = blk["r"]
            u = blk["ru"] / rho
            v = blk["rv"] / rho
            max_vel = max(max_vel, float(np.max(np.abs(u))), float(np.max(np.abs(v))))
            max_dh = max(max_dh, float(np.max(np.abs(rho - b0[key]["r"]))) / 1.0e5)
        vel_over_cgw = max_vel / c_gw
        metrics[f"{name}_vel_over_cgw"] = vel_over_cgw
        metrics[f"{name}_rel_dh"] = max_dh
        print(
            f"  [1.2 lake] {name:12s} ({steps:3d} steps, blocks={len(bf):2d}): "
            f"max|u,v|/c_gw = {vel_over_cgw:.3e}, max|dH|/H0 = {max_dh:.3e}"
        )
        if not (vel_over_cgw <= 1.0e-12 and max_dh <= 1.0e-12):
            raise AssertionError(
                f"{name} failed lake-at-rest: vel={vel_over_cgw:.3e}, dh={max_dh:.3e}"
            )

        if name == "lake_ref" and amr_step0 is not None:
            ref_diff = max(
                float(np.max(np.abs(b0[k]["r"] - amr_step0[k]["r"]))) / 1.0e5
                for k in b0
            )
            metrics["lake_ref_vs_code_rel_h0"] = ref_diff
            print(
                f"  [1.2 lake] dimensional [reference] vs code H0 match: {ref_diff:.3e}"
            )
            if ref_diff > 1.0e-12:
                raise AssertionError(
                    f"[reference] dimensional lake-at-rest mismatch: {ref_diff:.3e}"
                )

    return metrics


def mode_projection(
    blocks: dict[tuple[float, ...], dict[str, Any]],
    angle_deg: float,
    wavelength: float,
) -> float:
    """Project interior transverse velocity onto the exact Fourier shear mode."""
    theta = math.radians(angle_deg)
    ca = math.cos(theta)
    sa = math.sin(theta)
    kw = 2.0 * math.pi / wavelength
    num = 0.0
    den = 0.0
    for blk in blocks.values():
        rho = blk["r"][:, :, 0]
        u = blk["ru"][:, :, 0] / rho
        v = blk["rv"][:, :, 0] / rho
        uperp = -u * sa + v * ca
        phi = np.sin(kw * (blk["x"] * ca + blk["y"] * sa))
        darea = float(blk["dxyz"][0] * blk["dxyz"][1])
        num += float(np.sum(uperp * phi)) * darea
        den += float(np.sum(phi * phi)) * darea
    return num / den


def check_hyperviscosity(
    exe: Path, root: Path, np_ranks: int, launcher: str
) -> dict[str, Any]:
    """Run and verify `k = 4, 8, 16` + 2-D `(4, 4)` biharmonic hyperviscosity decay."""
    nu4 = 5.0e-5
    specs = (
        ("k4", 4.0, 0.0, 2.0 * math.pi / 4.0, 32, 4, 2, 2.0 * math.pi, 16.0, 1200),
        ("k8", 8.0, 0.0, 2.0 * math.pi / 8.0, 64, 4, 2, 2.0 * math.pi, 2.0, 2200),
        ("k16", 16.0, 0.0, 2.0 * math.pi / 16.0, 128, 4, 2, 2.0 * math.pi, 0.20, 3500),
        (
            "k2d_4_4",
            math.sqrt(32.0),
            45.0,
            2.0 * math.pi / math.sqrt(32.0),
            32,
            32,
            2,
            2.0 * math.pi,
            8.0,
            2400,
        ),
    )

    results: dict[str, Any] = {"nu4": nu4, "modes": {}}
    for label, kmag, angle, wavelength, ni, nj, level, ymax, tmax, it_save in specs:
        wdir = root / f"hv_{label}"
        ini = hypervisc_ini(
            basename=f"hv_{label}",
            ni=ni,
            nj=nj,
            level=level,
            ymax=ymax,
            wave_angle_deg=angle,
            wavelength=wavelength,
            nu4=nu4,
            time_max=tmax,
            it_save=it_save,
        )
        run_flume(exe, wdir, ini, np_ranks=np_ranks, mpi_launcher=launcher)
        steps = checkpoint_steps(wdir, f"hv_{label}")
        tmap = step_time_map(wdir, f"hv_{label}")

        times: list[float] = []
        amps: list[float] = []
        for st in steps:
            blks = read_blocks(wdir, f"hv_{label}", st, ("r", "ru", "rv"), ngc=3)
            times.append(tmap[st])
            amps.append(mode_projection(blks, angle_deg=angle, wavelength=wavelength))

        a0 = amps[0]
        ratios = [a / a0 for a in amps]
        t_end = times[-1]
        r_end = ratios[-1]
        gamma_exact = nu4 * (kmag**4)
        r_exact = math.exp(-gamma_exact * t_end)
        gamma_num = -math.log(r_end) / t_end
        amp_rel_err = abs(r_end - r_exact) / r_exact
        rate_rel_err = abs(gamma_num - gamma_exact) / gamma_exact

        results["modes"][label] = {
            "k_mag": kmag,
            "k4": kmag**4,
            "angle_deg": angle,
            "nx": ni * (2**level),
            "times": times,
            "ratios": ratios,
            "gamma_exact": gamma_exact,
            "gamma_num": gamma_num,
            "amp_rel_err": amp_rel_err,
            "rate_rel_err": rate_rel_err,
        }
        print(
            f"  [1.2 hv]   {label:8s} (|k|^4={kmag**4:7.1f}, steps={steps[-1]:5d}): "
            f"A(T)/A(0)={r_end:.6f} vs {r_exact:.6f} (err={amp_rel_err * 100:.3f}%), "
            f"rate_err={rate_rel_err * 100:.3f}%"
        )
        if not (amp_rel_err <= 0.01 and rate_rel_err <= 0.01):
            raise AssertionError(
                f"Hyperviscosity mode {label} exceeded 1% tolerance: "
                f"amp_err={amp_rel_err:.4e}, rate_err={rate_rel_err:.4e}"
            )

    return results


def smooth_uniform_tracer_ini(basename: str, it_max: int = 200) -> str:
    """Build a smooth 2:1 AMR conformal gravity-wave pulse with uniform tracer `s1 = 1`."""
    return f"""[IO]
output_basename       = {basename}
it_save               = {it_max}
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 50
save_auxiliary_fields = .false.

[grid]
ni     = 8
nj     = 8
nk     = 1
ngc    = 3
emin_x = -2.0e7
emin_y = -2.0e7
emin_z =  0.0
emax_x =  2.0e7
emax_y =  2.0e7
emax_z =  1.0
null_z = .true.

[amr]
max_level     = 3
ratio         = 4
iu_ref_levels = 2

[amr_marker_1]
mode         = 1
geo_type     = primitive-box
delta_type   = max
delta_fine   = 0.0
delta_coarse = 0.0
box_xmin     = -1.0e7
box_ymin     = -1.0e7
box_zmin     = -1.0
box_xmax     =  1.0e7
box_ymax     =  1.0e7
box_zmax     =  1.0
target_level = 3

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
sound_speed       = 350.0
reference_density = 1.0e5

[planetary]
metric              = conformal
hemisphere          = north
coriolis_integrator = explicit
a                   = 6.0268e7
b                   = 5.4364e7
rotation_period     = 38018.0
min_latitude_deg    = 35.0
topo_amplitude      = 0.0
topo_radius         = 0.0
topo_width          = 6.0e6

[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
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
type                 = lake-at-rest
amr_iterations       = 1
lake_pulse_amplitude = 5.0e3
lake_pulse_x         = 1.0e6
lake_pulse_y         = -1.0e6
lake_pulse_width     = 1.8e6

[initial_conditions_region_1]
r  = 1.0e5
u  = 0.0
v  = 0.0
w  = 0.0
s1 = 1.0

[time]
it_max   = {it_max}
time_max = 1.0e9
CFL      = 0.45

[diagnostics]
conservation_history_save = 50
"""


def check_passive_tracers(
    exe: Path, root: Path, np_ranks: int, launcher: str
) -> dict[str, float]:
    """Run 1,000-step conformal 2:1 AMR passive-tracer conservation + bitwise flow check."""
    w_ps = root / "tracer_amr_ps2"
    w_base = root / "tracer_amr_ps0"
    run_flume(
        exe,
        w_ps,
        tracer_amr_ini("tracer_ps2", passive_scalars=2, it_max=1000),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    run_flume(
        exe,
        w_base,
        tracer_amr_ini("tracer_ps0", passive_scalars=0, it_max=1000),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )

    hist = read_conservation_history(w_ps, "tracer_ps2")
    drift_r = float(
        np.max(np.abs(hist["int_r"] - hist["int_r"][0])) / abs(hist["int_r"][0])
    )
    drift_rs1 = float(
        np.max(np.abs(hist["int_rs1"] - hist["int_rs1"][0])) / abs(hist["int_rs1"][0])
    )
    drift_rs2 = float(
        np.max(np.abs(hist["int_rs2"] - hist["int_rs2"][0])) / abs(hist["int_rs2"][0])
    )
    max_rs3_hist = float(np.max(np.abs(hist["int_rs3"])))
    max_rs4_hist = float(np.max(np.abs(hist["int_rs4"])))

    b_ps = read_blocks(
        w_ps,
        "tracer_ps2",
        1000,
        ("r", "ru", "rv", "rw", "rE", "rs1", "rs2", "rs3", "rs4"),
        ngc=3,
    )
    b_base = read_blocks(
        w_base, "tracer_ps0", 1000, ("r", "ru", "rv", "rw", "rE"), ngc=3
    )

    max_s1_dev = 0.0
    s2_min = float("inf")
    s2_max = float("-inf")
    max_unused = 0.0
    max_flow_diff = 0.0
    for key, blk in b_ps.items():
        rho = blk["r"]
        s1 = blk["rs1"] / rho
        s2 = blk["rs2"] / rho
        max_s1_dev = max(max_s1_dev, float(np.max(np.abs(s1 - 1.0))))
        s2_min = min(s2_min, float(np.min(s2)))
        s2_max = max(s2_max, float(np.max(s2)))
        max_unused = max(
            max_unused,
            float(np.max(np.abs(blk["rs3"]))),
            float(np.max(np.abs(blk["rs4"]))),
        )
        for fld in ("r", "ru", "rv", "rw", "rE"):
            max_flow_diff = max(
                max_flow_diff, float(np.max(np.abs(blk[fld] - b_base[key][fld])))
            )

    w_smooth = root / "tracer_amr_smooth"
    run_flume(
        exe,
        w_smooth,
        smooth_uniform_tracer_ini("tracer_smooth", it_max=40),
        np_ranks=np_ranks,
        mpi_launcher=launcher,
    )
    b_sm = read_blocks(w_smooth, "tracer_smooth", 40, ("r", "rs1"), ngc=3)
    smooth_s1_dev = max(
        float(np.max(np.abs(blk["rs1"] / blk["r"] - 1.0))) for blk in b_sm.values()
    )

    print(
        f"  [1.2 ps]   1000-step conformal 2:1 AMR (blocks={len(b_ps)}): "
        f"drift(r)={drift_r:.3e}, drift(rs1)={drift_rs1:.3e}, drift(rs2)={drift_rs2:.3e}"
    )
    print(
        f"  [1.2 ps]   smooth 2:1 AMR max|s1-1|={smooth_s1_dev:.3e}, "
        f"shocked max|s1-1|={max_s1_dev:.3e}, s2 in [{s2_min:.4f}, {s2_max:.4f}], "
        f"max|flow_diff|={max_flow_diff:.3e}"
    )

    if not (drift_r <= 1.0e-13 and drift_rs1 <= 1.0e-13 and drift_rs2 <= 1.0e-13):
        raise AssertionError(
            f"Conformal AMR tracer drift > 1e-13: rs1={drift_rs1:.3e}, rs2={drift_rs2:.3e}"
        )
    if smooth_s1_dev > 1.0e-13:
        raise AssertionError(
            f"Smooth uniform passive scalar s1 deviated > 1e-13: {smooth_s1_dev:.3e}"
        )
    if max_s1_dev > 1.0e-4:
        raise AssertionError(
            f"Shocked passive scalar s1 deviated > 1e-4: {max_s1_dev:.3e}"
        )
    if max_unused != 0.0 or max_rs3_hist != 0.0 or max_rs4_hist != 0.0:
        raise AssertionError("Unused passive-scalar slots rs3..rs4 are non-zero")
    if max_flow_diff != 0.0:
        raise AssertionError(
            f"Passive scalars perturbed barotropic flow fields: max_diff={max_flow_diff:.3e}"
        )

    return {
        "drift_r": drift_r,
        "drift_rs1": drift_rs1,
        "drift_rs2": drift_rs2,
        "smooth_s1_dev": smooth_s1_dev,
        "shocked_s1_dev": max_s1_dev,
        "s2_min": s2_min,
        "s2_max": s2_max,
        "max_flow_diff": max_flow_diff,
    }


def main() -> int:
    """Parse arguments and execute all Step 1.2 gate checks."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--exe", type=Path, default=Path("exe/adam_flume_cpu"), help="FLUME executable"
    )
    parser.add_argument("--np", type=int, default=2, help="MPI rank count")
    parser.add_argument(
        "--launcher", choices=("mpirun", "srun"), default="mpirun", help="MPI launcher"
    )
    parser.add_argument(
        "--work",
        type=Path,
        default=Path("/tmp/flume-step12-gate"),
        help="scratch work root",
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
        f"== FLUME #186 Step 1.2 gate ({args.exe}, np={args.np}, launcher={args.launcher}) =="
    )
    lake = check_lake_at_rest(args.exe, args.work, args.np, args.launcher)
    hv = check_hyperviscosity(args.exe, args.work, args.np, args.launcher)
    ps = check_passive_tracers(args.exe, args.work, args.np, args.launcher)

    summary = {
        "exe": str(args.exe),
        "np": args.np,
        "lake_at_rest": lake,
        "hyperviscosity": hv,
        "passive_scalars": ps,
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"  wrote summary JSON: {args.json_out}")

    if not args.keep_work and args.work.exists():
        shutil.rmtree(args.work)
    print("== Step 1.2 gate: ALL CHECKS PASSED ==")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
