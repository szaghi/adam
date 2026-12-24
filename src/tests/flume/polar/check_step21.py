#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 2.1 (`scheme_space = rsw-ec6`).

Exercises and asserts all Step 2.1 acceptance gates on CPU or FNL executables:
1. Inviscid 2-D shallow-water co-rotating vortex-merging pair over 1,000 steps
   (`96 * 96` periodic multi-block grid, `[eos] type = barotropic, exponents = 2`,
   `runge-kutta-ssp-54`): asserts relative mass drift `<= 1e-14` and relative
   total shallow-water mechanical energy drift `<= 1e-11` (contrasted side-by-side
   against upwind WENO5 characteristic flux splitting on the identical setup).
2. Exact 2-D smooth traveling shallow-water Gaussian vortex convergence over one
   full diagonal period (`64^2 -> 128^2 -> 256^2` on `[0, 1]^2` with
   `CFL(N) = CFL_64 * (64 / N)^0.5` so `dt^4 = O(dx^6)`): asserts observed L2
   convergence order `p_obs >= 5.8` on both leg `64->128` and leg `128->256`.
3. Guard-rail validation checks: verifies `scheme_space = rsw-ec6` refuses
   ideal-gas Euler, non-quadratic barotropic exponents (`exponents /= 2`),
   insufficient ghost layers (`ngc < 3`), and `positivity_limiter = cell`.
4. Existing `baro-*` regression cases (`baro-collide-hll`, `baro-collide-hllc`,
   `baro-collide-llf`, `baro-mhd-glm-hlld`, `baro-tube`) bitwise unchanged via
   `src/tests/flume/regression/run.sh --no-build` (optional `--check-baro-reg`).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import h5py
import numpy as np

BARO_REG_CASES = (
    "baro-collide-hll",
    "baro-collide-hllc",
    "baro-collide-llf",
    "baro-jeans-box",
    "baro-mhd-glm-hlld",
    "baro-tube",
)


def run_flume(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    expect_fail: bool = False,
) -> str:
    """Write `input.ini` inside `work`, execute FLUME under MPI, and return output.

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
    expect_fail : bool, optional
        When True, require a non-zero exit code (guard-rail negative test).

    Returns
    -------
    str
        Combined stdout and stderr log output.

    Raises
    ------
    RuntimeError
        If the solver exit status contradicts `expect_fail`.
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
    if expect_fail:
        if proc.returncode == 0:
            raise RuntimeError(
                f"Expected guard-rail failure in {work}, but run succeeded."
            )
        return log_text
    if proc.returncode != 0:
        tail = "\n".join(log_text.splitlines()[-40:])
        raise RuntimeError(f"FLUME failed in {work} (rc={proc.returncode}):\n{tail}")
    return log_text


def checkpoint_steps(work: Path, basename: str) -> list[int]:
    """Return sorted checkpoint step numbers written in `work`.

    Parameters
    ----------
    work : Path
        Run working directory.
    basename : str
        `[IO] output_basename` prefix.

    Returns
    -------
    list[int]
        Sorted integer step indices.
    """
    files = list(work.glob(f"{basename}-*-proc*.h5"))
    return sorted({int(f.name.split("-")[-2]) for f in files})


def step_time_map(work: Path, basename: str) -> dict[int, float]:
    """Build a mapping from step index `it` to simulation `time`.

    Parameters
    ----------
    work : Path
        Run working directory.
    basename : str
        `[IO] output_basename` prefix.

    Returns
    -------
    dict[int, float]
        Dictionary mapping step integer `it` to physical/code time.
    """
    times: dict[int, float] = {0: 0.0}
    for suffix in ("conservation_history.dat", "residuals.dat"):
        p = work / f"{basename}-{suffix}"
        if p.exists():
            for line in p.read_text(encoding="utf-8").splitlines()[1:]:
                parts = line.split()
                if len(parts) >= 2:
                    times[int(parts[0])] = float(parts[1])
    return times


def read_blocks_2d(
    work: Path,
    basename: str,
    step: int,
    fields: tuple[str, ...],
    ngc: int,
) -> list[dict[str, Any]]:
    """Read interior 2-D block arrays (`null_z = .true.`) sorted by Morton/origin order.

    Parameters
    ----------
    work : Path
        Run working directory.
    basename : str
        `[IO] output_basename` prefix.
    step : int
        Checkpoint step index.
    fields : tuple[str, ...]
        Field dataset suffixes to extract (e.g. `("r", "ru", "rv")`).
    ngc : int
        Ghost-cell layers stored in XH5F output.

    Returns
    -------
    list[dict[str, Any]]
        List of block dictionaries sorted deterministically by `(origin_y, origin_x)`.
    """
    by_key: dict[tuple[float, float], dict[str, Any]] = {}
    pattern = f"{basename}-{step:09d}-proc*.h5"
    for path in sorted(work.glob(pattern)):
        with h5py.File(path, "r") as h5:
            blks = sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")})
            for blk in blks:
                origin = h5[f"{blk}-origin"][()][::-1].astype(float)
                dxyz = h5[f"{blk}-dxdydz"][()][::-1].astype(float)
                key = (round(float(origin[1]), 12), round(float(origin[0]), 12))
                entry: dict[str, Any] = {"origin": origin, "dxyz": dxyz}
                for name in fields:
                    raw = h5[f"{blk}-{name}"][()].transpose(2, 1, 0)
                    ks = 0 if raw.shape[2] <= 2 * ngc else ngc
                    arr = raw[ngc : raw.shape[0] - ngc, ngc : raw.shape[1] - ngc, ks]
                    entry[name] = np.ascontiguousarray(arr, dtype=np.float64)
                ni, nj = entry[fields[0]].shape
                origin_int = origin + ngc * dxyz
                entry["origin_int"] = origin_int
                entry["x"] = (
                    origin_int[0] + (np.arange(ni, dtype=np.float64) + 0.5) * dxyz[0]
                )
                entry["y"] = (
                    origin_int[1] + (np.arange(nj, dtype=np.float64) + 0.5) * dxyz[1]
                )
                by_key[key] = entry
    return [by_key[k] for k in sorted(by_key)]


def exact_mass_and_energy(
    blocks: list[dict[str, Any]], k_rsw: float
) -> tuple[float, float]:
    """Compute exact FP64 volume integrals of mass and shallow-water mechanical energy.

    Uses Python's `math.fsum` (exact Shewchuk compensated summation) across blocks
    in deterministic origin order so diagnostic rounding noise stays at `O(eps_mach)`.

    Parameters
    ----------
    blocks : list[dict[str, Any]]
        Sorted 2-D interior block dictionaries containing `r`, `ru`, `rv`, and `dxyz`.
    k_rsw : float
        Barotropic factor `K_1 = g' / 2 = c_0^2 / H_0` in `P(h) = K_1 * h^2`.

    Returns
    -------
    tuple[float, float]
        Total mass `int h dx dy` and total mechanical energy
        `int (0.5 * (ru^2 + rv^2) / h + K_1 * h^2) dx dy`.
    """
    mass_terms: list[float] = []
    energy_terms: list[float] = []
    for blk in blocks:
        da = float(blk["dxyz"][0] * blk["dxyz"][1])
        h = blk["r"]
        ru = blk["ru"]
        rv = blk["rv"]
        e_cell = (0.5 * (ru * ru + rv * rv) / h + k_rsw * (h * h)) * da
        m_cell = h * da
        mass_terms.append(math.fsum(m_cell.ravel().tolist()))
        energy_terms.append(math.fsum(e_cell.ravel().tolist()))
    return math.fsum(mass_terms), math.fsum(energy_terms)


def make_vortex_pair_ini(scheme_space: str, basename: str, it_max: int = 1000) -> str:
    """Build INI configuration for the 1,000-step inviscid RSW vortex-merging pair.

    Parameters
    ----------
    scheme_space : str
        `rsw-ec6` or `weno`.
    basename : str
        Output basename prefix.
    it_max : int, optional
        Number of steps (default `1000`).

    Returns
    -------
    str
        Complete INI text.
    """
    recon_line = (
        ""
        if scheme_space == "rsw-ec6"
        else "reconstruction_variables = characteristic\n"
    )
    weno_section = (
        ""
        if scheme_space == "rsw-ec6"
        else "\n[weno]\nscheme  = weno-u-5\nweights = js\n"
    )
    return f"""[grid]
ni     = 24
nj     = 24
nk     = 1
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 10.0
emax_y = 10.0
emax_z = 1.0
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
iu_ref_levels  = 2
max_level      = 2
ratio          = 4
frequency      = 0
iters          = 0
markers_number = 0

[physics]
physical_model = euler

[eos]
type              = barotropic
sound_speed       = 2.0
reference_density = 1.0
exponents         = 2.0

[numerics]
scheme_space = {scheme_space}
{recon_line}reflux       = .true.
{weno_section}
[runge_kutta]
scheme = runge-kutta-ssp-54

[time]
it_max   = {it_max}
time_max = 1.0e6
CFL      = 0.25

[initial_conditions]
type              = isentropic-vortex
amr_iterations    = 0
x0                = 5.0
y0                = 5.0
radius            = 0.85
strength          = 5.0
vortex_separation = 0.95

[initial_conditions_region_1]
r = 1.0
u = 0.0
v = 0.0
w = 0.0
p = 0.0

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

[IO]
output_basename       = {basename}
it_save               = 100
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 100
save_auxiliary_fields = .false.

[diagnostics]
conservation_history_save = 50
"""


def make_traveling_vortex_ini(iu_ref_levels: int, cfl: float, basename: str) -> str:
    """Build INI configuration for the exact 2-D traveling shallow-water vortex.

    Parameters
    ----------
    iu_ref_levels : int
        Uniform quadtree level (`1 -> 64^2`, `2 -> 128^2`, `3 -> 256^2` with `ni=32`).
    cfl : float
        Courant number scaled as `(64 / N)^0.5` so `O(dt^4) = O(dx^6)`.
    basename : str
        Output basename prefix.

    Returns
    -------
    str
        Complete INI text.
    """
    return f"""[grid]
ni     = 32
nj     = 32
nk     = 1
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = 0.0
emax_x = 1.0
emax_y = 1.0
emax_z = 1.0
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
iu_ref_levels  = {iu_ref_levels}
max_level      = {iu_ref_levels}
ratio          = 4
frequency      = 0
iters          = 0
markers_number = 0

[physics]
physical_model = euler

[eos]
type              = barotropic
sound_speed       = 1.0
reference_density = 1.0
exponents         = 2.0

[numerics]
scheme_space             = rsw-ec6
reconstruction_variables = conservative
reflux                   = .true.

[weno]
scheme  = weno-u-5
weights = js

[runge_kutta]
scheme = runge-kutta-ssp-54

[time]
it_max   = -1
time_max = 1.0
CFL      = {cfl:.15e}

[initial_conditions]
type           = isentropic-vortex
amr_iterations = 0
x0             = 0.5
y0             = 0.5
radius         = 0.065
strength       = 1.5

[initial_conditions_region_1]
r = 1.0
u = 1.0
v = 1.0
w = 0.0
p = 0.0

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

[IO]
output_basename       = {basename}
it_save               = 200000
restart               = .false.
restart_basename      = {basename}-rst
restart_save          = 0
residuals_save        = 50000
save_auxiliary_fields = .false.

[diagnostics]
conservation_history_save = 50000
"""


def exact_rsw_vortex_state(
    x: np.ndarray,
    y: np.ndarray,
    t: float,
    k_rsw: float = 1.0,
    h0: float = 1.0,
    u0: float = 1.0,
    v0: float = 1.0,
    x0: float = 0.5,
    y0: float = 0.5,
    radius: float = 0.065,
    strength: float = 1.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate exact periodic analytical 2-D shallow-water vortex at time `t`.

    Parameters
    ----------
    x, y : np.ndarray
        1-D cell-centre coordinates of a block.
    t : float
        Physical time.
    k_rsw, h0, u0, v0, x0, y0, radius, strength : float, optional
        Vortex and background parameters.

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        Exact `(h, h*u, h*v)` arrays on the `(ni, nj)` block grid.
    """
    xx, yy = np.meshgrid(x, y, indexing="ij")
    xc = math.fmod(x0 + u0 * t, 1.0)
    yc = math.fmod(y0 + v0 * t, 1.0)
    if xc < 0.0:
        xc += 1.0
    if yc < 0.0:
        yc += 1.0
    # Minimum periodic image on [0, 1]^2
    dx_raw = xx - xc
    dy_raw = yy - yc
    dx_raw = dx_raw - np.round(dx_raw)
    dy_raw = dy_raw - np.round(dy_raw)
    dx = dx_raw / radius
    dy = dy_raw / radius
    e = np.exp(0.5 * (1.0 - dx * dx - dy * dy))
    h = h0 - (strength * strength) / (16.0 * (math.pi**2) * k_rsw) * (e * e)
    u = u0 - (strength / (2.0 * math.pi)) * dy * e
    v = v0 + (strength / (2.0 * math.pi)) * dx * e
    return h, h * u, h * v


def check_vortex_pair_conservation(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    reuse_existing: bool = False,
) -> dict[str, Any]:
    """Run Gate 1: 1,000-step inviscid RSW vortex-merging pair conservation test."""
    k_rsw = 4.0  # c0^2 / H0 = 2.0^2 / 1.0
    e_bg = k_rsw * (1.0**2) * 100.0  # background potential energy on [0, 10]^2

    results: dict[str, Any] = {"k_rsw": k_rsw, "e_background": e_bg, "schemes": {}}
    for scheme in ("rsw-ec6", "weno"):
        bname = f"pair_{scheme.replace('-', '_')}"
        work = work_root / bname
        if not (reuse_existing and checkpoint_steps(work, bname)):
            run_flume(
                exe=exe,
                work=work,
                ini_text=make_vortex_pair_ini(
                    scheme_space=scheme, basename=bname, it_max=1000
                ),
                np_ranks=np_ranks,
                mpi_launcher=mpi_launcher,
            )
        steps = checkpoint_steps(work, bname)
        tmap = step_time_map(work, bname)
        m_series: list[float] = []
        e_series: list[float] = []
        t_series: list[float] = []
        c2_defects: list[float] = []

        for st in steps:
            blks = read_blocks_2d(work, bname, st, ("r", "ru", "rv"), ngc=3)
            m_val, e_val = exact_mass_and_energy(blks, k_rsw=k_rsw)
            m_series.append(m_val)
            e_series.append(e_val)
            t_series.append(tmap.get(st, 0.0))

            # Reconstruct global field to measure C2 point-inversion symmetry defect
            nx_tot = round(10.0 / float(blks[0]["dxyz"][0]))
            ny_tot = round(10.0 / float(blks[0]["dxyz"][1]))
            h_glob = np.zeros((nx_tot, ny_tot), dtype=np.float64)
            ru_glob = np.zeros((nx_tot, ny_tot), dtype=np.float64)
            rv_glob = np.zeros((nx_tot, ny_tot), dtype=np.float64)
            for blk in blks:
                i0 = round(float(blk["origin_int"][0] / blk["dxyz"][0]))
                j0 = round(float(blk["origin_int"][1] / blk["dxyz"][1]))
                ni_b, nj_b = blk["r"].shape
                h_glob[i0 : i0 + ni_b, j0 : j0 + nj_b] = blk["r"]
                ru_glob[i0 : i0 + ni_b, j0 : j0 + nj_b] = blk["ru"]
                rv_glob[i0 : i0 + ni_b, j0 : j0 + nj_b] = blk["rv"]
            sym_h = float(np.max(np.abs(h_glob - h_glob[::-1, ::-1])))
            sym_u = float(np.max(np.abs(ru_glob + ru_glob[::-1, ::-1])))
            sym_v = float(np.max(np.abs(rv_glob + rv_glob[::-1, ::-1])))
            c2_defects.append(max(sym_h, sym_u, sym_v))

        m0 = m_series[0]
        e0 = e_series[0]
        de0 = e0 - e_bg
        rel_mass = [abs(m - m0) / m0 for m in m_series]
        rel_energy_tot = [(e - e0) / e0 for e in e_series]
        rel_energy_pert = [(e - e0) / de0 for e in e_series]
        max_mass_drift = max(rel_mass)
        max_energy_drift = max(abs(x) for x in rel_energy_tot)
        results["schemes"][scheme] = {
            "steps": steps,
            "times": t_series,
            "mass0": m0,
            "energy0": e0,
            "pert_energy0": de0,
            "rel_mass_abs": rel_mass,
            "rel_energy_signed": rel_energy_tot,
            "rel_pert_energy_signed": rel_energy_pert,
            "max_rel_mass_drift": max_mass_drift,
            "max_rel_energy_drift": max_energy_drift,
            "max_c2_symmetry_defect": max(c2_defects),
        }

    ec6 = results["schemes"]["rsw-ec6"]
    weno = results["schemes"]["weno"]
    print(
        f"[Gate 1] rsw-ec6 1000-step vortex pair: "
        f"max|dM|/M0 = {ec6['max_rel_mass_drift']:.3e} (<= 1e-14), "
        f"max|dE|/E0 = {ec6['max_rel_energy_drift']:.3e} (<= 1e-11), "
        f"C2 sym = {ec6['max_c2_symmetry_defect']:.3e}; "
        f"weno5 |dE|/E0 = {weno['max_rel_energy_drift']:.3e} "
        f"({abs(weno['rel_pert_energy_signed'][-1]) * 100.0:.2f}% pert E lost)"
    )
    if ec6["max_rel_mass_drift"] > 1.0e-14:
        raise AssertionError(
            f"rsw-ec6 mass drift {ec6['max_rel_mass_drift']:.3e} exceeds 1e-14 gate"
        )
    if ec6["max_rel_energy_drift"] > 1.0e-11:
        raise AssertionError(
            f"rsw-ec6 energy drift {ec6['max_rel_energy_drift']:.3e} exceeds 1e-11 gate"
        )
    return results


def check_vortex_convergence(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    reuse_existing: bool = False,
) -> dict[str, Any]:
    """Run Gate 2: 64^2 -> 128^2 -> 256^2 traveling RSW vortex 6th-order convergence."""
    resolutions = (
        (64, 1, 0.20),
        (128, 2, 0.20 / math.sqrt(2.0)),
        (256, 3, 0.10),
    )
    rows: list[dict[str, Any]] = []
    for n_cells, lvl, cfl in resolutions:
        bname = f"vort_n{n_cells:03d}"
        work = work_root / bname
        if not (reuse_existing and len(checkpoint_steps(work, bname)) >= 2):
            run_flume(
                exe=exe,
                work=work,
                ini_text=make_traveling_vortex_ini(
                    iu_ref_levels=lvl, cfl=cfl, basename=bname
                ),
                np_ranks=np_ranks,
                mpi_launcher=mpi_launcher,
            )
        steps = checkpoint_steps(work, bname)
        last_step = steps[-1]
        t_end = step_time_map(work, bname)[last_step]
        blks = read_blocks_2d(work, bname, last_step, ("r", "ru", "rv"), ngc=3)

        l2_h_sq: list[float] = []
        l2_q_sq: list[float] = []
        linf_h = 0.0
        for blk in blks:
            da = float(blk["dxyz"][0] * blk["dxyz"][1])
            h_ex, ru_ex, rv_ex = exact_rsw_vortex_state(blk["x"], blk["y"], t=t_end)
            dh = blk["r"] - h_ex
            dru = blk["ru"] - ru_ex
            drv = blk["rv"] - rv_ex
            l2_h_sq.append(math.fsum((dh * dh * da).ravel().tolist()))
            l2_q_sq.append(
                math.fsum(((dh * dh + dru * dru + drv * drv) * da).ravel().tolist())
            )
            linf_h = max(linf_h, float(np.max(np.abs(dh))))

        l2_h = math.sqrt(math.fsum(l2_h_sq))
        l2_q = math.sqrt(math.fsum(l2_q_sq))
        n_actual = round(1.0 / float(blks[0]["dxyz"][0]))
        rows.append(
            {
                "N": n_actual,
                "dx": float(blks[0]["dxyz"][0]),
                "steps": last_step,
                "t_end": t_end,
                "l2_h": l2_h,
                "l2_state": l2_q,
                "linf_h": linf_h,
            }
        )

    p_h_12 = math.log2(rows[0]["l2_h"] / rows[1]["l2_h"])
    p_h_23 = math.log2(rows[1]["l2_h"] / rows[2]["l2_h"])
    p_q_12 = math.log2(rows[0]["l2_state"] / rows[1]["l2_state"])
    p_q_23 = math.log2(rows[1]["l2_state"] / rows[2]["l2_state"])
    for idx, (ph, pq) in enumerate(((None, None), (p_h_12, p_q_12), (p_h_23, p_q_23))):
        rows[idx]["p_obs_h"] = ph
        rows[idx]["p_obs_state"] = pq

    print(
        f"[Gate 2] rsw-ec6 traveling vortex L2(h): "
        f"64^2={rows[0]['l2_h']:.3e}, 128^2={rows[1]['l2_h']:.3e} (p={p_h_12:.3f}), "
        f"256^2={rows[2]['l2_h']:.3e} (p={p_h_23:.3f}); "
        f"L2(state) p={p_q_12:.3f}, {p_q_23:.3f} (>= 5.8)"
    )
    if min(p_h_12, p_h_23, p_q_12, p_q_23) < 5.8:
        raise AssertionError(
            f"Observed convergence orders ({p_h_12:.3f}, {p_h_23:.3f}, "
            f"{p_q_12:.3f}, {p_q_23:.3f}) below 5.8 gate!"
        )
    return {
        "rows": rows,
        "p_obs_h": [p_h_12, p_h_23],
        "p_obs_state": [p_q_12, p_q_23],
    }


def check_guard_rails(exe: Path, work_root: Path, mpi_launcher: str) -> dict[str, str]:
    """Run Gate 3: negative guard-rail tests for `scheme_space = rsw-ec6`."""
    base_ini = make_vortex_pair_ini(scheme_space="rsw-ec6", basename="guard", it_max=1)
    cases = {
        "ideal_gas": base_ini.replace(
            "[physics]\nphysical_model = euler\n\n[eos]\ntype              = barotropic\n"
            "sound_speed       = 2.0\nreference_density = 1.0\nexponents         = 2.0\n",
            "[physics]\nphysical_model = euler\ngamma          = 1.4\n",
        ),
        "wrong_exponent": base_ini.replace(
            "exponents         = 2.0", "exponents         = 1.4"
        ),
        "ngc_too_small": base_ini.replace("ngc    = 3", "ngc    = 2"),
        "positivity_limiter": base_ini.replace(
            "reflux       = .true.", "reflux       = .true.\npositivity_limiter = cell"
        ),
    }
    recorded: dict[str, str] = {}
    for label, bad_ini in cases.items():
        log_out = run_flume(
            exe=exe,
            work=work_root / f"guard_{label}",
            ini_text=bad_ini,
            np_ranks=1,
            mpi_launcher=mpi_launcher,
            expect_fail=True,
        )
        recorded[label] = (
            log_out.strip().splitlines()[-1] if log_out.strip() else "rejected"
        )
    print(
        f"[Gate 3] rsw-ec6 guard-rails rejected all {len(recorded)} invalid configs cleanly."
    )
    return recorded


def check_baro_regressions(repo_root: Path, backend: str) -> list[str]:
    """Run Gate 4: existing `baro-*` regression cases against committed goldens."""
    reg_dir = repo_root / "src" / "tests" / "flume" / "regression"
    env = os.environ.copy()
    env["REGRESSION_CASES"] = " ".join(BARO_REG_CASES)
    cmd = ["./run.sh", backend, "--no-build"]
    proc = subprocess.run(
        cmd, cwd=reg_dir, env=env, capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + "\n" + proc.stderr).splitlines()[-40:])
        raise RuntimeError(
            f"baro-* regressions failed on {backend} (rc={proc.returncode}):\n{tail}"
        )
    print(
        f"[Gate 4] existing baro-* regressions ({', '.join(BARO_REG_CASES)}) PASS on {backend}."
    )
    return list(BARO_REG_CASES)


def main() -> int:
    """Parse CLI arguments and run Step 2.1 gates."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="FLUME executable path")
    parser.add_argument("--work", type=Path, required=True, help="scratch working root")
    parser.add_argument("--np", type=int, default=2, help="MPI ranks (default: 2)")
    parser.add_argument(
        "--mpi-launcher",
        choices=("mpirun", "srun"),
        default="mpirun",
        help="MPI launcher (default: mpirun)",
    )
    parser.add_argument(
        "--json-out", type=Path, default=None, help="optional JSON summary path"
    )
    parser.add_argument(
        "--check-baro-reg",
        choices=("none", "cpu", "fnl"),
        default="none",
        help="also run baro-* regression cases via regression/run.sh --no-build",
    )
    parser.add_argument(
        "--reuse-existing",
        action="store_true",
        help="reuse completed checkpoint directories in --work when present",
    )
    args = parser.parse_args()

    work_root = args.work.resolve()
    work_root.mkdir(parents=True, exist_ok=True)
    repo_root = Path(__file__).resolve().parents[4]

    pair_res = check_vortex_pair_conservation(
        exe=args.exe,
        work_root=work_root,
        np_ranks=args.np,
        mpi_launcher=args.mpi_launcher,
        reuse_existing=args.reuse_existing,
    )
    conv_res = check_vortex_convergence(
        exe=args.exe,
        work_root=work_root,
        np_ranks=args.np,
        mpi_launcher=args.mpi_launcher,
        reuse_existing=args.reuse_existing,
    )
    guard_res = check_guard_rails(
        exe=args.exe, work_root=work_root, mpi_launcher=args.mpi_launcher
    )
    baro_passed: list[str] = []
    if args.check_baro_reg != "none":
        baro_passed = check_baro_regressions(
            repo_root=repo_root, backend=args.check_baro_reg
        )

    summary = {
        "exe": str(args.exe),
        "np": args.np,
        "vortex_pair": pair_res,
        "convergence": conv_res,
        "guard_rails": guard_res,
        "baro_regressions": baro_passed,
    }
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"check_step21: wrote {args.json_out}")
    print("check_step21: ALL GATES PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
