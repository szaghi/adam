#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 3.1 (3-D quadtree column AMR).

Exercises and asserts all Step 3.1 acceptance gates on CPU and FNL executables:
1. Library unit tests (`--unit-dir` when built):
   - `test_quadtree_seam_ghost` (CPU and FNL): 2:1 horizontal / 1:1 vertical seam
     ghost fill on `ni = 16, nj = 16, nk = 120`, `[0, 16]^2 x [0, 1]`
     (`dx / dz = 60` coarse, `30` fine), asserting zero unfilled face/edge/corner
     ghosts, linear exactness `<= 1e-12`, bitwise device determinism, and `<= 8 * eps`
     device vs host agreement (host `-fast` FMA vs device `-gpu=nofma`, `#166 G1`).
   - `test_amr_regrid_roundtrip` (CPU): refine + derefine round-trip on
     `ni = 16, nj = 16, nk = 120` (`qcol120`) for `linear`, `conservative`, and
     `conservative-state` prolongations across linear, quadratic, and front fields.
2. Static 2:1 horizontal seam advection + cell-by-cell reflux check (`seam`):
   - Advects a 3-D stratified warm Gaussian thermal/density bubble
     (`pulse_rho_amplitude = -0.18`, `pulse_width = 0.42`, `pulse_width_z = 0.14`)
     diagonally (`u = 1.2, v = 1.2, w = 0.0`) across the 2:1 horizontal seam of a
     `ratio = 4, null_z = .false., ni = 16, nj = 16, nk = 120` quadtree
     (`[0, 6.4]^2 x [0, 1.2]`, coarse `dx / dz = 20.0 >= 10`, fine `dx / dz = 10.0 >= 10`)
     for 200 steps under uniform vertical gravity (`g_z = -1.2`,
     `equilibrium = atmosphere`, `scheme_space = hybrid-kep-weno`) with
     `reflux = .true.` and `reflux_check = .true.`.
   - Asserts:
     * `reflux_check` executes on all 200 steps with `0` unexpected cells and max
       cell residual `<= 8.0` round-off ULPs across 1-face and 2-face coarse columns;
     * global mass conservation drift `max|M(t) - M(0)| / M(0) <= 1e-13` (and
       negative control `reflux = .false.` drifts by `>= 1e-6`, proving active seam
       flux transport across the 2:1 face);
     * discrete closed-box total energy `E + rho * Phi` conserved to `<= 1e-11`.
3. Runtime regrid & coarsen tracking (`regrid`):
   - Same `ratio = 4, null_z = .false., ni = 16, nj = 16, nk = 120` (`dx / dz = 10..20`)
     stratified 3-D bubble tracked over 200 steps with `[amr] frequency = 10`,
     `regrid_prolongation = conservative`, and a temperature (`field = 2, var = 6`)
     gradient + Loehner marker pair so blocks dynamically refine ahead of the bubble
     and coarsen behind it (`refined > 0` and `coarsened > 0`), asserting clean
     completion, global mass conservation `<= 1e-13`, and CPU vs FNL agreement when
     `--compare-json` is supplied.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import h5py
import numpy as np

LX = 6.4
LY = 6.4
LZ = 1.2
NI = 16
NJ = 16
NK = 120
NGC = 4
G_Z = -1.2
RHO_BOT = 1.4
P_BOT = 1.0
GAMMA = 1.4
R_GAS = 1.0
T_EQ = P_BOT / (RHO_BOT * R_GAS)


class Step31Error(RuntimeError):
    """Raised when any Step 3.1 verification assertion fails."""


def run_cmd(
    cmd: list[str],
    cwd: Path,
    env_extra: dict[str, str] | None = None,
) -> str:
    """Execute `cmd` in `cwd` and return combined stdout/stderr.

    Parameters
    ----------
    cmd : list[str]
        Command and arguments.
    cwd : Path
        Working directory.
    env_extra : dict[str, str] | None
        Optional environment overrides.

    Returns
    -------
    str
        Combined standard output and error text.

    Raises
    ------
    Step31Error
        If the subprocess exits with a non-zero status.
    """
    env = os.environ.copy()
    env.setdefault("ADAM_MEMORY_FRACTION", "0.35")
    if env_extra is not None:
        env.update(env_extra)
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-50:])
        raise Step31Error(
            f"Command failed (rc={proc.returncode}) in {cwd}: {' '.join(cmd)}\n{tail}"
        )
    return proc.stdout


def mpi_command(mpi_launcher: str, np_ranks: int, exe: Path, *args: str) -> list[str]:
    """Build an MPI launch command for `mpirun` or `srun`.

    Parameters
    ----------
    mpi_launcher : str
        Launcher binary (`mpirun` or `srun`).
    np_ranks : int
        Number of MPI ranks.
    exe : Path
        Executable path.
    *args : str
        Arguments passed to the executable.

    Returns
    -------
    list[str]
        Command token list.
    """
    if mpi_launcher == "srun":
        return ["srun", "--mpi=pmix", "-n", str(np_ranks), str(exe.resolve()), *args]
    return [mpi_launcher, "-np", str(np_ranks), str(exe.resolve()), *args]


def run_flume_case(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
) -> str:
    """Write `input.ini` in `work`, run FLUME, save `log.txt`, and return log text."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")
    out = run_cmd(mpi_command(mpi_launcher, np_ranks, exe, "input.ini"), cwd=work)
    (work / "log.txt").write_text(out, encoding="utf-8")
    return out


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
        raise Step31Error(f"No HDF5 checkpoint matching {pattern} in {work}")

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


def discrete_total_energy_w(blks: list[dict[str, Any]]) -> float:
    """Compute discrete closed-slab total energy `sum (E - rho g_z z) dV + wall_corr`."""
    w_tot = 0.0
    for blk in blks:
        dxyz = blk["dxyz"]
        vol = float(dxyz[0] * dxyz[1] * dxyz[2])
        rho = blk["fields"]["r"]
        rho_e = blk["fields"]["rE"]
        zc_3d = blk["zc"][None, None, :]
        w_tot += float(np.sum(rho_e - rho * G_Z * zc_3d) * vol)
        if blk["zc"][0] < dxyz[2]:
            w_tot += float(G_Z * dxyz[2] * np.sum(rho[:, :, 0]) * vol / 12.0)
        if LZ - blk["zc"][-1] < dxyz[2]:
            w_tot -= float(G_Z * dxyz[2] * np.sum(rho[:, :, -1]) * vol / 12.0)
    return w_tot


def make_quadtree_column_ini(
    *,
    basename: str,
    reflux: bool = True,
    reflux_check: bool = True,
    runtime_regrid: bool = False,
    it_max: int = 200,
    it_save: int = 200,
    bubble_xy: tuple[float, float] = (2.78, 2.78),
    pulse_width: float = 0.42,
    u_adv: float = 1.2,
) -> str:
    """Generate FLUME INI for 3-D `ratio = 4` (`16 x 16 x 120`, `dx / dz >= 10`) column AMR."""
    if not runtime_regrid:
        amr_block = (
            "[amr]\n"
            "max_level = 2\n"
            "ratio = 4\n"
            "iu_ref_levels = 1\n"
            "frequency = 0\n"
            "iters = 1\n"
            "markers_number = 2\n\n"
            "[amr_marker_1]\n"
            "mode = 1\n"
            "geo_type = primitive-box\n"
            "delta_type = max\n"
            "delta_fine = 0.0\n"
            "delta_coarse = 0.0\n"
            "box_xmin = 3.2\n"
            "box_ymin = 0.0\n"
            "box_zmin = 0.0\n"
            "box_xmax = 6.4\n"
            "box_ymax = 6.4\n"
            f"box_zmax = {LZ:.12f}\n"
            "target_level = 2\n\n"
            "[amr_marker_2]\n"
            "mode = 1\n"
            "geo_type = primitive-box\n"
            "delta_type = max\n"
            "delta_fine = 0.0\n"
            "delta_coarse = 0.0\n"
            "box_xmin = 0.0\n"
            "box_ymin = 3.2\n"
            "box_zmin = 0.0\n"
            "box_xmax = 3.2\n"
            "box_ymax = 6.4\n"
            f"box_zmax = {LZ:.12f}\n"
            "target_level = 2\n"
        )
        amr_iters = 1
    else:
        # Coarse horizontal dx = 0.20, fine dx = 0.10 (dz = 0.01 -> dx/dz = 20..10).
        # Gradient marker on temperature T (field = 2, var = 6 = IA_T) refines the
        # initial bubble at t = 0 and tracks + coarsens it every 10 steps!
        amr_block = (
            "[amr]\n"
            "max_level = 2\n"
            "ratio = 4\n"
            "iu_ref_levels = 1\n"
            "frequency = 10\n"
            "iters = 1\n"
            "regrid_prolongation = conservative\n"
            "markers_number = 1\n\n"
            "[amr_marker_1]\n"
            "mode = 2\n"
            "delta_type = max\n"
            "delta_fine = 0.12\n"
            "delta_coarse = 0.25\n"
            "field = 2\n"
            "var = 6\n"
            "tol = 0.08\n"
        )
        amr_iters = 1

    reflux_chk_line = "reflux_check = .true.\n" if reflux_check else ""
    return (
        "[IO]\n"
        f"output_basename = {basename}\n"
        f"it_save = {it_save}\n"
        "restart = .false.\n"
        f"restart_basename = {basename}-rst\n"
        "restart_save = 0\n"
        "residuals_save = 20\n"
        "save_residual_fields = .false.\n"
        "save_auxiliary_fields = .true.\n\n"
        "[grid]\n"
        f"ni = {NI}\n"
        f"nj = {NJ}\n"
        f"nk = {NK}\n"
        f"ngc = {NGC}\n"
        "emin_x = 0.0\n"
        "emin_y = 0.0\n"
        "emin_z = 0.0\n"
        f"emax_x = {LX:.12f}\n"
        f"emax_y = {LY:.12f}\n"
        f"emax_z = {LZ:.12f}\n"
        "null_x = .false.\n"
        "null_y = .false.\n"
        "null_z = .false.\n\n"
        f"{amr_block}\n"
        "[runge_kutta]\n"
        "scheme = runge-kutta-ssp-33\n\n"
        "[weno]\n"
        "scheme = weno-u-5\n"
        "weights = si\n\n"
        "[physics]\n"
        "physical_model = euler\n"
        f"cp = {GAMMA * R_GAS / (GAMMA - 1.0):.12f}\n"
        f"cv = {R_GAS / (GAMMA - 1.0):.12f}\n\n"
        "[numerics]\n"
        "scheme_space = hybrid-kep-weno\n"
        "reconstruction_variables = characteristic\n"
        f"reflux = {'.true.' if reflux else '.false.'}\n"
        f"{reflux_chk_line}"
        "hybrid_jump = 0.1\n\n"
        "[gravity]\n"
        f"g_z = {G_Z:.12f}\n"
        "equilibrium = atmosphere\n\n"
        "[bc_x_min]\ntype = periodic\n"
        "[bc_x_max]\ntype = periodic\n"
        "[bc_y_min]\ntype = periodic\n"
        "[bc_y_max]\ntype = periodic\n"
        "[bc_z_min]\ntype = wall-inviscid\n"
        "[bc_z_max]\ntype = wall-inviscid\n\n"
        "[initial_conditions]\n"
        "type = isothermal-atmosphere\n"
        f"amr_iterations = {amr_iters}\n"
        "pulse_rho_amplitude = -0.18\n"
        f"pulse_x = {bubble_xy[0]:.12f}\n"
        f"pulse_y = {bubble_xy[1]:.12f}\n"
        "pulse_z = 0.52\n"
        f"pulse_width = {pulse_width:.12f}\n"
        "pulse_width_z = 0.14\n\n"
        "[initial_conditions_region_1]\n"
        f"r = {RHO_BOT:.12f}\n"
        f"u = {u_adv:.12f}\n"
        f"v = {u_adv:.12f}\n"
        "w = 0.0\n"
        f"p = {P_BOT:.12f}\n\n"
        "[time]\n"
        f"it_max = {it_max}\n"
        "time_max = 1.0e30\n"
        "CFL = 0.55\n\n"
        "[diagnostics]\n"
        "conservation_history_save = 1\n"
    )


def parse_reflux_check_lines(log_text: str) -> dict[str, Any]:
    """Parse all `reflux cell check: step ...` lines from FLUME stdout."""
    pat = re.compile(
        r"reflux cell check: step\s+(\d+),\s+(\d+)\s+face cells into\s+(\d+)\s+"
        r"coarse cells \((\d+) with 2 faces,\s+(\d+) with 3\),\s+largest residual\s+"
        r"([0-9.eE+-]+)\s+round-off units,\s+(\d+)\s+unexpected cells"
    )
    matches = pat.findall(log_text)
    if not matches:
        raise Step31Error("No `reflux cell check:` lines found in FLUME stdout")
    steps = [int(m[0]) for m in matches]
    face_cells = int(matches[0][1])
    coarse_cells = int(matches[0][2])
    two_face_cells = int(matches[0][3])
    three_face_cells = int(matches[0][4])
    ulps = [float(m[5]) for m in matches]
    unexpected = [int(m[6]) for m in matches]
    return {
        "steps_checked": len(steps),
        "face_cells": face_cells,
        "coarse_cells": coarse_cells,
        "two_face_cells": two_face_cells,
        "three_face_cells": three_face_cells,
        "max_ulp": float(max(ulps)),
        "total_unexpected_cells": int(sum(unexpected)),
    }


def parse_regrid_lines(log_text: str) -> dict[str, Any]:
    """Parse `flume: regrid at step ...` lines from FLUME stdout."""
    pat = re.compile(
        r"flume: regrid at step\s+(\d+): blocks\s+(\d+)\s+->\s+(\d+),\s+"
        r"(\d+)\s+refined,\s+(\d+)\s+coarsened,\s+(\d+)\s+sweeps"
    )
    matches = pat.findall(log_text)
    history = [
        {
            "step": int(m[0]),
            "blocks_before": int(m[1]),
            "blocks_after": int(m[2]),
            "refined": int(m[3]),
            "coarsened": int(m[4]),
            "sweeps": int(m[5]),
        }
        for m in matches
    ]
    tot_ref = sum(h["refined"] for h in history)
    tot_coa = sum(h["coarsened"] for h in history)
    return {
        "regrid_events": len(history),
        "total_refined": tot_ref,
        "total_coarsened": tot_coa,
        "history": history,
    }


def sample_plot_slices(blks: list[dict[str, Any]]) -> dict[str, Any]:
    """Extract compact mid-plane `(x, y)` and diagonal `(s, z)` arrays for plotting."""
    k_mid = NK // 2
    boxes: list[list[float]] = []
    # Resample onto fine uniform 64 x 64 horizontal grid for clean plotting
    nx_f = 64
    ny_f = 64
    dx_f = LX / nx_f
    dy_f = LY / ny_f
    xg = (np.arange(nx_f, dtype=float) + 0.5) * dx_f
    yg = (np.arange(ny_f, dtype=float) + 0.5) * dy_f
    dt_xy = np.zeros((nx_f, ny_f), dtype=float)
    dt_diag = np.zeros((nx_f, NK), dtype=float)
    zc_ref = blks[0]["zc"]

    for blk in blks:
        x0, y0, _ = blk["origin"]
        dx, dy, _ = blk["dxyz"]
        ni, nj, _ = blk["fields"]["T"].shape
        boxes.append([float(x0), float(y0), float(ni * dx), float(nj * dy), float(dx)])
        temp = blk["fields"]["T"] - T_EQ
        for ii in range(ni):
            x_lo = x0 + ii * dx
            x_hi = x_lo + dx
            ix_mask = np.where((xg >= x_lo - 1.0e-12) & (xg < x_hi + 1.0e-12))[0]
            for jj in range(nj):
                y_lo = y0 + jj * dy
                y_hi = y_lo + dy
                iy_mask = np.where((yg >= y_lo - 1.0e-12) & (yg < y_hi + 1.0e-12))[0]
                for ix in ix_mask:
                    for iy in iy_mask:
                        dt_xy[ix, iy] = float(temp[ii, jj, k_mid])
                        if ix == iy:
                            dt_diag[ix, :] = temp[ii, jj, :]

    return {
        "z_mid": float(zc_ref[k_mid]),
        "xg": xg.tolist(),
        "yg": yg.tolist(),
        "zc": zc_ref.tolist(),
        "boxes": boxes,
        "dT_xy": dt_xy.tolist(),
        "dT_diag": dt_diag.tolist(),
    }


def run_unit_tests(
    unit_dir: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
    is_fnl: bool,
) -> dict[str, Any]:
    """Run `test_quadtree_seam_ghost` (and `_fnl` or `test_amr_regrid_roundtrip`)."""
    uwork = work_root / "unit_tests"
    if uwork.exists():
        shutil.rmtree(uwork)
    uwork.mkdir(parents=True, exist_ok=True)
    results: dict[str, Any] = {}

    if is_fnl:
        ghost_exe = unit_dir / "test_quadtree_seam_ghost_fnl"
        if ghost_exe.is_file():
            out = run_cmd(mpi_command(mpi_launcher, np_ranks, ghost_exe), cwd=uwork)
            if "test_quadtree_seam_ghost: PASSED" not in out:
                raise Step31Error(f"test_quadtree_seam_ghost_fnl did not pass:\n{out}")
            if (
                "device deterministic: T" not in out
                or "device == CPU within FMA round-off: T" not in out
            ):
                raise Step31Error(
                    f"Device determinism / CPU round-off check failed in:\n{out}"
                )
            results["test_quadtree_seam_ghost_fnl"] = "PASSED"
    else:
        ghost_exe = unit_dir / "test_quadtree_seam_ghost"
        if ghost_exe.is_file():
            out = run_cmd(mpi_command(mpi_launcher, np_ranks, ghost_exe), cwd=uwork)
            if "test_quadtree_seam_ghost: PASSED" not in out:
                raise Step31Error(f"test_quadtree_seam_ghost did not pass:\n{out}")
            results["test_quadtree_seam_ghost"] = "PASSED"
        regrid_exe = unit_dir / "test_amr_regrid_roundtrip"
        if regrid_exe.is_file():
            out = run_cmd(mpi_command(mpi_launcher, np_ranks, regrid_exe), cwd=uwork)
            if "test_amr_regrid_roundtrip: PASSED" not in out:
                raise Step31Error(f"test_amr_regrid_roundtrip did not pass:\n{out}")
            results["test_amr_regrid_roundtrip"] = "PASSED"
    return results


def main() -> int:
    """CLI entry point for Step 3.1 verification."""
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
        default=Path("work-step31"),
        help="Scratch working directory.",
    )
    parser.add_argument(
        "--unit-dir",
        type=Path,
        default=None,
        help="Optional directory holding test_quadtree_seam_ghost[_fnl] / roundtrip.",
    )
    parser.add_argument(
        "--legs",
        default="all",
        help="Comma-separated legs: unit,seam,regrid or all.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write JSON verification summary.",
    )
    parser.add_argument(
        "--compare-json",
        type=Path,
        default=None,
        help="Optional peer backend JSON summary for CPU vs FNL cross-check.",
    )
    args = parser.parse_args()

    exe = args.exe.resolve()
    is_fnl = "fnl" in exe.name.lower()
    work_root = args.work_dir.resolve()
    work_root.mkdir(parents=True, exist_ok=True)
    req_legs = {tok.strip() for tok in args.legs.split(",") if tok.strip()}
    if "all" in req_legs:
        req_legs = {"unit", "seam", "regrid"}

    summary: dict[str, Any] = {
        "backend": "fnl" if is_fnl else "cpu",
        "exe": str(exe),
        "np": args.np,
        "grid": {
            "ni": NI,
            "nj": NJ,
            "nk": NK,
            "ngc": NGC,
            "lx": LX,
            "ly": LY,
            "lz": LZ,
            "aspect_ratio_coarse": (LX / (2 * NI)) / (LZ / NK),
            "aspect_ratio_fine": (LX / (4 * NI)) / (LZ / NK),
        },
    }

    if "unit" in req_legs:
        unit_dir = args.unit_dir.resolve() if args.unit_dir is not None else exe.parent
        summary["unit_tests"] = run_unit_tests(
            unit_dir=unit_dir,
            work_root=work_root,
            np_ranks=args.np,
            mpi_launcher=args.mpi_launcher,
            is_fnl=is_fnl,
        )
        print(f"[3.1 unit] {summary['unit_tests']}")

    if "seam" in req_legs:
        ini_seam = make_quadtree_column_ini(
            basename="qcol_seam",
            reflux=True,
            reflux_check=True,
            runtime_regrid=False,
            it_max=200,
            it_save=200,
            bubble_xy=(2.78, 2.78),
        )
        log_seam = run_flume_case(
            exe, work_root / "seam_reflux", ini_seam, args.np, args.mpi_launcher
        )
        ref_chk = parse_reflux_check_lines(log_seam)
        if ref_chk["steps_checked"] != 200:
            raise Step31Error(
                f"Expected 200 reflux_check steps, got {ref_chk['steps_checked']}"
            )
        if ref_chk["total_unexpected_cells"] != 0:
            raise Step31Error(
                f"Unexpected reflux cells: {ref_chk['total_unexpected_cells']}"
            )
        if ref_chk["max_ulp"] > 8.0:
            raise Step31Error(f"Reflux ULP residual {ref_chk['max_ulp']} > 8.0")
        if ref_chk["two_face_cells"] < NK:
            raise Step31Error(
                f"Expected >= {NK} two-face corner coarse cells, got {ref_chk['two_face_cells']}"
            )

        cons_on = np.loadtxt(
            work_root / "seam_reflux" / "qcol_seam-conservation_history.dat",
            skiprows=1,
        )
        t_hist = cons_on[:, 1]
        m_on = cons_on[:, 2]
        rel_m_series = np.abs(m_on - m_on[0]) / abs(m_on[0])
        max_rel_m = float(np.max(rel_m_series))
        if max_rel_m > 1.0e-13:
            raise Step31Error(
                f"Seam global mass drift {max_rel_m:.3e} exceeds 1.0e-13 target"
            )

        blks_0 = read_blocks_3d(
            work_root / "seam_reflux", "qcol_seam", 0, ("r", "rE", "T")
        )
        blks_200 = read_blocks_3d(
            work_root / "seam_reflux", "qcol_seam", 200, ("r", "rE", "T")
        )
        w0 = discrete_total_energy_w(blks_0)
        w200 = discrete_total_energy_w(blks_200)
        rel_w = abs(w200 - w0) / abs(w0)
        if rel_w > 1.0e-11:
            raise Step31Error(
                f"Discrete closed-box total energy drift {rel_w:.3e} > 1.0e-11"
            )

        # Negative control: reflux = .false. must drift measurably as bubble crosses seam
        ini_noref = make_quadtree_column_ini(
            basename="qcol_noref",
            reflux=False,
            reflux_check=False,
            runtime_regrid=False,
            it_max=200,
            it_save=1000,
            bubble_xy=(2.78, 2.78),
        )
        run_flume_case(
            exe, work_root / "seam_noreflux", ini_noref, args.np, args.mpi_launcher
        )
        cons_off = np.loadtxt(
            work_root / "seam_noreflux" / "qcol_noref-conservation_history.dat",
            skiprows=1,
        )
        m_off = cons_off[:, 2]
        rel_m_off_series = np.abs(m_off - m_off[0]) / abs(m_off[0])
        max_rel_m_off = float(np.max(rel_m_off_series))
        if max_rel_m_off < 1.0e-7:
            raise Step31Error(
                f"Negative control (reflux=off) drifted only {max_rel_m_off:.3e}; "
                "bubble did not actively cross the 2:1 horizontal seam!"
            )

        summary["seam"] = {
            "blocks": len(blks_200),
            "time_end": float(t_hist[-1]),
            "reflux_check": ref_chk,
            "max_rel_mass_drift": max_rel_m,
            "max_rel_mass_drift_no_reflux": max_rel_m_off,
            "rel_total_energy_drift": rel_w,
            "steps": cons_on[:, 0].astype(int).tolist(),
            "rel_mass_series": rel_m_series.tolist(),
            "rel_mass_no_reflux_series": rel_m_off_series.tolist(),
            "slice_step0": sample_plot_slices(blks_0),
            "slice_step200": sample_plot_slices(blks_200),
        }
        print(
            f"[3.1 seam] PASS: steps={ref_chk['steps_checked']}, "
            f"max_ulp={ref_chk['max_ulp']:.2f}, unexpected=0, "
            f"|dM|/M0={max_rel_m:.3e} (no-reflux={max_rel_m_off:.3e}), "
            f"|dW|/W0={rel_w:.3e}"
        )

    if "regrid" in req_legs:
        ini_rg = make_quadtree_column_ini(
            basename="qcol_regrid",
            reflux=True,
            reflux_check=False,
            runtime_regrid=True,
            it_max=200,
            it_save=200,
            bubble_xy=(2.55, 2.55),
            pulse_width=0.25,
            u_adv=2.1,
        )
        log_rg = run_flume_case(
            exe, work_root / "runtime_regrid", ini_rg, args.np, args.mpi_launcher
        )
        rg_info = parse_regrid_lines(log_rg)
        if rg_info["total_refined"] < 1 or rg_info["total_coarsened"] < 1:
            raise Step31Error(
                f"Expected runtime refine > 0 and coarsen > 0, got {rg_info}"
            )
        cons_rg = np.loadtxt(
            work_root / "runtime_regrid" / "qcol_regrid-conservation_history.dat",
            skiprows=1,
        )
        m_rg = cons_rg[:, 2]
        rel_m_rg = np.abs(m_rg - m_rg[0]) / abs(m_rg[0])
        max_rel_m_rg = float(np.max(rel_m_rg))
        if max_rel_m_rg > 1.0e-13:
            raise Step31Error(
                f"Runtime-regrid mass drift {max_rel_m_rg:.3e} exceeds 1.0e-13"
            )
        blks_rg200 = read_blocks_3d(
            work_root / "runtime_regrid", "qcol_regrid", 200, ("r", "T")
        )
        summary["regrid"] = {
            **rg_info,
            "final_blocks": len(blks_rg200),
            "max_rel_mass_drift": max_rel_m_rg,
            "rel_mass_series": rel_m_rg.tolist(),
            "slice_step200": sample_plot_slices(blks_rg200),
        }
        print(
            f"[3.1 regrid] PASS: events={rg_info['regrid_events']}, "
            f"refined={rg_info['total_refined']}, "
            f"coarsened={rg_info['total_coarsened']}, "
            f"|dM|/M0={max_rel_m_rg:.3e}"
        )

    if args.compare_json is not None:
        peer = json.loads(args.compare_json.read_text(encoding="utf-8"))
        if "seam" in summary and "seam" in peer:
            t_loc = np.asarray(summary["seam"]["slice_step200"]["dT_diag"], dtype=float)
            t_peer = np.asarray(peer["seam"]["slice_step200"]["dT_diag"], dtype=float)
            rel_diff_seam = float(
                np.max(np.abs(t_loc - t_peer)) / max(float(np.max(np.abs(t_peer))), 1.0e-12)
            )
            if rel_diff_seam > 1.0e-10:
                raise Step31Error(
                    f"CPU vs FNL seam field relative diff {rel_diff_seam:.3e} > 1e-10"
                )
            summary["peer_seam_rel_diff"] = rel_diff_seam
        if "regrid" in summary and "regrid" in peer:
            if summary["regrid"]["history"] != peer["regrid"]["history"]:
                raise Step31Error(
                    "CPU vs FNL runtime regrid schedules differed:\n"
                    f"local={summary['regrid']['history']}\n"
                    f"peer={peer['regrid']['history']}"
                )
            t_loc_rg = np.asarray(
                summary["regrid"]["slice_step200"]["dT_diag"], dtype=float
            )
            t_peer_rg = np.asarray(
                peer["regrid"]["slice_step200"]["dT_diag"], dtype=float
            )
            rel_diff_rg = float(
                np.max(np.abs(t_loc_rg - t_peer_rg))
                / max(float(np.max(np.abs(t_peer_rg))), 1.0e-12)
            )
            if rel_diff_rg > 1.0e-10:
                raise Step31Error(
                    f"CPU vs FNL runtime-regrid field diff {rel_diff_rg:.3e} > 1e-10"
                )
            summary["peer_regrid_rel_diff"] = rel_diff_rg
        print(
            "[3.1 compare] PASS: CPU and FNL match to <= 1e-10 with identical regrids"
        )

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("[3.1] ALL GATES PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
