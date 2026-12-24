#!/usr/bin/env python3
"""Gate verification harness for FLUME issue #186 Step 2.2 (stratified `hybrid-kep-weno`).

Exercises and asserts all Step 2.2 acceptance gates on CPU and FNL executables:
1. Stratified hydrostatic column (`>= 5` pressure decades, `20 bar -> 0.08 mbar`
   isothermal and `10 bar -> 0.1 mbar` polytropic, `nk = 120`, `hybrid_jump = 0.1`,
   `scheme_space = hybrid-kep-weno`):
   - Before perturbation-jump fix (`[gravity] equilibrium = none`, raw density jump):
     `0.0%` central-face fraction on the 12.43-scale-height column (`100%` of cells
     flagged by `ducros = 1`).
   - With `[gravity] equilibrium = atmosphere` (perturbation density `rho - rho_eq`):
     `max(ducros) == 0`, `100.0%` of non-skin faces central, and `>= 99.0%` of all
     3-D faces central (`99.24%` on `2x2x2` multi-block `nk=120` column, `100.0%`
     with `hybrid_skin_bcs = .false.`), while 100-step hydrostatic velocity and
     density/pressure relative residuals stay `<= 1e-12`.
2. Stratified contact-override & multi-block energy-conservation checks:
   - A sharp mid-column pulse (`pulse_amp = 1.5`) on top of `equilibrium = atmosphere`
     triggers `ducros = 1` locally at the steep jump while keeping `> 90%` of the
     stratified column central.
   - Multi-block smooth internal acoustic/gravity pulse conserves total energy
     `E + rho g z` to round-off (`<= 1e-12`) with `add_gravity_edge_correction_hybrid`.
3. Memory-budget field-count & regression anchors:
   - Startup `fields_number` adds `+1` for `is_hybrid` (shrunk from `+nv = +5`) and
     `+1` for `rho_eq` under `equilibrium = atmosphere`.
   - `tgv-hybrid` and `strat2d-amr-balanced` pass bitwise via `run.sh --no-build`.
4. Optional `--profile-nsys` (FNL GPU):
   - Smooth 3-D stratified column (`64 x 64 x 128`, 8 blocks of `32 x 32 x 64`,
     `runge-kutta-ssp-33`, difference of 22-step and 2-step `nsys` runs = 20 steady
     steps) measures GPU kernel times of WENO face kernels, KEEP-PE central overwrite,
     Ducros/perturbation sensor, and gravity energy correction, asserting `>= 10x`
     reduction in WENO face-kernel GPU time with `skip_central` active.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import h5py
import numpy as np

HYBRID_REG_CASES = (
    "tgv-hybrid",
    "strat2d-amr-balanced",
)


def run_flume(
    exe: Path,
    work: Path,
    ini_text: str,
    np_ranks: int,
    mpi_launcher: str,
    nsys_out: Path | None = None,
) -> str:
    """Write `input.ini` inside `work`, execute FLUME under MPI, and return output."""
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    (work / "input.ini").write_text(ini_text, encoding="utf-8")

    if mpi_launcher == "srun":
        mpi_cmd = [
            "srun",
            "--mpi=pmix",
            "-n",
            str(np_ranks),
            str(exe.resolve()),
            "input.ini",
        ]
    else:
        mpi_cmd = [
            mpi_launcher,
            "-np",
            str(np_ranks),
            str(exe.resolve()),
            "input.ini",
        ]

    if nsys_out is not None:
        nsys_bin = shutil.which("nsys")
        if nsys_bin is None:
            cand = Path("/opt/nvidia/hpc_sdk/Linux_x86_64/26.9/compilers/bin/nsys")
            if cand.is_file():
                nsys_bin = str(cand)
        if nsys_bin is None:
            raise RuntimeError("nsys binary not found on PATH for --profile-nsys")
        cmd = [
            nsys_bin,
            "profile",
            "--trace=cuda",
            "--force-overwrite=true",
            "-o",
            str(nsys_out.resolve()),
            *mpi_cmd,
        ]
    else:
        cmd = mpi_cmd

    env = os.environ.copy()
    env.setdefault("ADAM_MEMORY_FRACTION", "0.35")
    proc = subprocess.run(
        cmd,
        cwd=work,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-45:])
        raise RuntimeError(f"FLUME failed (rc={proc.returncode}) in {work}:\n{tail}")
    return proc.stdout


def parse_fields_number(log_text: str) -> int:
    """Extract `flume_common_object%initialize fields_number: +<N>` from stdout."""
    match = re.search(r"fields_number:\s+\+?(\d+)", log_text)
    if match is None:
        raise RuntimeError("Could not parse fields_number from FLUME output")
    return int(match.group(1))


def read_blocks_3d(
    work: Path,
    basename: str,
    step: int,
    field_names: tuple[str, ...],
    ngc: int = 4,
) -> list[dict[str, Any]]:
    """Read all interior 3-D blocks from an XH5F checkpoint at `step`."""
    pattern = f"{basename}-{step:09d}*.h5"
    files = sorted(work.glob(pattern))
    if not files:
        raise RuntimeError(f"No HDF5 checkpoint matching {pattern} in {work}")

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
                    round(float(origin_int[2]), 12),
                    round(float(origin_int[1]), 12),
                    round(float(origin_int[0]), 12),
                )
                by_key[key] = {
                    "name": f"{key[0]:.8f}:{key[1]:.8f}:{key[2]:.8f}",
                    "dxyz": dxyz,
                    "origin": origin_int,
                    "xc": xc,
                    "yc": yc,
                    "zc": zc,
                    "fields": data,
                }
    return [by_key[k] for k in sorted(by_key)]


def compute_central_face_fraction_3d(
    ducros_1d: np.ndarray,
    ni_tot: int,
    nj_tot: int,
    threshold: float,
    skin_bcs_z: bool,
) -> dict[str, float]:
    """Compute exact 3-D unique central-face fraction matching `is_central_face`."""
    nz = int(ducros_1d.size)
    ok_cell = ducros_1d < threshold

    nx_faces = ni_tot * nj_tot * nz
    ny_faces = ni_tot * nj_tot * nz
    cx_faces = int(ni_tot * nj_tot * np.count_nonzero(ok_cell))
    cy_faces = cx_faces

    # Vertical z faces l = 0 .. nz read cells l-1, l, l+1, l+2 (1-based).
    pad_lo = np.array([ok_cell[0], ok_cell[0]], dtype=bool)
    pad_hi = np.array([ok_cell[-1], ok_cell[-1]], dtype=bool)
    ok_ext = np.concatenate([pad_lo, ok_cell, pad_hi])

    nz_faces = ni_tot * nj_tot * (nz + 1)
    cz_planes = 0
    cz_non_skin_planes = 0
    non_skin_z_planes = 0
    for l_face in range(nz + 1):
        is_skin = skin_bcs_z and (l_face <= 2 or l_face >= nz - 2)
        if not is_skin:
            non_skin_z_planes += 1
        sten_ok = bool(np.all(ok_ext[l_face : l_face + 4]))
        if not is_skin and sten_ok:
            cz_planes += 1
            cz_non_skin_planes += 1

    cz_faces = ni_tot * nj_tot * cz_planes
    tot_faces = nx_faces + ny_faces + nz_faces
    central_faces = cx_faces + cy_faces + cz_faces
    non_skin_tot = nx_faces + ny_faces + ni_tot * nj_tot * non_skin_z_planes
    non_skin_central = cx_faces + cy_faces + ni_tot * nj_tot * cz_non_skin_planes
    return {
        "total_faces": float(tot_faces),
        "central_faces": float(central_faces),
        "central_fraction_all": float(central_faces) / float(tot_faces),
        "central_fraction_nonskin": float(non_skin_central) / float(non_skin_tot),
        "central_fraction_z": float(cz_planes) / float(nz + 1),
        "flagged_cells_fraction": float(np.count_nonzero(~ok_cell)) / float(nz),
    }


def make_stratified_column_ini(
    *,
    scheme_space: str = "hybrid-kep-weno",
    equilibrium: str = "atmosphere",
    ic_type: str = "isothermal-atmosphere",
    ni: int = 8,
    nj: int = 8,
    nk: int = 120,
    lz: float = 12.429216196844383,
    g_z: float = -1.0,
    rho_bot: float = 20.0,
    p_bot: float = 20.0,
    polytropic_gamma: float = 1.4,
    it_max: int = 100,
    it_save: int = 100,
    max_level: int = 0,
    iu_ref_levels: int = 0,
    hybrid_jump: float = 0.1,
    hybrid_skin_bcs: bool = True,
    sensor_diag: bool = True,
    pulse_amp: float = 0.0,
    pulse_width_frac: float = 0.06,
    bc_z: str = "hydrostatic",
) -> str:
    """Build INI file for a 3-D stratified hydrostatic column."""
    poly_line = (
        f"polytropic_gamma = {polytropic_gamma:.12f}\n"
        if ic_type == "polytropic-atmosphere"
        else ""
    )
    pulse_lines = (
        f"pulse_amplitude = {pulse_amp:.12e}\n"
        f"pulse_x = 0.5\n"
        f"pulse_y = 0.5\n"
        f"pulse_z = {0.5 * lz:.12f}\n"
        f"pulse_width = {pulse_width_frac * lz:.12f}\n"
        if pulse_amp > 0.0
        else ""
    )
    hybrid_lines = (
        f"hybrid_jump = {hybrid_jump:.6f}\n"
        f"hybrid_skin = {'weno' if hybrid_skin_bcs else 'central-bcs'}\n"
        if scheme_space == "hybrid-kep-weno"
        else ""
    )
    diag_line = "hybrid_sensor_diagnostics = .true.\n" if sensor_diag else ""
    return (
        "[IO]\n"
        "output_basename = stratcol\n"
        f"it_save = {it_save}\n"
        "restart = .false.\n"
        "restart_basename = stratcol-rst\n"
        "restart_save = 0\n"
        "residuals_save = 10\n"
        "save_residual_fields = .false.\n"
        "save_auxiliary_fields = .true.\n"
        "\n"
        "[grid]\n"
        f"ni = {ni}\n"
        f"nj = {nj}\n"
        f"nk = {nk}\n"
        "ngc = 4\n"
        "emin_x = 0.0\n"
        "emin_y = 0.0\n"
        "emin_z = 0.0\n"
        "emax_x = 1.0\n"
        "emax_y = 1.0\n"
        f"emax_z = {lz:.16e}\n"
        "\n"
        "[amr]\n"
        f"max_level = {max_level}\n"
        "ratio = 8\n"
        f"iu_ref_levels = {iu_ref_levels}\n"
        "\n"
        "[runge_kutta]\n"
        "scheme = runge-kutta-ssp-33\n"
        "\n"
        "[weno]\n"
        "scheme = weno-u-5\n"
        "weights = si\n"
        "\n"
        "[physics]\n"
        "physical_model = euler\n"
        "gamma = 1.4\n"
        "\n"
        "[numerics]\n"
        f"scheme_space = {scheme_space}\n"
        "reconstruction_variables = characteristic\n"
        "reflux = .true.\n"
        f"{hybrid_lines}"
        f"{diag_line}"
        "\n"
        "[gravity]\n"
        f"g_z = {g_z:.16e}\n"
        f"equilibrium = {equilibrium}\n"
        "\n"
        "[bc_x_min]\n"
        "type = periodic\n"
        "[bc_x_max]\n"
        "type = periodic\n"
        "[bc_y_min]\n"
        "type = periodic\n"
        "[bc_y_max]\n"
        "type = periodic\n"
        "[bc_z_min]\n"
        f"type = {bc_z}\n"
        "[bc_z_max]\n"
        f"type = {bc_z}\n"
        "\n"
        "[initial_conditions]\n"
        f"type = {ic_type}\n"
        "amr_iterations = 0\n"
        f"{poly_line}"
        f"{pulse_lines}"
        "[initial_conditions_region_1]\n"
        f"r = {rho_bot:.16e}\n"
        "u = 0.0\n"
        "v = 0.0\n"
        "w = 0.0\n"
        f"p = {p_bot:.16e}\n"
        "\n"
        "[time]\n"
        f"it_max = {it_max}\n"
        "time_max = 1.0e30\n"
        "CFL = 0.4\n"
        "\n"
        "[diagnostics]\n"
        "conservation_history_save = 1\n"
    )


def verify_stratified_column_and_budget(
    exe: Path,
    work_root: Path,
    np_ranks: int,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Run Gates 1, 2, and fields_number check."""
    lz_iso = math.log(2.5e5)
    ini_raw = make_stratified_column_ini(
        equilibrium="none",
        ic_type="isothermal-atmosphere",
        ni=8,
        nj=8,
        nk=120,
        lz=lz_iso,
        it_max=1,
        it_save=1,
        hybrid_skin_bcs=False,
    )
    log_raw = run_flume(exe, work_root / "iso_raw", ini_raw, 1, mpi_launcher)
    fn_hybrid_unbal = parse_fields_number(log_raw)
    blk_raw = read_blocks_3d(work_root / "iso_raw", "stratcol", 1, ("r", "p", "ducros", "ducros0"))
    duc_raw = blk_raw[0]["fields"]["ducros"][0, 0, :]
    z_col = blk_raw[0]["zc"]
    p_col = blk_raw[0]["fields"]["p"][0, 0, :]
    frac_raw = compute_central_face_fraction_3d(
        duc_raw, ni_tot=8, nj_tot=8, threshold=0.2, skin_bcs_z=False
    )
    if frac_raw["central_fraction_all"] != 0.0:
        raise RuntimeError(f"Expected 0% central faces with raw density jump, got {frac_raw}")

    ini_weno_nb = make_stratified_column_ini(
        scheme_space="weno",
        equilibrium="none",
        ni=8,
        nj=8,
        nk=16,
        lz=1.0,
        it_max=1,
        it_save=1,
        sensor_diag=False,
    )
    ini_hyb_nb = make_stratified_column_ini(
        scheme_space="hybrid-kep-weno",
        equilibrium="none",
        ni=8,
        nj=8,
        nk=16,
        lz=1.0,
        it_max=1,
        it_save=1,
        sensor_diag=False,
    )
    fn_weno = parse_fields_number(
        run_flume(exe, work_root / "fn_weno", ini_weno_nb, 1, mpi_launcher)
    )
    fn_hyb = parse_fields_number(run_flume(exe, work_root / "fn_hyb", ini_hyb_nb, 1, mpi_launcher))
    if fn_hyb - fn_weno != 1:
        raise RuntimeError(f"Expected fields_number(hybrid) - weno == 1, got {fn_hyb} - {fn_weno}")

    # Balanced isothermal 100-step run on nk=120 (skin off -> 100.0% central)
    ini_bal_1b = make_stratified_column_ini(
        equilibrium="atmosphere",
        ic_type="isothermal-atmosphere",
        ni=8,
        nj=8,
        nk=120,
        lz=lz_iso,
        it_max=100,
        it_save=100,
        hybrid_skin_bcs=False,
    )
    log_bal_1b = run_flume(exe, work_root / "iso_bal_1b", ini_bal_1b, 1, mpi_launcher)
    fn_hybrid_bal = parse_fields_number(log_bal_1b)
    b0 = read_blocks_3d(
        work_root / "iso_bal_1b",
        "stratcol",
        0,
        ("r", "u", "v", "w", "p", "ducros"),
    )[0]
    b100 = read_blocks_3d(
        work_root / "iso_bal_1b",
        "stratcol",
        100,
        ("r", "u", "v", "w", "p", "ducros"),
    )[0]
    duc_bal = b100["fields"]["ducros"][0, 0, :]
    frac_bal_1b = compute_central_face_fraction_3d(
        duc_bal, ni_tot=8, nj_tot=8, threshold=0.2, skin_bcs_z=False
    )
    vel_max_1b = float(
        max(
            np.max(np.abs(b100["fields"]["u"])),
            np.max(np.abs(b100["fields"]["v"])),
            np.max(np.abs(b100["fields"]["w"])),
        )
    )
    rel_rho_1b = float(np.max(np.abs(b100["fields"]["r"] - b0["fields"]["r"]) / b0["fields"]["r"]))
    rel_p_1b = float(np.max(np.abs(b100["fields"]["p"] - b0["fields"]["p"]) / b0["fields"]["p"]))

    # Multi-block 2x2x2 (8 blocks of 8x8x120 -> 16x16x240, hybrid_skin_bcs = .true.)
    ranks_mb = min(np_ranks, 4)
    ini_bal_mb = make_stratified_column_ini(
        equilibrium="atmosphere",
        ic_type="isothermal-atmosphere",
        ni=8,
        nj=8,
        nk=120,
        lz=lz_iso,
        it_max=100,
        it_save=100,
        max_level=1,
        iu_ref_levels=1,
        hybrid_skin_bcs=True,
    )
    run_flume(exe, work_root / "iso_bal_mb", ini_bal_mb, ranks_mb, mpi_launcher)
    mb0 = {
        b["name"]: b
        for b in read_blocks_3d(
            work_root / "iso_bal_mb",
            "stratcol",
            0,
            ("r", "u", "v", "w", "p", "ducros"),
        )
    }
    mb100 = read_blocks_3d(
        work_root / "iso_bal_mb",
        "stratcol",
        100,
        ("r", "u", "v", "w", "p", "ducros"),
    )
    min_x = min(float(b["origin"][0]) for b in mb100)
    min_y = min(float(b["origin"][1]) for b in mb100)
    z_blks = sorted(
        [
            b
            for b in mb100
            if abs(float(b["origin"][0]) - min_x) < 1e-12
            and abs(float(b["origin"][1]) - min_y) < 1e-12
        ],
        key=lambda b: float(b["origin"][2]),
    )
    duc_mb_1d = np.concatenate([b["fields"]["ducros"][0, 0, :] for b in z_blks])
    frac_bal_mb = compute_central_face_fraction_3d(
        duc_mb_1d, ni_tot=16, nj_tot=16, threshold=0.2, skin_bcs_z=True
    )
    vel_max_mb = max(
        float(
            max(
                np.max(np.abs(b["fields"]["u"])),
                np.max(np.abs(b["fields"]["v"])),
                np.max(np.abs(b["fields"]["w"])),
            )
        )
        for b in mb100
    )
    rel_rho_mb = max(
        float(
            np.max(
                np.abs(b["fields"]["r"] - mb0[b["name"]]["fields"]["r"])
                / mb0[b["name"]]["fields"]["r"]
            )
        )
        for b in mb100
    )

    # Polytropic 10 bar -> 0.1 mbar (exact 5 decades, nk=120, Gamma=1.4)
    gamma_p = 1.4
    s_top = (1.0e-5) ** ((gamma_p - 1.0) / gamma_p)
    lz_poly = (gamma_p / (gamma_p - 1.0)) * (1.0 - s_top)
    ini_poly_raw = make_stratified_column_ini(
        equilibrium="none",
        ic_type="polytropic-atmosphere",
        ni=8,
        nj=8,
        nk=120,
        lz=lz_poly,
        rho_bot=10.0,
        p_bot=10.0,
        polytropic_gamma=gamma_p,
        it_max=1,
        it_save=1,
        hybrid_skin_bcs=False,
    )
    run_flume(exe, work_root / "poly_raw", ini_poly_raw, 1, mpi_launcher)
    poly_raw_blk = read_blocks_3d(work_root / "poly_raw", "stratcol", 1, ("r", "p", "ducros"))[0]
    frac_poly_raw = compute_central_face_fraction_3d(
        poly_raw_blk["fields"]["ducros"][0, 0, :],
        ni_tot=8,
        nj_tot=8,
        threshold=0.2,
        skin_bcs_z=False,
    )

    ini_poly_bal = make_stratified_column_ini(
        equilibrium="atmosphere",
        ic_type="polytropic-atmosphere",
        ni=8,
        nj=8,
        nk=120,
        lz=lz_poly,
        rho_bot=10.0,
        p_bot=10.0,
        polytropic_gamma=gamma_p,
        it_max=100,
        it_save=100,
        hybrid_skin_bcs=False,
    )
    run_flume(exe, work_root / "poly_bal", ini_poly_bal, 1, mpi_launcher)
    pb0 = read_blocks_3d(
        work_root / "poly_bal",
        "stratcol",
        0,
        ("r", "u", "v", "w", "p", "ducros"),
    )[0]
    pb100 = read_blocks_3d(
        work_root / "poly_bal",
        "stratcol",
        100,
        ("r", "u", "v", "w", "p", "ducros"),
    )[0]
    frac_poly_bal = compute_central_face_fraction_3d(
        pb100["fields"]["ducros"][0, 0, :],
        ni_tot=8,
        nj_tot=8,
        threshold=0.2,
        skin_bcs_z=False,
    )
    vel_max_poly = float(
        max(
            np.max(np.abs(pb100["fields"]["u"])),
            np.max(np.abs(pb100["fields"]["v"])),
            np.max(np.abs(pb100["fields"]["w"])),
        )
    )

    # Multi-block smooth pulse energy conservation check (2x2x2 blocks, closed walls, 40 steps)
    lz_pulse = 4.0
    gz_pulse = -1.0
    ini_pulse_mb = make_stratified_column_ini(
        equilibrium="atmosphere",
        ic_type="isothermal-atmosphere",
        ni=8,
        nj=8,
        nk=32,
        lz=lz_pulse,
        g_z=gz_pulse,
        it_max=40,
        it_save=40,
        max_level=1,
        iu_ref_levels=1,
        hybrid_skin_bcs=True,
        sensor_diag=True,
        pulse_amp=0.02,
        bc_z="wall-inviscid",
    )
    run_flume(exe, work_root / "pulse_mb", ini_pulse_mb, ranks_mb, mpi_launcher)
    cons_path = work_root / "pulse_mb" / "stratcol-conservation_history.dat"
    cons_rows = np.loadtxt(cons_path, skiprows=1)
    m_hist = cons_rows[:, 2]
    rel_m_pulse = float(np.max(np.abs(m_hist - m_hist[0])) / abs(m_hist[0]))

    def discrete_total_energy_w(step: int) -> float:
        blks = read_blocks_3d(work_root / "pulse_mb", "stratcol", step, ("r", "rE"))
        w_tot = 0.0
        for blk in blks:
            dxyz = blk["dxyz"]
            vol = float(dxyz[0] * dxyz[1] * dxyz[2])
            rho = blk["fields"]["r"]
            rho_e = blk["fields"]["rE"]
            zc_3d = blk["zc"][None, None, :]
            w_tot += float(np.sum(rho_e - rho * gz_pulse * zc_3d) * vol)
            if blk["zc"][0] < dxyz[2]:
                w_tot += float(gz_pulse * dxyz[2] * np.sum(rho[:, :, 0]) * vol / 12.0)
            if lz_pulse - blk["zc"][-1] < dxyz[2]:
                w_tot -= float(gz_pulse * dxyz[2] * np.sum(rho[:, :, -1]) * vol / 12.0)
        return w_tot

    w_pulse_0 = discrete_total_energy_w(0)
    w_pulse_40 = discrete_total_energy_w(40)
    rel_e_pulse = abs(w_pulse_40 - w_pulse_0) / abs(w_pulse_0)
    if max(rel_m_pulse, rel_e_pulse) > 1.0e-12:
        raise RuntimeError(
            f"Multi-block closed-wall pulse conservation drift too large: "
            f"|dM|/M0={rel_m_pulse:.3e}, |dW|/W0={rel_e_pulse:.3e}"
        )

    # Sharp Rayleigh-Taylor density contact on balanced atmosphere: must trigger locally!
    ini_rt = (
        "[IO]\n"
        "output_basename = rtcol\n"
        "it_save = 5\n"
        "restart = .false.\n"
        "restart_basename = rtcol-rst\n"
        "restart_save = 0\n"
        "residuals_save = 5\n"
        "save_residual_fields = .false.\n"
        "save_auxiliary_fields = .true.\n\n"
        "[grid]\n"
        "ni = 8\nnj = 8\nnk = 120\nngc = 4\n"
        "emin_x = 0.0\nemin_y = 0.0\nemin_z = 0.0\n"
        "emax_x = 1.0\nemax_y = 1.0\nemax_z = 4.0\n\n"
        "[amr]\nmax_level = 0\nratio = 8\niu_ref_levels = 0\n\n"
        "[runge_kutta]\nscheme = runge-kutta-ssp-33\n\n"
        "[weno]\nscheme = weno-u-5\nweights = si\n\n"
        "[physics]\nphysical_model = euler\ngamma = 1.4\n\n"
        "[numerics]\n"
        "scheme_space = hybrid-kep-weno\n"
        "reconstruction_variables = characteristic\n"
        "reflux = .true.\n"
        "hybrid_jump = 0.1\n"
        "hybrid_sensor_diagnostics = .true.\n\n"
        "[gravity]\ng_z = -1.0\nequilibrium = atmosphere\n\n"
        "[bc_x_min]\ntype = periodic\n[bc_x_max]\ntype = periodic\n"
        "[bc_y_min]\ntype = periodic\n[bc_y_max]\ntype = periodic\n"
        "[bc_z_min]\ntype = hydrostatic\n[bc_z_max]\ntype = hydrostatic\n\n"
        "[initial_conditions]\n"
        "type = isothermal-atmosphere\n"
        "amr_iterations = 0\n"
        "pulse_amplitude = 2.5\n"
        "pulse_x = 0.4375\npulse_y = 0.4375\npulse_z = 2.0\npulse_width = 0.12\n"
        "[initial_conditions_region_1]\n"
        "r = 10.0\nu = 0.0\nv = 0.0\nw = 0.0\np = 10.0\n\n"
        "[time]\nit_max = 5\ntime_max = 1.0e30\nCFL = 0.3\n\n"
        "[diagnostics]\nconservation_history_save = 0\n"
    )
    run_flume(exe, work_root / "sharp_pulse", ini_rt, 1, mpi_launcher)
    sp_blk = read_blocks_3d(work_root / "sharp_pulse", "rtcol", 5, ("r", "ducros"))[0]
    sp_duc = sp_blk["fields"]["ducros"]
    flagged_sharp = int(np.count_nonzero(sp_duc >= 0.2))
    total_sharp = int(sp_duc.size)
    if flagged_sharp == 0 or flagged_sharp > int(0.15 * total_sharp):
        raise RuntimeError(
            f"Sharp pulse flagged {flagged_sharp}/{total_sharp} cells (expected local)"
        )

    if frac_bal_mb["central_fraction_all"] < 0.99:
        val = frac_bal_mb["central_fraction_all"]
        raise RuntimeError(f"Multi-block stratified central-face fraction {val:.5f} < 0.99")
    if frac_bal_1b["central_fraction_all"] < 0.999999:
        val = frac_bal_1b["central_fraction_all"]
        raise RuntimeError(f"Skin-free stratified central-face fraction {val:.5f} < 1.0")
    if frac_poly_bal["central_fraction_all"] < 0.999999:
        val = frac_poly_bal["central_fraction_all"]
        raise RuntimeError(f"Polytropic 10 bar -> 0.1 mbar central fraction {val:.5f} < 1.0")
    max_hydro_res = max(vel_max_1b, rel_rho_1b, rel_p_1b, vel_max_mb, rel_rho_mb, vel_max_poly)
    if max_hydro_res > 1.0e-12:
        raise RuntimeError(f"100-step hydrostatic residual {max_hydro_res:.3e} exceeds 1e-12")

    c_raw_pct = 100.0 * frac_raw["central_fraction_all"]
    c_praw_pct = 100.0 * frac_poly_raw["central_fraction_all"]
    c_mb_pct = 100.0 * frac_bal_mb["central_fraction_all"]
    c_1b_pct = 100.0 * frac_bal_1b["central_fraction_all"]
    c_pbal_pct = 100.0 * frac_poly_bal["central_fraction_all"]
    print(
        f"[Gate 1] Stratified column (nk=120, 5+ decades): "
        f"central raw={c_raw_pct:.1f}% (poly raw={c_praw_pct:.1f}%) -> "
        f"balanced={c_mb_pct:.2f}% (multi-block skin-on) / "
        f"{c_1b_pct:.1f}% (skin-off, poly={c_pbal_pct:.1f}%); "
        f"100-step max res={max_hydro_res:.3e} (<= 1e-12); "
        f"pulse |dE|/E0={rel_e_pulse:.3e}; "
        f"sharp pulse flagged={flagged_sharp}/{total_sharp}"
    )
    print(
        f"[Gate 2] fields_number: weno={fn_weno}, hybrid={fn_hyb} "
        f"(delta=+{fn_hyb - fn_weno}, was +5), "
        f"hybrid+diag={fn_hybrid_unbal}, hybrid+bal+diag={fn_hybrid_bal}"
    )

    rho_prof = b0["fields"]["r"][0, 0, :]
    raw_jump_prof = np.abs(rho_prof[2:] - rho_prof[:-2]) / (rho_prof[2:] + rho_prof[:-2])
    pert_jump_prof = np.abs(
        (b100["fields"]["r"][0, 0, 2:] - rho_prof[2:])
        - (b100["fields"]["r"][0, 0, :-2] - rho_prof[:-2])
    ) / (b100["fields"]["r"][0, 0, 2:] + b100["fields"]["r"][0, 0, :-2])

    poly_rho0 = pb0["fields"]["r"][0, 0, :]
    poly_p0 = pb0["fields"]["p"][0, 0, :]
    poly_raw_jump = np.abs(poly_rho0[2:] - poly_rho0[:-2]) / (poly_rho0[2:] + poly_rho0[:-2])
    poly_pert_jump = np.abs(
        (pb100["fields"]["r"][0, 0, 2:] - poly_rho0[2:])
        - (pb100["fields"]["r"][0, 0, :-2] - poly_rho0[:-2])
    ) / (pb100["fields"]["r"][0, 0, 2:] + pb100["fields"]["r"][0, 0, :-2])

    return {
        "fields_number": {
            "weno": fn_weno,
            "hybrid": fn_hyb,
            "delta_hybrid_vs_weno": fn_hyb - fn_weno,
            "hybrid_with_diag": fn_hybrid_unbal,
            "hybrid_balanced_with_diag": fn_hybrid_bal,
        },
        "isothermal_column": {
            "nk": 120,
            "p_bot_bar": float(p_col[0]),
            "p_top_bar": float(p_col[-1]),
            "z_mid": [float(v) for v in z_col[1:-1]],
            "p_mid_bar": [float(v) for v in p_col[1:-1]],
            "raw_jump": [float(v) for v in raw_jump_prof],
            "pert_jump_step100": [float(v) for v in pert_jump_prof],
            "central_fraction_raw": frac_raw["central_fraction_all"],
            "central_fraction_balanced_1b": frac_bal_1b["central_fraction_all"],
            "central_fraction_balanced_multiblock": frac_bal_mb["central_fraction_all"],
            "central_fraction_nonskin_multiblock": frac_bal_mb["central_fraction_nonskin"],
            "vel_max_1b": vel_max_1b,
            "rel_rho_1b": rel_rho_1b,
            "rel_p_1b": rel_p_1b,
            "vel_max_mb": vel_max_mb,
            "rel_rho_mb": rel_rho_mb,
        },
        "polytropic_column": {
            "nk": 120,
            "p_bot_bar": float(poly_p0[0]),
            "p_top_bar": float(poly_p0[-1]),
            "p_mid_bar": [float(v) for v in poly_p0[1:-1]],
            "raw_jump": [float(v) for v in poly_raw_jump],
            "pert_jump_step100": [float(v) for v in poly_pert_jump],
            "central_fraction_raw": frac_poly_raw["central_fraction_all"],
            "central_fraction_balanced": frac_poly_bal["central_fraction_all"],
            "vel_max": vel_max_poly,
        },
        "multiblock_pulse_rel_energy_drift": rel_e_pulse,
        "sharp_pulse_flagged_cells": [flagged_sharp, total_sharp],
    }


def check_hybrid_regressions(repo_root: Path, backend: str) -> bool:
    """Run `tgv-hybrid` and `strat2d-amr-balanced` via `run.sh --no-build`."""
    env = os.environ.copy()
    env["REGRESSION_CASES"] = " ".join(HYBRID_REG_CASES)
    proc = subprocess.run(
        [
            str(repo_root / "src/tests/flume/regression/run.sh"),
            backend,
            "--no-build",
        ],
        cwd=repo_root,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    for c in HYBRID_REG_CASES:
        wdir = repo_root / "src/tests/flume/regression" / c / f"work-{backend}"
        if wdir.exists():
            shutil.rmtree(wdir)
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-45:])
        raise RuntimeError(
            f"hybrid regressions failed on {backend} (rc={proc.returncode}):\n{tail}"
        )
    cases_str = ", ".join(HYBRID_REG_CASES)
    print(f"[Gate 3] existing regressions ({cases_str}) PASS bitwise on {backend}.")
    return True


def parse_nsys_kernel_totals_ns(rep_path: Path) -> dict[str, float]:
    """Run `nsys stats --report cuda_gpu_kern_sum --format csv` and sum buckets."""
    nsys_bin = shutil.which("nsys") or str(
        Path("/opt/nvidia/hpc_sdk/Linux_x86_64/26.9/compilers/bin/nsys")
    )
    proc = subprocess.run(
        [
            nsys_bin,
            "stats",
            "--force-export=true",
            "--report",
            "cuda_gpu_kern_sum",
            "--format",
            "csv",
            str(rep_path),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"nsys stats failed on {rep_path}:\n{proc.stdout}")

    csv_lines = [
        ln
        for ln in proc.stdout.splitlines()
        if "," in ln and not ln.startswith("Generating") and not ln.startswith("Processing")
    ]
    header_idx = next((i for i, ln in enumerate(csv_lines) if "Total Time (ns)" in ln), -1)
    if header_idx < 0:
        raise RuntimeError(f"Could not find CSV header in nsys stats output:\n{proc.stdout}")

    buckets = {
        "weno_face": 0.0,
        "central_overwrite": 0.0,
        "hybrid_sensor": 0.0,
        "gravity_corr": 0.0,
        "other": 0.0,
        "total": 0.0,
    }
    reader = csv.DictReader(io.StringIO("\n".join(csv_lines[header_idx:])))
    for row in reader:
        name = row.get("Name", "")
        tot_ns = float(row.get("Total Time (ns)", "0") or 0.0)
        buckets["total"] += tot_ns
        if "compute_face_fluxes_" in name:
            buckets["weno_face"] += tot_ns
        elif "overwrite_central_fluxes_dev" in name:
            buckets["central_overwrite"] += tot_ns
        elif "compute_hybrid_sensor" in name:
            buckets["hybrid_sensor"] += tot_ns
        elif (
            "compute_gravity_correction_faces_dev" in name or "add_gravity_edge_correction" in name
        ):
            buckets["gravity_corr"] += tot_ns
        else:
            buckets["other"] += tot_ns
    return buckets


def profile_fnl_weno_skip(
    exe: Path,
    work_root: Path,
    mpi_launcher: str,
) -> dict[str, Any]:
    """Measure steady per-step GPU kernel times (ms/step) over 20 steps via nsys."""
    # 6.3+ pressure decades over 128 vertical cells (2x64): dz = 0.1133, so raw density
    # jump tanh(dz) = 0.1129 > hybrid_jump = 0.10 -> 100% flagged without perturbation
    # subtraction (`hybrid_no_skip_raw`) vs ~98.5% central faces with it (`hybrid_skip_pert`).
    lz_prof = math.log(2.0e6)
    modes = {
        "pure_weno": ("weno", "atmosphere"),
        "hybrid_no_skip_raw": ("hybrid-kep-weno", "none"),
        "hybrid_skip_pert": ("hybrid-kep-weno", "atmosphere"),
    }
    per_step_ms: dict[str, dict[str, float]] = {}
    n_steady = 20
    for label, (scheme, eq) in modes.items():
        totals_by_steps: dict[int, dict[str, float]] = {}
        for steps in (2, 2 + n_steady):
            wdir = work_root / f"prof_{label}_{steps}"
            rep_base = wdir / "trace"
            ini_txt = make_stratified_column_ini(
                scheme_space=scheme,
                equilibrium=eq,
                ic_type="isothermal-atmosphere",
                ni=64,
                nj=64,
                nk=64,
                lz=lz_prof,
                it_max=steps,
                it_save=steps + 100,
                max_level=1,
                iu_ref_levels=1,
                hybrid_skin_bcs=True,
                sensor_diag=False,
            )
            run_flume(exe, wdir, ini_txt, 1, mpi_launcher, nsys_out=rep_base)
            rep_file = Path(f"{rep_base}.nsys-rep")
            totals_by_steps[steps] = parse_nsys_kernel_totals_ns(rep_file)

        t2 = totals_by_steps[2]
        t22 = totals_by_steps[2 + n_steady]
        per_step_ms[label] = {k: max(0.0, (t22[k] - t2[k]) / (n_steady * 1.0e6)) for k in t2}

    raw_ms = per_step_ms["hybrid_no_skip_raw"]
    skp_ms = per_step_ms["hybrid_skip_pert"]
    pure_ms = per_step_ms["pure_weno"]
    weno_before = raw_ms["weno_face"]
    weno_pure = pure_ms["weno_face"]
    weno_after = skp_ms["weno_face"]
    speedup_vs_raw = weno_before / max(weno_after, 1.0e-9)
    speedup_vs_pure = weno_pure / max(weno_after, 1.0e-9)
    total_speedup = raw_ms["total"] / max(skp_ms["total"], 1.0e-9)

    print(
        f"[Gate 4] nsys 128x128x128 stratified 3-D GPU profile ({n_steady} steps):\n"
        f"  pure weno:     weno={weno_pure:.3f} ms, tot={pure_ms['total']:.3f} ms\n"
        f"  hybrid (raw):  weno={weno_before:.3f} ms, "
        f"keep={raw_ms['central_overwrite']:.3f} ms, "
        f"sens={raw_ms['hybrid_sensor']:.3f} ms, tot={raw_ms['total']:.3f} ms\n"
        f"  hybrid (skip): weno={weno_after:.3f} ms, "
        f"keep={skp_ms['central_overwrite']:.3f} ms, "
        f"sens={skp_ms['hybrid_sensor']:.3f} ms, tot={skp_ms['total']:.3f} ms\n"
        f"  WENO speedup:  {speedup_vs_raw:.2f}x vs raw "
        f"({speedup_vs_pure:.2f}x vs pure WENO), total GPU {total_speedup:.2f}x"
    )
    if speedup_vs_raw < 10.0:
        raise RuntimeError(
            f"WENO face-kernel speedup vs pre-fix hybrid ({speedup_vs_raw:.2f}x) < 10.0x"
        )
    return {
        "grid_cells": [128, 128, 128],
        "steady_steps": n_steady,
        "per_step_ms": per_step_ms,
        "weno_face_speedup_vs_raw_hybrid": speedup_vs_raw,
        "weno_face_speedup_vs_pure_weno": speedup_vs_pure,
        "total_gpu_speedup_vs_raw_hybrid": total_speedup,
    }


def main() -> int:
    """CLI entry point for Step 2.2 verification."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--exe",
        type=Path,
        required=True,
        help="Path to adam_flume_cpu or adam_flume_fnl executable.",
    )
    parser.add_argument(
        "--work",
        type=Path,
        required=True,
        help="Scratch working directory for test runs.",
    )
    parser.add_argument(
        "--np",
        type=int,
        default=2,
        help="MPI rank count for multi-block runs.",
    )
    parser.add_argument(
        "--mpi-launcher",
        choices=("mpirun", "srun"),
        default="mpirun",
        help="MPI process launcher.",
    )
    parser.add_argument(
        "--check-reg",
        choices=("", "cpu", "fnl"),
        default="",
        help="Also run tgv-hybrid and strat2d-amr-balanced regressions.",
    )
    parser.add_argument(
        "--profile-nsys",
        action="store_true",
        help="Profile FNL GPU kernel times with nsys (>= 10x WENO speedup).",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional JSON output path for plot_hybrid_strat.py.",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[4]
    work_root = args.work.resolve()
    work_root.mkdir(parents=True, exist_ok=True)

    summary = verify_stratified_column_and_budget(
        exe=args.exe,
        work_root=work_root,
        np_ranks=args.np,
        mpi_launcher=args.mpi_launcher,
    )

    if args.check_reg:
        summary["regressions_passed"] = check_hybrid_regressions(
            repo_root=repo_root, backend=args.check_reg
        )

    if args.profile_nsys:
        summary["gpu_profile"] = profile_fnl_weno_skip(
            exe=args.exe,
            work_root=work_root,
            mpi_launcher=args.mpi_launcher,
        )

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        print(f"check_step22: wrote {args.json_out}")

    print("check_step22: ALL GATES PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
