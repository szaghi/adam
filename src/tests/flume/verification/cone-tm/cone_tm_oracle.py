#!/usr/bin/env python3
"""FLUME verification oracle: the conical flow over a FOSSIL cone against Taylor-Maccoll (issue #170, step 4.2).

The runs (cone-tm.ini, quarter domain, a uniform level each) hold the steady conical flow of a cone of semi-vertex angle
theta_c with its tip at (x_t, 0, 0) and its axis along x. On the last checkpoint of each run:

* the shock angle: on every cell row along x (fixed y, z) the crossing x_s of the mid pressure (p_inf + p_2) / 2
  (p_2 the Taylor-Maccoll pressure behind the shock) is interpolated between the two cells that bracket it, scanning
  from the inflow; the crossings at distances [r0, r1] from the tip (--window) give the least-squares line
  r_s = (x_s - x_t) tan(beta) through the tip-free fit x_s = a + r_s / tan(beta);
* the surface pressure: the fluid cells whose distance to the analytic cone surface lies in (0.5, 1.5] dx and whose
  foot on the generator lies in the middle 60 % of the generator inside the domain (--generator), compared with the
  Taylor-Maccoll pressure at the cell's polar angle (the profile is nearly flat there): mean and max relative error;
* the field error: the L1 relative pressure error against Taylor-Maccoll's p(psi) over the fluid cells of the window,
  away from the shock (|psi - beta| > --shock-band degrees);
* positivity and finiteness of every fluid cell;
* the facet noise (#170 G4): std(p / p_TM(psi)) over the cells within half a cell of the conical ray midway between the
  cone and the shock, at the window's distances (the exact pressure is constant along it). It holds the facets' waves
  and the discretisation error together; --facet-ref RUN separates the facets' share: the same ray of a run on the
  same grid with the finest facets, and std((p - p_ref) / p_TM) per run of that grid spacing.

Checked (finest run): |beta - beta_TM| <= --beta-tol (0.5 deg), mean surface pressure error <= --p-tol (2 %), with
--noise-tol T the facet noise <= T. The table
of the errors per run (level x sagitta) is printed; --table FILE writes it as CSV for the docs.

When a run holds FLUME's wall loads (`[solid_1] loads = .true.`, `loads_p_ref` = p_inf: the last
`*-solid_1-<it>.csv`, issue #170 step 4.3), on the samples whose foot lies in the same middle of the generator:
* the pressure drag coefficient C_D = sum w (p - p_inf) (-n_x) / (q_inf sum w (-n_x)), against Taylor-Maccoll's
  C_D = Cp_cone (the pressure on the cone is uniform): within --cd-tol (2 %) at the finest run;
* the mean facet pressure against the mean near-wall field pressure of the same run: within --facet-tol (1 %).

Usage: cone_tm_oracle.py RUN [RUN ...] [--mach M] [--cone DEG] [--tip X] [--window R0 R1] [--table FILE]
       [--noise-tol T] [--facet-ref RUN ...]
"""

from __future__ import annotations

import argparse
import configparser
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shock-cylinder"))
sys.path.insert(0, str(HERE))
from shock_cylinder_oracle import last_blocks  # noqa: E402
from taylor_maccoll import solve  # noqa: E402


def read_ini(work: Path) -> configparser.ConfigParser:
    """The run's input."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(next(work.glob("*.ini")))
    return ini


def image(blocks, gamma):
    """The uniform 3-D pressure and density images of a single-level run, with the cell-centre axes."""
    dxs = {tuple(np.round(dx, 14)) for dx, _ in blocks.values()}
    if len(dxs) != 1:
        sys.exit("cone_tm_oracle: the run is not on one uniform level")
    d = np.array(next(iter(dxs)))
    los = np.array(list(blocks))
    o = los.min(axis=0)
    n = [int(round((max(k[a] + q.shape[a + 1] * d[a] for k, (_, q) in blocks.items()) - o[a]) / d[a])) for a in range(3)]
    p = np.full(n, np.nan)
    rho = np.full(n, np.nan)
    for lo, (_, q) in blocks.items():
        i = [int(round((lo[a] - o[a]) / d[a])) for a in range(3)]
        s = tuple(slice(i[a], i[a] + q.shape[a + 1]) for a in range(3))
        ke = 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / q[0]
        p[s] = (gamma - 1.0) * (q[4] - ke)
        rho[s] = q[0]
    axes = [o[a] + (np.arange(n[a]) + 0.5) * d[a] for a in range(3)]
    return axes, p, rho, d


def measure(work: Path, a: argparse.Namespace, tm, gamma: float) -> dict:
    """Shock angle, surface and field pressure errors, sanity of one run."""
    (xs, ys, zs), p, rho, d = image(last_blocks(work), gamma)
    dx = float(d[0])
    xt = a.tip
    th = math.radians(tm.cone)
    xx, yy, zz = np.meshgrid(xs, ys, zs, indexing="ij")
    r = np.hypot(yy, zz)
    big_r = np.hypot(xx - xt, r)
    psi = np.degrees(np.arctan2(r, xx - xt))
    # distance to the analytic cone surface (outside it: positive), and the foot's distance from the tip along it
    dist = big_r * np.sin(np.radians(psi) - th)
    foot = big_r * np.cos(np.radians(psi) - th)
    fluid = (dist > 0.0) | (xx < xt)
    bad = int(np.sum(~np.isfinite(p[fluid])) + np.sum(~np.isfinite(rho[fluid])))
    pmin, rmin = float(np.nanmin(p[fluid])), float(np.nanmin(rho[fluid]))
    # shock crossings row by row
    p2 = tm.p[0]
    pmid = 0.5 * (1.0 + p2) * a.p_inf
    xsh, rsh = [], []
    nx, ny, nz = p.shape
    for j in range(ny):
        for k in range(nz):
            row = p[:, j, k]
            above = np.nonzero(row > pmid)[0]
            if above.size == 0 or above[0] == 0:
                continue
            i = above[0]
            x_s = xs[i - 1] + (pmid - row[i - 1]) / (row[i] - row[i - 1]) * dx
            r_s = math.hypot(ys[j], zs[k])
            if a.window[0] <= math.hypot(x_s - xt, r_s) <= a.window[1]:
                xsh.append(x_s)
                rsh.append(r_s)
    if len(xsh) < 10:
        sys.exit(f"cone_tm_oracle: {work.name}: only {len(xsh)} shock crossings in the window")
    slope = np.polyfit(np.array(rsh), np.array(xsh), 1)[0]  # dx_s / dr_s = 1 / tan(beta)
    beta = math.degrees(math.atan2(1.0, slope))
    # the surface: the generator inside the domain runs from the tip to where the cone leaves the box
    gen_len = min((xs[-1] + 0.5 * dx - xt) / math.cos(th), min(ys[-1], zs[-1]) / math.sin(th))
    g0, g1 = a.generator[0] * gen_len, a.generator[1] * gen_len
    near = fluid & (dist > 0.5 * dx) & (dist <= 1.5 * dx) & (foot >= g0) & (foot <= g1)
    tm_p = np.vectorize(tm.p_at)
    p_ref = tm_p(psi[near]) * a.p_inf
    e_surf = np.abs(p[near] - p_ref) / p_ref
    win = fluid & (big_r >= a.window[0]) & (big_r <= a.window[1]) & (np.abs(psi - tm.beta) > a.shock_band) & \
        (dist > 0.5 * dx)
    p_win = tm_p(psi[win]) * a.p_inf
    e_field = float(np.sum(np.abs(p[win] - p_win)) / np.sum(p_win))
    # facet noise (G4): along the conical ray midway between the cone and the shock the exact pressure is constant, so
    # what varies along it is numerical (the waves the facet edges radiate, the discretisation): the cells within half
    # a cell of the ray at the window's distances, std of p / p_TM(psi)
    psi_mid = 0.5 * (tm.cone + tm.beta)
    ray = fluid & (big_r >= a.window[0]) & (big_r <= a.window[1]) & \
        (np.abs(np.radians(psi - psi_mid)) * big_r <= 0.5 * dx)
    ratio = p[ray] / (tm_p(psi[ray]) * a.p_inf)
    out = dict(dx=dx, beta=beta, n_shock=len(xsh), e_surf=float(np.mean(e_surf)), e_surf_max=float(np.max(e_surf)),
               n_surf=int(np.sum(near)), p_surf=float(np.mean(p[near])) / a.p_inf, e_field=e_field, bad=bad,
               pmin=pmin, rmin=rmin, noise=float(np.std(ratio)), noise_n=int(ratio.size), psi_mid=psi_mid,
               ray_ratio=ratio)
    csvs = sorted(work.glob("*-solid_1-*.csv"))
    if csvs:  # FLUME's wall loads (4.3): the last output
        d = np.genfromtxt(csvs[-1], delimiter=",", names=True)
        rs = np.hypot(d["x"] - xt, np.hypot(d["y"], d["z"]))  # samples lie on the faceted cone: their distance from the tip
        sel = (d["found"] == 1) & (rs >= g0) & (rs <= g1) & (d["nx"] < 0.0)
        q_inf = 0.5 * gamma * a.p_inf * a.mach**2
        w, nx, pw = d["weight"][sel], d["nx"][sel], d["p"][sel]
        out["cd"] = float(np.sum(w * (pw - a.p_inf) * (-nx)) / (q_inf * np.sum(w * (-nx))))
        out["p_facet"] = float(np.sum(w * pw) / np.sum(w)) / a.p_inf
        out["n_facet"] = int(np.sum(sel))
    return out


def main() -> int:
    """Run the checks, print the report, return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("runs", type=Path, nargs="+", help="work directories; the last one is the finest (checked)")
    ap.add_argument("--mach", type=float, default=1.96)
    ap.add_argument("--cone", type=float, default=22.5, help="semi-vertex angle, degrees")
    ap.add_argument("--tip", type=float, default=0.1, help="x of the tip (on the axis y = z = 0)")
    ap.add_argument("--window", type=float, nargs=2, default=[0.15, 0.45], help="distances from the tip")
    ap.add_argument("--generator", type=float, nargs=2, default=[0.2, 0.8], help="generator fraction for the surface")
    ap.add_argument("--shock-band", type=float, default=3.0, help="degrees around the shock left out of the field error")
    ap.add_argument("--beta-tol", type=float, default=0.5, help="shock angle tolerance (finest run), degrees")
    ap.add_argument("--p-tol", type=float, default=0.02, help="mean surface pressure tolerance (finest run), relative")
    ap.add_argument("--table", type=Path, default=None, help="write the per-run errors as CSV")
    ap.add_argument("--cd-tol", type=float, default=0.02, help="relative C_D tolerance against TM (finest run)")
    ap.add_argument("--facet-tol", type=float, default=0.01, help="facet vs field surface pressure tolerance")
    ap.add_argument("--noise-tol", type=float, default=None,
                    help="G4: check std(p / p_TM) along the mid ray of the finest run against this (e.g. 0.002)")
    ap.add_argument("--facet-ref", type=Path, nargs="*", default=[],
                    help="G4: runs with the finest facets, one per grid spacing: std of the ray's difference per run")
    a = ap.parse_args()

    ini = read_ini(a.runs[0])
    gamma = float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])
    a.p_inf = float(ini["bc_x_min"]["p"])
    mach = float(ini["bc_x_min"]["u"]) / math.sqrt(gamma * a.p_inf / float(ini["bc_x_min"]["r"]))
    if abs(mach - a.mach) > 1.0e-9:
        sys.exit(f"cone_tm_oracle: the inflow Mach number is {mach}, not {a.mach}")
    tm = solve(a.mach, a.cone, gamma)
    print(f"Taylor-Maccoll: M {a.mach}, cone {a.cone} deg: shock {tm.beta:.4f} deg, p_c/p_inf {tm.p_surface:.5f}, "
          f"Cp {tm.cp_surface:.5f}, surface Mach {tm.mach_surface:.4f}")
    status = 0
    rows = []
    refs = {}
    for run in a.facet_ref:  # the facets' share of the ray's noise: the same grid, finer facets
        m = measure(run, a, tm, gamma)
        refs[round(m["dx"], 12)] = (run.resolve(), m["ray_ratio"])
    for run in a.runs:
        m = measure(run, a, tm, gamma)
        m["eb"] = abs(m["beta"] - tm.beta)
        ok = m["bad"] == 0 and m["pmin"] > 0.0 and m["rmin"] > 0.0
        status |= 0 if ok else 1
        rows.append((run.name, m))
        print(f"{run.name}: dx {m['dx']:.3e}, shock {m['beta']:.4f} deg (err {m['eb']:.4f}, {m['n_shock']} rows), "
              f"surface p/p_inf {m['p_surf']:.5f} (err mean {100 * m['e_surf']:.3f} %, max {100 * m['e_surf_max']:.3f} "
              f"%, {m['n_surf']} cells), field L1 {100 * m['e_field']:.3f} %, min rho {m['rmin']:.4f}, "
              f"min p {m['pmin']:.4f}, non-finite {m['bad']}  {'PASS' if ok else 'FAIL'}")
        print(f"   facet noise: std(p / p_TM) {100 * m['noise']:.3f} % along the ray psi = {m['psi_mid']:.2f} deg "
              f"({m['noise_n']} cells)")
        ref = refs.get(round(m["dx"], 12))
        if ref is not None and ref[0] != run.resolve() and ref[1].shape == m["ray_ratio"].shape:
            m["facet_noise"] = float(np.std(m["ray_ratio"] - ref[1]))
            print(f"   facets' share: std((p - p_ref) / p_TM) {100 * m['facet_noise']:.4f} % against {ref[0].name}")
        if "cd" in m:
            print(f"   loads: C_D {m['cd']:.5f} vs TM {tm.cp_surface:.5f} (err {100 * abs(m['cd'] / tm.cp_surface - 1):.3f} %),"
                  f" facet p/p_inf {m['p_facet']:.5f} vs field {m['p_surf']:.5f} "
                  f"(err {100 * abs(m['p_facet'] / m['p_surf'] - 1):.3f} %, {m['n_facet']} samples)")
    f = rows[-1][1]
    ok = f["eb"] <= a.beta_tol and f["e_surf"] <= a.p_tol
    status |= 0 if ok else 1
    print(f"finest {rows[-1][0]}: |shock - TM| {f['eb']:.4f} <= {a.beta_tol} deg, surface pressure error "
          f"{100 * f['e_surf']:.3f} % <= {100 * a.p_tol:.1f} %  {'PASS' if ok else 'FAIL'}")
    if "cd" in f:
        e_cd = abs(f["cd"] / tm.cp_surface - 1.0)
        e_fc = abs(f["p_facet"] / f["p_surf"] - 1.0)
        ok = e_cd <= a.cd_tol and e_fc <= a.facet_tol
        status |= 0 if ok else 1
        print(f"finest {rows[-1][0]} loads: |C_D / C_D,TM - 1| {100 * e_cd:.3f} % <= {100 * a.cd_tol:.1f} %, facet vs "
              f"field pressure {100 * e_fc:.3f} % <= {100 * a.facet_tol:.1f} %  {'PASS' if ok else 'FAIL'}")
    if a.noise_tol is not None:
        ok = f["noise"] <= a.noise_tol
        status |= 0 if ok else 1
        print(f"finest {rows[-1][0]} facet noise: {100 * f['noise']:.3f} % <= {100 * a.noise_tol:.2f} %  "
              f"{'PASS' if ok else 'FAIL'}")
    if a.table is not None:
        with a.table.open("w") as fh:
            fh.write("run,dx,shock_deg,shock_err_deg,surface_p,surface_err_mean,surface_err_max,field_l1\n")
            for name, m in rows:
                fh.write(f"{name},{m['dx']:.6e},{m['beta']:.6f},{m['eb']:.6f},{m['p_surf']:.6f},{m['e_surf']:.6e},"
                         f"{m['e_surf_max']:.6e},{m['e_field']:.6e}\n")
    return status


if __name__ == "__main__":
    sys.exit(main())
