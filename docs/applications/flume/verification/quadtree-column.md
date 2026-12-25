# 3-D quadtree column AMR and reflux

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| QC (`3.1`) | Rotating planetary atmospheres | Phase 3 ([#186](https://github.com/szaghi/adam/issues/186)) · 3.1 | P + C | CPU, FNL | yes | `test-quadtree-seam-ghost-gnu` |

## Case and scope

The 3-D stratified Saturn atmospheric model (`M1` of [#186](https://github.com/szaghi/adam/issues/186), `10 bar -> 0.1 mbar`)
spans a thin vertical weather-to-stratosphere shell ($L_z \sim 600\ \mathrm{km}$, $nk = 120$) across a polar cap tens of
thousands of kilometres wide ($\Delta x / \Delta z \ge 10\text{–}80$). Refining vertically would split hydrostatic columns
across MPI ranks and insert $2:1$ vertical hanging nodes inside the implicit HEVI-IMEX vertical Helmholtz sweep. FLUME
instead pairs `[amr] ratio = 4` (horizontal-only quadtree refinement) with `null_z = .false.` and `nk = 120`, keeping
every block a **full-height column** ($\Delta z = L_z / nk$ invariant across levels, horizontal $2:1 \times 1:1$ seam
faces).

Before coupling the batched 1-D vertical HEVI-IMEX solver (`3.3`), Step `3.1` verifies end-to-end correctness of ADAM's
3-D `ratio = 4, null_z = .false., ni = 16, nj = 16, nk = 120` high-aspect-ratio column quadtree across:
1. **seam ghost prolongation and restriction (`test_quadtree_seam_ghost` + `-fnl-nvf`):** $2:1$ horizontal / $1:1$
   vertical coarse$\leftrightarrow$fine ghost fill on $[0, 16]^2 \times [0, 1]$ ($\Delta x / \Delta z = 60$ coarse,
   $30$ fine) across face, edge, and corner ghosts, asserting linear exactness to $\le 10^{-12}$, two-run bitwise device
   determinism, and $\le 8\,\varepsilon_{\mathrm{mach}}$ device–host agreement (under `#166 G1` device `-gpu=nofma` vs
   host `-fast` FMA);
2. **regrid prolongation/restriction round-trip (`test_amr_regrid_roundtrip`):** 120-layer full-column refine and
   derefine round-trip (`qcol120`) for `linear`, `conservative`, and `conservative-state` prolongations across linear,
   quadratic, and steep-front data;
3. **200-step diagonal stratified thermal-bubble seam crossing & cell-by-cell reflux check (`check_step31.py --legs seam`):**
   a warm isobaric Gaussian thermal/density bubble (`pulse_rho_amplitude = -0.18`, `pulse_width = 0.42`,
   `pulse_width_z = 0.14`) in a vertically stratified atmosphere (`g_z = -1.2`, `[gravity] equilibrium = atmosphere`,
   `scheme_space = hybrid-kep-weno`) advected diagonally (`u = v = 1.2`) across a `2:1` horizontal seam corner
   ($\Delta x / \Delta z = 20 \to 10$) with `reflux = .true.` and `reflux_check = .true.` (extended to subtract the
   resting equilibrium's seam mismatch `seam_e`);
4. **200-step runtime regrid & coarsen tracking (`check_step31.py --legs regrid`):** dynamic `[amr] frequency = 10`,
   `regrid_prolongation = conservative` tracking of the moving 3-D thermal bubble via an auxiliary temperature gradient
   marker (`field = 2, var = 6`), exercising concurrent column refinement ahead of the bubble, column coarsening behind
   it, and well-balanced equilibrium/flux-register rebuilds on CPU and FNL.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Tree & column blocks | `[amr] ratio = 4`, `null_z = .false.`, `ni = 16, nj = 16, nk = 120`, `ngc = 4`, `refine_ratio = [2, 2, 1]` ($2:1$ in $x, y$; $1:1$ in $z$) | `adam_grid_object.F90`, `adam_maps_object.F90`, `adam_field_object.F90` (`refine2D`, `derefine2D`, `refine_conservative`) |
| Stratified flow & scheme | `physical_model = euler` ($\gamma = 1.4$), `[gravity] g_z = -1.2, equilibrium = atmosphere`, `scheme_space = hybrid-kep-weno` (`weno-u-5, weights = si`, `hybrid_jump = 0.1`), `runge-kutta-ssp-33`, `CFL = 0.55` | `adam_flume_cpu_hybrid_kernels.F90`, `adam_flume_fnl_hybrid_kernels.F90` |
| Anisotropic thermal bubble | `[initial_conditions] type = isothermal-atmosphere`, `pulse_rho_amplitude = -0.18`, `pulse_width = 0.42`, `pulse_width_z = 0.14`, free stream $(u, v, w) = (1.2, 1.2, 0)$ | `adam_flume_ic_object.F90` |
| Seam reflux & cell check | `reflux = .true.`, `reflux_check = .true.` (`face_tangential_ratios` $= [2, 1]$ on $x, y$ faces, subtracting `seam_e` per register face under `equilibrium = atmosphere`) | `adam_flux_register_object.F90`, `adam_flume_common_object.F90` (`reflux_cell_check`) |
| Boundaries | `periodic` in $x$ and $y$; closed `wall-inviscid` at $z = 0$ and $z = 1.2$ (closed mass and total-energy $E + \rho\Phi$ budget) | `adam_flume_bc_object.F90` |

## Initial and boundary conditions

| Leg | Domain & AMR configuration | Duration & assertions |
|---|---|---|
| `unit` (`test_quadtree_seam_ghost`, `test_amr_regrid_roundtrip`) | $[0, 16]^2 \times [0, 1]$, `ni = nj = 16, nk = 120, ngc = 3` ($\Delta x / \Delta z = 60$ coarse, $30$ fine), origin block refined $2:1$ (`4 -> 7 -> 4` leaves) | $0$ unfilled face/edge/corner ghosts, linear error $\le 10^{-12}$, two-run bitwise device determinism & $\le 8\,\varepsilon$ device–CPU match; conservative round-trip error & integral drift $\le 10^{-13}$ |
| `seam` (`qcol_seam` vs `qcol_noref`) | $[0, 6.4]^2 \times [0, 1.2]$, `ni = nj = 16, nk = 120, ngc = 4` ($\Delta x / \Delta z = 20$ coarse, $10$ fine); 3 quadrants refined to level 2 ($13$ blocks, $399\,360$ cells) surrounding coarse quadrant $[0, 3.2]^2$ on all 4 horizontal faces ($4 \times 120 = 480$ two-face corner coarse cells); bubble at $(2.78, 2.78, 0.52)$ | 200 steps ($t \approx 0.70$): `reflux_check` active every step ($0$ unexpected cells, max residual $\le 8$ ULPs), $|\Delta M|/M_0 \le 10^{-13}$ (`reflux = off` drifts $> 10^{-6}$), discrete $|\Delta(E + \rho\Phi)|/W_0 \le 10^{-11}$ |
| `regrid` (`qcol_regrid`) | $[0, 6.4]^2 \times [0, 1.2]$, `iu_ref_levels = 1, max_level = 2, frequency = 10, regrid_prolongation = conservative`; temperature gradient marker (`mode = 2, field = 2, var = 6, tol = 0.08, delta_fine = 0.12, delta_coarse = 0.25`); bubble at $(2.55, 2.55, 0.52)$, `pulse_width = 0.25`, $(u, v) = (2.1, 2.1)$ | 200 steps (20 regrid checks): blocks refine ahead of the bubble and coarsen behind it (`refined > 0`, `coarsened > 0`), $|\Delta M|/M_0 \le 10^{-13}$, identical CPU & FNL regrid schedule and fields within $10^{-10}$ |

## Input files

| File | Role |
|---|---|
| `src/tests/amr/test_quadtree_seam_ghost.F90` | 2:1 seam ghost unit test including `quadtree, 16x16x120 ar` ($\Delta x / \Delta z = 30..60$, CPU & FNL) |
| `src/tests/amr/test_amr_regrid_roundtrip.F90` | library refine/derefine round-trip unit test including `qcol120` ($16 \times 16 \times 120$, Neumaier-compensated integral check) |
| `src/tests/flume/polar/check_step31.py` | Step `3.1` harness (`--legs unit,seam,regrid`, `--compare-json` CPU vs FNL verification) |
| `src/tests/flume/polar/plot_quadtree_column.py` | light/dark renderer for `quadtree-column-seam-check{,-dark}.png` (`--theme both`) |

```bash
exe/.regression-venv/bin/python src/tests/flume/polar/check_step31.py --exe exe/adam_flume_cpu --np 4 --json-out s31_cpu.json
exe/.regression-venv/bin/python src/tests/flume/polar/check_step31.py --exe exe/adam_flume_fnl --np 1 --compare-json s31_cpu.json --json-out s31_fnl.json
```

## Results

![3-D quadtree column AMR 2:1 seam crossing, reflux check and mass conservation](/flume/quadtree-column-seam-check.png)

*(a) Mid-column horizontal temperature anomaly $T(x, y, z_{\mathrm{mid}}) - T_{\mathrm{eq}}$ at step 200 after the
stratified warm bubble (dashed step-0 contours) crosses the $2:1$ horizontal seam corner $(x, y) = (3.2, 3.2)$ from the
coarse quadrant ($\Delta x / \Delta z = 20$) into the refined quadrants ($\Delta x / \Delta z = 10$). (b) Diagonal
vertical $(x = y, z)$ cross-section across all $nk = 120$ layers showing smooth $1:1$ vertical seam continuity during
buoyant rise and diagonal advection. (c) Relative mass-conservation drift $|M(t) - M_0|/M_0$ over 200 steps for static
$2:1$ seam with `reflux = off`, static $2:1$ seam with `reflux + reflux_check`, and dynamic runtime regrid/coarsen.*

| Check (`ni = nj = 16, nk = 120`, `ratio = 4`, $\Delta x / \Delta z \ge 10$) | Bound | CPU (`iac_gnu`, 4 ranks) | FNL (`iac_nvf`, 1 & 2 A30 GPUs) |
|---|---|---|---|
| `test_quadtree_seam_ghost` (`16x16x120`, face/edge/corner linear error & device vs CPU) | $\le 10^{-12}$, $\le 8\,\varepsilon$ | PASS ($\le 4.67\cdot 10^{-16}$) | PASS (determ. `T`, $\le 4.67\cdot 10^{-16}$) |
| `test_amr_regrid_roundtrip` (`qcol120`, conservative round-trip & integral drift) | $\le 10^{-13}$ | PASS ($\le 1.5\cdot 10^{-15}$) | — (host unit test) |
| `seam`: 200-step `reflux_check` ($7\,680$ face cells $\to 7\,200$ coarse cells, $480$ two-face) | $\le 8.0$ ULP, $0$ unexp. | PASS ($1.15$ ULP, $0$ unexp.) | PASS ($1.09$ ULP, $0$ unexp.) |
| `seam`: 200-step relative mass drift $\max|\Delta M|/M_0$ (`reflux = on` vs `off`) | $\le 10^{-13}$ (`off` $> 10^{-6}$) | $1.20\cdot 10^{-16}$ (`off`: $1.62\cdot 10^{-5}$) | $2.40\cdot 10^{-16}$ (`off`: $1.62\cdot 10^{-5}$) |
| `seam`: 200-step closed-slab discrete total-energy drift $|\Delta(E + \rho\Phi)|/W_0$ | $\le 10^{-11}$ | $5.17\cdot 10^{-16}$ | $6.46\cdot 10^{-16}$ |
| `regrid`: 200-step runtime refine/coarsen counts & relative mass drift $\max|\Delta M|/M_0$ | $+R > 0, -C > 0$, $\le 10^{-13}$ | $4$ events ($+3, -3$), $1.20\cdot 10^{-16}$ | $4$ events ($+3, -3$), $\le 2.40\cdot 10^{-16}$ |
| CPU vs FNL 3-D field agreement (`seam` & `regrid` step-200 slices + regrid schedule) | $\le 10^{-10}$, exact schedule | — | $3.94\cdot 10^{-14}$ (`seam`), $9.38\cdot 10^{-14}$ (`regrid`) |

## Findings

- On a $2 \times 2$ base quadtree with three quadrants refined ($13$ blocks of $16 \times 16 \times 120$), the remaining
  coarse block $[0, 3.2]^2$ borders fine blocks across all four horizontal faces (`x_min`, `x_max`, `y_min`, `y_max`),
  feeding $4 \times (16 \times 120) = 7\,680$ coarse face cells into $(16 \times 4 - 4) \times 120 = 7\,200$ distinct
  coarse interior cells — including $4 \times 120 = 480$ vertical corner cells each corrected simultaneously by two
  perpendicular $2:1 \times 1:1$ seam faces. Extending `reflux_cell_check` to subtract the resting atmosphere's seam
  flux mismatch `seam_e` verifies every single coarse cell to $\le 1.15$ round-off ULPs at every step under
  `[gravity] equilibrium = atmosphere`.
- Tracking the auxiliary temperature $T = p/(\rho R)$ (`field = 2, var = 6`) isolates the 3-D isobaric thermal bubble
  cleanly against the vertically varying isothermal hydrostatic background ($\nabla T_{\mathrm{eq}} \equiv \mathbf{0}$),
  refining full-height 120-layer columns ahead of the diagonally advecting bubble and coarsening columns behind it while
  rebuilding `dq_e`, `rho_eq`, `seam_e`, and the $2:1$ flux register without mass drift or device heap allocations.
