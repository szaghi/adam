# FOSSIL geometry of the immersed solids

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| FG | Euler | [#170](https://github.com/szaghi/adam/issues/170) | G (geometry), P (flows) | CPU | yes | `shock-cylinder-curve`, `shock-sphere-stl` |

## Case and scope

The FOSSIL solids of FLUME ([#170](https://github.com/szaghi/adam/issues/170)) are STL surfaces (3-D) and FOSSIL curves
(2-D) loaded by [FOSSIL](https://github.com/szaghi/FOSSIL). A faceted body is only as good as its facets: before a flow
is computed on it, its geometry error must be known. This page fixes the bodies of the FOSSIL cases and bounds their
error.

The bodies are written by `src/tests/flume/geometry/make_bodies.py` from the parameters of each case (decision D2 of
#170: parametric and reviewable, with the facet count a parameter):

| Body | Kind | Parameters (default set) | Used by |
|---|---|---|---|
| `wedge` | curve | isosceles, half-angle 27.2°, chord 1, flat base, apex towards −x | Album fig. 241; the oblique-shock oracle |
| `circle` | curve | regular N-gon inscribed in the circle of radius 0.13 at (0.5, 0.5) | the analytic `analytical_circle` control |
| `sphere` | STL | icosphere inscribed in the sphere of radius 0.5 | the analytic `analytical_sphere` control |
| `cone` | STL | semi-vertex angle 12.5°, length 1, flat base | the Taylor–Maccoll oracle |
| `cone-cylinder` | STL | 12.5° cone, radius 0.5, cylinder of 4 calibres, flat base | Album fig. 259 |
| `ogive-cylinder` | STL | tangent ogive of 3 calibres, cylinder of 3 calibres, 2° conical boattail of 1 calibre, flat base | Album fig. 261 |

![The FOSSIL bodies of the default set](/flume/fossil-bodies.png)

## Construction

Every body is **inscribed** in its analytic surface: each vertex lies on the surface (to round-off, checked by the
generator: error $\le 10^{-12} R$), so the faceted surface lies inside the analytic one, within the **sagitta** $s$ of
its chords. The facet count follows from a sagitta target (`--sagitta`, absolute):

- azimuthal segments $M$ of a body of revolution of radius $R$: $R\,(1 - \cos(\pi/M)) \le s$, with $M$ a multiple of 4;
- the arc of the tangent ogive (radius $\rho$), sampled with $\rho\,(1 - \cos(\Delta\varphi/2)) \le s/2$; the ogive's
  azimuth then takes the other half, since the two chord errors add up on its facets;
- the icosphere subdivided until the largest distance from a facet plane to the sphere is below $s$.

**Symmetric meshes.** The planes $y = y_0$ and $z = z_0$ through the axis are mirror planes of the mesh, not only of
the body: the ring coordinates come from one cosine table read forwards and backwards (so a vertex and its mirror
image have bitwise opposite offsets), and every quad of a ring is split along the diagonal that the mirrors map onto
each other (rising in the first and third quadrants, falling in the second and fourth). A mesh that is not symmetric
gives normals that are not, and a symmetric flow then departs from symmetry at the wall (#170, risk R-2). The
generator checks both mirrors within $10^{-14}$ of the body's size (a mirror about an offset plane is not bitwise in
floating point) and stops on a failure: a vertex moved by $10^{-9}$ is caught.

**Orientation.** Outward facet normals (3-D); counter-clockwise loops with the solid on the left (2-D), FOSSIL's
convention. FOSSIL's signed distance is negative inside, the opposite of ADAM's `phi`.

## Checks (leg `bodies`)

`src/tests/flume/verification/fossil-geometry/check.sh --legs bodies` writes the default set at three sagittae and runs
`test_ib_fossil_bodies` on each, which loads every body with FOSSIL, the path of the solids:

- every STL is watertight, manifold and a volume (FOSSIL's `is_watertight`, `is_manifold`, `is_volume`);
- every curve is valid (closed, counter-clockwise, no zero-length segment, no self-intersection: `check_validity`);
- the faceted volume (area) $V_h$ of an inscribed body lies within $0 \le (V - V_h)/V \le 2 s / R$ of the exact $V$.

Measured relative volume deficit $(V - V_h)/V$ (bound $2s/R$ in brackets):

| Body | $s = 2\times10^{-3}$ | $5\times10^{-4}$ | $1.25\times10^{-4}$ |
|---|---|---|---|
| wedge | 0 (exact polygon) | 0 | 0 |
| circle | $1.64\times10^{-2}$ ($2.46\times10^{-2}$) | $5.07\times10^{-3}$ | $1.27\times10^{-3}$ |
| sphere | $2.16\times10^{-3}$ ($2.28\times10^{-3}$) | $5.41\times10^{-4}$ | $1.35\times10^{-4}$ |
| cone | $1.14\times10^{-2}$ ($1.71\times10^{-2}$) | $2.85\times10^{-3}$ | $7.14\times10^{-4}$ |
| cone-cylinder | $5.07\times10^{-3}$ ($7.61\times10^{-3}$) | $1.27\times10^{-3}$ | $3.17\times10^{-4}$ |
| ogive-cylinder | $3.29\times10^{-3}$ | $8.91\times10^{-4}$ | $2.25\times10^{-4}$ |

The deficit falls by 4 for a sagitta 4 times smaller: the geometry error is $O(s)$, i.e. $O(\ell^2)$ in the facet size
$\ell$, as for any inscribed faceting. A facet edge is also a corner of the wall seen by the flow: the faceting noise of
a solution is a separate bound (#170, G4).

## The input of a FOSSIL solid (leg `load`)

`check.sh --legs load` runs `load.sh` (next to it): an STL (scaled and translated) and a curve load
through `ib_object` (the `[solid_N]` keys `definition = stl | curve`, `file`, `scale`, `translate_*`, `normal_axis`), and
eight inputs are refused at load with their message: a missing file, an open STL, a clockwise curve, a curve whose
normal axis is not the grid's null axis, an STL on a 2-D grid, a curve on a 3-D grid, a zero scale, `file.off`.

## The distance function of a FOSSIL solid (leg `phi`)

`check.sh --legs phi` runs `test_ib_fossil_phi` on a FOSSIL solid and its analytic twin in one input, on two whole
levels of blocks (`compute_phi` works block by block): an icosphere STL of radius 0.25 scaled by 2 and translated, against
the analytic sphere of radius 0.5; a 256-gon curve translated, against the analytic circle, on a 2-D grid. Measured:

| Body | Blocks (band / capped) | max $\lvert\phi_{FOSSIL} - \phi\rvert$ on band cells | sagitta | marker votes (mismatches) |
|---|---|---|---|---|
| icosphere, 20480 facets | 345 / 231 | $5.669\times10^{-4}$ | $5.690\times10^{-4}$ | 167 (0) |
| 256-gon | 45 / 35 | $3.765\times10^{-5}$ | $3.765\times10^{-5}$ | 28 (0) |

Every capped block holds $\pm r_b$ with the analytic sign and lies at least $r_b - s$ from the analytic surface; the sign of
$\phi$ is the analytic one on every cell farther than the sagitta from the surface (a cell between the faceted and the
analytic wall may have either sign); the curve's plane is copied exactly along the null axis.

## The wall normals (leg `normals`)

`check.sh --legs normals` runs `test_ib_fossil_wedge` on the isosceles wedge (half-angle 27.2°, apex at (−0.5, 0)) on a
64 × 64 block over $[-1, 1]^2$, and `test_ib_invert_guard`:

| Check | Measured | Bound |
|---|---|---|
| $\phi$ and the normals mirror-symmetric about $y = 0$ (centres off the axis) | $3.3\times10^{-16}$ | $10^{-14}$ |
| normals of the solid cells whose nearest wall point lies on a face: the face's normal | $1.2\times10^{-16}$ (360 cells) | $10^{-12}$ |
| normals on the bisector row (centres on $y = 0$: two feet at the same distance): $(1, 0)$ | $7.3\times10^{-16}$ (22 cells) | $10^{-14}$ |
| the same without the bisector rule (negative control): one face's normal | $1.04$ | fails |
| a capped block inside the wedge: $\phi = +r_b$, zero normals, left unchanged by the inversion | exact | — |
| an analytic circle centred on a cell centre: the inversion keeps the state finite | finite (3 NaN before 2.3) | — |

A flow check of the same rule: the small shock–sphere case (32³ cells, sphere of radius 0.13 centred on a cell centre)
runs 100 steps with the analytic sphere bitwise equal before and after 2.3, and with a FOSSIL icosphere (5120 facets,
sagitta $1.5\times10^{-4}$) to a finite state whose mass integral is within $5\times10^{-5}$ of the analytic run's.

## The FOSSIL AMR marker (leg `marker`)

`[amr_marker_N] mode = 1, geo_type = stl, solid = N` marks by the geometry of a FOSSIL solid
(`ib_object%mark_fossil`): a block is refined when the wall passes within `band` of its cell centres (ghosts included),
or a sharp feature within `feature_band`; it reads no $\phi$, so its vote holds at every regrid.
`check.sh --legs marker` (and leg `phi`) run `test_ib_fossil_phi`'s marker checks: with `band = 0` it marks every block
where $\phi$ changes sign, and with `feature_band = 0.05` every block holding a known sharp feature.

| Body | Blocks marked | holding a feature | missed |
|---|---|---|---|
| icosphere (no feature above 30°), band 0 | 167 | 0 | 0 |
| 256-gon, band 0 | 28 | 0 | 0 |
| cone STL (12.5°): its base edge, 720 sampled points | 72 | 40 | 0 |
| wedge curve (27.2°): its three corners | 36 | 24 | 0 |

A flow check: the shock over the cylinder with the cylinder a FOSSIL 256-gon, the marker `geo_type = stl` and a
regrid every 10 steps, runs 200 steps to a finite state on 2 ranks (176 blocks, the analytic case's layout).

## FOSSIL solids in a flow (legs `circle`, `sphere`)

The same flow with a body faceted more and more finely, against the finest faceting, on the last checkpoint: the L1
density difference over the fluid cells farther than 2 cells from the body (`fossil_flow_oracle.py`). Every run must be
mirror-symmetric (within $10^{-10}$, relative) and positive. The runs stop at a time, not after a number of steps: the
time step reads the solid cells too (#170 risk R-4), whose extended states depend on the wall normals, so the runs take
slightly different steps; the last step is shortened to land on the end time, so every checkpoint compared is at the
same time.

**Pass criterion (G2, amended 2026-12-12 and 2026-12-13).** The difference falls with a **fitted order ≥ 0.9 in the
facet size $\ell$** (the mean segment length of a curve, the square root of the mean facet area of an STL), fitted over
the facetings that **flip no cell centre**. First order is what the stored normals give: the normal of an inscribed
faceting errs by $O(\ell/R)$, while its distance errs by $O(\ell^2)$ (the sagitta). The plan's first criterion, a fall
of 3× per 4× facets, asked for second order on the circle and fourth on the sphere.

**Why some facetings are left out of the fit.** An inscribed faceting lies inside its analytic surface, by up to its
sagitta $s$. A cell centre between the two surfaces is fluid for the faceting and solid for the analytic body: it
*flips*. Whole cells flipped dominate the error, and they disappear at once, at the faceting whose sagitta falls below
the distance of the nearest centres from the surface; the drop at that step measures the disappearance, not a rate.
The oracle counts the flipped centres of every run (a ray from the centre of the body through each candidate centre,
against the facets), fits the order over the runs that flip none, and refuses a reference that flips any. The per-step
orders are reported, not checked: they scatter about the fit.

![The L1 density difference of each faceting from the finest against the facet size: the circle, left, and the sphere
at 128³, right; open squares flip cell centres](/flume/fossil-flow-convergence.png)

**circle** (`check.sh --legs circle`, 2 ranks): the shock over the cylinder to $t = 0.1$ (90 steps), the cylinder an
N-gon against N = 4096; no N-gon flips a centre:

| N | $\ell$ | sagitta | L1 vs N = 4096 | order in $\ell$ (step) | asymmetry |
|---|---|---|---|---|---|
| 64 | $1.28\times10^{-2}$ | $1.57\times10^{-4}$ | $5.35\times10^{-5}$ | | $4.8\times10^{-15}$ |
| 256 | $3.19\times10^{-3}$ | $9.79\times10^{-6}$ | $8.98\times10^{-6}$ | 1.29 | $1.3\times10^{-14}$ |
| 1024 | $7.98\times10^{-4}$ | $6.12\times10^{-7}$ | $3.98\times10^{-6}$ | 0.59 | $2.1\times10^{-14}$ |
| 4096 | $1.99\times10^{-4}$ | $3.82\times10^{-8}$ | — | | $2.3\times10^{-13}$ |

Fitted order **0.94** (pass). The analytic circle lies $7.90\times10^{-7}$ from the 4096-gon, below the coarser
facetings' differences: against it the N-gons fall 68 times from N = 64 to 4096, 64 times the segments (fitted
0.98).

**sphere** (`FLUME_NP=64 check.sh --legs sphere`, medooza): the same flow in 3-D on 128³ cells (the sphere 16.6 cells
of radius, `make_flow_inputs.py --cells 128`), to $t = 0.15$ (215–216 steps), icospheres against 1 310 720 facets
(sagitta $5.8\times10^{-7}$). The leg runs the three finer icospheres (job 1373317); the two coarser ones show the
flip regime (their runs from job 1372933, compared by the same oracle in job 1373318):

| Facets | $\ell$ | sagitta | centres flipped | L1 vs 1 310 720 | order in $\ell$ (step) | asymmetry |
|---|---|---|---|---|---|---|
| 1 280 | $1.29\times10^{-2}$ | $5.89\times10^{-4}$ | 192 | $2.96\times10^{-4}$ | | $7.2\times10^{-15}$ |
| 5 120 | $6.44\times10^{-3}$ | $1.48\times10^{-4}$ | 192 | $2.25\times10^{-4}$ | 0.39 | $2.0\times10^{-14}$ |
| 20 480 | $3.22\times10^{-3}$ | $3.70\times10^{-5}$ | 0 | $3.13\times10^{-5}$ | 2.85 | $3.9\times10^{-14}$ |
| 81 920 | $1.61\times10^{-3}$ | $9.26\times10^{-6}$ | 0 | $2.04\times10^{-5}$ | 0.62 | $8.4\times10^{-14}$ |
| 327 680 | $8.05\times10^{-4}$ | $2.32\times10^{-6}$ | 0 | $6.07\times10^{-6}$ | 1.75 | $3.7\times10^{-13}$ |
| 1 310 720 | $4.03\times10^{-4}$ | $5.79\times10^{-7}$ | 0 | — | | $8.5\times10^{-13}$ |

Fitted order over the three flip-free icospheres **1.18** (pass); over all five it would read 1.46, carried by the step
at which the 192 flipped centres disappear (the nearest centres lie $4.2\times10^{-3}\,\Delta x$ inside the sphere; the
5 120-facet sagitta is $1.9\times10^{-2}\,\Delta x$, the 20 480-facet one $4.7\times10^{-3}\,\Delta x$, but its deepest
points miss the centres). The analytic sphere lies $5.15\times10^{-6}$ from the reference, the normals' representation
(central differences of $\phi$, D3). The differences sit at the bow shock and in the steep layer against the body (over
99 % of the L1 in 7 % of the fluid), and every region shows similar per-step ratios: one cause, the body, read out
at the shock. On the coarsest icosphere the shock difference is one-signed (the smaller faceted body moves the shock). At the 32³ of the first leg the sphere spanned 4.2 cells of radius and the grid's error in the
normals masked the faceting's.

The sphere leg needs one medooza node: 64 ranks, and above 200 GB for the 1 310 720-facet reference (FOSSIL holds the
whole surface on every rank; it ran with 900 GB, `--mem=900G`); the five runs and the oracle take 12 minutes (job
1373317). `make_bodies.py` stops at 1 310 720 icosphere facets (`ICOSPHERE_MAX_LEVEL`) and refuses a finer sagitta.

## Wall loads (leg `loads`)

`[solid_N] loads = .true.` ([#170](https://github.com/szaghi/adam/issues/170) 4.3) writes, at every field output, the
pressure at FOSSIL's load samples (one per facet or segment, interpolated from the cell pressure, ghosts included) and the
force and moment of the gauge pressure `p - loads_p_ref` (FOSSIL's `integrate_loads`). In a gas at rest the force on a
closed faceted body vanishes, since its facet areas times their normals close:

| Body | Samples found | max \|p − p∞\| / p∞ | max \|F\| / (p∞ A) |
|---|---|---|---|
| icosphere, 1280 facets (`shock-sphere-stl` at rest) | 1280 of 1280 | $\le 2.2\times10^{-16}$ | $2.1\times10^{-18}$ |
| 256-gon curve (`shock-cylinder-curve` at rest) | 256 of 256 | $\le 2.2\times10^{-16}$ | $9.4\times10^{-19}$ |

The bound of the plan is $10^{-10}$. The loads in a flow are checked on the cone against Taylor–Maccoll
([Taylor–Maccoll cone](./taylor-maccoll-cone)).

## Backends and ranks (G3)

**Ranks** (`verification/ranks/check.sh --legs fossil`): the regression case `shock-cylinder-curve` (the cylinder a
256-gon curve, the solid marker) with a second marker on the density and regrids every 10 steps, so the grid follows the
shock (176 blocks at the start, 400 at step 120) and $\phi$, the normals and the marker are recomputed on new blocks;
the static balancing splits the blocks over every rank. The np 2 and np 4 runs equal the np 1 run **bit for bit** at
step 120 (102 400 cells, every field).

**The device queries** (`[solids] fossil_device`, [numerics](../../numerics#immersed-boundary-euler)): bitwise with the
host queries when the host code is built without FMA; the timing table is in the numerics page.

**Unchanged elsewhere** (medooza, 2026-12-06): the FOSSIL wiring (the 3.1 tree) against its base `58eb73a4`, every
regression case run by both executables and compared bit for bit (`src/tests/regression-ab.sh`): CPU 95 bitwise; FNL
(A30) FLUME 69 and PRISM 23 bitwise. The cases left: the two FOSSIL cases (the base cannot run them), the PIC cases
(the base stops at np 2 on the CPU, bitwise at np 1; on the FNL they differ between two runs of the base itself), and
`rmf-weno` (a CPU-only case). The regression suite of the 4.3 tree against the goldens: FLUME 71/71 and PRISM 18/18 on
the CPU, FLUME 71/71 and PRISM 18/18 on the FNL (A30).

## Reproduce

```bash
fobis build --mode test-ib-fossil-bodies-gnu && fobis build --mode test-ib-fossil-load-gnu && fobis build --mode test-ib-fossil-phi-gnu
fobis build --mode test-ib-fossil-wedge-gnu && fobis build --mode test-ib-invert-guard-gnu
src/tests/flume/verification/fossil-geometry/check.sh --legs bodies,load,phi,normals,marker
src/tests/flume/verification/fossil-geometry/check.sh --legs circle                 # flow, ~15 min on 2 ranks
FLUME_NP=64 src/tests/flume/verification/fossil-geometry/check.sh --legs sphere     # one medooza node, --mem=900G
src/tests/flume/verification/fossil-geometry/check.sh --legs loads                  # wall loads at rest, 1 min
src/tests/flume/verification/ranks/check.sh --legs fossil --np 4                    # np 1 vs np 4, bitwise
python3 src/tests/flume/geometry/make_bodies.py --help                   # every body and parameter
src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --only fossil-bodies --theme both
src/tests/flume/verification/make_doc_runs.sh RUNS fossil-flow     # RUNS/fossil-flow/circle.txt; copy sphere.txt there
src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs RUNS --only fossil-flow --theme both
```
