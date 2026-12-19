# Oblique shock on a FOSSIL wedge

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| OW | Euler | [#170](https://github.com/szaghi/adam/issues/170) 4.1 | E (exact solution) | CPU, FNL | yes | — |

## Case and scope

The first exact oracle of the FOSSIL wiring: the steady, attached oblique shock that a wedge turns into a supersonic
stream, at the conditions of Album fig. 228 (Van Dyke 1982): Mach 1.96 in air ($\gamma$ = 1.4), 10° deflection. The
weak solution of the $\theta$–$\beta$–$M$ relation

$$\tan\theta = 2\cot\beta\,\frac{M^2\sin^2\beta - 1}{M^2(\gamma + \cos 2\beta) + 2}, \qquad
\frac{p_2}{p_1} = 1 + \frac{2\gamma}{\gamma + 1}\left(M^2\sin^2\beta - 1\right)$$

gives $\beta$ = 40.145° and $p_2/p_1$ = 1.6963. Behind the shock the state is uniform: the case checks that the wall of
a FOSSIL curve (its exact distance and its stored normal, steps 2.2–2.3 of #170) turns the flow by exactly the wall
angle, at every resolution.

**Setup** (`src/tests/flume/verification/wedge-oblique/wedge-oblique.ini`): half domain $[0,1]\times[0,0.5]$, the
inviscid wall $y = 0$ the wedge's symmetry plane (decision D5); the wedge a FOSSIL curve written by
`make_bodies.py` (apex at $(0.1, 0)$, half-angle 10°, chord 2: the base lies beyond the outflow); free stream
$\rho$ = 1.4, $p$ = 1, $u$ = 1.96; supersonic inflow, extrapolation at the outflow and at the top (where the shock
leaves, at $x$ = 0.69). Uniform quadtree of 32 × 16-cell blocks at levels 2, 3, 4 ($dx$ = 1/128, 1/256, 1/512);
WENO-5, SSP-33, CFL 0.5, impulsive start from the free stream, $t$ = 1.5 (the field in the window is steady from
$t \approx$ 0.9: a run to $t$ = 3 at level 3 changes nothing).

**Measures** (`wedge_oblique_oracle.py`, last checkpoint, distances 0.15 to 0.45 from the apex): the shock angle is the
least-squares line through the crossings, row by row, of the mid pressure $(p_1 + p_2)/2$; $p_2/p_1$ is the mean
pressure of the uniform region between the face and the shock, 5° away from both. **Gate** (finest level):
$|\beta - \beta_{exact}| \le$ 0.3°, $|p_2/p_1 - \text{exact}| \le$ 1 %, both errors falling with $dx$.

## Results

![The oblique shock on a FOSSIL wedge: the pressure at the finest level and the errors against the cell size](/flume/wedge-oblique.png)

| Level | $dx$ | $\beta$ | error | $p_2/p_1$ | error |
|---|---|---|---|---|---|
| 2 | 1/128 | 40.1707° | 0.026° | 1.69027 | 0.35 % |
| 3 | 1/256 | 40.1519° | 0.0072° | 1.69620 | 0.005 % |
| 4 | 1/512 | 40.1454° | 0.0007° | 1.69623 | 0.003 % |

The FNL backend (A30, nvfortran 26.9) gives the same values to every digit of the table. Both gates hold with a wide
margin; the observed orders are 1.9 and 3.3 for the angle, 6.1 and 0.7 for the pressure
ratio (the plateau is at round-off of the measure from level 3). The region at the top right, past $x$ = 0.69, is the
shock leaving through the extrapolated top boundary: outside the window, it cannot reach it (the flow there is
supersonic).

### The sharp closure (the default since #178 3.4)

Since [#178](https://github.com/szaghi/adam/issues/178) 3.4 the CPU runs of `check.sh` take the sharp closure (the
input states no `closure`); the table above is the legacy closure's (`[solids] closure = legacy`). With the sharp one,
CPU, 16 ranks (medooza jobs 1374332 and 1374337, the same numbers before and after the tie rule of `convex_edge_foot`):

| Level | $dx$ | $\beta$ | error | $p_2/p_1$ | error |
|---|---|---|---|---|---|
| 2 | 1/128 | 39.9436° | 0.201° | 1.68365 | 0.745 % |
| 3 | 1/256 | 40.1669° | 0.022° | 1.69723 | 0.056 % |
| 4 | 1/512 | 40.1333° | 0.011° | 1.69601 | 0.016 % |

Both gates hold and both errors fall with $dx$ (orders 3.2 and 1.0 for the angle, 3.7 and 1.8 for the pressure ratio),
but the sharp closure is less accurate than the legacy one on this case at every level (0.011° against 0.0007° at
level 4): measured, not explained (an untested candidate: the wedge's tip, a convex corner of the FOSSIL polygon, where
the sharp closure's clouds and feet are least regular).

## The extension depth: `[solids] n_eikonal`

With the library default `n_eikonal = 2` the same runs give $\beta$ errors 0.039°, 0.052°, 0.050° and $p_2/p_1$ errors
0.57 %, 0.235 %, 0.228 %: the gates hold, but the errors stop falling. Behind the shock the flow turns 9.953° at levels
3 **and** 4, 0.047° short of the wall, independently of $dx$. The extension's pseudo-time sweeps reach about one cell
each: two sweeps leave solid cells inside the three-cell reach of the WENO-5 stencil with the state they started with
(here the horizontal free stream). At level 3, `n_eikonal` = 3 gives 0.046 %, 4 gives 0.006 %, 8 gives 0.005 %: the
extension must cover the stencil, `n_eikonal` ≥ `ngc` + 1. The FOSSIL oracles and the Album inputs set 4; the library
default, which every immersed-boundary case and its goldens use, is unchanged (an owner's decision, #170).

## Reproduce

```bash
src/tests/flume/verification/wedge-oblique/check.sh                 # levels 2, 3, 4 on 4 ranks, about 15 min
FLUME_EXE=$PWD/exe/adam_flume_fnl src/tests/flume/verification/wedge-oblique/check.sh --np 2
src/tests/flume/verification/make_doc_runs.sh RUNS wedge-oblique
src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs RUNS --only wedge-oblique --theme both
```
