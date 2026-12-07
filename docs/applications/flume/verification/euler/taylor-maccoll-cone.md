# Taylor–Maccoll cone on a FOSSIL STL

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| TM | Euler | [#170](https://github.com/szaghi/adam/issues/170) 4.2, 4.3 | E (exact solution) | CPU, FNL | yes | — |

## Case and scope

The second exact oracle of the FOSSIL wiring, on the STL path: the supersonic flow over a sharp cone at zero incidence
is conical (its state depends on the polar angle $\psi$ from the axis only) and its exact solution is the
Taylor–Maccoll equation, integrated from the attached shock to the cone. Two conditions: Album fig. 257, a cone of
semi-vertex angle 22.5° at Mach 1.96, and the 12.5° nose of fig. 259 at Mach 1.84.

`src/tests/flume/verification/cone-tm/taylor_maccoll.py` integrates (RK4, in the velocity scaled by its maximum)

$$\frac{dV_r}{d\psi} = V_\psi, \qquad
\frac{dV_\psi}{d\psi} = \frac{V_r V_\psi^2 - k\,(1 - V_r^2 - V_\psi^2)(2V_r + V_\psi\cot\psi)}{k\,(1 - V_r^2 - V_\psi^2) - V_\psi^2},
\qquad k = \frac{\gamma - 1}{2},$$

from the oblique-shock state of a shock angle $\beta$ to the angle where $V_\psi = 0$ (the cone of that $\beta$), and
finds $\beta$ for a given cone by bisection; the pressures follow from the isentropic relation behind the shock. It
reproduces the classical Mach 2 values (10° → 31.21°, 20° → 37.80°).

| Condition | Shock | $p_c/p_\infty$ | $C_p$ on the cone | Surface Mach |
|---|---|---|---|---|
| fig. 257: 22.5°, Mach 1.96 | 40.655° | 2.0757 | 0.4000 | 1.4635 |
| fig. 259: 12.5°, Mach 1.84 | 35.082° | 1.3715 | 0.1568 | 1.6314 |

**Setup** (`cone-tm.ini`): quarter domain $[0,1]\times[0,0.5]^2$, the inviscid walls $y = 0$ and $z = 0$ the symmetry
planes through the axis (decision D5); the cone a FOSSIL STL written by `make_bodies.py` (tip at $(0.1, 0, 0)$, length 2:
the base lies beyond the outflow), its generator split every 0.02 (`--max-segment`: the same surface, more facets, so the
wall loads have a sample along the body); free stream $\rho$ = 1.4, $p$ = 1, supersonic inflow, extrapolation elsewhere;
uniform octree of 32 × 16 × 16-cell blocks, levels 1–3 ($dx$ = 1/64 … 1/256); `n_eikonal` = 4
([why](./oblique-shock-wedge#the-extension-depth-solids-n-eikonal)); impulsive start, $t$ = 1.2.

**Measures** (`cone_tm_oracle.py`): the shock angle from the crossings, row by row along $x$, of the mid pressure at
0.15–0.45 from the tip; the surface pressure on the cells 0.5–1.5 cells off the cone over the middle 60 % of its
generator in the domain, against Taylor–Maccoll's $p(\psi)$ at each cell; the field's L1 pressure error. **Gates**
(finest level): shock within 0.5°, mean surface pressure within 2 %.

## Results

![The Taylor–Maccoll cone: the pressure next to the symmetry plane and the surface pressure along the generator](/flume/taylor-maccoll-cone.png)

Fig. 257 condition, sagitta $10^{-3}$ (WSL CPU):

| Level | $dx$ | Shock | error | Surface $p/p_\infty$ | mean error | field L1 |
|---|---|---|---|---|---|---|
| 1 | 1/64 | 41.349° | 0.694° | 2.0661 | 0.58 % | 0.25 % |
| 2 | 1/128 | 40.896° | 0.241° | 2.0682 | 0.37 % | 0.093 % |

**The level × sagitta matrix** (fig. 257 condition; FNL on 4 A30, medooza job 1371908; the CPU runs at sagitta
$10^{-3}$, levels 1 and 2, give the same values to every printed digit):

| Sagitta | Level | $dx$ | Shock | error | Surface $p/p_\infty$ | mean error | field L1 |
|---|---|---|---|---|---|---|---|
| 4e-3 | 1 | 1/64 | 41.344° | 0.6890° | 2.0615 | 0.638 % | 0.219 % |
| 4e-3 | 2 | 1/128 | 40.856° | 0.2013° | 2.0640 | 0.509 % | 0.106 % |
| 4e-3 | 3 | 1/256 | 40.623° | 0.0313° | 2.0669 | 0.401 % | 0.084 % |
| 1e-3 | 1 | 1/64 | 41.349° | 0.6939° | 2.0661 | 0.582 % | 0.248 % |
| 1e-3 | 2 | 1/128 | 40.896° | 0.2414° | 2.0682 | 0.369 % | 0.093 % |
| 1e-3 | 3 | 1/256 | 40.657° | 0.0026° | 2.0708 | 0.234 % | 0.046 % |
| 2.5e-4 | 1 | 1/64 | 41.345° | 0.6904° | 2.0670 | 0.585 % | 0.271 % |
| 2.5e-4 | 2 | 1/128 | 40.902° | 0.2476° | 2.0691 | 0.344 % | 0.082 % |
| 2.5e-4 | 3 | 1/256 | 40.671° | 0.0158° | 2.0718 | 0.199 % | 0.041 % |

At the finest level the surface error falls with the facets (0.40 %, 0.23 %, 0.20 %); with the coarsest facets it falls
slowly with $dx$ (0.64 %, 0.51 %, 0.40 %): the facet floor, so the geometry error and the grid error are separated.
The shock angle is within 0.03° from level 3 on.
The CPU matrix (32 ranks, medooza job 1371852; the 3.1 tree's executable and the unsplit cone, the same surface
triangulated without the rings) agrees with it within 0.0013° in the shock angle and $10^{-5}$ in the surface pressure
at every point; finest point 40.6718°, 0.198 %.

**The fig. 259 condition** (12.5°, Mach 1.84, sagitta $2.5\times10^{-4}$, FNL job 1371909):

| Level | $dx$ | Shock | error | Surface $p/p_\infty$ | mean error |
|---|---|---|---|---|---|
| 1 | 1/64 | 36.510° | 1.4285° | 1.3755 | 0.762 % |
| 2 | 1/128 | 35.762° | 0.6803° | 1.3700 | 0.222 % |
| 3 | 1/256 | 35.438° | 0.3568° | 1.3705 | 0.107 % |

The shock error halves with each level (first order): 0.36° at level 3, within the 0.5° gate. The wall loads at the
finest level of each condition: $C_D$ within 0.38 % (fig. 257) and 0.32 % (fig. 259) of Taylor–Maccoll.

## Wall loads (4.3)

`[solid_1] loads = .true.`, `loads_p_ref = 1` (the free-stream pressure: the force is the pressure drag) writes at every
output the pressure at FOSSIL's load samples, one per facet, and the force ([library input](/reference/library-input)).
The pressure at a sample is interpolated from the **fluid** cells of its stencil only: the committed state of the solid
cells is the one they started with (the immersed-boundary extension lives in the stage states), so it is no wall value;
a first implementation that interpolated over every cell gave 1.53 $p_\infty$ for 2.07, and a drag of half the exact one.

On a cone the pressure is uniform, so the pressure drag coefficient of the conical surface is $C_D = C_{p,cone}$
(base excluded). Over the samples of the middle 60 % of the generator, $C_D = \sum w\,(p - p_\infty)(-n_x) /
(q_\infty \sum w\,(-n_x))$:

| Level | $C_D$ | vs Taylor–Maccoll 0.4000 | mean facet $p/p_\infty$ | vs the near-wall field |
|---|---|---|---|---|
| 1 | 0.39455 | 1.37 % | 2.0610 | 0.25 % |
| 2 | 0.39653 | 0.87 % | 2.0663 | 0.09 % |

The gates are 2 % and 1 %. A closed body in a gas at rest is the other check of the loads:
[FOSSIL geometry](./fossil-geometry), leg `loads`.

## Reproduce

```bash
src/tests/flume/verification/cone-tm/check.sh                              # both conditions, levels 1-3 x 3 sagittas
src/tests/flume/verification/cone-tm/check.sh --legs fig257 --levels "1 2" --sagittas 1e-3 --np 8
python3 src/tests/flume/verification/cone-tm/taylor_maccoll.py --mach 1.96 --cone 22.5
src/tests/flume/verification/make_doc_runs.sh RUNS cone-tm
src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs RUNS --only taylor-maccoll-cone --theme both
```
