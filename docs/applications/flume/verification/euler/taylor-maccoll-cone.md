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

**The closure.** Since [#178](https://github.com/szaghi/adam/issues/178) 3.4 the default closure is the sharp one where
it runs (`[solids] closure`, [library input](/reference/library-input)). On this case it does not: near the domain
faces (the cone's tip on the symmetry axis, its base at $x$ = 1) the clouds of 20 ghost points have no full-rank fit
within $8h$, so the run takes the legacy closure before its first time step, with the note
`[solids] closure: legacy (the default: the sharp closure cannot fill ... 20 without a full-rank cloud ...)`.
Every number on this page is therefore the legacy closure's: the default reproduces the level 1 and 2 rows below to
every digit (medooza job 1374410; level 2: 40.8962°, 0.369 %, field 0.093 %). An explicit `closure = silw` stops the
run at the same build.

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

## Facet noise (G4)

A faceted cone turns the flow by a small angle at every edge between two facets, and every edge sends a weak wave into
the field. Their sum is a ripple on the conical solution. It is measured where the exact pressure is constant: along
the conical ray $\psi_m = (\theta_c + \beta)/2$ midway between the cone and its shock, over the cells within half a cell
of the ray at 0.15–0.45 from the tip. `cone_tm_oracle.py` reports two numbers per run:

- the **noise**, std($p / p_{TM}$) along the ray: the facets' waves and the discretisation error together;
- the **facets' share**, std($(p - p_{ref}) / p_{TM}$) along the same ray, where $p_{ref}$ is the run on the same grid
  with the finest facets (sagitta $2.5\times10^{-4}$): the discretisation error is nearly the same in both runs and
  cancels, the facet waves do not (their edges sit elsewhere).

FNL on 4 A30, fig. 257 condition (medooza jobs 1371930, 1371932):

| Level | noise, s 4e-3 | 1e-3 | 2.5e-4 | facets' share, s 4e-3 | 1e-3 |
|---|---|---|---|---|---|
| 1 | 1.017 % | 1.025 % | 1.036 % | 0.808 % | 0.337 % |
| 2 | 0.544 % | 0.572 % | 0.507 % | 0.501 % | 0.452 % |
| 3 | 0.251 % | 0.225 % | 0.229 % | 0.265 % | 0.108 % |

The noise does not follow the facets: from sagitta $4\times10^{-3}$ to $2.5\times10^{-4}$ (4 times as many facets
around the cone) it stays within ±10 % at each level, and it halves with each level (first order). The facets' share does follow
them: at levels 1 and 3 it falls by 2.4–2.5 when the sagitta falls by 4, a little faster than the turning angle at an
edge ($\propto\sqrt{s}$, a factor 2); level 2 (0.50 %, 0.45 %) is the exception. So the ripple the plan bounds, std $\le$ 0.2 %, is the discretisation error at levels 1–3: 0.23 %
at level 3, at every sagitta. The facets' share at sagitta $10^{-3}$ is 0.11 % at level 3, an upper bound (it holds the
reference's own share too).

**Level 4** (sagitta $10^{-3}$, $dx$ = 1/512, 33.5 M cells; CPU, 256 ranks on 8 medooza nodes, jobs 1371935 and
1371947): noise **0.096 %**, within the 0.2 % gate, and halved again (0.225 % at level 3). The shock is within 0.026°,
the surface pressure within 0.143 % and $C_D$ within 0.244 % of Taylor–Maccoll. The gate is met where the grid error has
fallen below it; the facets' share at sagitta $10^{-3}$ was already within it at level 3.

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
src/tests/flume/verification/cone-tm/check.sh --legs fig257 --levels 4 --sagittas 1e-3 --np 256 --noise-tol 0.002   # G4
python3 src/tests/flume/verification/cone-tm/taylor_maccoll.py --mach 1.96 --cone 22.5
src/tests/flume/verification/make_doc_runs.sh RUNS cone-tm
src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs RUNS --only taylor-maccoll-cone --theme both
```
