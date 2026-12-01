# Coils at the stage time: the time order

| Cases | Issues | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|
| `coils-stage-time` (12 runs) | [#134](https://github.com/szaghi/adam/issues/134) (1.2 L2, 2.6, D10) | P | CPU | yes | no (measurement, not a leg) |

## Case and scope

The coil currents are a source of Maxwell's equations that depends on time. Each Runge–Kutta stage must see the
current at its own time, $t^n + c_k\,\Delta t$ (SELAH's `stage_time(k)`): a current taken at the start of the step is a
first-order error in time, whatever the order of the scheme. Before #134 1.2 (L2) the two-register path
(`runge-kutta-1/2/3`) and the Yoshida splitting stamped the currents at $t^n$ for every stage; the Butcher path had been
fixed in #132. This page measures what the fix bought: the observed time order of a coil-driven case on the three paths
that stamp the coils.

- `runge-kutta-2` (Heun, order 2) and `runge-kutta-3` (TVD-RK3, order 3): the stepper's two-register path;
- `runge-kutta-ssp-54` (SSP(5,4), order 4): the Butcher path.

The grid and the space operator are the same in every run, so the difference between two runs is the time error alone.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | Maxwell, SI, four rectangular AC coils (250 MHz) | [models](../models#models); [coils](../initial-conditions#coils) |
| Space | centred finite differences of order 6 | [numerics](../numerics) |
| Time | the three schemes above, SELAH | [numerics](../numerics#time-integration) |
| Coil current | $J(t) = A\,g(t/t_d)\cos(\omega (t - t_d) + \varphi)$, $g(s) = 10s^3 - 15s^4 + 6s^5$ on $[0, 1]$ | `compute_coils_current` |

The envelope $g$ switches the currents on smoothly over $t_d$ = `time_delay`: $g$ and its first two derivatives are
continuous, so the one step that contains $t_d$ adds an error of order $\Delta t^4$ and does not cap the orders measured
here.

## Initial and boundary conditions, input

The `rmf` regression case on 32³ cells (one uniform refinement of a 16³ block, $\Delta x = 3.75$ mm), vacuum at
$t = 0$, Neumann faces; `time_delay` $= 2.5\cdot10^{-10}$ s, the run ending at `time_max` $= 5\cdot10^{-10}$ s exactly
(the last step is clipped). `src/tests/prism/verification/coils-stage-time/input.ini`; `run.sh` overrides the scheme and
the CFL.

**Measure** (`coils_order.py`). The error of a run is the electromagnetic energy norm of its difference from the
reference run of the same scheme at $t_\text{end}$, over the reference's,

$$e = \Big(\sum (|\delta\mathbf D|^2/\varepsilon_0 + |\delta\mathbf B|^2/\mu_0) \big/ \sum (|\mathbf D_\text{ref}|^2/\varepsilon_0 + |\mathbf B_\text{ref}|^2/\mu_0)\Big)^{1/2},$$

over the interior cells of every block. Each scheme runs at $\Delta t$, $\Delta t/2$, $\Delta t/4$ and at the reference
$\Delta t/16$; the observed order of a halving is $p = \log_2(e(h)/e(h/2))$. With the reference at $\Delta t/16$ the
measured error is $e(h) - e(\Delta t/16)$, which biases $p$ by less than 0.07 for these orders.

- **The two-register schemes** run at CFL 0.1, 0.05, 0.025 and 0.00625. Heun is mildly unstable on the imaginary axis,
  $|R(iy)|^2 = 1 + y^4/4$, so a small CFL keeps the growth of the grid modes out of the measure.
- **SSP(5,4)** runs at CFL 0.4, 0.2, 0.1 and 0.025. At CFL 0.1 its fourth-order error, $4.6\cdot10^{-12}$, already sits on
  the round-off floor of the measure, about $4\cdot10^{-13}$: the centred scheme conserves energy, so rounding accumulates
  about linearly with the number of steps, near $N\varepsilon$ at the reference. A first ladder at CFL 0.1 … 0.00625
  measured orders 2.85 and 0.72 for this reason.

**Pass:** the order of the finest halving within 0.15 of the scheme's order.

```bash
src/tests/prism/verification/coils-stage-time/run.sh <out> --np 4        # 12 runs, ~25 min on 4 cores
```

## Results

| Scheme | Path | CFL ($\Delta t$ … $\Delta t/16$) | $e(\Delta t)$ | $e(\Delta t/2)$ | $e(\Delta t/4)$ | $p$, first halving | $p$, finest halving |
|---|---|---|---|---|---|---|---|
| `runge-kutta-2` | two-register | 0.1 … 0.00625 | $1.713\cdot10^{-6}$ | $4.234\cdot10^{-7}$ | $1.008\cdot10^{-7}$ | 2.016 | **2.070** |
| `runge-kutta-3` | two-register | 0.1 … 0.00625 | $3.924\cdot10^{-9}$ | $4.902\cdot10^{-10}$ | $6.048\cdot10^{-11}$ | 3.001 | **3.019** |
| `runge-kutta-ssp-54` | Butcher | 0.4 … 0.025 | $1.149\cdot10^{-9}$ | $7.181\cdot10^{-11}$ | $4.500\cdot10^{-12}$ | 4.000 | **3.996** |

*Measured: ADAM `4b056c04` + the night-2026-12-01 tree (#134 phase 2), SELAH `ed451f4`, CPU gfortran 16.2.0 + Open MPI
5.0.11 (`iac_gnu`) on medooza (gnode22), np 4, 2026-12-01 (`coils-stage-time/run.sh`, job 1371149). Every run of a scheme
ends at the same $t_\text{end}$ to the last digit.*

![Energy-norm time error of the coil-driven rmf case against the time step](/prism/coils-order.png)

*The energy-norm error at $t_\text{end}$ against $\Delta t/\Delta t_0$ ($\Delta t_0$: CFL 0.1, SSP(5,4) CFL 0.4), with
the slopes 2, 3 and 4 through the finest point (dashed).*

## Findings

- With the coils stamped at the stage time, each path keeps its order: 2.07, 3.02 and 4.00 on the finest halving. A
  current taken at the start of the step would show order 1 once its error dominates.
- The measure of a fourth-order scheme on an energy-conserving discretisation meets the round-off floor early, near
  $10^{-12}$ in the energy norm at a few thousand steps: an order study of SSP(5,4) needs CFL near its stability limit.
- Not measured: the Yoshida splitting (CPU only), whose coil time is a partition sum since 1.2, and the FNL backend.
