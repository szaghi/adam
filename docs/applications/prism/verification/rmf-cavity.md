# Rotating magnetic field in a cavity

| Cases | Issues | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|
| `rmf-cavity` (1 run) | [#142](https://github.com/szaghi/adam/issues/142) (Part D) | P | FNL | yes | no (measurement, not a leg) |

## Case and scope

Two pairs of rectangular coils in quadrature make a magnetic field that rotates in the plane between them. The case is the
rotating-field test of the ADAM paper: four $5\times10$ cm coils, 3 cm off the axis, 99.5 A at 250 MHz, inside a
$25.6\times25.6\times32$ cm perfectly conducting cavity, 1 mm cells, 1 ps steps, 14 ns. The field at the centre is
measured against the Biot–Savart field of the four coils, and the divergence of $\mathbf B$ against round-off.

::: warning A reconstruction
The run in the paper is the co-author's; its input is in no repository. `rmf-cavity/input.ini` rebuilds it from the
manuscript (geometry, current, frequency, cell, step, duration). What the manuscript does not state (the Gaussian width of
the wires, 2 mm; the switch-on over 10 ns; `fd_centered` of order 6 with SSP(5,4)) is taken from
`src/tests/prism/fnl/fd/BC_tests/Rectangular_array_PEC`, the same coils in a larger cavity.
:::

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | Maxwell, SI, four rectangular AC coils | [models](../models#models); [coils](../initial-conditions#coils) |
| Space | centred finite differences of order 6, $256\times256\times320$ cells | [numerics](../numerics) |
| Time | SSP(5,4), SELAH, 14 000 steps of 1 ps | [numerics](../numerics#time-integration) |
| Boundaries | `PEC` on the six faces | [boundary conditions](../boundary-conditions) |
| Coil current | $I(t) = A\,g(t/t_d)\cos(\omega(t-t_d)+\varphi)$, $g(s) = 10s^3 - 15s^4 + 6s^5$, $t_d = 10$ ns; phases $-90^\circ$ ($y$ pair) and $0^\circ$ ($x$ pair) | `compute_coils_current` |

## Measures

`rmf_cavity.py`, criteria fixed before the run:

- the field at the centre after the switch-on, against the thin-wire Biot–Savart field with
  the run's currents: within 2 % of the largest reference value, both components;
- $\max|\nabla\cdot\mathbf B|$ over the run at most $10^{-10}$ T/m.

The Biot–Savart field leaves out the retardation and the images of the coils in the walls.

```bash
src/tests/prism/verification/rmf-cavity/run.sh <out> --np 4     # 4 A30
```

## Results

| Measure | Criterion | Measured |
|---|---|---|
| $B_x$ at the centre after the switch-on, largest deviation from Biot–Savart | 2 % of 1.490 mT | 0.42 % |
| $B_y$ at the centre | 2 % of 1.490 mT | 0.41 % |
| $\max\lvert\nabla\cdot\mathbf B\rvert$, 14 ns | $10^{-10}$ T/m | $7.2\cdot10^{-14}$ T/m |

*Measured: ADAM `f5b997fa` + the night-2026-12-01 tree, FNL nvfortran 26.9, CUDA 12.9 (`iac_nvf`) on 4 NVIDIA A30
(medooza, gnode03), 2026-12-02, 3000 s (`rmf-cavity/run.sh --np 4`, job 1371244).*

![Field at the centre of the cavity against the Biot–Savart field of the four coils](/prism/rmf-cavity.png)

*$B_x$ (top) and $B_y$ (bottom) at the centre of the cavity; dashed: the Biot–Savart field of the four coils with the run's
currents; the dotted line is the end of the switch-on.*

## Findings

- The field at the centre is the quasi-static one within 0.42 %: the manuscript's "within 1 %" holds on the reconstruction.
- $\nabla\cdot\mathbf B$ stays at round-off: $\max\lvert\nabla\cdot\mathbf B\rvert$ is $5\cdot10^{-14}$ of the
  field at the centre over the cell size (1.49 T/m). It grows slowly, as the
  manuscript says; its level is about 40 times the one read off the manuscript's figure ($\approx2\cdot10^{-15}$ T/m at 14 ns). The
  paper's run and its measure are not available, so the difference is not explained.
- Not checked: the CPU backend (14 000 steps of 21 million cells) and the dependence on the reconstructed parameters.
