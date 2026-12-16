# A flat base's convex corner

| Case | Flow | Dimensions | Body | Backends | Check |
|---|---|---|---|---|---|
| Album fig. 259's cone-cylinder with its flat base | supersonic free flight at Mach 1.84, impulsive start | 3-D quarter domain, runtime AMR | FOSSIL STL | CPU, FNL | `src/tests/flume/verification/convex-corner/check.sh` |

## The defect

A flat base ends a body of revolution with a convex 90° edge. In the inviscid flow of an impulsive start, the stream
turns around the edge into the region behind the base, and the expansion runs towards vacuum: at Mach 1.7 a 90° turn
takes a Prandtl–Meyer angle of about 108° of the 130° available. Without the positivity limiter, which FLUME refused
with immersed solids until [#170](https://github.com/szaghi/adam/issues/170) (part 2), the first fluid cell behind the
base drains and the state turns non-finite. The immersed boundary itself keeps its cells admissible: the extension is a
convex combination of a cell and its upwind neighbours, the inversion changes only the momentum's direction.

Measured on the case below without the limiter (level 3, CPU, medooza jobs 1372057 and 1372061): the fluid's lowest
pressure sits in the first cell behind the base face ($x - x_b$ = +0.008, $r$ = 0.42) and falls from
$1.1\times10^{-2}\,p_\infty$ (step 190) to $8.3\times10^{-3}\,p_\infty$ (step 240, density $1.3\times10^{-2}$ against
1.4); at step 250 ($t \approx 0.64$) 830 cells are non-finite. The solid cells stay at $p \ge p_\infty$. The same
happened to fig. 261's base at levels 3 and 5 with `n_eikonal` 4 and 2.

## The case

`iris/scripts/make_album3d.py OUT fig259 --base --level 3 --n-eikonal 4 --tmax 1.5`: the cone-cylinder of Album
fig. 259 (12.5° cone, a cylinder of 2.44 calibres, the base at $x$ = 4.695, measured on the photograph's trace), a
quarter domain $[-1, 7] \times [0, 5]^2$, Mach 1.84, runtime AMR to level 3 ($dx$ = 1/32), `n_eikonal` = 4, to
$t$ = 1.5; with `--limiter`, `[numerics] positivity_limiter = cell`.

## Results

| Run | Backend | End | Limiter | Base region's lowest $p$ |
|---|---|---|---|---|
| without the limiter | CPU, 32 ranks | non-finite at step 250, $t$ = 0.64 | – | $8.3\times10^{-3}\,p_\infty$ at step 240 |
| with the limiter | CPU, 32 ranks (job 1372068) | $t$ = 1.490, step 580 | 22 faces at step 261, 0 inadmissible backbones | $0.18\,p_\infty$ |
| with the limiter | FNL, 4 A30 (job 1372077) | $t$ = 1.490, step 580 | as on the CPU | $0.1805\,p_\infty$, the CPU's to 4 digits |
| fig. 261 with its base, with the limiter | CPU (job 1372071) | $t$ = 1.479, step 560 | 12 faces at step 232 | $0.23\,p_\infty$ |
| with the limiter, the sharp closure (`closure = silw`) | CPU, 16 ranks (job 1373805) | $t$ = 1.492, step 600 | limited faces at 64 steps | not measured |

The sharp closure ([#178](https://github.com/szaghi/adam/issues/178) 3.2) masks the solid cells out of the limiter's
factors and of the time step; its point sets on the final grid hold 7428 ghost points and 1.76 million cloud nodes, with
no refused tie, no rank-deficient cloud and no node off its ghost point's level (`ADAM_IB_POINTS_REPORT=1`). Measured:
the night-2026-12-15 tree, CPU, medooza gnode21.

A smooth flow is untouched: the shock over the STL sphere (`shock-sphere-stl`, 20 steps, 2 ranks) with the limiter on
equals the run without it bit for bit (512 checkpoint datasets), on both backends. The limiter is opt-in, so every
regression golden stands (FLUME 71/71, PRISM 18/18 on the CPU).

## Reproduce

```bash
src/tests/flume/verification/convex-corner/check.sh --np 32               # with the limiter: finite to t = 1.5
src/tests/flume/verification/convex-corner/check.sh --without --np 32     # without: the non-finite values
src/tests/flume/verification/convex-corner/check.sh --closure silw --np 32 # the sharp closure, with the limiter
```
