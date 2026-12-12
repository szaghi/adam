# An Album of Fluid Motion on FOSSIL solids

::: tip IRIS
The material of these cases (the scripts, the inputs as run, the plates, the animations and a companion page per figure) lives in the repository's `iris/` directory: `iris/scripts/` and `iris/figures/fig-NNN/`. The images on these pages are links into it.
:::

FLUME reproduces, with its ideal-gas Euler system and immersed bodies loaded by
[FOSSIL](https://github.com/szaghi/FOSSIL), the inviscid content of seven photographs of Van Dyke's *An Album of Fluid
Motion* (1982) ([#170](https://github.com/szaghi/adam/issues/170), phase 5). Each case has a page that compares the
computation with the photograph in the photograph's own technique, and states what an Euler computation cannot show.

| Figure | Flow | Body | Page |
|---|---|---|---|
| 241 | a plane shock diffracted by a finite wedge (shock tube, 2-D) | wedge of total angle 54.4°, a FOSSIL curve | [fig. 241](./fig-241) |
| 256 | a 10° wedge-plate in a supersonic tunnel, printed at Mach 1.32, computed at 1.36: the detached bow wave, in an infinite-fringe interferogram (2-D) | wedge of semi-vertex angle 10° on a plate, a FOSSIL curve | [fig. 256](./fig-256) |
| 257 | a 22.5° cone on a sting in a wind tunnel at Mach 1.96: the attached conical shock, in schlieren (3-D) | cone, flat annular base, sting, an STL | [fig. 257](./fig-257) |
| 258 | a 60° cone on a sting in a wind tunnel at Mach 1.96: the detached bow wave, in schlieren (3-D) | cone, flat annular base, sting, an STL | [fig. 258](./fig-258) |
| 259 | a cone-cylinder in free flight at Mach 1.84 (3-D) | 12.5° cone, cylinder and flat base, an STL | [fig. 259](./fig-259) |
| 260 | a body with a concave nose in free flight at Mach 2.1: the shock-free forebody (3-D) | power-law nose, cylinder and flat base, an STL | [fig. 260](./fig-260) |
| 261 | an ogive-cylinder with a 2° boattail in free flight at Mach 1.7 (3-D) | tangent ogive, cylinder, boattail, an STL | [fig. 261](./fig-261) |

The conditions of each figure, what the legend prints and what it leaves out, come from the fluid-motion-album bundle of
the [llm-wiki](https://szaghi.github.io/llm-wiki/bundles/fluid-motion-album/). The two exact oracles that bound the
errors of the FOSSIL wiring before these runs are the [oblique shock on a wedge](../verification/euler/oblique-shock-wedge)
and the [Taylor–Maccoll cone](../verification/euler/taylor-maccoll-cone).

## Numerical shadowgraph and schlieren

A **shadowgraph** records the second derivatives of the refractive index of the gas, which is linear in its density
(Gladstone–Dale): the contrast of the plate is proportional to the Laplacian of the density integrated along the light
path, $\int \nabla^2 \rho \, \mathrm{d}z$. A **schlieren** records the first derivatives, the density gradient's
component normal to the knife edge, integrated along the path. Both photographs of a 3-D body are projections: the
light crosses the whole field. An **infinite-fringe interferogram** records the density itself: each fringe is a line of
constant density integrated along the light path, one fringe per step $\Delta\rho$ set by the light's wavelength and
the test section's span, and a uniform stream is one shade. In a planar flow the light crosses a uniform span, so the
fringes are the density's contours exactly ([#174](https://github.com/szaghi/adam/issues/174)).

`iris/scripts/shadowgraph.py` makes the three images from FLUME's checkpoints (`--kind interferogram --fringe DRHO`: the
intensity $\cos^2(\pi(\rho - \rho_\infty)/\Delta\rho)$, dark on the half-integer levels):

1. on every block, on its own cells, the second-order central differences of the density, the ghost cells giving the
   stencil at the block faces: the Laplacian over the non-null axes (shadowgraph), or the gradient's magnitude or one
   of its components (schlieren);
2. onto a uniform image at the finest spacing $h$ of the run. A 2-D run gives the field on its plane; a 3-D run is
   integrated along the line of sight (`--axis`), block by block (the sum of the cell values times their extent along
   it). A coarse cell spans $2^{L-l}$ pixels per axis, filled by linear interpolation between its centre and its
   neighbours' (so the derivative is also computed on the first ghost layer, $n_{gc} \ge 2$): second order, like the
   differences;
3. mirrored about the symmetry planes of the run (`--mirror`, decision D5 of #170: quarter and half domains);
4. rendered in grey, dark where the Laplacian is positive (the light leaves those regions), clipped at percentiles;
   `--body` paints the body over the image (a FOSSIL curve, or an STL by its projected silhouette), since its solid
   cells hold the immersed-boundary extension, not flow.

The image is a sum of per-block contributions, each independent of the rank that wrote the block: the same field on
any rank count gives the same image to round-off.

**Self-test** (`shadowgraph.py --self-test`): a Gaussian density blob $\rho = 1 + e^{-r^2/\sigma^2}$, $\sigma = 0.15$,
on $[-0.5, 0.5]^3$, on a two-level grid written in FLUME's layout (64 blocks of $32^3$ cells, the central eight refined
once), integrated along $z$. Its closed form is
$\int_{-L}^{L} \nabla^2 \rho \, \mathrm{d}z = \nabla_2^2 g \; \sigma\sqrt{\pi}\,\mathrm{erf}(L/\sigma) + g\,
[\partial_z e^{-z^2/\sigma^2}]_{-L}^{L}$, $g = e^{-(x^2+y^2)/\sigma^2}$:

| Check | Result | Bound |
|---|---|---|
| relative L2 error of the image against the closed form (256² pixels, $h$ = 1/256) | $4.3\times10^{-4}$ | $10^{-3}$ |
| the same with a piecewise-constant fill of the coarse cells (first order) | $5.0\times10^{-3}$ | — |
| the same blocks written in 1 and in 4 files | $1.5\times10^{-16}$ | $10^{-12}$ |

```bash
exe/.regression-venv/bin/python iris/scripts/shadowgraph.py --self-test
exe/.regression-venv/bin/python iris/scripts/shadowgraph.py RUN [--step N|--all] [--kind schlieren] \
   [--axis z] [--mirror y] [--body wedge.loop] [--out image.png]
```
