# Plate: Album fig. 256, detached bow wave on a 10° wedge

![Album fig. 256: numerical interferogram](fig-256-plate.jpg)

- **What it is**: the infinite-fringe interferogram of FLUME's Euler solution on a FOSSIL curve body (the wedge-plate,
  2-D): the intensity $\cos^2(\pi (\rho - \rho_\infty) / \Delta\rho)$, dark on the half-integer levels of
  $(\rho - \rho_\infty)/\Delta\rho$, so every fringe is a line of constant density; the body painted dark grey. No grain,
  no vignette.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 256; an interferogram by Ashkenas & Bryson (1951),
  courtesy of H. Ashkenas. No part of the photograph is reproduced: only its window and its fringe counts, measured on
  the llm-wiki's trace `fig-256-p158-a.svg`.
- **Conditions**: free stream Mach **1.36**, inviscid. The legend prints Mach 1.32; at 1.32 the computed standoff grows to
  about three times the trace's (it has not settled at $t$ = 178), at 1.36 it settles at 0.229 $h$ and the bow wave
  crosses the trace's rows within 0.04 $h$ (the Mach bracket of the companion, `../fig-256.md`).
- **The fringe step**: $\Delta\rho$ = 0.0680 (0.0486 $\rho_\infty$), the oracle's: the step that gives the trace's
  8 fringes on the row $y$ = 10.45 $h$ through the shoulder's fan (7 and 8 on the rows 11.20 and 9.70 $h$, the trace's 8
  and 8).
- **State**: step 44241, $t$ = 150 (code units: the plate's half-thickness $h$ = 1, the free stream's $\rho$ = 1.4,
  $p$ = 1, sound speed 1): the free stream has crossed the photograph's window about seven times since the impulsive
  start; the standoff grew by 0.004 $h$ over the last 15 time units.
- **Resolution**: level 6's spacing, $h$/42.7 (job 1372772, 2683 leaves), on $x \in [-10, 50]$, $y \in [-36, 36]$: twice
  the photograph's window each way, so that the bow wave's reflection from the side faces stays out of it.
- **Window**: $x$ = −9.0 to 18.3 $h$ from the apex, $y$ = −17.0 to +16.5 $h$ (the trace's frame); 900 × 1104 px.
- **Not reproduced**: the photograph's tunnel reticle, the joint on the plate, the free stream's uneven background. The
  computed flow is not exactly mirror-symmetric (a relative density difference of 7e-3 between mirror cells, a
  shock-front instability: the companion's checks).
- **Made by**: `iris/scripts/fig256_render.py` (`plate`), then `publish_outputs.py 256`.
