# Plate: Album fig. 258, 60° cone at Mach 1.96

![Album fig. 258: numerical schlieren](fig-258-plate.jpg)

- **What it is**: the numerical schlieren of FLUME's level-5 Euler solution on a FOSSIL STL body, a horizontal knife edge: the
  vertical component of the density gradient integrated along a line of sight across the axis (odd about
  it, so the two halves show opposite shades) (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 258; photograph credit: A. W. Sharp, courtesy of N. Johannesen (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `fig-258-p159-b.svg`.
- **Conditions**: free stream Mach 1.96, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step 10568, $t$ = 6.12 (code units: calibre 1, sound speed 1): the free
  stream has travelled 12.0 calibres since the impulsive start.
- **Window**: $x$ = -0.45 to 4.22 calibres from the tip, $r$ = -2.34 to +2.54 (the
  photograph's: $x$ = -0.45 to 4.22, the body's base at 0.29).
- **The base**: the cone's flat annular base steps down to the sting, which runs through the
  outflow; the flow behind the base computed with the positivity limiter (`[numerics]
  positivity_limiter = cell`), which keeps the expansion around the base edge admissible (#170 part 2).
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
