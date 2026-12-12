# Plate: Album fig. 261, ogive–cylinder at Mach 1.7

![Album fig. 261: numerical shadowgraph](fig-261-plate.jpg)

- **What it is**: the numerical shadowgraph of FLUME's level-5 Euler solution on a FOSSIL STL body, the Laplacian of the
  density integrated along a line of sight across the axis (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 261; photograph credit: Aerodynamics Range Facility, U.S. Army Ballistic Research Laboratory (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `fig-261-p161-a.svg`.
- **Conditions**: free stream Mach 1.7, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step 20497, $t$ = 12.94 (code units: calibre 1, sound speed 1): the free
  stream has travelled 22.0 calibres since the impulsive start.
- **Window**: $x$ = -0.10 to 9.00 calibres from the tip, $r$ = -4.54 to +4.38 (the
  photograph's: $x$ = -0.10 to 9.00, the body's base at 6.85).
- **The base**: the body ends at its flat base, the wake behind it computed with the positivity limiter
  (`[numerics] positivity_limiter = cell`), which keeps the expansion around the base edge admissible
  (#170 part 2). The wake's unsteady structures are three-dimensional: the line of sight integrates
  them as they are, the animation's frames (one meridian plane revolved) only approximately.
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
