# Plate: Album fig. 260, concave-nosed body at Mach 2.1

![Album fig. 260: numerical shadowgraph](fig-260-plate.png)

- **What it is**: the numerical shadowgraph of FLUME's level-5 Euler solution on a FOSSIL STL body, the Laplacian of the
  density integrated along a line of sight across the axis (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 260; photograph credit: Transonic Range, U.S. Army Ballistic Research Laboratory (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `fig-260-p160-b.svg`.
- **Conditions**: free stream Mach 2.1, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step 15658, $t$ = 9.05 (code units: calibre 1, sound speed 1): the free
  stream has travelled 19.0 calibres since the impulsive start.
- **Window**: $x$ = -0.09 to 7.28 calibres from the tip, $r$ = -4.22 to +4.50 (the
  photograph's: $x$ = -0.09 to 7.28, the body's base at 4.36).
- **The base**: the body ends at its flat base, the wake behind it computed with the positivity limiter
  (`[numerics] positivity_limiter = cell`), which keeps the expansion around the base edge admissible
  (#170 part 2). The wake's unsteady structures are three-dimensional: the line of sight integrates
  them as they are, the animation's frames (one meridian plane revolved) only approximately.
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
