# Plate: Album fig. 261, ogive–cylinder at Mach 1.7

![Album fig. 261: numerical shadowgraph](fig-261-plate.png)

- **What it is**: the numerical shadowgraph of FLUME's level-5 Euler solution on a FOSSIL STL body, the Laplacian of the
  density integrated along a line of sight across the axis (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 261; photograph credit: Aerodynamics Range Facility, U.S. Army Ballistic Research Laboratory (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `fig-261-p161-a.svg`.
- **Conditions**: free stream Mach 1.7, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step 15983, $t$ = 11.76 (code units: calibre 1, sound speed 1), the end of two
  flow-throughs.
- **Window**: $x$ = -0.10 to 6.85 calibres from the tip, $r$ = -4.54 to +4.38 (the
  photograph's: $x$ = -0.10 to 9.00, the body's base at 6.85).
- **Not computed**: the window is cut at the end of the domain, the base plane: the base
  and the wake behind it are
  missing. A flat base's convex 90 degree corner breaks the immersed boundary on fine grids (#170, open defect).
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
