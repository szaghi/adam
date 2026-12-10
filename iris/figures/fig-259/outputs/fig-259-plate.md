# Plate: Album fig. 259, cone–cylinder at Mach 1.84

![Album fig. 259: numerical shadowgraph](fig-259-plate.png)

- **What it is**: the numerical shadowgraph of FLUME's level-5 Euler solution on a FOSSIL STL body, the Laplacian of the
  density integrated along a line of sight across the axis (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. 259; photograph credit: A. C. Charters (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `fig-259-p160-a.svg`.
- **Conditions**: free stream Mach 1.84, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step 14859, $t$ = 10.87 (code units: calibre 1, sound speed 1), the end of two
  flow-throughs.
- **Window**: $x$ = -0.10 to 5.65 calibres from the tip, $r$ = -1.43 to +2.12 (the
  photograph's: $x$ = -0.10 to 5.65, the body's base at 4.60).
- **Not computed**: the base
  is not modelled (the cylinder runs through the outflow at x = 9), so the flow around and behind it is
  missing. A flat base's convex 90 degree corner breaks the immersed boundary on fine grids (#170, open defect).
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
