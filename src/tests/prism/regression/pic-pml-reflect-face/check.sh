#!/usr/bin/env bash
# pic-pml-reflect-face: PIC regression legs (CPU np 1 for all 40 steps, FNL np 1 and np 2), see ../pic_check.sh.
# Outflow phase R6, the face selector: x_min plane specular, x_max absorbing through the PML (no plane; the plasma box reaches into the
# x_max layer, so electrons cross it to the sink), y/z PEC diffuse_elastic. The charge is checked cell by cell (PIC_CHECK_ABSORBING=1).
# Usage: ./check.sh <cpu|fnl> [--capture]   (FNL_NP=1 on WSL; np 2 on the cluster)
export PIC_CHECK_ABSORBING=1
export PIC_CHECK_PML_FACES=x   # Gauss off the 3 outer cells of the x layers (pic-pml-t0)
exec "$(cd "$(dirname "$0")" && pwd)/../pic_check.sh" "$(cd "$(dirname "$0")" && pwd)" pic_pml_reflect_face 40 "$@"
