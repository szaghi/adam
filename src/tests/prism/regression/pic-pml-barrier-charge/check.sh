#!/usr/bin/env bash
# pic-pml-barrier-charge: PIC regression legs (CPU np 1 for all 40 steps, FNL np 1 and np 2), see ../pic_check.sh.
# The escape criterion of an isolated plasma (wall_selector = barrier, wall_barrier_model = net_charge) with the removal at the planes of the x PML faces, y/z at the PEC. The charge is checked cell by cell (PIC_CHECK_ABSORBING=1).
# Usage: ./check.sh <cpu|fnl> [--capture]   (FNL_NP=1 on WSL; np 2 on the cluster)
export PIC_CHECK_ABSORBING=1
export PIC_CHECK_PML_FACES=x   # Gauss off the 3 outer cells of the x layers (pic-pml-t0)
exec "$(cd "$(dirname "$0")" && pwd)/../pic_check.sh" "$(cd "$(dirname "$0")" && pwd)" pic_pml_barrier_charge 40 "$@"
