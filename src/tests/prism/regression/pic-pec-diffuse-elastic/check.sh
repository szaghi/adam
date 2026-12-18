#!/usr/bin/env bash
# pic-pec-diffuse-elastic: PIC regression legs (CPU np 1 for all 40 steps, FNL np 1 and np 2), see ../pic_check.sh.
# The plasma of pic-pec-absorb with the PEC faces reflecting the particles (wall_model = diffuse_elastic, particle_outflow phase R):
# no particle leaves; the charge is checked cell by cell as at the absorbing faces (PIC_CHECK_ABSORBING=1: the deposited
# charge holds the filtered PEC image near the faces).
# Usage: ./check.sh <cpu|fnl> [--capture]   (FNL_NP=1 on WSL; np 2 on the cluster)
export PIC_CHECK_ABSORBING=1
exec "$(cd "$(dirname "$0")" && pwd)/../pic_check.sh" "$(cd "$(dirname "$0")" && pwd)" pic_pec_diffuse_elastic 40 "$@"
