#!/bin/bash -l
# The AMR ghost-fill benchmark (src/tests/perf/ghost-fill/amr, #157) on one MI300X: the matrix of run.sh with the OpenMP-offload
# build (mode test-amr-ghost-bench-fnl-omp-amd, varset thera_amd gfx942). Result file in results/ as the H100 and A30 runs
# (mi300x-<job>.txt); the runs happen under /mnt/thera/data/incoming/giarossi. Submit from the repository root.
#SBATCH --job-name=amr-ghost
#SBATCH --partition=MI300x
#SBATCH --nodes=1
#SBATCH --gres=gpu:1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --time=03:00:00
#SBATCH --output=/mnt/thera/data/incoming/giarossi/amr-ghost-bench-%j.log
set -uo pipefail
source /home/mbycklin/bin/spack-setup-env.sh
module load rocm-afar-drop/23.2.1-gfx942 rocm-openmpi rocm-openblas rocm-hdf5-ompi-5.0.10/1.14.6
export PATH="$HOME/miniforge3/bin:$PATH"
export OMPI_MCA_pml=ucx OMPI_MCA_osc=ucx UCX_TLS=self,sm,rocm HSA_ENABLE_IPC_MODE_LEGACY=1 UCX_MAX_RNDV_RAILS=1
export OMPX_FORCE_SYNC_REGIONS=1 OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
say() { echo; echo "===== $(date -Is)  $*"; echo; }
OUT=$PWD/src/tests/perf/ghost-fill/amr/results/mi300x-$SLURM_JOB_ID.txt
EXE=$PWD/exe/test_amr_ghost_bench_fnl
WORK=/mnt/thera/data/incoming/giarossi/amr-ghost-bench-$SLURM_JOB_ID; mkdir -p $WORK
say "build (fobis, mode test-amr-ghost-bench-fnl-omp-amd) at $(git log --oneline -1)"
fobis build --mode test-amr-ghost-bench-fnl-omp-amd --varset "thera_amd gfx942" -j 32 > $WORK/build.log 2>&1 \
   || { tail -40 $WORK/build.log; echo "BUILD FAILED"; exit 3; }
tail -2 $WORK/build.log; ls -la $EXE
say "device kernels: resources and call targets (no malloc expected)"
python3 -I ~/gr_kres_bench.py $EXE | grep -E "kernel |update_ghost_local|run_"
python3 -I ~/gr_logs/isa_calls2.py $EXE 2>/dev/null | sed -n "/call targets/,\$p" | head -12
cd $WORK
run() { echo "## $*"; mpirun -np 1 "$EXE" "$@" 2>&1 | grep -E "^#|^V0|^C[a-z]|^K[0-9a-z]|^P[0-9]|^D[0-9]|differ|rror|STOP|fault|Abort"; echo; }
say "the matrix of run.sh"
{
   echo "# host $(hostname) $(date -Is); $(amdflang --version | head -1); mode test-amr-ghost-bench-fnl-omp-amd, varset thera_amd gfx942; $(git -C $SLURM_SUBMIT_DIR log --oneline -1)"
   for fill in tricubic quintic weno6 quintic-mp; do
      for restr in mean lagrange6 weno6; do run 24 2 0.75 $fill $restr 30 16.0; done
   done
   for box in 0.25 0.5; do
      for pair in "tricubic mean" "weno6 weno6"; do run 24 2 $box $pair 30 16.0; done
   done
   for b in 16 32; do
      for pair in "tricubic mean" "quintic lagrange6"; do run $b 2 0.5 $pair 30 16.0; done
   done
   for pair in "tricubic mean" "weno6 weno6"; do run 24 3 0.5 $pair 20 16.0 40; done
} > $OUT 2>&1
echo "written $OUT: $(grep -c "^## " $OUT) cases"; grep -c "bitwise.*F" $OUT
say "the production-like grid, default pair"; awk "/^## 24 2 0.75 tricubic mean/{p=1} /^## 24 2 0.75 tricubic lagrange6/{p=0} p" $OUT
say "done"
