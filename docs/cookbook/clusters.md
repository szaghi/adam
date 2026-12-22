# MPI and clusters

Recipes for running on more than one rank, on a workstation and under a batch scheduler. The GPU-specific settings are
in [GPU](/cookbook/gpu).

## C1. Run on several ranks

**Problem.** Run a case with MPI.

**Command** (the FLUME Sod tube, `src/tests/flume/regression/sod-x`):

```bash
cd src/tests/flume/regression/sod-x
mpirun -np 4 ../../../../../exe/adam_flume_cpu input.ini
```

The executable takes the input file as its only argument (default `input.ini`); a file with a `[forest]` section is a
multi-realm manifest ([forest R0](/cookbook/forest#r0-the-driver-pattern)). Each rank writes its own
`-procNNNNNN.h5` field files and `-procNNNNNN.fbd` restart files.

**What you get.** The blocks are spread over the ranks by Morton order, in whole sibling families. A grid with fewer
families than ranks leaves ranks with **no block**: that is supported (they take part in every collective and do no
work), not an error, on both backends ([ranks without blocks](/applications/flume/verification/infrastructure/ranks-without-blocks)).
A restart needs the rank count it was saved with; more or fewer ranks stop the run, unless the FLUME files are
repartitioned first (`repartition.py`, [IO4](/cookbook/io#io4-restart-a-run)).

**Reference.** [`[amr] iu_ref_levels`](/reference/library-input#amr) (the family distribution).

## C2. A batch job

**Problem.** Run under Slurm on a cluster node.

**Job** (the shape of `src/tests/flume/speedup/jobs/medooza-cpu.slurm` and `medooza-fnl.slurm`, with the site names
removed):

```bash
#!/bin/bash
#SBATCH --job-name=flume-cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --mem=96G
#SBATCH --time=02:00:00
set -euo pipefail
# load the toolchain the executable was built with (the varset's compiler and MPI)
srun --mpi=pmix --cpu-bind=cores -n "$SLURM_NTASKS" ./adam_flume_cpu input.ini
```

For FNL, one rank per GPU:

```bash
#SBATCH --gres=gpu:4
#SBATCH --ntasks-per-node=4
srun --mpi=pmix -n "$SLURM_NTASKS" ./adam_flume_fnl input.ini
```

Under **PBS Pro** (ESA SpaceHPC, `src/tests/flume/speedup/jobs/spacehpc-fnl.pbs`), one rank per GPU on whole nodes:

```bash
#PBS -l select=2:ngpus=4:ncpus=96:mpiprocs=4:mem=400gb
#PBS -l place=excl
module purge; module load nvhpc-hpcx-cuda12/26.3
mpirun -machinefile "$PBS_NODEFILE" --map-by ppr:4:node -np 8 ./adam_flume_fnl input.ini
```

Open MPI forwards to the ranks only the environment variables named with `-x`; PBS passes no arguments to a job
script (the speedup jobs read a plan file named in `-v`).

**Rules.**
- **Check the GPUs before timing.** A GPU with a hardware power brake or thermal slowdown runs several times slower
  without an error (an H100 at 495 of 1980 MHz was 4.3 times slower): read `nvidia-smi
  --query-gpu=clocks_event_reasons.active,enforced.power.limit` on every node first, as `spacehpc-fnl.pbs` does.
- **Same toolchain at run time as at build time.** Load the compiler and MPI of the varset the executable was built
  with; HDF5 and the MPI Fortran modules are compiler-specific.
- **Give `--mem`.** On the CPU backend a rank's block budget is the node's memory, capped by the job's cgroup limit
  (what `--mem` sets), divided by the ranks on the node (`host_memory_avail()` in `adam_mpih_global`, from HERALD's
  `mpih%memory`); on FNL it is the device memory.
- **GPU binding.** HERALD binds device `mod(node rank, visible devices)` on each node, and FUNDAL's `dev_init` binds
  the same one (`bind_device`, the run stops if they disagree). With one rank per GPU and `srun --gpu-bind` (or one
  visible device per task) every rank gets its own GPU; ranks that see the same device share it, and the block budget
  is divided among them (`mpih%device%sharers`), so they never oversubscribe it.
- **Open MPI 5 with hcoll on some clusters** segfaults in `MPI_Finalize` (exit 139) after a correct run. Disable it
  with `export OMPI_MCA_coll_hcoll_enable=0`; the regression harnesses fail a case whose run exits non-zero, so a crash
  at finalize does not pass unseen.

**Reference.** [GPU5](/cookbook/gpu#gpu5-run-on-a-development-box-with-wsl2-not-on-a-cluster) for the settings that
belong to a WSL2 workstation only.

## C3. Workstation (WSL2) and cluster settings are not interchangeable

**Problem.** Know which environment settings belong where.

The WSL2 workstation settings, and what to use instead on a cluster, are in
[GPU5](/cookbook/gpu#gpu5-run-on-a-development-box-with-wsl2-not-on-a-cluster); never copy them into a job script.

**AMD GPUs (OpenMP offload).** The FNL ghost exchange posts MPI directly on device buffers, so the MPI must be
ROCm-aware. Without it a run is correct and very slow, with no warning. Measured on 8 MI300X, FLUME `profile-couette3d`
large, Open MPI 5.0.10: 209 s with the default transport, 9.3 s with

```bash
export OMPI_MCA_pml=ucx OMPI_MCA_osc=ucx
export UCX_TLS=self,sm,rocm          # or self,sm,rocm_copy,rocm_ipc: the same time
export HSA_ENABLE_IPC_MODE_LEGACY=1
export UCX_MAX_RNDV_RAILS=1
```

These settings come from one cluster (Thera, Open MPI built with UCX and ROCm): check them against your site's. If a
multi-rank run is much slower than the kernels explain, check the transport first.

**Reference.** [GPU5](/cookbook/gpu#gpu5-run-on-a-development-box-with-wsl2-not-on-a-cluster).

## C4. MPI-IO on NFS: the slice locks and the shared checkpoint file

**Problem.** A run writes files that several ranks share (the slices, and the checkpoints with `[IO] shared_file`) on an
NFS file system, where Open MPI's OMPIO locks the file around each write.

**What happens.** On medooza's NFSv4 a slice write hung until the locks were switched off with
`OMPI_MCA_fs_ufs_lock_algorithm=1` ([album fig. 257](/applications/flume/album/fig-257)); the slices are safe without
them, since every rank writes its own records. A checkpoint file shared by all the ranks
([IO6](/cookbook/io#one-file-or-many)) is not: NFS clients write back whole pages of their cache, so a page holding the
bytes of ranks on two nodes goes back with a stale copy of the other node's, and the file is damaged. MOTIOn measured it
on the same NFS (4 nodes of 64 ranks, its [performance guide](https://szaghi.github.io/MOTIOn/guide/performance#one-file-on-nfs)):
without the lock and not aligned, damaged 7 runs of 7; without the lock and aligned to the page, right 28 of 28, but 14
to 200 times slower than a file per rank; with the lock (the default), not finished in an hour. On Lustre (ESA SpaceHPC)
a shared file written from several nodes was right without the lock.

**Do.** On NFS, keep the default layout (a file per rank) for runs on several nodes. Where one file is required, switch
the lock off and align the datasets to the page:

```ini
[IO]
shared_file           = .true.
shared_file_align     = 4096   ; the NFS page (on Lustre leave it out: no lock is needed, and 1 MiB pads every field)
shared_file_threshold = 1
```

A run that asks for a shared file on several nodes with `OMPI_MCA_fs_ufs_lock_algorithm=1` and no
`shared_file_align` stops at initialization. `shared_file_threshold` is the smallest dataset aligned (bytes; MOTIOn's
default 1) and `shared_file_gather` the bytes up to which a rank's consecutive writes are held and written as one; the
three are off by default. What each layout costs on medooza's NFS and on SpaceHPC's Lustre:
[FLUME's performance page](/applications/flume/performance#a-checkpoint-one-file-or-one-per-rank).

**Reference.** [IO6](/cookbook/io#one-file-or-many); `refuse_unsafe_shared_file` in `src/lib/common/adam_io_object.F90`.
