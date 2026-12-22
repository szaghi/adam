# Input and output

Recipes for the files a run writes: the field checkpoints, the restart files, the histories and the slices, and how to
read each of them. The keys are in the [library input reference](/reference/library-input#io); the application pages
list their own histories ([FLUME](/applications/flume/input#output-files),
[PRISM](/applications/prism/overview#outputs)).

## IO1. What a run writes

**Problem.** Know which files a run produces and which key controls each.

**Input** (`src/tests/flume/regression/sod-x/input.ini`):

```ini
[IO]
output_basename        = sod-x
it_save                = 100000
restart                = .false.
restart_basename       = sod-x-restart
restart_save           = 0
residuals_save         = 1
save_residual_fields   = .false.
save_auxiliary_fields  = .false.
```

**What you get.**

| Files | Content | Written |
|---|---|---|
| `<output_basename>-<it:9>.xdmf` + `<output_basename>-<it:9>-procNNNNNN.h5` | The fields of every block, **ghost cells included**, one HDF5 file per rank (or one for all, IO6) and one XDMF index per save | step 0, every `it_save` steps and the last step (`it_save > 0`; a restarted FLUME run skips its first) |
| `<restart_basename>.time`, `.tnd`, `-procNNNNNN.fbd` | Restart: the time, the tree nodes, the blocks of each rank | every `restart_save` steps (FLUME: also the last step) |
| `<restart_basename>.xdmf` + `<restart_basename>-procNNNNNN.h5` | A snapshot of the restart state, interior cells only, viewable as a field file (origin at the first interior cell, [#109](https://github.com/szaghi/adam/issues/109)) | with every restart |
| FLUME: units and sinks restart files; PRISM: PIC restart files | The app's extra restart state | with every restart |
| `<output_basename>-residuals.dat` | L2 norm of every residual, one row per step | every `residuals_save` steps |
| application histories | FLUME: `-conservation_history.dat`, `-divb_history.dat` (MHD); PRISM: `-energy_history.dat`, `-divergence_history.dat`, PIC and probe histories | see the application pages |
| `<output_basename>-slice_NN-<it:9>.mat` | Slices (recipe IO5) | `[slice_N] n_save` |

**Reference.** [`[IO]`](/reference/library-input#io); the
[FLUME output table](/applications/flume/input#output-files); the
[PRISM outputs](/applications/prism/overview#outputs).

## IO2. Open the fields in ParaView

**Problem.** Look at a checkpoint.

**Do.** Open `<output_basename>-<it:9>.xdmf` in ParaView. It indexes the
`-procNNNNNN.h5` files of every rank; each block is a uniform Cartesian grid, and the ghost cells are part of it, so
neighbouring blocks overlap by `2 ngc` cells. To hide the overlap, apply *Extract Subset* or colour by cell data and
ignore the block edges.

::: warning Windows ParaView reading files on the WSL file system
A Windows ParaView opening an XDMF under `\\wsl$\<distro>\...` (or `\\wsl.localhost\...`, or a drive mapped to them)
loads the file **with no warning and empty data**: HDF5 1.10+ locks every file it opens, and the lock fails on the
WSL file server. Set the Windows **user** environment variable `HDF5_USE_FILE_LOCKING=FALSE` and restart ParaView. It is
safe for read-only viewing and needs no copy to NTFS. The same applies to any Windows HDF5 reader (VisIt, h5py on
Windows).
:::

**Reference.** IO1 for the file names.

## IO3. Read a checkpoint in Python

**Problem.** Post-process the fields with NumPy.

**Layout.** In every `-procNNNNNN.h5` each block `b` of the rank has four datasets, named
`block_<b:9>-proc<rank:6>-<name>`:

| Dataset | Shape | Content |
|---|---|---|
| `...-origin` | `(3,)` | the block's minimum corner **in (z, y, x) order**, at the corner of the ghost cells: `emin - ngc dx` |
| `...-dxdydz` | `(3,)` | the cell spacing, (z, y, x) order |
| `...-time_iteration` | `(1,)` | the step |
| `...-<variable>` | `(nk + 2 ngc, nj + 2 ngc, ni + 2 ngc)` | one array per variable, (z, y, x) order |

The group `/xh5f` is the **header**: what the blocks and the fields are, so that a reader needs neither the INI file nor the
XDMF one. Its layout, with a reader that uses it, is MOTIOn's [XH5F v1](https://szaghi.github.io/MOTIOn/guide/xh5f-v1). What
ADAM writes there:

| Object | Content |
|---|---|
| `time`, `time_iteration`, `rank`, `ranks` | the time and the step of the save, the rank of the file and the number of ranks |
| `null_axes` | 1 for each null direction, (x, y, z) order |
| `blocks/ghosts` | ghost layers stored on each side: `ngc`, 0 in the restart snapshot |
| `blocks/level` | refinement level of the block in the tree, 0 for the root |
| `blocks/cells`, `origin`, `spacing` | cells stored, corner and spacing, (x, y, z) order |
| `time_unit`, `length_unit` | FLUME: `code`, or `input` (the units of the INI file) with `[reference] output_units = dimensional`; PRISM, RIPPLE: blank |
| `constants` | FLUME, in the units of the file: `gamma` and `R` (ideal gas, `T = p / (rho R)`), or `sound_speed` (isothermal, barotropic) |

A script that lists the datasets of a file finds `xh5f` among them: take the names that end in `-origin`, as below.

**Code** (the reader of `src/tests/ripple/oracle.py`, which holds for FLUME and PRISM field files):

```python
import h5py

with h5py.File("sod-x-000000000-proc000000.h5", "r") as h5:     # step 0; sod-x also saves its last step
    for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
        origin = h5[f"{blk}-origin"][()][::-1]        # (x, y, z), ghost corner
        dxyz = h5[f"{blk}-dxdydz"][()][::-1]          # (x, y, z)
        r = h5[f"{blk}-r"][()].transpose(2, 1, 0)      # density r[i, j, k], ghosts included
```

The interior of a block is `r[ngc:-ngc, ngc:-ngc, ngc:-ngc]`. The variable names are the application's: FLUME writes
`r`, `ru`, `rv`, `rw`, `rE` (plus the MHD and scalar slots, and the [derived output
fields](/applications/flume/input#derived-output-fields) with `save_auxiliary_fields`); PRISM writes `Dx`, `Dy`, `Dz`,
`Bx`, `By`, `Bz`, then `phi`, `psi`, `Jx`, `Jy`, `Jz` and `rho` as its model has them.

**Reference.** `open_file_xh5f`, `open_block_xh5f` in `src/lib/common/adam_realm_object.F90`; `set_gas_metadata` in FLUME's `save_xh5f`.

## IO4. Restart a run

**Problem.** Stop a run and continue it later.

**Input.** Write restarts during the first run, then resume with `restart = .true.` and the same basename:

```ini
[IO]
restart          = .true.
restart_basename = sod-x-restart
restart_save     = 100
```

**Rules** (`load_restart_files`, `src/lib/common/adam_adam_object.F90`; `load_blocks`,
`src/lib/common/adam_field_object.F90`):
- **Same rank count** (or repartition the files first, below). Each rank reads its own
  `<restart_basename>-procNNNNNN.fbd`. A missing file stops the run (`file ... does not exist`, error code -104), so a
  restart on **more** ranks stops. A restart on **fewer** ranks stops too: the tree file names the rank of every
  block, and a block of a rank this run does not have stops the run ("saved on more ranks than ... of this run",
  `tree%load_nodes`, [#109](https://github.com/szaghi/adam/issues/109)). A missing `.tnd` stops the run.
- **Same block shape.** `nv`, `ni`, `nj`, `nk` and `ngc` must equal the saved ones; a mismatch stops the run (-103).
- **Same backend budget.** A rank that saved more blocks than the restarted run can allocate stops (-102).
- The time and the step come from `<restart_basename>.time`, the tree from `.tnd`. The residuals history is appended,
  so a run split by restarts has the history of the uninterrupted one.
- In a forest each realm restarts from its own files: give every realm its own `restart_basename`
  ([forest R9](/cookbook/forest#r9-restart)).

**What you get.** The run continues from the saved step; FLUME's multi-realm restart is bitwise identical to the
straight run (MV-14, [forest R9](/cookbook/forest#r9-restart)).

**Another rank count (FLUME).** `src/tests/flume/speedup/repartition.py` (stdlib Python, issue
[#133](https://github.com/szaghi/adam/issues/133)) rewrites a restart saved on N ranks for M ranks, offline:

```bash
# one basename per realm; --out must not be the dump's own directory
python3 -I src/tests/flume/speedup/repartition.py run/sod-x-restart --to 4 --out run4/
python3 -I src/tests/flume/speedup/repartition.py run/sod-x-restart --info   # the dump's layout, nothing written
```

It copies `.time`, `.reference` and, when present, `.sinks` and `.dff`; it splits the per-rank `.fbd` and the
wall-model filter `.wmf` files block by block (the bytes are copied, never converted), and rewrites `.tnd`, whose
records name the owner rank and the position of every block in that rank's `.fbd`. The blocks are spread as ADAM
spreads them (`tree%mpi_redistribute`), on the codes in Morton order:

| `--rule` | Split | Layout of | Use for |
|---|---|---|---|
| `units` (default) | complete sibling sets kept whole, contiguous min-max split (#123) | every runtime regrid | any run; required with runtime AMR (`[amr] frequency > 0`): derefinement reads a sibling set on one rank |
| `siblings` | even contiguous chunks, sibling sets split | the cold start of a static grid (`frequency = 0`, `balance_static`) | static grids only |

A restart never rebalances, so the restarted run keeps this layout until its first regrid. Repartitioning a dump to
its own rank count with the rule that wrote it reproduces its files byte for byte. The restarted run on M ranks
equals the continuation on N ranks bitwise: DV-1's `repart-*` legs (`src/tests/flume/verification/ranks/check.sh
--legs repart-uniform,repart-refined,repart-forest`) check it on a uniform tree, a runtime-refined tree and a
two-realm forest. The tree ratio is inferred from the block codes and levels (`--ratio` when they cannot tell); a
dump with particles is refused.

**Reference.** [`[IO] restart`, `restart_basename`, `restart_save`](/reference/library-input#io).

## IO5. Sample the solution on a line or a plane: slices

**Problem.** Record the state on a lattice of points at a cadence, without writing full checkpoints.

**Input** (`src/tests/prism/regression/slices/slices.ini`):

```ini
[slices]
slices_number = 4

[slice_1]
itype  = trilinear
n_save = 5
ni     = 97
nj     = 1
nk     = 1
emin_x = -0.06
emin_y = 0.0013
emin_z = 0.0013
emax_x = 0.06
emax_y = 0.0013
emax_z = 0.0013
```

**What you get.** `<output_basename>-slice_01-<it:9>.mat` every `n_save` steps and at the last step: one file for
all ranks, written with MPI-IO: each rank packs the points it owns and writes them in one collective call through a file
view ([#124](https://github.com/szaghi/adam/issues/124); one write per point was ~30 times slower on an NFS working
directory). The format (`save_slice`, `src/lib/common/adam_adam_object.F90`):
- a header of four 32-bit integers, `ni, nj, nk, nc`, with `nc` the columns per point;
- then, for every point with `i` fastest, `nc = 3 + nv` 64-bit reals: `x, y, z` and the state variables (`save_slice` can
  also write the level set `phi`, but no caller passes it).

Reading it in Python (`src/tests/prism/regression/slices/slices_convergence.py`):

```python
import numpy as np

raw = open("slices-slice_01-000000005.mat", "rb").read()
ni, nj, nk, nc = np.frombuffer(raw[:16], dtype=np.int32)
data = np.frombuffer(raw[16:], dtype=np.float64).reshape(nk, nj, ni, nc)
x, dz = data[0, 0, :, 0], data[0, 0, :, 5]          # x and Dz (columns x, y, z, Dx, Dy, Dz, ...) along the line
```

To Tecplot ASCII: ASCOT, `src/app/ascot/ascot.F90` (`ascot -i <file>.mat -o <file>.dat`, `-v` for the variable names), which
`scripts/slices_converter.py mat2dat` calls for a whole series, followed by `dat2png` and `png2mp4` for a movie.
ASCOT's modes are `ascot-nvf-cuda` and `ascot-omp-amd` ([build modes](/reference/build-modes)); the program itself uses
only PENF.

**Reference.** [`[slices]`, `[slice_N]`](/reference/library-input#slices-and-slice-n); the slice oracle
`src/tests/prism/regression/slices/check.sh`.

## IO6. One file or many {#one-file-or-many}

**Problem.** Write each checkpoint as one HDF5 file for all the ranks, not one per rank: fewer files to move, archive or
open ([#185](https://github.com/szaghi/adam/issues/185)).

**Input.**

```ini
[IO]
shared_file = .true.
```

**What you get.** Every field save writes `<output_basename>-<it:9>.h5` in place of the `-procNNNNNN.h5` files, and the
restart snapshot `<restart_basename>.h5`; the XDMF index is the same file, naming the one HDF5 file. The datasets are those
of the per-rank files, with the same names and the same values bit for bit (`block_<b:9>-proc<rank:6>-<name>`: the rank
that owned a block stays in its name, the only record of it), so the readers of IO3 read both. The header `/xh5f` lists
the blocks of every rank, with `rank = -1` and `ranks` the number of ranks. In a multi-realm run each realm writes one
file per save, as it writes one XDMF index.

**What does not change.** The restart files (`.time`, `.tnd`, `-procNNNNNN.fbd`, and FLUME's and PRISM's own) stay per
rank, and a restart still needs the number of ranks that wrote them; the slices are one MPI-IO file each in both
layouts; the PIC particle snapshots stay per rank.

**When.** Measured on FLUME checkpoints of about 0.6 GB, 64 ranks per node
([performance](/applications/flume/performance#a-checkpoint-one-file-or-one-per-rank)): a file per rank is the fastest
on every file system, 0.09–0.18 s a save on Lustre and 0.56–0.76 s on NFS, on 1 and on 4 nodes. One file costs 10 to 35
times that on Lustre (1.1–1.6 s on one node, 2.9–4.1 s on four), with no setting needed; on NFS it takes about three
minutes a save with the default lock on one node and does not finish on four, and with the lock off and aligned
2.4–4.9 s on one node with waits of minutes, none finished on four. Keep the default for checkpoints; take one file on
Lustre when a single file is worth that cost, and on NFS only on one node.

**Caveats.**

- **The build.** The file is written by HDFor's MPI part, which the NVIDIA and GNU modes compile (the macro
  `MOTION_SHARED_FILE`, [install](/start/install#install-external-dependencies)); an AMD (amdflang) build stops a run
  with `shared_file = .true.` at initialization.
- **All the ranks write one file.** The blocks and fields are declared by every rank before the first is written, so a
  save is collective: a rank without blocks takes part too. An error on one rank (a full disk) is an error of all when
  the file is closed, and the file is not finished.
- **Network file systems.** On NFS a shared file is slower than one per rank, and on several nodes it needs Open MPI's
  file lock or aligned datasets (`shared_file_align = 4096`; the run stops on the unsafe combination,
  [C4](/cookbook/clusters#c4-mpi-io-on-nfs-the-slice-locks-and-the-shared-checkpoint-file)): MOTIOn's measures are in its
  [performance guide](https://szaghi.github.io/MOTIOn/guide/performance#one-file-on-nfs).
- **Scripts.** The regression harness (`run.sh`, `digest.py`, `regression_ab.py`) reads both layouts through
  `src/tests/common/checkpoints.py`; the other scripts under `src/tests` and `scripts` read the per-rank files (the
  committed inputs keep the default).

**Reference.** `open_file_xh5f`, `declare_xh5f` in `src/lib/common/adam_realm_object.F90`; MOTIOn's
[one file or many](https://szaghi.github.io/MOTIOn/guide/usage#one-file-or-many).
