# Library input reference

The sections below are read by the ADAM library itself, so every application built on it (FLUME, PRISM) reads them
the same way. Each application adds its own sections:
[FLUME input reference](/applications/flume/input), [PRISM input reference](/applications/prism/input). Where the two
applications use a library key differently, the **Used** column says so.

## Parsing rules

The input is an INI file read by [FiNeR](https://github.com/szaghi/FiNeR):

- **Section and key names are case-sensitive**: `CFL`, not `cfl`; `[IO]`, not `[io]`. When a key or section is
  duplicated, the first occurrence wins.
- **Comments.** A line whose first non-blank character is `;`, `#` or `!` is a comment. After a value, only `;` starts
  an inline comment.
- **Missing key, or a value that does not convert.** FiNeR returns an error code and leaves the variable untouched,
  both when the key is absent and when its value does not convert to the key's type (a non-numeric value for a number,
  `finer_option_t.F90`). Most readers then stop the run (`failed to load [section].(key)`); the readers that ignore the
  error are marked **no check** below, and the variable keeps its declared default, or stays undefined when it has
  none. Integers are accepted for reals (`1` is a valid real).
- **Optional keys with a default** (Req. *no*, read through the library's `ini_get`, [#80](https://github.com/szaghi/adam/issues/80)
  P1): an absent key takes the default in the table; a key that is present but does not convert stops the run, like a
  required one.
- **An input may extend another** ([#80](https://github.com/szaghi/adam/issues/80) P4): a key before the first section,
  `extends = <file>`, names a base input, read first; the including file's keys are then added onto it, replacing the
  value of every key both define and adding the others (sections included). The base may extend another in turn (up to
  8 files; a file extending itself stops the run, so does a base file that does not exist). The path is relative to the
  **including file's directory**, unlike the manifest's `[realm.N] ini`. `extends` is not a key of the result: the
  unused-keys warning never lists it. Any input of any application may use it; the per-realm inputs of a forest
  typically do (realm 2 = realm 1 with its extent and its output names changed):

  ```ini
  ; realm_2.ini
  extends = realm_1.ini

  [IO]
  output_basename  = rmf_2realm_r2
  restart_basename = HF_fnl-restart_r2

  [grid]
  emin_x = 0.0
  emax_x = 0.06
  ```
- **Every error of a block at once.** The parsers record a missing or malformed key and go on reading the keys of the
  same block (section), then stop with all of them ([#80](https://github.com/szaghi/adam/issues/80) P2): one error keeps
  the message `failed to load [section].(key)`; several give `N input errors:` and one line each. A value outside its
  accepted set still stops at once, with the errors recorded so far.
- **Counts and lists are not stated** ([#80](https://github.com/szaghi/adam/issues/80) F4, F5). A count key of
  enumerated sections (`[amr] markers_number`, `[slices] slices_number`, `[solids] number`, `[initial_conditions]
  regions_number`, the PRISM coil counts) defaults to the number of sections present, `[<prefix>1]` .. `[<prefix>N]`,
  which must be numbered without gaps (a gap stops the run); stating it is still accepted. A list key (`[cooling]
  temperatures`, `[eos] densities`, `[sinks] mass`, ...) takes as many values as are written.
- **Keys set to their default, and the defaults taken** ([#80](https://github.com/szaghi/adam/issues/80) F6, the
  `--dump-defaults` of the plan). With `ADAM_REPORT_DEFAULTS=1` in the environment, rank 0 prints after the
  initialization of each realm one line per key read with a default: `[ini-defaults] equal [section].(key)` when the
  input sets it to its default at every read (the line can be deleted with no effect), `[ini-defaults] taken
  [section].(key) = value` when the input omits it. A multi-realm run appends `(realm N)`. Keys read without a default,
  or by a parser that does not use the library's `ini_get`, are not listed. With `ADAM_INIT_ONLY=1` it lists the
  defaults of an input without running it.
- **Keys nobody reads.** After the initialization of each realm, rank 0 lists the keys of its input file that no parser
  has read (`N input option(s) ... never read` and one `[section].(key)` per line): a misspelled key, a key no longer
  used, or the keys of a feature switched off (the `[slice_N]` sections with `slices_number = 0`, the `[weno]` ROR keys,
  `[field] nv`, which the applications set themselves). No key is read after the initialization, so
  the list is final ([#80](https://github.com/szaghi/adam/issues/80) P5). `[IO] unused_keys` sets what happens:
  `error` (default) prints them as errors and stops the run; `warn` prints them as warnings and the run goes on (an old
  input, while you clean it). The environment variable `ADAM_UNUSED_KEYS` (`warn` or `error`), when set, overrides the
  key; the FLUME and PRISM regression harnesses set it to `error`, so a committed regression input cannot carry a dead
  key whatever the default. To sweep inputs
  without running them, `ADAM_INIT_ONLY=1` stops every run right after the initialization (the list printed). It needs
  FiNeR with `unused_options`.
- **Logical keys.** FiNeR reads the value when its first character is one of `.tTfF` (`.true.`, `T`, `true`,
  `.false.`, ...); any other value (`yes`, `1`) is a conversion error, as above.
- **CRLF files** (Windows line endings) read as LF ones on every compiler: FiNeR drops every CR before splitting the
  file into lines (FiNeR `c55f8d3`). Before that fix, nvfortran kept the CR at the end of every value and every FNL
  build stopped on a CRLF input at its first numeric key; a dependency fetched before 2026-10-26 needs
  `fobis fetch --update`.
- **Removed keys.** FiNeR ignores keys nobody reads, so a removed key is not an error by itself. The lint
  `src/tests/lint/check-removed-input-keys.sh` (run at the top of the PRISM and FLUME regression sweeps) rejects, in
  the committed PRISM, FLUME and AMR test inputs: `[fWLayer] C` (replaced by `width`), `[PIC] elliptic_correction`
  (removed in [#84](https://github.com/szaghi/adam/issues/84) E3d; `.true.` stops the run) and the whole
  `[linear-algebra]` section (removed in #84 E4 with the legacy elliptic smoothers it configured).

## Legend for the tables

- **Req.**: `yes` means a missing key stops the run. `cond.` means it is required only under the stated condition.
  `no` means optional (the default applies). `no check` means the error is ignored; see the notes for what happens.
- **Used**: who depends on the value. `both`, `FLUME`, `PRISM`, or `neither` (the key is read, so it must usually be
  present, but no application uses it).

---

## [IO]

`io_object%load_from_file`. Each application adds keys of its own to this section: FLUME `save_auxiliary_fields`,
PRISM `save_fields`, `save_memory_status`, `save_curl_fields`, `save_divergence_fields` and the seam div(B) monitor
`seam_divB_tol` / `seam_divB_error` ([PRISM input](/applications/prism/input#io); in the input of another application
they are unread keys). `divergence_history_save`, `save_gradient_fields` and `save_laplacian_fields` are no longer read
([#80](https://github.com/szaghi/adam/issues/80) P5): nothing ever used them.

| Key | Type | Req. | Default | Accepted / invalid | Used | Meaning |
|-----|------|------|---------|--------------------|------|---------|
| `output_basename` | string | yes | — | any path prefix | both | Prefix of every output file (fields, histories, slices). |
| `it_save` | int | yes | — | `<= 0` disables field saves | both | Field (XH5F) save cadence in steps. |
| `restart` | logical | no | `.false.` | logical | both | `.true.`: skip the initial conditions and load the `restart_basename` restart files. |
| `restart_basename` | string | yes (even when `restart = .false.`) | — | path prefix | both | Basename of the restart files, read and written. |
| `restart_save` | int | yes | — | `<= 0` disables | both | Restart save cadence in steps. |
| `residuals_save` | int | yes | — | `<= 0` disables | both | Residual L2-norm history cadence (`<output_basename>-residuals.dat`). |
| `save_residual_fields` | logical | no | `.false.` | logical | both | Also write the residuals `dq_*` into the field files. |
| `shared_file` | logical | no | `.false.` | logical; `.true.` stops a build without the macro `MOTION_SHARED_FILE` (the AMD modes) | both | `.true.`: every checkpoint is one HDF5 file written by all the ranks, `<basename>.h5`, in place of one per rank ([one file or many](/cookbook/io#one-file-or-many), [#185](https://github.com/szaghi/adam/issues/185)). Restart is unchanged. |
| `shared_file_align` | int | no | `0` (off) | bytes, `>= 0`; negative is fatal | both | With `shared_file`: every dataset of at least `shared_file_threshold` bytes starts at a multiple of it (the NFS page, 4096; on Lustre it gains no time and pads every dataset smaller than it). Required on several nodes with `OMPI_MCA_fs_ufs_lock_algorithm=1`, else the run stops ([C4](/cookbook/clusters#c4-mpi-io-on-nfs-the-slice-locks-and-the-shared-checkpoint-file)). |
| `shared_file_threshold` | int | no | `0` (MOTIOn's 1) | bytes, `>= 0` | both | The smallest dataset aligned. |
| `shared_file_gather` | int | no | `0` (off) | bytes, `>= 0` | both | With `shared_file`: a rank's consecutive writes are held up to this many bytes and written as one; the file is the same byte for byte. |
| `unused_keys` | string | no | `error` | `warn`, `error`; other values are fatal. The environment variable `ADAM_UNUSED_KEYS` overrides it. | both | What the keys no parser read do ([parsing rules](#parsing-rules)): warnings, or an error that stops the run ([#80](https://github.com/szaghi/adam/issues/80) P5). |

**Output files.** The library writes the fields as one `<output_basename>-<it:9 digits>-procNNNNNN.h5` per rank plus one
`.xdmf` (XH5F, ghost cells included), or with `shared_file = .true.` one `<output_basename>-<it:9 digits>.h5` for all the
ranks, with the same datasets; the restart files as `<restart_basename>.time`, `.tnd` and `-procNNNNNN.fbd` (per rank in
both layouts), and the slices as raw MPI-IO `.mat` files.

---

## [grid]

`grid_object%load_from_ini_file`. Every key is required.

| Key | Type | Req. | Accepted / checks | Used | Meaning |
|-----|------|------|-------------------|------|---------|
| `ni`, `nj`, `nk` | int | yes | no check of `>= 1`. The applications add parity and width rules for AMR (see their pages). | both | Cells per block along i, j, k, ghost cells excluded. |
| `ngc` | int | yes | each application checks it against its stencils: `>= [weno] S`, `>= fdv_order/2`, and more (see their pages) | both | Ghost cells per side. |
| `emin_x`, `emin_y`, `emin_z` | real | yes | no check | both | Domain minimum corner. Divided by `L0` in a PRISM non-dimensional model. |
| `emax_x`, `emax_y`, `emax_z` | real | yes | no check (`emax > emin` is not validated) | both | Domain maximum corner. |
| `null_x`, `null_y`, `null_z` | logical | no (default `.false.`) | logical | both | Null (inactive) direction: excluded from the fluxes and the time step. No boundary condition is applied to the ghost cells beyond a null axis: no result depends on them (a few kernels read them with weight 0; [#146](https://github.com/szaghi/adam/issues/146); on a 2-D block they were 21 times the boundary rows of the other faces, refilled at every stage). The blocks still store them; FLUME's HDF5 output, written with its ghosts, shows them filled with the cell at the face, as the extrapolation condition did. |

---

## [amr]

Read in four places: the grid reads `ratio`, the tree the refinement shape, `adam_object` the seam fills, `amr_object`
the cadence and the markers.

| Key | Type | Req. | Default | Accepted / invalid | Used | Meaning |
|-----|------|------|---------|--------------------|------|---------|
| `ratio` | int | yes | — | `2` (binary), `4` (quadtree), `8` (octree); any other value is fatal. | both | Refinement ratio of the tree. |
| `max_level` | int | yes | — | Refinements beyond it are cancelled silently. | both | Maximum refinement level. |
| `iu_ref_levels` | int | yes | — | `<= 0`: none | both | Uniform refinement levels applied at initialisation, before the initial conditions. During the AMR updates the blocks are spread over the ranks by whole sibling families (`ratio` blocks each), in contiguous Morton runs that minimise the busiest rank's block count ([#123](https://github.com/szaghi/adam/issues/123)), so a grid with fewer families than ranks leaves ranks with no block; a static grid is then balanced by block count (`balance_static`). |
| `i_prune`, `j_prune`, `k_prune`, `l_prune` | int | no | -1 | see the notes below | both | Pruning of a "simple initial forest". No application calls `prune`, but the values enter the neighbour/boundary search: if all four are `>= 0` the tree sizes its search box `2**(l-l_prune)*(ijk_prune+1)`. **Keep `l_prune` negative** (the default). `i/j/k_prune` are read only when `l_prune >= 0` ([#80](https://github.com/szaghi/adam/issues/80)): with a negative `l_prune` they take no effect, and an input that sets them reports them unread. |
| `frequency` | int | no | 0 | `>= 0` | FLUME | Runtime regrid cadence ([#74](https://github.com/szaghi/adam/issues/74)): `0` no runtime regridding, `n > 0` regrid after every `n`-th step. PRISM reads it and refines at initialization only. |
| `balance_static` | logical | no | `.true.` | `.true.`, `.false.` | both | After the initial AMR, balance a grid that is never regridded at runtime (FLUME: `frequency = 0`; PRISM: always) by block count: the Morton-ordered blocks are cut into `floor` or `ceiling` of blocks/ranks per rank, sibling families split where the cut falls in them, no rank empty when there are at least as many blocks as ranks ([#123](https://github.com/szaghi/adam/issues/123)). The S4c grid of [#121](https://github.com/szaghi/adam/issues/121), 120 blocks on 8 ranks, goes from 20/13/19/17/13/19/19/0 (the greedy walk before the min-max split of the sibling sets; busiest 18 with it) to 15 each. `.false.` keeps the family-preserving layout of the AMR updates. Runtime AMR always keeps the families whole: derefinement averages a parent's children on one rank (`tree%derefine` stops if it finds a family split). |
| `iters` | int | no | 1 | any | both | Maximum marker sweeps per AMR update (it stops early when the grid is stable); a sweep refines or coarsens one level. |
| `markers_number` | int | no | the number of `[amr_marker_N]` sections | `>= 0` | both | Number of `[amr_marker_N]` sections: omit it, the sections are counted ([#80](https://github.com/szaghi/adam/issues/80) F5). |
| `memory_fraction` | real | no | 0.85 | in (0, 1]; other values are fatal. The environment variable `ADAM_MEMORY_FRACTION`, when set, overrides it ([#80](https://github.com/szaghi/adam/issues/80) P5). | both | Fraction of the memory a rank may use (host RAM per rank, or the device) that sizes its block pool, allocated whole at initialization. In a forest each realm gets a share of that memory in proportion to the cells one of its blocks stores, ghosts included (see [the manifest](#forest-manifest-multi-realm)). FLUME counts its three face fluxes at their own size, without ghosts ([#146](https://github.com/szaghi/adam/issues/146)). The regression harnesses set `ADAM_MEMORY_FRACTION=0.05`: a tiny case does not pay for a pool that fills the node. |
| `regrid_prolongation` | string | no | `linear` (FLUME: `conservative`) | `linear`, `conservative`, `conservative-state`; any other value is fatal | FLUME | How a refined block's children are filled from the parent at a runtime regrid; FLUME's [input reference](/applications/flume/input#setting-up-runtime-amr) describes the three. |
| `seam_ghost_fill` | string | no | `tricubic` | `injection`, `restriction-compatible`, `tricubic`, `quintic`, `weno6`, `quintic-mp`; any other value is fatal. The 6-point fills (`quintic`, `weno6`, `quintic-mp`) need at least 6 cells per refined axis in every block (fatal otherwise); on a `coupling = refined` forest seam both realms must declare the same value. | both | Coarse-to-fine ghost fill at 2:1 AMR seams ([#68](https://github.com/szaghi/adam/issues/68) D1, D2). `tricubic`: the tensor 4-point Lagrange interpolation, exact for per-direction degree 3. `quintic`: the 6-point one, exact for degree 5. `weno6`: a WENO-Z combination of the cubics of the 4-point sub-stencils, dropping those that hold a jump. `quintic-mp`: the quintic clamped to a monotonicity-preserving bound. With every regime, an app that sets `maps%seam_density_var` (FLUME) has the density and the velocity of a fine ghost clamped to a monotonicity-preserving bound of the coarse cells around it, and a ghost whose clamped density is below 0.1 times its coarse cell's take that cell's state ([#101](https://github.com/szaghi/adam/issues/101)). |
| `seam_restriction` | string | no | `mean` | `mean`, `lagrange6`, `weno6`; any other value is fatal. `lagrange6` and `weno6` need at least 6 cells per refined axis in every block (fatal otherwise); on a `coupling = refined` forest seam both realms must declare the same value. | both | Fine-to-coarse ghost fill at 2:1 AMR seams ([#68](https://github.com/szaghi/adam/issues/68) C1–C3). `mean`: the mean of the fine cells, second order. `lagrange6`: the tensor 6-point Lagrange interpolation to the coarse centre, exact for degree 5. `weno6`: a WENO-Z combination of the 4-point cubics, falling back to the mean across a jump. |

`ratio`, `max_level` and `iu_ref_levels` are required and the four prune indexes default to -1: a missing required key,
or any unreadable value, stops the run with `failed to load [amr].(<key>)`. Before [#80](https://github.com/szaghi/adam/issues/80)
the tree reader ignored the error and passed one buffer to every key, so a missing key silently took the value of the key
read before it.

**When the markers act.** At initialization, during the `[initial_conditions] amr_iterations` passes (each pass sets the
initial condition and runs one AMR update of up to `iters` sweeps), in both applications; in FLUME also at the runtime
regrids (`frequency > 0`).

### [amr_marker_N] (N = 1..markers_number)

`amr_object%load_from_file` reads the keys a `mode` needs; the applications implement different modes.

| Mode | FLUME | PRISM |
|------|-------|-------|
| `1` geometric (`AMR_GEO`) | `solid` and `primitive-box`; `stl` fatal | `primitive-box`; `solid` does nothing; `stl` fatal |
| `2` gradient (`AMR_GRAD`) | yes | **does nothing** (the branch is empty) |
| `3` total variation (`AMR_TV`) | fatal at initialisation ("not implemented in FLUME") | yes: the total variation of the coils' current density |
| `4` Löhner (`AMR_LOHNER`) | yes, at runtime regrids only (it reads ghost cells the initial AMR does not fill) | **does nothing** (no branch) |
| `5` Jeans length (`AMR_JEANS`) | yes, needs `[gravity] self_gravity = .true.` | **does nothing** (no branch) |
| `6` registered criterion (`AMR_USER`) | yes, at runtime regrids only: the criterion the program registered under `name` ([#110](https://github.com/szaghi/adam/issues/110)); an unregistered name is fatal at the first regrid | **does nothing** (no branch) |
| `7` local Kolmogorov resolution (`AMR_KOLMOGOROV`) | yes, needs a viscosity (`[physics] viscosity` or `reynolds`; fatal otherwise); at the initial AMR it refines only ([#133](https://github.com/szaghi/adam/issues/133)) | **does nothing** (no branch) |

An unknown mode reads no further keys and stops nothing in the library; FLUME stops on it at the first AMR pass.

| Key | Type | Req. | Accepted / invalid | Modes | Meaning |
|-----|------|------|--------------------|-------|---------|
| `mode` | int | yes | see the table above | all | Marker kind. |
| `delta_type` | string | yes (all modes) | `x`, `y`, `z`, `max` (the maximum over the active directions); other values are fatal at marking in FLUME, and in PRISM's mode-3 marker leave the compared spacing undefined (no check) | 1 (solid), 2, 3, 5 (read, unused, by 4, 6, 7) | Which block spacing is compared with `delta_fine`/`delta_coarse`. |
| `delta_fine` | real | yes (all modes) | no check | 1 (solid), 2, 3 | Admissible spacing where the criterion fires. |
| `delta_coarse` | real | yes (all modes) | no check | 1 (solid), 2, 3 | Admissible spacing elsewhere. |
| `geo_type` | string | mode 1 | `solid`, `primitive-box`, `stl` (alias `fossil`); other values are fatal at load | 1 | Geometric marker kind. |
| `solid` | int | mode 1 + `solid` or `stl` | `solid`: `1..[solids] number`, otherwise fatal at marking; `stl`: a FOSSIL solid (`definition = stl` or `curve`), otherwise fatal at initialization | 1 | `solid`: refine the blocks crossed by that solid's surface (a sign change of its $\phi$). `stl`: the FOSSIL solid whose geometry marks (FLUME; PRISM refuses `stl`). |
| `box_xmin`, `box_ymin`, `box_zmin`, `box_xmax`, `box_ymax`, `box_zmax` | real | mode 1 + `primitive-box` | no check | 1 | Box: the blocks whose centroid lies inside it are refined. |
| `target_level` | int | mode 1 + `primitive-box` | no check (capped by `max_level`) | 1 | Refine the in-box blocks until they reach this level. |
| `band` | real | no (mode 1 + `stl` or `solid`) | `>= 0`, default 0 | 1 | `solid` (FLUME, [#178](https://github.com/szaghi/adam/issues/178) 1.3): the blocks whose distance function comes within `band` of the surface, ghosts included, get `delta_fine` too (0: only the blocks the surface crosses); it keeps the band of the sharp closure on the finest level. `stl`: FLUME, [#170](https://github.com/szaghi/adam/issues/170): a block gets `delta_fine` when the FOSSIL solid's wall passes within `band` of its cell centres, ghosts included (FOSSIL's block classification); 0: the blocks the wall cuts, a superset of those where $\phi$ changes sign. No $\phi$ is read: the vote holds at every regrid. Replaces `stl_filename` (the geometry is the solid's). |
| `feature_band` | real | no (mode 1 + `stl`) | `>= 0`, default 0 (off) | 1 | FLUME: a block also gets `delta_fine` when a sharp feature lies within `feature_band` of it: an STL feature edge (dihedral angle above `feature_angle`, FOSSIL `box_feature_many`) or a curve corner turning by more (`feature_corners`). A cone's apex is a vertex, not a feature edge: the wall band covers it. |
| `feature_angle` | real | no (mode 1 + `stl`) | default 30 (degrees) | 1 | FLUME: sharp-feature threshold. |
| `field` | int | modes 2, 3, 4 | `1` = conservative state, `2` = auxiliary fields; other values are fatal at marking | 2, 4 | Array holding the marker variable (PRISM's mode 3 reads it, unused). |
| `var` | int | modes 2, 3, 4 | a variable index of that array, otherwise fatal at marking | 2, 4 | Marker variable. |
| `tol` | real | modes 2, 3 | no check | 2, 3 | Threshold: the gradient magnitude (mode 2) or the total variation (mode 3) above which the block gets `delta_fine`. |
| `refine_tol`, `derefine_tol` | real | modes 4, 7 | mode 4: `0 <= derefine_tol < refine_tol <= 1`; mode 7: `0 < derefine_tol < refine_tol / 2` (no upper cap); otherwise fatal | 4, 7 | Thresholds of the block's largest estimator: refine above `refine_tol`, coarsen below `derefine_tol`, keep between. |
| `epsilon` | real | no (mode 4) | `>= 0`, default 0.01 | 4 | Noise filter relative to the variable. |
| `floor` | real | no (mode 4) | `>= 0`, default 0 | 4 | Absolute noise filter, for a variable that vanishes in quiet regions. |
| `buffer` | int | no (mode 4) | `>= 0`, default 1 (FLUME: also `<= ngc - 1`) | 4 | Ghost layers the estimator reads. |
| `jeans_cells` | real | no (mode 5) | `> 0`, default 8 | 5 | Refine where some interior cell resolves its Jeans length with fewer cells. |
| `name` | string | mode 6 | the name a criterion was registered under; empty is fatal at load, unregistered at initialisation | 6 | The registered criterion (`adam_amr_criterion_object`). |
| `jeans_cells_derefine` | real | no (mode 5) | `> jeans_cells`, default `2 * jeans_cells`; otherwise fatal | 5 | Coarsen where every interior cell has more cells per Jeans length; keep between. |

**The Kolmogorov marker (mode 7).** On every interior cell of a block it evaluates the ratio of the spacing to the local
Kolmogorov length,

$$
r = \frac{h}{\eta},\qquad \eta = \left(\frac{\nu^3}{\varepsilon}\right)^{1/4},\qquad
\varepsilon = 2\nu\, S_d : S_d,\qquad \nu = \frac{\mu(T)}{\rho},\qquad h = \Big(\prod_{d\ \mathrm{active}} \Delta x_d\Big)^{1/n},
$$

so $r = h\,(2 S_d:S_d)^{1/4}/\nu^{1/2}$, with $S_d = S - \tfrac13\operatorname{tr}(S)\,I$ the deviatoric part of the
strain rate $S = (\nabla u + \nabla u^T)/2$ (the trace over the three components), $\mu(T)$ the viscosity law of the run
(constant, power law or Sutherland; molecular only, an SGS eddy viscosity is not counted) and $h$ the geometric mean
of the spacings over the $n$ active axes: a null axis has no resolution to measure, so its extent does not enter.
The velocity gradient is the gradient marker's stencil: second-order centred differences, across the faces between
blocks too (one ghost layer), first-order one-sided at the faces on the realm boundary (physical or seam), whose
ghosts it never reads; a linear field is differentiated exactly. A block takes its largest $r$: refined above
`refine_tol`, coarsened below `derefine_tol`, kept between. $r$ is proportional to $h$, so it halves across one level:
the band must be wider than a factor 2 (`derefine_tol < refine_tol / 2`), or a block coarsened at one regrid would vote
to refine at the next. In a pure shear $u = U(y)$, $r^2 = h^2 |U'|/\nu$. In wall units, at a no-slip wall
($\varepsilon^+ = 1$) $r = h^+$; in the log layer ($\varepsilon^+ \approx 1/(\kappa y^+)$) $r = h^+/(\kappa y^+)^{1/4}$,
a slow relaxation away from the wall: unlike a vorticity or Q threshold, $r$ has an absolute meaning (a resolution) and
sees the wall shear layer, where Q vanishes. Values of order 1 to a few resolve the dissipative scales
(on the turbulent channel grid of [#133](https://github.com/szaghi/adam/issues/133), $\Delta x^+ = 10.8$, $\Delta y^+ =
2.3$, $\Delta z^+ = 7.2$, the log-law estimate gives $r \approx 5.6$ at the walls and 1.8 at the centreline). Unit
test KM-1 (`test-flume-kolmogorov-marker-gnu`) checks the closed forms, regression case `kolmogorov-channel` the regrids.

FLUME's page lists its variable indices and the [runtime AMR setup](/applications/flume/input#setting-up-runtime-amr).

---

## [field]

| Key | Type | Req. | Used | Meaning |
|-----|------|------|------|---------|
| `nv` | int | **not read** | neither | Both applications pass `nv` from their physics, so `field_object` never reads this key; it can be omitted. |

---

## [runge_kutta]

`stepper_object%load_from_file` (the integrator on [SELAH](https://github.com/szaghi/SELAH),
[#132](https://github.com/szaghi/adam/issues/132)); each application also reads `scheme` first, to size the per-block memory budget.

| Key | Type | Req. | Accepted / invalid | Used | Meaning |
|-----|------|------|--------------------|------|---------|
| `scheme` | string | yes | see the table below; an unknown name is fatal | both | Time integrator. It also sizes the per-block memory budget (stage fields). |

| Name | Kind | Stored stage fields | SELAH scheme, form (registers) | FLUME | PRISM |
|------|------|---------------------|--------------------------------|-------|-------|
| `runge-kutta-1` | low-storage, forward Euler | 1 | `euler`, two-register (2) | accepted | EM: accepted; PIC, PML, 2:1 faces: refused |
| `runge-kutta-2` | low-storage TVD, 2nd order | 1 | `ssp-22`, two-register (2) | accepted | as above |
| `runge-kutta-3` | low-storage TVD, 3rd order | 1 | `ssp-33`, two-register (2) | accepted | as above |
| `runge-kutta-ssp-11` | SSP, forward Euler | 1 | `euler`, Butcher (2) | accepted | EM and PML: accepted; PIC: refused |
| `runge-kutta-ssp-22` | SSP, 2nd order | 2 | `ssp-22`, Butcher (3) | accepted | accepted |
| `runge-kutta-ssp-33` | SSP, 3rd order | 3 | `ssp-33`, Butcher (4) | accepted | accepted |
| `runge-kutta-ssp-54` | SSP, 5 stages, 4th order | 5 | `ssp-54`, Butcher (6) | accepted | accepted |
| `runge-kutta-yoshida` | symplectic, 4th order, 4 stages | 0 | `yoshida-4`, splitting (1) | **refused** | EM on CPU: accepted; FNL, PIC, PML, 2:1 faces: refused |
| `ars-222` | L-stable IMEX RK(2,2,2), 3 stages | — | `ars-222`, low-storage IMEX (4) | **refused** (until `[hevi]`) | **refused** |
| `ars-232` | L-stable IMEX RK(2,3,2), 3 stages | — | `ars-232`, low-storage IMEX (6) | **refused** (until `[hevi]`) | **refused** |
| `ars-343` | L-stable IMEX RK(3,4,3), 4 stages | — | `ars-343`, Butcher IMEX (10) | **refused** (until `[hevi]`) | **refused** |
| `ars-443` | L-stable IMEX RK(4,4,3), 5 stages | — | `ars-443`, Butcher IMEX (12) | **refused** (until `[hevi]`) | **refused** |
| `kc-ark-3` | L-stable ESDIRK IMEX, 3rd order, 4 stages | — | `kc-ark-3`, Butcher IMEX (10) | **refused** (until `[hevi]`) | **refused** |
| `kc-ark-4` | L-stable ESDIRK IMEX, 4th order, 6 stages | — | `kc-ark-4`, Butcher IMEX (14) | **refused** (until `[hevi]`) | **refused** |
| `kc-ark-5` | L-stable ESDIRK IMEX, 5th order, 8 stages | — | `kc-ark-5`, Butcher IMEX (18) | **refused** (until `[hevi]`) | **refused** |

The stored stage fields were those of ADAM's own integrator (`adam_rk_object`, deleted in phase 6 of #132); FLUME, PRISM
and RIPPLE allocate SELAH's registers instead, the residual register included (`stepper_stored_fields`): one block field (of `nv` variables) more than the
stage fields, whatever the scheme (Yoshida: 1 instead of 0). `[diagnostics] divb_flux` borrows two of them between steps, so it is
accepted with every scheme ([#128](https://github.com/szaghi/adam/issues/128) D1).

The staged path of the forest (any 2:1 AMR face, any multi-realm forest) needs an SSP scheme in both applications. In
a forest manifest, seams with `coupling_cadence = stage_coincident` require both realms to use the same `scheme`
(fatal otherwise).

---

## [weno]

`weno_object%load_from_file`, read on demand ([#80](https://github.com/szaghi/adam/issues/80) P5): FLUME and RIPPLE
always; PRISM only with `[numerics] scheme_space = weno`, a CPU path (the FNL backend refuses it). With another PRISM
scheme the section is not read, so its keys are unread keys.

| Key | Type | Req. | Default | Accepted / invalid | Used | Meaning |
|-----|------|------|---------|--------------------|------|---------|
| `scheme` | string | yes | — | see the table below; an unknown name is fatal | both | WENO order (stencil half-width `S`). `ngc >= S` is checked by FLUME always, by PRISM with `scheme_space = weno`. |
| `weights` | string | no | `js` | `js` (Jiang–Shu, absolute ε), `si` (scale-invariant); an unknown value is fatal | both | Nonlinear weights (PRISM uses them with `scheme_space = weno`). |
| `mirror` | logical | no | — | any; read and ignored, with a warning | both | **Deprecated, no effect.** SETH's WENO-JS kernels evaluate every face in the mirror order since [SETH#8](https://github.com/szaghi/SETH/issues/8)'s fold, so a face and its mirror image get the same weights and states bit for bit without a switch ([#138](https://github.com/szaghi/adam/issues/138)). The key will be removed together with SETH's deprecated `_sym` aliases. |

The order-reduction keys (`ror_number`, `ror_scheme_N`, `ror_threshold`, `ror_vars_number`, `ror_ivar_N`,
`enable_ror_stats`) and the immersed-boundary order reduction (`ib_reduction_extent`, `ib_reduced_order`) are no longer
read ([#80](https://github.com/szaghi/adam/issues/80)): nothing in FLUME, PRISM or RIPPLE used them, and their state left
with ADAM's WENO kernels ([#139](https://github.com/szaghi/adam/issues/139) S6). An input that sets them reports them
unread. The kernels the scheme selects are [SETH](https://github.com/szaghi/SETH)'s (`seth_weno<2S-1>_js`, regulariser
$\varepsilon = 10^{-6}$ absolute, `SETH_WENO_JS_EPS`).

| Name | S | Order | Kind |
|------|---|-------|------|
| `weno-u-1`, `weno-u-3`, `weno-u-5`, `weno-u-7`, `weno-u-9` | 1–5 | 1, 3, 5, 7, 9 | upwind WENO-JS (`seth_weno<2S-1>_js*`, $\varepsilon = 10^{-6}$) |
| `teno-5` (`teno5`), `teno-6` (`teno6`) | 3 | 5, 6 | targeted ENO (Fu, Hu & Adams 2016; `seth_teno{5,6}` and `seth_teno{5,6}_interp`, $\varepsilon = 10^{-40}$, $C_T = 10^{-5}$ / $10^{-7}$; [#186](https://github.com/szaghi/adam/issues/186) 2.3): FLUME only (`weno-riemann` on every model; `weno` and `hybrid-kep-weno` on hydrodynamic Euler models); refused at initialization by PRISM and RIPPLE |
| `weno-c-2`, `weno-c-4`, `weno-c-6`, `weno-c-8` | 1–4 | 2, 4, 6, 8 | centred: refused at initialization in every application ([#139](https://github.com/szaghi/adam/issues/139) D6, until an application calls SETH's centred kernels) |

---

## [fdv]

`realm_object` reads it: the finite-difference/finite-volume operators (gradient, divergence, curl) of
[GIDEON](https://github.com/szaghi/GIDEON) (`fdv_order` is their order, [#159](https://github.com/szaghi/adam/issues/159)). Read on demand ([#80](https://github.com/szaghi/adam/issues/80) P5): PRISM always, FLUME
only for an MHD model (its div(B) diagnostic and derived fields), RIPPLE never; where it is not read, its keys are unread
keys.

| Key | Type | Req. | Accepted / invalid | Used | Meaning |
|-----|------|------|--------------------|------|---------|
| `fdv_scheme` | string | yes | `FD`/`fd`/`Fd`/`fD` or `FV`/`fv`/`Fv`/`fV`; other values are fatal | PRISM | Operator family. PRISM's curl, divergence and coil stamping follow it; FLUME's div(B) diagnostic is always centred FD. |
| `fdv_order` | int | yes | even, 2 to 10 (half-stencil `fdv_order/2 <= 5`); no range check at load. PRISM checks `fdv_order/2 <= ngc` at initialization; FLUME checks it (and `<= 3` on FNL) at the first div(B) diagnostic of an MHD run. | both | Order of the centred operators. PRISM: its whole spatial operator and the t0 elliptic solves (which accept 2, 4, 6, 8: an order 10 stops at the first solve). FLUME: the div(B) diagnostic of MHD runs only. |

---

## [solids] and [solid_N]

`ib_object`: immersed solids, analytical or [FOSSIL](https://github.com/szaghi/FOSSIL) geometry (STL surfaces and
curves, [#170](https://github.com/szaghi/adam/issues/170)). FLUME applies them (Euler only); PRISM loads them and passes
their distance function to its Runge-Kutta stages, and no committed PRISM input uses them.

### [solids]

| Key | Type | Req. | Default | Meaning |
|-----|------|------|---------|---------|
| `number` | int | no | the number of `[solid_N]` sections | Number of `[solid_N]` sections: omit it, the sections are counted ([#80](https://github.com/szaghi/adam/issues/80) F5). `0`: no immersed boundary. |
| `n_eikonal` | int | no | `ngc + 1` | Extension sweeps per residual evaluation, filling the solid cells (one cell deeper per sweep). Fewer than `[grid] ngc` is fatal: the stencils of the fluid cells read `ngc` solid layers, and the layers no sweep reached kept stale data (an h-independent 0.2 % error of the wedge and the cone with 2 sweeps, [#170](https://github.com/szaghi/adam/issues/170) 4.1); the default was 2 until [#178](https://github.com/szaghi/adam/issues/178) 0.2. Read only when there are solids ([#80](https://github.com/szaghi/adam/issues/80)). |
| `closure` | string | no | `auto` | Wall closure ([#178](https://github.com/szaghi/adam/issues/178)): `legacy` (the extension sweeps and the inversion), `silw` (the sharp closure: FLUME, Euler slip walls, an SSP-33 or SSP-54 integrator, CPU and FNL backends (FNL since #178 4.1); [numerics](/applications/flume/numerics)) or `auto`, the default (since #178 3.4): `silw` where it runs, `legacy` elsewhere, with a note naming the reason (a viscous or MHD run, a no-slip wall, forward Euler or SSP-22). An explicit `silw` where it does not run is fatal; so is any other value. Under the default, a ghost point without a unique foot point or a full-rank cloud, or a cloud reaching another refinement level, makes the run take `legacy` (checked once, before the first time step, with a note: the Taylor–Maccoll cone's clouds at the domain faces); with an explicit `silw` it is fatal. |
| `silw_alpha` | real | no | 1.25 | `closure = silw`: the auxiliary point parameter; outside the stable window [0.93, 5.07] it is fatal. |
| `silw_extrapolation` | string | no | `hybrid` | `closure = silw`: the extrapolation weights, `hybrid` (the linear ones unless the TENO indicator of Fu 2019b flags a discontinuity among the samples, then the MR-WENO ones; #178 3.5), `linear` or `mr-weno` (Lu et al. 2021); any other value is fatal. |
| `silw_conservative` | logical | no | `.false.` | `closure = silw`: the conservative wall fluxes (#178 3.6, opt-in; CPU only: `.true.` stops an FNL run, #178 4.1): per stage, before the positivity limiter, the net mass and energy flux through each closed body's wall faces is removed from those faces in proportion to their flux magnitudes; exact where the limiter leaves the wall faces alone (see [numerics](../applications/flume/numerics#sharp-closure-solids-closure-silw)). |
| `conservation_history` | logical | no | `.false.` (`.true.` with a `conservation_tol`) | The conservation monitors of the solids ([#178](https://github.com/szaghi/adam/issues/178) 5.1; FLUME, CPU and FNL): `<output_basename>-ib_conservation.dat`, one row per step (it, t, $M_h$, $D_h/M_h(0)$, the staircase identity, $B$, $L_h$ per solid; [numerics](/applications/flume/numerics#conservation-monitors-of-the-solids)); the exact fluid fractions are computed at every build of $\phi$ and their sum (the fluid measure) is printed. Changes no result. |
| `conservation_tol` | real | no | off ($<0$) | A bound on $|D_h|/M_h(0)$: above it a warning, or a stop with `conservation_error`; implies `conservation_history`. |
| `conservation_error` | logical | no | `.false.` | `conservation_tol` stops the run instead of warning. |
| `fossil_device` | logical | no | `.false.` | FOSSIL solids ([#170](https://github.com/szaghi/adam/issues/170)): run the distance queries of `compute_phi` on the device (FOSSIL's `query_many_device`; the geometry is mapped once). The tie search of the medial-axis cells stays on the host. On a CPU build FOSSIL runs the same loop on the host. |

### [solid_N] (N = 1..number)

| Key | Type | Req. | Accepted / invalid | Meaning |
|-----|------|------|--------------------|---------|
| `name` | string | yes | any | Label (printed only). |
| `wall` | string | one of `wall`, `bc_type` | `slip`, `no-slip`, `no-slip-isothermal`; any other value is fatal at load; `wall` together with `bc_type` is fatal, and so is a solid that gives neither ([#178](https://github.com/szaghi/adam/issues/178) 3.1, 6.1) | The wall: `slip` the inviscid (Euler) wall, `no-slip` the viscous one of the legacy closure, `no-slip-isothermal` the sharp closure's isothermal no-slip wall at `wall_temperature` (#178 6.1; FLUME, CPU only: every wall of the run isothermal, the viscosity and the conductivity on, the constant viscosity law; the legacy closure has none, so a run where the sharp closure cannot run stops; [numerics](/applications/flume/numerics#isothermal-no-slip-walls-of-the-sharp-closure)). |
| `wall_temperature` | real | with `no-slip-isothermal` | $> 0$ | The isothermal wall's temperature, in the units of $T = p/(\rho R)$ (#178 6.1). |
| `bc_type` | int | one of `wall`, `bc_type` | `1` viscous (all momentum negated inside the solid), `2` inviscid (normal momentum reflected); any other value is fatal at load ([#178](https://github.com/szaghi/adam/issues/178) 0.3: it applied no inversion, silently) | The former spelling of `wall` (`2` = `slip`, `1` = `no-slip`), kept for the existing inputs. Wall treatment of the solid-cell state under the legacy closure. A cell inside several solids is extended and inverted by one, its owner (the largest $\phi$, the lowest index on a tie). |
| `inside` | string | no (`solid`) | `solid`, `fluid`; any other value is fatal at load; `fluid` with `stl` or `curve` is fatal (orient the FOSSIL geometry instead) | Which side of the primitive is the solid ([#178](https://github.com/szaghi/adam/issues/178) 0.1): `fluid` negates its $\phi$, so the solid is the outside of the circle, sphere or prism (an outer wall, e.g. the annulus of the supersonic vortex). |
| `definition` | string | yes | `analytical_sphere`, `analytical_circle`, `analytical_rectangle`, `stl`, `curve`; any other value (`file.off` included: convert an OFF surface to STL) is fatal at load | Geometry kind. `stl`: a FOSSIL STL surface, 3-D grids only (no null axis). `curve`: a FOSSIL curve (2-D loops), 2-D grids only (one null axis, the curve's `normal_axis`). |
| `file` | string | `stl`, `curve` | the file must exist; an STL must be a closed volume (FOSSIL: watertight, manifold, a volume), a curve a valid solid (closed counter-clockwise loops with the solid on their left, no self-intersection): fatal otherwise | Geometry file, ASCII or binary STL, or FOSSIL's ASCII loop format (one `u v` vertex per line, loops separated by blank lines). Bodies for the FLUME cases: `src/tests/flume/geometry/make_bodies.py`. Loaded on every rank. |
| `scale` | real | no (1) | `> 0`, fatal otherwise | `stl`, `curve`: uniform scale, body to world: `x = scale * x_body + translate`. |
| `translate_x`, `translate_y`, `translate_z` | real | no (0) | no check | `stl`, `curve`: translation, body to world. The queries map the cell centres into the body frame; the surface is never moved. |
| `normal_axis` | char | no (`z`) | `x`, `y`, `z`; fatal at load if it is not the grid's null axis | `curve`: normal of the curve's plane; its (u, v) are (y, z) for `x`, (z, x) for `y`, (x, y) for `z`. |
| `loads` | logical | no (`.false.`) | `stl`, `curve`; FLUME only, gamma-law gases (fatal at initialization otherwise) | Wall pressure and loads at every field output ([#170](https://github.com/szaghi/adam/issues/170) 4.3): the pressure interpolated at FOSSIL's load samples (one per facet or segment), the force and the moment about the origin of `p - loads_p_ref` over the samples inside the domain, to `<output_basename>-solid_<N>_loads.dat` and `<output_basename>-solid_<N>-<it>.csv`. |
| `loads_p_ref` | real | no (0) | no check | Reference pressure of the loads' gauge (a pressure, scaled by `[reference]`). On a body cut by a symmetry plane or by the domain, the free-stream pressure makes the force the pressure drag. |
| `sphere_center_x`, `sphere_center_y`, `sphere_center_z`, `sphere_radius` | real | `analytical_sphere` | no check | Sphere. |
| `circle_center_x`, `circle_center_y`, `circle_center_z`, `circle_radius` | real | `analytical_circle` | no check | Infinite cylinder. |
| `circle_axis` | char | `analytical_circle` | `x`, `y`, `z`; other values are fatal at load | Cylinder axis. |
| `rectangle_center_x`, `rectangle_center_y`, `rectangle_center_z`, `rectangle_edge_1`, `rectangle_edge_2` | real | `analytical_rectangle` | no check | Infinite rectangular prism: `rectangle_edge_1`, `rectangle_edge_2` are its side lengths along the first and the second of the two axes normal to `rectangle_axis`, in x, y, z order (axis `x`: y, z; `y`: x, z; `z`: x, y). Its distance function is the exact signed distance from the boundary, positive inside like the sphere's and the circle's ([#143](https://github.com/szaghi/adam/issues/143): before the fix it took the farther edge inside and was wrong beside the faces). |
| `rectangle_axis` | char | `analytical_rectangle` | `x`, `y`, `z`; other values are fatal at load | Prism axis. |

---

## [slices] and [slice_N]

`slices_object`: the state sampled on a lattice of points and written as raw MPI-IO `.mat` files,
`<output_basename>-slice_NN-<it:9>.mat`. Both applications write them.

### [slices]

| Key | Type | Req. | Accepted / invalid | Meaning |
|-----|------|------|--------------------|---------|
| `slices_number` | int | no (default: the number of `[slice_N]` sections) | `>= 0`, negative is fatal | Number of `[slice_N]` sections: omit it, the sections are counted ([#80](https://github.com/szaghi/adam/issues/80) F5). `0`: no slices. |

### [slice_N] (N = 1..slices_number)

Every key is required (fatal when missing) and checked at initialization.

| Key | Type | Accepted / invalid | Meaning |
|-----|------|--------------------|---------|
| `itype` | string | `trilinear`, `inverse_distance`; other values are fatal | Interpolation from the cells to the slice points. |
| `n_save` | int | `>= 1`; `0` or negative is fatal | Save cadence in steps; the last step is also saved. |
| `ni`, `nj`, `nk` | int | `>= 1`, otherwise fatal | Points of the lattice, cell-centred on the box. |
| `emin_x`, `emin_y`, `emin_z`, `emax_x`, `emax_y`, `emax_z` | real | `emin <= emax`, and every point inside the realm's domain, otherwise fatal | Box sampled by the lattice, in the grid's units (divided by `L0` in a PRISM non-dimensional model). |

---

## Forest manifest (multi-realm)

`adam_forest_manifest` reads it, for both applications: a separate INI whose `[realm.N]` entries point at full realm
inputs (each with the sections above and the application's own; one realm input may [extend](#parsing-rules) another,
`extends = <file>`, and list only the keys it changes). If the file passed to the executable has a `[forest]`
section with `realms_number >= 1`, it is a manifest; otherwise it is itself a single-realm input. Manifest errors use
Fortran `error stop`, not the library's `error_stop`.

| Section | Key | Type | Req. | Accepted / invalid | Meaning |
|---------|-----|------|------|--------------------|---------|
| `[forest]` | `realms_number` | int | yes | `>= 1`, otherwise fatal. Its presence with `>= 1` makes the file a manifest. | Number of realms. |
| `[realm.N]` (N = 1..realms_number) | `ini` | string (≤ 256 chars) | yes | used verbatim: it resolves against the process working directory, **not** the manifest's directory | Realm input. |
| `[forest.topology]` | `inter_realm_faces_number` | int | no | default 0 (no coupling) | Number of glued faces. |
| `[forest.topology.face_N]` | `realm_a`, `realm_b` | int | yes | `1..realms_number`, otherwise fatal | Realms on each side of the seam. |
| | `face_a`, `face_b` | string | yes | `+x -x +y -y +z -z`, also upper case and the suffix forms `x+`, `X-`, …; other values are fatal | Glued faces. |
| | `coupling` | string | no | `mirror` (default), `refined`, `auto`, `periodic`, `interpolate` (lower, Capitalised or UPPER case); other values are fatal. `periodic` and `interpolate` are reserved: the forest stops at setup on them. | `mirror` joins seam cells of the same size (fatal otherwise). `refined` joins a 2:1 jump ([#52](https://github.com/szaghi/adam/issues/52)): the seam cells must differ by exactly 2 along every axis the trees refine and be equal along a null one (a quadtree's $z$), both realms of the same tree kind (`[amr] ratio`), the seam normal to a refined axis ([#71](https://github.com/szaghi/adam/issues/71)). `auto` ([#110](https://github.com/szaghi/adam/issues/110)) is decided at every topology build: either of the two when each side holds one cell size, else face by face (mixed levels along the seam: each face joins equal cells or a 2:1 jump, either realm the fine one), so runtime AMR may change it; it requires, whatever side is fine, the same block cell counts along the seam, the same `seam_ghost_fill` and `seam_restriction`, and even block cell counts along the refined axes in both realms (a pair that turns 2:1 also needs the `refined` conditions). With runtime AMR the forest keeps the seam cells equal (`mirror`), at the declared 2:1 jump (`refined`), one level per side for both, or, for `auto`, face by face equal or in a ratio of 2 between neighbouring leaves (edges and corners included): cell sizes, not levels, since each realm counts levels from its own root. |
| | `coupling_cadence` | string | no | `end_of_step` (default, α) or `stage_coincident` (β), in the same three case forms; other values are fatal. β requires both realms to have equal `[runge_kutta] scheme`, equal `nv` and equal stages per step (fatal otherwise). Conflicting cadences between the same realm pair are fatal. | Seam fill once per step (α) or at every Runge-Kutta stage (β). A 1:1 same-resolution seam needs β to stay divergence-free ([#31](https://github.com/szaghi/adam/issues/31)). |

**Memory.** Every realm runs on every rank, so the realms share a rank's memory. Each one gets a share in proportion to
the cells one of its blocks stores, `(ni + 2 ngc)(nj + 2 ngc)(nk + 2 ngc)` from its `[grid]` (rank 0 prints the shares at
startup). Realms that allocate the same fields per block then get the same block capacity. Before
[#146](https://github.com/szaghi/adam/issues/146) each realm got an equal share, so the realm with the largest blocks ran
out of capacity first: the Mach 3 step's realm C holds 76 % of the cells and got a third of the memory.

The [forest concepts](/concepts/forest) and the [forest cookbook](/cookbook/forest) describe the multi-realm machinery.
