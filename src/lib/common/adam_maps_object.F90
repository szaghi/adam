!< ADAM, maps class definition
module adam_maps_object
!< ADAM, maps class definition

! ADAM classes, libraries, parameters
use :: adam_tree_object, only : tree_object, tree_iterator_object, NODE_BOUNDARY_CONDITION, &
                                 NODE_LESS_REFINED, NODE_MORE_REFINED, NODE_STANDARD
use :: adam_tree_node_object
use :: adam_parameters
! ADAM singleton objects
use :: adam_mpih_global, only : mpih
use :: adam_grid_object, only : grid_object
use :: adam_seam_interpolation_library, only : SEAM_SUB_COINCIDENT, seam_meta_pack, seam_shift_anchor_pos, &
                                               seam_tricubic_centered_pos, seam_compatible_centered_pos, &
                                               seam_quintic_centered_pos, SEAM_FILL_QUINTIC, &
                                               SEAM_FILL_INJECTION, SEAM_FILL_COMPATIBLE, SEAM_FILL_TRICUBIC, &
                                               SEAM_RESTRICT_MEAN, SEAM_RESTRICT_WENO6, seam_restriction_code, &
                                               seam_restriction_meta_pack
! third party modules
use :: penf
! sdk modules
use :: mpi

implicit none
private
public :: maps_object
public :: inter_realm_neighbor_t
public :: FACE_X_MAX, FACE_X_MIN, FACE_Y_MAX, FACE_Y_MIN, FACE_Z_MAX, FACE_Z_MIN
public :: COUPLING_MIRROR, COUPLING_PERIODIC, COUPLING_INTERPOLATE, COUPLING_REFINED, COUPLING_AUTO
public :: CADENCE_END_OF_STEP, CADENCE_STAGE_COINCIDENT
public :: face_axis_sign

!< Face direction codes (see [[inter_realm_neighbor_t]]).
!<
!< Encoded as small integers rather than a Fortran enum because the values
!< travel through the manifest INI parser and need stable, INI-friendly
!< representations.
integer(I4P), parameter :: FACE_X_MAX = 1_I4P  !< +x face (max-x boundary of a block).
integer(I4P), parameter :: FACE_X_MIN = 2_I4P  !< -x face (min-x boundary of a block).
integer(I4P), parameter :: FACE_Y_MAX = 3_I4P  !< +y face.
integer(I4P), parameter :: FACE_Y_MIN = 4_I4P  !< -y face.
integer(I4P), parameter :: FACE_Z_MAX = 5_I4P  !< +z face.
integer(I4P), parameter :: FACE_Z_MIN = 6_I4P  !< -z face.

!< Inter-realm coupling kinds.
!<
!< COUPLING_MIRROR joins cells of the same size (e.g. the two-realm x-split rmf regression). COUPLING_REFINED (issue #52)
!< joins a coarse realm to a realm refined 2:1 along the seam. PERIODIC and INTERPOLATE are schema-reserved: the forest
!< refuses them at initialization.
integer(I4P), parameter :: COUPLING_MIRROR      = 1_I4P  !< Peer cells copied as-is (the trivial pass-through coupling).
integer(I4P), parameter :: COUPLING_PERIODIC    = 2_I4P
                                                         !< Periodic identification across the inter-realm face (reserved, not
                                                         !< implemented).
integer(I4P), parameter :: COUPLING_INTERPOLATE = 3_I4P  !< Interpolate across mismatched grids (reserved, not implemented).
integer(I4P), parameter :: COUPLING_REFINED     = 4_I4P  !< 2:1 resolution jump across the seam, nested blocks (issue #52).
integer(I4P), parameter :: COUPLING_AUTO        = 5_I4P  !< Mirror or refined, from the levels of the two sides at every
                                                         !< topology build: the kind of a seam runtime AMR may change
                                                         !< (issue #110); the refined requirements are checked always.

!< Inter-realm seam-coupling cadence.
!<
!< `CADENCE_END_OF_STEP` is the α default: peer ghosts are refreshed once per
!< global timestep, after `close_step_forest` on every realm (AMReX-aligned;
!< first-order seam coupling in time; admits asymmetric per-realm K).
!<
!< `CADENCE_STAGE_COINCIDENT` is the β opt-in: peer ghosts are refreshed once
!< per RK substage, inside the stage loop, before `end_stage_forest` reads
!< them. Admissible only when both endpoint realms agree on (ODE scheme, K,
!< physics layout). Recovers bit-equivalence to a monolithic single-realm
!< run on the union grid when admissible. See `docs/concepts/forest.md`.
integer(I4P), parameter :: CADENCE_END_OF_STEP      = 0_I4P !< α: once per step, after close_step_forest (default).
integer(I4P), parameter :: CADENCE_STAGE_COINCIDENT = 1_I4P !< β: once per RK substage, inside the stage loop.

type :: inter_realm_neighbor_t
   !< Description of a single inter-realm face coupling.
   !<
   !< One entry per (my realm, my block, my face) that touches a face on
   !< another realm. Populated by the forest during initialization from
   !< the `[forest.topology]` section of the manifest.
   !<
   !< Architectural note: this type carries only intrinsic-typed
   !< components — no derived-type pointer components reachable from
   !< kernels. The `peer_realm` index is used by the consumer to look up
   !< the peer realm in the `realm(:)` array the forest passes through;
   !< the
   !< lookup happens on the host side outside any device region (R2).
   integer(I4P) :: my_realm   = 0_I4P
                                      !< Realm index that owns this entry (1-based; redundant with the enclosing maps' realm, kept
                                      !< for self-describing dumps).
   integer(I4P) :: my_block   = 0_I4P !< Block index in MY realm whose face touches the peer.
   integer(I4P) :: my_face    = 0_I4P !< Face code on MY block (FACE_X_MAX..FACE_Z_MIN).
   integer(I4P) :: peer_realm = 0_I4P !< Realm index of the peer.
   integer(I4P) :: peer_block = 0_I4P !< Block index in the peer realm whose face touches mine.
   integer(I4P) :: peer_face  = 0_I4P !< Face code on the peer block (typically opposite to my_face).
   integer(I4P) :: coupling   = COUPLING_MIRROR !< Coupling kind (COUPLING_MIRROR | COUPLING_REFINED | reserved kinds).
endtype inter_realm_neighbor_t

type :: maps_object
   !< Maps class definition
   logical :: is_initialized_=.false. !< Flag: maps have been initialized.
   integer(I4P) :: seam_ghost_fill = SEAM_FILL_INJECTION !< Coarse->fine seam ghost-fill regime (issue #21 N2): selects the
                                                         !< flag emitted on coarse->fine map rows (1 = injection legacy copy,
                                                         !< 4 = interpolate per the packed metadata column). Set from the
                                                         !< `[amr] seam_ghost_fill` INI key by `adam_object%initialize`
                                                         !< BEFORE any ghost-map build; default injection so that map builds
                                                         !< predating the parse (or tests bypassing it) keep legacy behavior.
   integer(I4P) :: seam_density_var = 0_I4P !< Guard of the coarse->fine seam fill (issue #101): the index of the
                                            !< density in the field, the three momenta at the next indices; 0 for no guard
                                            !< (the default: PRISM and every app that does not set it). With it, the
                                            !< density and the momenta of a fine seam ghost are clamped to the MP bound of
                                            !< the coarse cells around it (seam_mp_bound), and a ghost whose clamped
                                            !< density is below SEAM_DENSITY_GUARD (0.1) times its coarse anchor cell's
                                            !< takes in every variable the anchor's value (the injection value).
   integer(I4P) :: seam_restriction = SEAM_RESTRICT_MEAN !< Fine->coarse seam ghost restriction (issue #68 C1, C3): the
                                                         !< mean (meta 0 on the restriction rows), the 6-point Lagrange or
                                                         !< the WENO (codes and regime packed in the meta column, see
                                                         !< `restriction_meta`). Set from `[amr] seam_restriction` by
                                                         !< `adam_object%initialize` before any ghost-map build.
   integer(I4P) :: seam_restriction_fallbacks = 0_I4P    !< Restriction rows whose fine pair is not inside the donor block
                                                         !< (they keep the mean, meta 0), counted by the last ghost-map
                                                         !< build (local rows, plus one per variable of the MPI send rows).
   integer(I4P) :: ghost_maps_build = 0_I4P !< Builds of the ghost-cell maps so far (make_comm_local_maps_ghost): a map
                                            !< derived from them (make_restricted_ghost_maps) records the build it read.
   integer(I4P) :: parent_build = -1_I4P    !< Restricted maps: the parent's ghost_maps_build they were made from.
   logical      :: restricted_uncovered=.true.  !< Restricted maps: some flagged cell of this rank is filled by no local or
                                                !< MPI row (a boundary, null-axis or inter-realm ghost): the update needs the
                                                !< boundary conditions.
   logical      :: restricted_derived=.true.    !< Restricted maps: some kept row of any rank is not a plain copy (a seam
                                                !< interpolant or restriction, which the positivity blend may touch).
   integer(I4P) :: refine_ratio(3) = 2_I4P !< Refinement ratio per axis of a 2:1 seam: 2, or 1 along an axis the tree does not
                                           !< refine (z of a quadtree, y and z of a binary tree, issue #46). Set from the tree.
   ! local maps
   integer(I8P), allocatable :: local_map(:,:)            !< Local map, list block index changes of my nodes.
   integer(I8P), allocatable :: local_map_ghost(:,:)      !< Local map for ghost cells updating [fec_number, 4].
   integer(I8P), allocatable :: local_map_ghost_cell(:,:) !< Local map ghost cells update, cells order.
   integer(I8P), allocatable :: local_map_bc_face(:,:)    !< Local map for face BC ghost cells.
   integer(I8P), allocatable :: local_map_bc_edge(:,:)    !< Local map for edge BC ghost cells.
   integer(I8P), allocatable :: local_map_bc_corner(:,:)  !< Local map for corner BC ghost cells.
   integer(I8P), allocatable :: local_map_bc_crown(:,:,:) !< Local map for face BC ghost cells, crown order.
   ! MPI send/recv maps
   integer(I4P)              :: my_nodes_number=0_I4P     !< Number of my nodes, keep_nodes_number + recv_nodes_number.
   integer(I4P)              :: send_nodes_number=0_I4P   !< Number of nodes to be sent.
   integer(I4P)              :: recv_nodes_number=0_I4P   !< Number of nodes to be received.
   integer(I4P)              :: keep_nodes_number=0_I4P   !< Number of nodes to be keept.
   integer(I4P)              :: inner_blocks_number=0_I4P !< Number of inner blocks where I need fecs.
   integer(I4P), allocatable :: inner_outer_block_map(:)  !< Inner/outer blocks map.
   integer(I4P), allocatable :: comm_map_n_send(:)        !< Communication map, number of blocks to send [procs_number].
   integer(I4P), allocatable :: comm_map_n_recv(:)        !< Communication map, number of blocks to recv [procs_number].
   integer(I4P), allocatable :: comm_map_send_ptr(:)      !< Communication map, pointers in list to send [procs_number+1].
   integer(I4P), allocatable :: comm_map_recv_ptr(:)      !< Communication map, pointers in list to recv [procs_number+1].
   integer(I8P), allocatable :: comm_map_send(:)          !< Communication map, blocks to send [sum(comm_map_n_send)].
   integer(I8P), allocatable :: comm_map_recv(:)          !< Communication map, blocks to receive [sum(comm_map_n_recv)].
   ! MPI send/recv ghost cells maps
   integer(I4P), allocatable :: comm_map_n_send_ghost(:)      !< Communication map, number of ghost celss to send [procs_number].
   integer(I4P), allocatable :: comm_map_n_recv_ghost(:)      !< Communication map, number of ghost celss to recv [procs_number].
   integer(I4P), allocatable :: comm_map_send_ptr_ghost(:)    !< Communication map, pointers in list to send [procs_number+1].
   integer(I4P), allocatable :: comm_map_recv_ptr_ghost(:)    !< Communication map, pointers in list to recv [procs_number+1].
   integer(I8P), allocatable :: comm_map_send_ghost(:,:)      !< Communication map, send ghost cells, fec order.
   integer(I8P), allocatable :: comm_map_send_ghost_cell(:,:) !< Communication map, send ghost cells, cells order.
   integer(I8P), allocatable :: comm_map_recv_ghost(:,:)      !< Communication map, recv ghost cells, fec order.
   integer(I8P), allocatable :: comm_map_recv_ghost_cell(:,:) !< Communication map, recv ghost cells, cells order.
   ! MPI send/recv ghost buffers
   real(R8P), allocatable :: send_buffer_ghost(:) !< Send buffer of ghost cells.
   real(R8P), allocatable :: recv_buffer_ghost(:) !< Receive buffer of ghost cells.
   ! Inter-realm coupling. Unallocated for single-realm runs (the no-op
   ! case). Populated by the forest during initialization from the
   ! manifest's [forest.topology] section.
   type(inter_realm_neighbor_t), allocatable :: inter_realm_neighbors(:)
                                                                         !< Face couplings to other realms; unallocated when this
                                                                         !< realm has no inter-realm neighbors.
   !
   ! Inter-realm ghost-cell map (per-cell seam comm-map).
   !
   ! One row per ghost cell that lives in THIS realm and pulls its value
   ! from another realm. Mirrors `local_map_ghost_cell` (the intra-realm
   ! ghost map) with `peer_realm` prepended as column 1.
   !
   ! Layout: `inter_realm_ghost_cell(c, 1:10)` =
   !   [peer_realm, b_send, b_recv, i_send, j_send, k_send,
   !    i_recv, j_recv, k_recv, one_or_eight]
   !
   ! where:
   !   * `peer_realm`   — 1-based index of the realm to read from;
   !   * `b_send`       — block index in the peer realm;
   !   * `b_recv`       — block index in THIS realm;
   !   * `i/j/k_send`   — INTERIOR cell coordinates in the peer block
   !                      (1..ni_peer / 1..nj_peer / 1..nk_peer);
   !   * `i/j/k_recv`   — GHOST cell coordinates in self's block
   !                      (in [1-ngc..ni+ngc] etc.);
   !   * `one_or_eight` — 1 for same-resolution mirror copy, reserved 8
   !                      for the 2:1-coarser case (currently only
   !                      same-resolution = 1 is populated; AMR jumps are
   !                      a follow-up).
   !
   ! Unallocated when there are no inter-realm seams. Populated by
   ! `forest_object%populate_inter_realm_topology` by enumerating every
   ! ghost cell in every self-seam-block's ghost region and resolving the
   ! matching peer (realm, block, interior cell) — including the corner /
   ! edge ghosts.
   !
   ! Consumer: a flat-loop seam exchange dispatched from the realm-side
   ! `fill_seam_from_peer_forest` TBP overrides.
   integer(I4P), allocatable :: inter_realm_ghost_cell(:,:) !< Per-cell inter-realm ghost map; layout per the comment above.
   !
   ! Inter-realm seam → flux register lookup.
   !
   ! Maps a (block, face_1_6) pair on THIS realm to the index of the
   ! corresponding entry in `forest_flux_register%face(:)`. The
   ! face_1_6 axis is the BC-routine numbering (FEC_1_6_ARRAY space:
   ! 1=-x, 2=+x, 3=-y, 4=+y, 5=-z, 6=+z) so PRISM's residual routines —
   ! which already compute `fec_1_6` in their BC loops — can look up the
   ! register index directly without a second translation.
   !
   ! Layout: `inter_realm_face_register_index(1:nb, 1:6)` — encodes both
   ! the register index AND this realm's side (coarse vs fine) in one
   ! signed integer:
   !
   !   0       : not a seam face for this (block, face) pair
   !   +idx    : seam face; this realm is the COARSE side of register entry idx
   !   -idx    : seam face; this realm is the FINE   side of register entry idx
   !
   ! The consumer recovers the register index via `abs()` and the
   ! coarse/fine role via the sign — no realm-identity field is needed
   ! on the realm object. The sign mirrors the manifest convention
   ! `pair%realm_a = coarse, pair%realm_b = fine` (currently same
   ! resolution; the labels become load-bearing when true AMR coarse-fine
   ! adjacency lands).
   !
   ! Populated by `forest_object%populate_inter_realm_topology` at the
   ! same time as the per-cell ghost map and the BC_SEAM override; ALL
   ! three derive from the same manifest face-pair walk.
   !
   ! Consumer: PRISM's `compute_residuals_fv_centered` consults the table
   ! after reconstructing each face's flux. If non-zero, the routine
   ! calls `forest_flux_register%accumulate_coarse_flux` (sign > 0) or
   ! `accumulate_fine_flux` (sign < 0) on the indexed entry.
   integer(I4P), allocatable :: inter_realm_face_register_index(:,:)
                                                                     !< (block, face_1_6) → signed flux register face index; 0 = not
                                                                     !< a seam face, +idx = coarse side, -idx = fine side.
   ! Realm faces (BC fec 1..6: -x, +x, -y, +y, -z, +z) that are inter-realm seams, set by the forest with the BC_SEAM
   ! override of the crown: the edge and corner boundary rows need the kind of every face they lie beyond (issue #65 P0).
   logical                   :: seam_face(6)=.false.                 !< Realm faces that are inter-realm seams.
   !
   ! Fine-side 2:1 quadrant offsets for the intra-realm AMR reflux (issue #28).
   !
   ! For every LOCALLY-OWNED fine block whose `inter_realm_face_register_index`
   ! entry is negative (fine side of a 2:1 AMR seam), this table carries the
   ! block's quadrant offset (inner, outer) ∈ {0,1}² within the coarse partner's
   ! face skin, precomputed at registration time from the two blocks' Morton
   ! codes (`coord_fine − 2·coord_coarse` along each tangential axis). The
   ! accumulation hooks (`accumulate_seam_fluxes_fv` and its FNL twin) read the
   ! offsets from here instead of deriving them from the coarse block's
   ! `emin/emax` — the coarse block may live on ANOTHER RANK at np>1, where its
   ! local geometry arrays are meaningless (issue #28 defect D2).
   integer(I4P), allocatable :: amr_seam_quadrant(:,:,:)
                                                                     !< (1:2, block, face_1_6) → fine-block quadrant offset
                                                                     !< (inner, outer) ∈ {0,1}²; meaningful only where
                                                                     !< `inter_realm_face_register_index` < 0.
   !
   ! Seam ghost-cell maps — agnostic-dummy redesign.
   !
   ! These supersede `inter_realm_ghost_cell` (which remains allocated during
   ! the migration). The redesign separates the same-rank fast path from the
   ! cross-rank MPI path — mirroring the intra-realm split between
   ! `local_map_ghost_cell` and `comm_map_send/recv_ghost_cell` — so the
   ! forest's Phase 2 seam fill can dispatch identically to intra-realm ghost
   ! fill: pack a buffer from the peer's active `q`, unpack into THIS realm's
   ! ghost slots, with no knowledge of the peer's integrator buffer layout.
   !
   ! Layout: `seam_local_map_ghost_cell(c, 1:9)` =
   !   [peer_realm, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv]
   !
   ! Same columns as `inter_realm_ghost_cell` minus `one_or_eight`
   ! (same-resolution only; AMR coarse-fine seams are a follow-up). Rows
   ! are SORTED BY peer_realm so per-peer row ranges can be extracted in
   ! O(1) via the seam_local_peer_* index arrays below.
   integer(I4P), allocatable :: seam_local_map_ghost_cell(:,:)
                                                                     !< Per-cell same-rank inter-realm ghost map; layout per the
                                                                     !< comment above; rows sorted by peer_realm.
   integer(I4P), allocatable :: seam_local_peer_realm(:)     !< Peer realm index for each row range (one entry per distinct peer).
   integer(I4P), allocatable :: seam_local_peer_row_start(:) !< First row index in seam_local_map_ghost_cell for each peer.
   integer(I4P), allocatable :: seam_local_peer_row_count(:) !< Row count in seam_local_map_ghost_cell for each peer.
   integer(I4P), allocatable :: seam_local_cadence(:)        !< Per-peer seam-fill cadence
                                                             !< (CADENCE_END_OF_STEP | CADENCE_STAGE_COINCIDENT; populated from
                                                             !< manifest face_pairs).
   !
   ! Per-peer pack/unpack buffers. Shape: `(nv * max_rows_per_peer, n_peers)`.
   ! Each peer's pack-then-unpack roundtrip uses an independent column — the
   ! forest may process peers serially OR in parallel without aliasing.
   ! Allocated at topology init; reused every stage (no per-step allocation).
   real(R8P), allocatable :: seam_local_send_buf(:,:) !< Per-peer pack buffer for same-rank seams.
   real(R8P), allocatable :: seam_local_recv_buf(:,:) !< Per-peer unpack buffer for same-rank seams.
   !
   ! Cross-rank seam rows (issue #40): seam ghosts of this realm whose peer cell is owned by another rank. Built by the
   ! forest from the replicated trees in one canonical order on every rank, so the rows a rank sends to another and the
   ! rows that rank receives match one to one without exchanging indices. Columns `[rank, b, i, j, k]`:
   !   * recv: `rank` owns the peer cell, `(b, i, j, k)` is this realm's seam ghost cell on this rank;
   !   * send: `rank` owns the peer realm's seam ghost, `(b, i, j, k)` is this realm's interior cell on this rank,
   !     followed by `kind, meta` (issue #52): copy the cell, interpolate the fine ghost around this coarse anchor cell
   !     (`meta` = packed octant and anchor shifts), or restrict the 2x2x2 fine cells from this base cell. Same-rank
   !     interpolate/restrict rows are stored here too, with `rank` = this rank (a message to self).
   ! Rows are grouped per peer slot (same slots as `seam_local_peer_realm`: for receive rows the realm that owns the cells,
   ! for send rows the realm that owns the ghosts) and, inside a slot, by rank (canonical order kept within a rank).
   integer(I4P), allocatable :: seam_mpi_recv_cell(:,:)      !< Cross-rank receive rows [rank, b, i, j, k].
   integer(I4P), allocatable :: seam_mpi_recv_row_start(:)   !< First receive row of each peer slot.
   integer(I4P), allocatable :: seam_mpi_recv_row_count(:)   !< Receive rows of each peer slot.
   integer(I4P), allocatable :: seam_mpi_send_cell(:,:)      !< Send rows [rank, b, i, j, k, kind, meta] (own cells).
   integer(I4P), allocatable :: seam_mpi_send_row_start(:)   !< First send row of each peer slot.
   integer(I4P), allocatable :: seam_mpi_send_row_count(:)   !< Send rows of each peer slot.
   ! Overlaps of this realm's fine-side (realm_b) faces of inter-realm mirror seams with the register faces (the realm_a
   ! leaf faces), issue #51: the seam blocks of the two realms need not line up. The rows of a (block, bc_fec) are
   ! contiguous, from `seam_overlap_start(b, fec)`, `seam_overlap_count(b, fec)` of them (zero: no overlap); columns
   ! `[cursor, register offset inner, outer, block offset inner, outer, extent inner, outer, register inner count]`, in
   ! cells of the face skins (inner axis fastest: x faces y, z; y faces x, z; z faces x, y). Owned blocks only.
   integer(I4P), allocatable :: seam_overlap(:,:)        !< Overlap rows (8, rows).
   integer(I4P), allocatable :: seam_overlap_start(:,:)  !< First row of each (block, bc_fec).
   integer(I4P), allocatable :: seam_overlap_count(:,:)  !< Rows of each (block, bc_fec).
   ! Seam exchange timing (issue #53, off unless ADAM_SEAM_TIMING=1): wall time of the phases of `seam_fill` filling
   ! this realm's ghosts, summed over the calls on this rank.
   logical      :: seam_timing     = .false.  !< Accumulate the timers below.
   real(R8P)    :: seam_wtime(5)   = 0._R8P   !< Local copy, buffers, pack (peer owner), MPI, unpack; MPI is the posts
                                              !< (and, outside the forest's batch, the wait; the batch's one wait is
                                              !< the forest's `seam wait`, issue #53 F3).
   integer(I8P) :: seam_fills      = 0_I8P    !< Calls that moved cross-rank (or to-self) rows on this rank.
   integer(I8P) :: seam_rows(2)    = 0_I8P    !< Cross-rank rows moved: received (unpacked), packed (sent).
   contains
      ! public methods
      procedure, pass(self) :: blocks_reorder             !< Reorder blocks indexes in field.
      procedure, pass(self) :: get_block_layout          !< Return block Morton codes and/or coordinates.
      procedure, pass(self) :: initialize                 !< Initialize maps.
      procedure, pass(self) :: make_comm_local_maps       !< Make communication/local maps.
      procedure, pass(self) :: make_comm_local_maps_ghost !< Make communication/local maps of ghost cells.
      procedure, pass(self) :: make_local_maps_bc         !< Make local maps of boundary conditions.
      procedure, pass(self) :: make_restricted_ghost_maps !< The ghost maps of a parent restricted to masked cells.
      procedure, pass(self) :: mpi_gather_nodes_data      !< Gather nodes data between MPI processes.
      procedure, pass(self) :: save_local_map             !< Save local map.
      ! private methods
      procedure, pass(self), private :: alloc_comm_local_maps_ghost    !< Allocate communication/local maps of ghost cells.
      procedure, pass(self), private :: count_bc_numbers               !< Count BC numbers.
      procedure, pass(self), private :: ijk_mmd                        !< Return IJK min/max/delta.
      procedure, pass(self), private :: ijk_mmd_ghost                  !< Return IJK min/max/delta, ghost maps.
      procedure, pass(self), private :: make_comm_map_recv_ghost_cell  !< Make communication recv map of ghost cells in cell order.
      procedure, pass(self), private :: make_comm_map_send_ghost_cell  !< Make communication send map of ghost cells in cell order.
      procedure, pass(self), private :: make_local_map_ghost_cell      !< Make local map of ghost cells in cell order.
      procedure, pass(self), private :: populate_comm_local_maps_ghost !< Populate communication/local maps of ghost cells.
      procedure, pass(self), private :: restriction_meta               !< Return the meta of a fine->coarse restriction row.
endtype maps_object

contains
   ! public module-scope helpers
   pure subroutine face_axis_sign(face_code, axis, sgn)
   !< Translate FACE_X_MAX / FACE_X_MIN / ... into (axis 1..3, sign ±1).
   !<
   !< Canonical decoder for the FACE_* face-direction constants. Used by
   !< the forest's seam-topology builder, by inter-realm ghost-fill paths,
   !< and by realm-side reflux TBPs that need to map a `face_code` onto
   !< the corresponding axis and sign.
   integer(I4P), intent(in)  :: face_code !< Face code (FACE_X_MAX..FACE_Z_MIN).
   integer(I4P), intent(out) :: axis      !< 1=x, 2=y, 3=z. 0 on malformed input.
   integer(I4P), intent(out) :: sgn       !< +1 if MAX, -1 if MIN. 0 on malformed input.

   select case (face_code)
   case (FACE_X_MAX); axis = 1_I4P; sgn = +1_I4P
   case (FACE_X_MIN); axis = 1_I4P; sgn = -1_I4P
   case (FACE_Y_MAX); axis = 2_I4P; sgn = +1_I4P
   case (FACE_Y_MIN); axis = 2_I4P; sgn = -1_I4P
   case (FACE_Z_MAX); axis = 3_I4P; sgn = +1_I4P
   case (FACE_Z_MIN); axis = 3_I4P; sgn = -1_I4P
   case default;      axis = 0_I4P; sgn = 0_I4P
   end select
   endsubroutine face_axis_sign

   ! public methods
   subroutine blocks_reorder(self, tree)
   !< Reorder blocks indexes in field.
   class(maps_object), intent(inout) :: self                !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   type(tree_node_object), pointer   :: node_ptr            !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I4P)                      :: outer_blocks_number !< Number of outer blocks where I need fecs.
   integer(I4P)                      :: inner_blocks_number !< Number of inner blocks where I need fecs.
   logical                           :: is_inner_block      !< Flag to check if a neighbor block is inner or not.
   integer(I8P), allocatable         :: neighbor(:)         !< List of code neighbors.
   type(tree_node_object), pointer   :: neigh               !< Pointer to node neighbor.
   integer(I4P)                      :: neighbor_type       !< Neighbors type.
   integer(I4P), allocatable         :: inner_block_map(:)  !< Inner blocks map.
   integer(I4P), allocatable         :: outer_block_map(:)  !< Outer blocks map.
   integer(I4P)                      :: fec, n              !< Counter.

   outer_blocks_number = 0
   inner_blocks_number = 0
   allocate(inner_block_map(self%my_nodes_number))
   allocate(outer_block_map(self%my_nodes_number))
   if (allocated(self%inner_outer_block_map)) deallocate(self%inner_outer_block_map)
   allocate(self%inner_outer_block_map(self%my_nodes_number))
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      if (mpih%myrank == node_ptr%myrank) then
         is_inner_block = .true.
         do fec=1, 26
            neighbor      = node_ptr%neighbor(fec)%codes
            neighbor_type = node_ptr%neighbor(fec)%ntype
            if (neighbor_type /= NODE_BOUNDARY_CONDITION) then
               do n=1, size(neighbor, dim=1)
                  neigh => tree%node(code=neighbor(n))
                  if (mpih%myrank /= neigh%myrank) is_inner_block = .false.
               enddo
            endif
         enddo
         if (is_inner_block) then
            inner_blocks_number = inner_blocks_number + 1
            inner_block_map(inner_blocks_number) = node_ptr%block_index
            node_ptr%block_index_new = inner_blocks_number
         else
            outer_blocks_number = outer_blocks_number + 1
            outer_block_map(outer_blocks_number) = node_ptr%block_index
            node_ptr%block_index_new = -outer_blocks_number
         endif
      endif
   enddo
   self%inner_blocks_number = inner_blocks_number
   self%inner_outer_block_map(1:inner_blocks_number ) = inner_block_map(1:inner_blocks_number)
   self%inner_outer_block_map(inner_blocks_number+1:) = outer_block_map(1:outer_blocks_number)
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      if (mpih%myrank == node_ptr%myrank) then
         if (node_ptr%block_index_new < 0) then
            node_ptr%block_index = -node_ptr%block_index_new + inner_blocks_number
         else
            node_ptr%block_index =  node_ptr%block_index_new
         endif
      endif
   enddo
   call self%mpi_gather_nodes_data(tree=tree, node_member='block_index')
   endsubroutine blocks_reorder

   subroutine get_block_layout(self, tree, code, coordinates)
   !< Return block Morton codes and/or coordinates from the underlying tree.
   !< Provides a single-level accessor so callers do not traverse tree directly.
   class(maps_object), intent(in)            :: self           !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   integer(I8P),       intent(out), optional :: code(:)        !< Block Morton codes [blocks_number].
   integer(I4P),       intent(out), optional :: coordinates(:,:) !< Block coordinates IJKL [4,blocks_number].

   if (present(code))        code        = tree%block_code
   if (present(coordinates)) coordinates = tree%block_coordinates
   endsubroutine get_block_layout

   subroutine initialize(self, tree, verbose)
   !< Initialize maps.
   class(maps_object), intent(inout)        :: self     !< The maps.
   type(tree_object),  intent(inout) :: tree !< Tree (sibling realm component, threaded in).
   logical,            intent(in), optional :: verbose  !< Trigger verbose output.
   logical                                  :: verbose_ !< Trigger verbose output, local variable.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('maps_object%initialize start')
   if (.not.tree%is_initialized_) &
      call mpih%error_stop(': maps_object%initialize: tree is not initialized')
   select case(tree%ratio)
   case(2_I4P)
      self%refine_ratio = [2_I4P, 1_I4P, 1_I4P]
   case(4_I4P)
      self%refine_ratio = [2_I4P, 2_I4P, 1_I4P]
   case default
      self%refine_ratio = 2_I4P
   endselect
   allocate(self%comm_map_n_send(0:mpih%procs_number-1))
   allocate(self%comm_map_n_recv(0:mpih%procs_number-1))
   allocate(self%comm_map_send_ptr(0:mpih%procs_number))
   allocate(self%comm_map_recv_ptr(0:mpih%procs_number))
   self%comm_map_n_send = 0_I4P
   self%comm_map_n_recv = 0_I4P
   self%comm_map_send_ptr = 0_I4P
   self%comm_map_recv_ptr = 0_I4P
   allocate(self%comm_map_n_send_ghost(0:mpih%procs_number-1))
   allocate(self%comm_map_n_recv_ghost(0:mpih%procs_number-1))
   allocate(self%comm_map_send_ptr_ghost(0:mpih%procs_number))
   allocate(self%comm_map_recv_ptr_ghost(0:mpih%procs_number))
   call self%make_comm_local_maps(tree=tree)
   self%is_initialized_ = .true.
   if (verbose_) call mpih%print_message('maps_object%initialize finish')
   endsubroutine initialize

   subroutine make_comm_local_maps(self, tree)
   !< Make communication/local maps.
   !<```
   !<   comm_map_send     = [ 17, 511, 92, 3, 54, 56, 11, 12...] (block index).
   !<                          |   |       |  ||       |
   !<   comm_map_send_ptr = [  0,  1,  3,  4,  4, 6, (8)]        (pointer to comm_map_send)
   !<   comm_map_recv     = [ 23, 4, 51, 69, 145, 2, 72, 16, 6]  (block index).
   !<                         |       |  ||          |       |
   !<   comm_map_recv_prt = [ 0,  2,  3,  3,  6, 8, (9)]         (pointer to comm_map_recv)
   !<```
   class(maps_object), intent(inout) :: self                 !< The maps.
   type(tree_object),  intent(inout) :: tree !< Tree (sibling realm component, threaded in).
   type(tree_node_object), pointer   :: node_ptr             !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I8P), allocatable         :: codes_sorted(:)      !< List of (sorted) codes.
   integer(I4P), allocatable         :: comm_map_send_ctr(:) !< Communication map, counters in list to send [procs_number+1].
   integer(I4P), allocatable         :: comm_map_recv_ctr(:) !< Communication map, counters in list to recv [procs_number+1].
   integer(I8P)                      :: my_nodes_number      !< Number of my nodes.
   integer(I4P)                      :: n_send               !< Number of nodes that I have to send.
   integer(I4P)                      :: n_recv               !< Number of nodes that I have to receive.
   integer(I4P)                      :: n_keep               !< Number of nodes that I have to keep.
   integer(I8P)                      :: c, l                 !< Counter.
   integer(I4P)                      :: p                    !< Counter.

   call mpih%print_message('maps_object%make_comm_local_maps start')
   ! initialize communication maps
   self%comm_map_n_send = 0_I4P
   self%comm_map_n_recv = 0_I4P
   if (allocated(self%comm_map_send)) deallocate(self%comm_map_send)
   if (allocated(self%comm_map_recv)) deallocate(self%comm_map_recv)
   if (allocated(self%local_map    )) deallocate(self%local_map    )

   ! compute the number of blocks to send/receive
   my_nodes_number = 0_I8P
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      if (node_ptr%myrank==mpih%myrank) my_nodes_number = my_nodes_number + 1_I8P
      ! a node of mine without a target rank (`myrank_new` keeps its default, -1) would index comm_map_n_send(-1)
      ! (issue #171): every path that builds a tree sets it (mpi_redistribute, load_nodes), so this is a broken tree
      if (node_ptr%myrank==mpih%myrank .and. node_ptr%myrank_new < 0_I4P) &
         call mpih%error_stop(msg=': maps_object%make_comm_local_maps: node '//trim(str(node_ptr%code))// &
                                  ' of rank '//trim(str(node_ptr%myrank, .true.))//' has no target rank (myrank_new '// &
                                  trim(str(node_ptr%myrank_new))//'); the tree was built without mpi_redistribute')
      if     (is_node_to_send(n=node_ptr)) then
         ! I have this node that must be sent to node_ptr%myrank_new
         self%comm_map_n_send(node_ptr%myrank_new) = self%comm_map_n_send(node_ptr%myrank_new) + 1
      elseif (is_node_to_receive(n=node_ptr)) then
         ! node_ptr%rank has this node that must be sent to me
         self%comm_map_n_recv(node_ptr%myrank) = self%comm_map_n_recv(node_ptr%myrank) + 1
      endif
   enddo
   n_send = sum(self%comm_map_n_send, dim=1)
   n_recv = sum(self%comm_map_n_recv, dim=1)
   n_keep = my_nodes_number - n_send
   self%my_nodes_number = n_keep + n_recv
   self%recv_nodes_number = n_recv
   self%send_nodes_number = n_send
   if (n_keep > 0_I4P) allocate(self%local_map(n_keep,2))

   ! allocate communications maps
   if (n_send>0_I4P) then
      allocate(self%comm_map_send(n_send))
      self%comm_map_send = 0_I8P
   endif
   if (n_recv>0_I4P) then
      allocate(self%comm_map_recv(n_recv))
      self%comm_map_recv = 0_I8P
   endif

   ! compute communication maps pointers/counters
   self%comm_map_send_ptr = 0_I4P
   self%comm_map_recv_ptr = 0_I4P
   do p=1, mpih%procs_number
      self%comm_map_send_ptr(p) = self%comm_map_send_ptr(p-1) + self%comm_map_n_send(p-1)
      self%comm_map_recv_ptr(p) = self%comm_map_recv_ptr(p-1) + self%comm_map_n_recv(p-1)
   enddo
   comm_map_send_ctr = self%comm_map_send_ptr
   comm_map_recv_ctr = self%comm_map_recv_ptr

   ! populate communication maps
   codes_sorted = tree%codes() ! sorted list of Morton codes
   ! send map
   if (n_send>0_I4P) then
      do c=1, size(codes_sorted, dim=1) ! sort blocks in Morton order
         node_ptr => tree%node(code=codes_sorted(c))
         if (is_node_to_send(n=node_ptr)) then
            self%comm_map_send(comm_map_send_ctr(node_ptr%myrank_new)+1) = node_ptr%block_index
            comm_map_send_ctr(node_ptr%myrank_new) = comm_map_send_ctr(node_ptr%myrank_new) + 1
         endif
      enddo
   endif
   ! receive map
   if (n_recv>0_I4P) then
      do c=1, size(codes_sorted, dim=1) ! sort blocks in Morton order
         node_ptr => tree%node(code=codes_sorted(c))
         if (is_node_to_receive(n=node_ptr)) then
            self%comm_map_recv(comm_map_recv_ctr(node_ptr%myrank)+1) = node_ptr%block_index_new
            comm_map_recv_ctr(node_ptr%myrank) = comm_map_recv_ctr(node_ptr%myrank) + 1
         endif
      enddo
   endif
   ! local maps
   if (n_keep > 0_I4P) then
      l = 0
      do c=1, size(codes_sorted, dim=1) ! sort blocks in Morton order
         node_ptr => tree%node(code=codes_sorted(c))
         if (is_node_to_keep(n=node_ptr)) then
            l = l + 1
            self%local_map(l,1) = node_ptr%block_index_new
            self%local_map(l,2) = node_ptr%block_index
         endif
      enddo
   endif

   ! update tree blocks coordinates
   call tree%update_blocks_coordinates(my_nodes_number=self%my_nodes_number)
   call mpih%print_message('maps_object%make_comm_local_maps finish')
   contains
      function is_node_to_keep(n)
      !< Check if node `n` must be kept.
      type(tree_node_object), intent(in), pointer :: n               !< Pointer to current node.
      logical                                     :: is_node_to_keep !< Check result.

      is_node_to_keep = ((mpih%myrank == n%myrank).and.(n%myrank == n%myrank_new))
      endfunction is_node_to_keep

      function is_node_to_send(n)
      !< Check if node `n` must be sent.
      type(tree_node_object), intent(in), pointer :: n               !< Pointer to current node.
      logical                                     :: is_node_to_send !< Check result.

      is_node_to_send = ((mpih%myrank == n%myrank).and.(n%myrank /= n%myrank_new))
      endfunction is_node_to_send

      function is_node_to_receive(n)
      !< Check if node `n` must be received.
      type(tree_node_object), intent(in), pointer :: n                  !< Pointer to current node.
      logical                                     :: is_node_to_receive !< Check result.

      is_node_to_receive = ((mpih%myrank == n%myrank_new).and.(n%myrank /= n%myrank_new))
      endfunction is_node_to_receive
   endsubroutine make_comm_local_maps

   subroutine make_comm_local_maps_ghost(self, tree, grid, nv)
   !< Make communication/local maps of ghost cells.
   class(maps_object), intent(inout) :: self !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),       intent(in)    :: nv   !< Number of field variables.

   call mpih%print_message('maps_object%make_comm_local_maps_ghost start')
   call self%alloc_comm_local_maps_ghost(tree=tree, grid=grid, nv=nv)
   call self%populate_comm_local_maps_ghost(tree=tree, grid=grid)
   self%seam_restriction_fallbacks = 0_I4P
   call self%make_local_map_ghost_cell(nijk=[grid%ni, grid%nj, grid%nk], ngc=grid%ngc)
   call self%make_comm_map_recv_ghost_cell(nv=nv, nijk=[grid%ni, grid%nj, grid%nk], ngc=grid%ngc)
   call self%make_comm_map_send_ghost_cell(nv=nv, nijk=[grid%ni, grid%nj, grid%nk], ngc=grid%ngc)
   if (self%seam_restriction /= SEAM_RESTRICT_MEAN) &
      call mpih%print_message('maps_object: '//trim(merge('lagrange6', 'weno6    ', self%seam_restriction /= &
                              SEAM_RESTRICT_WENO6))//' restriction, '//trim(str(self%seam_restriction_fallbacks))// &
                              ' rows keep the mean (fine pair outside the donor block)')
   self%ghost_maps_build = self%ghost_maps_build + 1_I4P
   call mpih%print_message('maps_object%make_comm_local_maps_ghost finish')
   endsubroutine make_comm_local_maps_ghost

   subroutine mpi_gather_nodes_data(self, tree, node_member)
   !< Gather nodes data status between MPI processes.
   class(maps_object), intent(inout) :: self           !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   character(*),       intent(in)    :: node_member    !< Node member to be shared.
   type(tree_node_object), pointer   :: node_ptr       !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I8P), allocatable         :: send_buffer(:) !< Send buffer nodes data.
   integer(I8P), allocatable         :: recv_buffer(:) !< Recv buffer nodes data.
   integer(I4P), allocatable         :: recv_count(:)  !< Number of nodes that are received from each process.
   integer(I4P), allocatable         :: disp_count(:)  !< Displacement of nodes that are received from each process.
   integer(I8P)                      :: n, p           !< Counter.

   allocate(send_buffer(self%my_nodes_number   * 2)) ! [Morton code, refinement_needed]
   allocate(recv_buffer(tree%nodes_number * 2)) ! [Morton code, refinement_needed]
   allocate(recv_count(0:mpih%procs_number - 1))
   allocate(disp_count(0:mpih%procs_number - 1))
   ! populating receive counters and send buffer
   recv_count = 0_I4P
   n = 0_I8P
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      recv_count(node_ptr%myrank) = recv_count(node_ptr%myrank) + 2
      if (mpih%myrank == node_ptr%myrank) then
         n = n + 1
         send_buffer(n) = node_ptr%code
         n = n + 1
         select case(trim(node_member))
         case('refinement_needed')
            send_buffer(n) = node_ptr%refinement_needed
         case('block_index')
            send_buffer(n) = node_ptr%block_index
         endselect
      endif
   enddo
   ! computing displacement counts
   disp_count = 0_I4P
   do p=1, mpih%procs_number - 1
      disp_count(p) = disp_count(p-1) + recv_count(p-1)
   enddo

   call MPI_ALLGATHERV(send_buffer, self%my_nodes_number * 2, MPI_INTEGER8, &
                       recv_buffer, recv_count, disp_count, MPI_INTEGER8, MPI_COMM_WORLD, mpih%error)

   ! update nodes data
   do n=1, tree%nodes_number*2, 2
      node_ptr => tree%node(code=recv_buffer(n))
      select case(trim(node_member))
      case('refinement_needed')
         node_ptr%refinement_needed = int(recv_buffer(n+1), I4P)
      case('block_index')
         node_ptr%block_index = recv_buffer(n+1)
      endselect
   enddo
   endsubroutine mpi_gather_nodes_data

   subroutine save_local_map(self, file_name)
   !< Save local map.
   class(maps_object), intent(in)  :: self      !< The maps.
   character(*),       intent(in)  :: file_name !< Output file name.
   integer(I4P)                    :: file_unit !< Output file unit.
   integer(I4P)                    :: i1        !< Counter.

   if (allocated(self%local_map_ghost)) then
      open(newunit=file_unit, file=trim(adjustl(file_name)), form='FORMATTED')
      do i1=lbound(self%local_map_ghost, dim=1), ubound(self%local_map_ghost, dim=1)
         write(unit=file_unit, fmt='(13(I6,1X))') self%local_map_ghost(i1, :)
      enddo
      close(file_unit)
   endif
   endsubroutine save_local_map

   subroutine make_local_maps_bc(self, tree, grid, verbose)
   !< Make local maps of boundary conditions.
   class(maps_object), intent(inout)        :: self                   !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   logical,            intent(in), optional :: verbose                !< Flag to activate verbose mode.
   logical                                  :: verbose_               !< Flag to activate verbose mode, local var.
   type(tree_node_object), pointer          :: node_ptr               !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I4P)                             :: neighbor_type          !< Neighbors type.
   integer(I4P)                             :: neighbor_bc_fec        !< Neighbors fec for BC.
   integer(I4P)                             :: fec                    !< Counter.
   integer(I8P)                             :: ijk_min_max_delta(1:9) !< IJK min/max/delta.
   integer(I4P)                             :: fec_bc_faces_number    !< BC faces number.
   integer(I4P)                             :: fec_bc_edges_number    !< BC edges number.
   integer(I4P)                             :: fec_bc_corners_number  !< BC corners number.
   integer(I4P)                             :: fec_bc_type            !< BC type.
   integer(I4P), allocatable                :: c_crown(:), c          !< Counter.
   integer(I4P)                             :: crown                  !< Crown layer counter.
   integer(I4P)                             :: nijk(3)                !< Cells of a block along each axis.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('maps_object%make_local_maps_bc start')

   ! find faces/edges/cornes BC
   if (allocated(self%local_map_bc_face))   deallocate(self%local_map_bc_face)
   if (allocated(self%local_map_bc_edge))   deallocate(self%local_map_bc_edge)
   if (allocated(self%local_map_bc_corner)) deallocate(self%local_map_bc_corner)
   call self%count_bc_numbers(tree=tree, fec_bc_faces_number=fec_bc_faces_number, &
                              fec_bc_edges_number=fec_bc_edges_number, &
                              fec_bc_corners_number=fec_bc_corners_number)
   ! allocate BC arrays
   if (fec_bc_faces_number > 0.or.fec_bc_edges_number > 0.or.fec_bc_corners_number > 0) then
      if (fec_bc_faces_number > 0)   allocate(self%local_map_bc_face(fec_bc_faces_number, 12))
      if (fec_bc_edges_number > 0)   allocate(self%local_map_bc_edge(fec_bc_edges_number, 12))
      if (fec_bc_corners_number > 0) allocate(self%local_map_bc_corner(fec_bc_corners_number, 12))
      fec_bc_faces_number = 0_I4P
      fec_bc_edges_number = 0_I4P
      fec_bc_corners_number = 0_I4P
      iter%b = 1_I4P ; iter%p => null()
      do while(tree%loop(iter, node_ptr=node_ptr))
         if (node_ptr%myrank==mpih%myrank) then
            do fec=1, 26
               neighbor_type   = node_ptr%neighbor(fec)%ntype
               neighbor_bc_fec = node_ptr%neighbor(fec)%bc_fec
               if (neighbor_type == NODE_BOUNDARY_CONDITION) then
                  fec_bc_type = grid%fec_bc_type(fec=neighbor_bc_fec)
                  ijk_min_max_delta = self%ijk_mmd(grid=grid, fec=fec, neighbor_bc_fec=neighbor_bc_fec)
                  if (fec<=6) then
                     fec_bc_faces_number = fec_bc_faces_number + 1_I4P
                     call set_local_map_bc(fec=fec_bc_faces_number,                  &
                                           block_index=node_ptr%block_index,         &
                                           neighbor_bc_fec=int(neighbor_bc_fec,I8P), &
                                           ijk_min_max_delta=ijk_min_max_delta,      &
                                           fec_bc_type=int(fec_bc_type,I8P),         &
                                           local_map_bc=self%local_map_bc_face)
                  endif
                  if (fec>=7.and.fec<=18) then
                     fec_bc_edges_number = fec_bc_edges_number + 1_I4P
                     call set_local_map_bc(fec=fec_bc_edges_number,                  &
                                           block_index=node_ptr%block_index,         &
                                           neighbor_bc_fec=int(neighbor_bc_fec,I8P), &
                                           ijk_min_max_delta=ijk_min_max_delta,      &
                                           fec_bc_type=int(fec_bc_type,I8P),         &
                                           local_map_bc=self%local_map_bc_edge)
                  endif
                  if (fec>=19) then
                     fec_bc_corners_number = fec_bc_corners_number + 1_I4P
                     call set_local_map_bc(fec=fec_bc_corners_number,                &
                                           block_index=node_ptr%block_index,         &
                                           neighbor_bc_fec=int(neighbor_bc_fec,I8P), &
                                           ijk_min_max_delta=ijk_min_max_delta,      &
                                           fec_bc_type=int(fec_bc_type,I8P),         &
                                           local_map_bc=self%local_map_bc_corner)
                  endif
               endif
            enddo
         endif
      enddo
   endif
   ! put faces/edges/corners arrays into crowns one
   if (allocated(self%local_map_bc_crown)) deallocate(self%local_map_bc_crown)
   if (allocated(self%local_map_bc_face).or.allocated(self%local_map_bc_edge).or.allocated(self%local_map_bc_corner)) then
      ! issue #146: no row for a ghost cell beyond a null axis (`[grid] null_x/y/z`): no flux crosses that axis and no
      ! result depends on those ghosts (a few kernels read them with weight 0), and on a 2-D block they were 21x the
      ! boundary rows of the other faces, refilled at every stage; the cells keep whatever (finite) values they held
      nijk = [grid%ni, grid%nj, grid%nk]
      c = 0
      if (allocated(self%local_map_bc_face  )) c = c + bc_cells_number(local_map_bc=self%local_map_bc_face,   &
                                                                       null=grid%null_xyz, nijk=nijk)
      if (allocated(self%local_map_bc_edge  )) c = c + bc_cells_number(local_map_bc=self%local_map_bc_edge,   &
                                                                       null=grid%null_xyz, nijk=nijk)
      if (allocated(self%local_map_bc_corner)) c = c + bc_cells_number(local_map_bc=self%local_map_bc_corner, &
                                                                       null=grid%null_xyz, nijk=nijk)
      ! no row left (every boundary cell beyond a null axis, e.g. periodic x and y of a 2-D block): the crown stays
      ! unallocated, the "no rows" of every consumer, as on an all-periodic domain (a zero-row crown made the FNL
      ! device copy fail, `dev_assign_to_device`)
      if (c > 0) then
         allocate(self%local_map_bc_crown(1:c,1:9,1:grid%ngc))
         allocate(c_crown(1:grid%ngc))
         self%local_map_bc_crown = -1
         c_crown = 1
         if (allocated(self%local_map_bc_face  )) call populate_local_map_bc_crown(local_map_bc=self%local_map_bc_face,        &
                                                                                   local_map_bc_crown=self%local_map_bc_crown, &
                                                                                   c_crown=c_crown, null=grid%null_xyz,       &
                                                                                   nijk=nijk)
         if (allocated(self%local_map_bc_edge  )) call populate_local_map_bc_crown(local_map_bc=self%local_map_bc_edge,        &
                                                                                   local_map_bc_crown=self%local_map_bc_crown, &
                                                                                   c_crown=c_crown, null=grid%null_xyz,       &
                                                                                   nijk=nijk)
         if (allocated(self%local_map_bc_corner)) call populate_local_map_bc_crown(local_map_bc=self%local_map_bc_corner,      &
                                                                                   local_map_bc_crown=self%local_map_bc_crown, &
                                                                                   c_crown=c_crown, null=grid%null_xyz,       &
                                                                                   nijk=nijk)
         deallocate(c_crown)
         ! issue #110: the face rows of an inter-realm seam face keep BC_SEAM through every rebuild (a runtime regrid
         ! rebuilds the crown before the forest rebuilds the seams), so no boundary condition overwrites the seam ghosts in
         ! between; `seam_face` is set by the forest, and is all false when the crown is first built, at initialisation
         if (any(self%seam_face)) then
            do crown=1, grid%ngc
               do c=1, size(self%local_map_bc_crown, dim=1)
                  if (self%local_map_bc_crown(c,1,crown) <= 0_I8P) cycle
                  fec = int(self%local_map_bc_crown(c,9,crown), I4P)
                  if (fec < 1 .or. fec > 6) cycle
                  if (self%seam_face(fec)) self%local_map_bc_crown(c,8,crown) = int(BC_SEAM, I8P)
               enddo
            enddo
         endif
      endif
   endif
   if (verbose_) call mpih%print_message('tree_object%make_local_maps_bc finish')
   endsubroutine make_local_maps_bc

   ! private methods
   subroutine alloc_comm_local_maps_ghost(self, tree, grid, nv)
   !< Allocate communication/local maps of ghost cells, `local_map_ghost, comm_map_send_ghost, comm_map_recv_ghost`.
   class(maps_object), intent(inout) :: self             !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),       intent(in)    :: nv               !< Number of field variables.
   type(tree_node_object), pointer   :: node_ptr         !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I8P), allocatable         :: neighbor(:)      !< List of code neighbors.
   type(tree_node_object), pointer   :: neigh            !< Pointer to node neighbor.
   integer(I4P)                      :: neighbor_type    !< Neighbors type.
   integer(I4P)                      :: my_fec_number    !< Number of faces/edges/corners ghost cells locally exchanged.
   integer(I4P)                      :: recv_fec_number  !< Number of faces/edges/corners ghost cells externally received.
   integer(I4P)                      :: send_fec_number  !< Number of faces/edges/corners ghost cells externally sent.
   integer(I4P)                      :: fec, n, p        !< Counter.
   integer(I4P)                      :: weight_reduction !< Neighbor weight reduction for send/recv at different level.

   if (allocated(self%local_map_ghost    )) deallocate(self%local_map_ghost    )
   if (allocated(self%comm_map_send_ghost)) deallocate(self%comm_map_send_ghost)
   if (allocated(self%comm_map_recv_ghost)) deallocate(self%comm_map_recv_ghost)
   my_fec_number = 0
   recv_fec_number = 0
   send_fec_number = 0
   self%comm_map_n_recv_ghost = 0
   self%comm_map_n_send_ghost = 0
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      do fec=1, 26
         ! the tangential axes the tree refines halve the ghost slab of a finer neighbour (issue #46)
         weight_reduction = 2 ** count(FEC_TO_DELTA(:, fec)==0_I4P .and. self%refine_ratio==2_I4P, dim=1)
         if (allocated(node_ptr%neighbor(fec)%codes)) then
            neighbor      = node_ptr%neighbor(fec)%codes
            neighbor_type = node_ptr%neighbor(fec)%ntype
            if (neighbor_type /= NODE_BOUNDARY_CONDITION) then
               do n=1, size(neighbor, dim=1)
                  neigh => tree%node(code=neighbor(n))
                  if (.not.associated(neigh)) then
                     call mpih%print_message(msg=': error neighbor n='//trim(str(n))//&
                                                      ' of neighbors='//trim(str(neighbor))//' not associated')
                  endif
                  if     ((mpih%myrank == neigh%myrank).and.(mpih%myrank == node_ptr%myrank)) then
                     my_fec_number = my_fec_number + 1
                  elseif ((mpih%myrank /= neigh%myrank).and.(mpih%myrank == node_ptr%myrank)) then
                     ! when receiving from same or less refined than me the size of the message is full, when receiving from
                     ! more refined the message is an averaged portion (reduced size)
                     recv_fec_number = recv_fec_number + 1
                     if (neighbor_type==NODE_MORE_REFINED) then
                        self%comm_map_n_recv_ghost(neigh%myrank) = self%comm_map_n_recv_ghost(neigh%myrank) + &
                                                                   grid%weight_neighbor(fec)/ weight_reduction
                     else
                        self%comm_map_n_recv_ghost(neigh%myrank) = self%comm_map_n_recv_ghost(neigh%myrank) + &
                                                                   grid%weight_neighbor(fec)
                     endif
                  elseif ((mpih%myrank == neigh%myrank).and.(mpih%myrank /= node_ptr%myrank)) then
                     ! when sending to same or more refined than me the size of the message is full, when sending to less
                     ! refined the message is an averaged portion (reduced size)
                     send_fec_number = send_fec_number + 1
                     if (neighbor_type==NODE_MORE_REFINED) then
                        self%comm_map_n_send_ghost(node_ptr%myrank) = self%comm_map_n_send_ghost(node_ptr%myrank) + &
                                                                      grid%weight_neighbor(fec)/ weight_reduction
                     else
                        self%comm_map_n_send_ghost(node_ptr%myrank) = self%comm_map_n_send_ghost(node_ptr%myrank) + &
                                                                      grid%weight_neighbor(fec)
                     endif
                  endif
               enddo
            endif
         endif
      enddo
   enddo
   ! create pointer for each process in the send/recv buffers
   self%comm_map_send_ptr_ghost = 0_I4P
   self%comm_map_recv_ptr_ghost = 0_I4P
   do p=1, mpih%procs_number
      self%comm_map_send_ptr_ghost(p) = self%comm_map_send_ptr_ghost(p-1) + self%comm_map_n_send_ghost(p-1)
      self%comm_map_recv_ptr_ghost(p) = self%comm_map_recv_ptr_ghost(p-1) + self%comm_map_n_recv_ghost(p-1)
   enddo
   ! allocate maps
   if (my_fec_number>0  ) allocate(self%local_map_ghost(    1:my_fec_number,  1:13))
   if (send_fec_number>0) allocate(self%comm_map_send_ghost(1:send_fec_number,1:15))
   if (recv_fec_number>0) allocate(self%comm_map_recv_ghost(1:recv_fec_number,1:15))
   ! mpi buffers
   ! Allocate only when there is something to exchange: on a single rank
   ! (or any rank with no neighbours) the ghost counts sum to zero, and a
   ! zero-size buffer must not be allocated — it would later be offloaded
   ! to the device and fault. Leaving it unallocated is the correct
   ! "nothing to exchange" state, which the FNL copy layer skips.
   if (allocated(self%send_buffer_ghost)) deallocate(self%send_buffer_ghost)
   if (sum(self%comm_map_n_send_ghost, dim=1) > 0) &
      allocate(self%send_buffer_ghost(1:sum(self%comm_map_n_send_ghost, dim=1)*nv))
   if (allocated(self%recv_buffer_ghost)) deallocate(self%recv_buffer_ghost)
   if (sum(self%comm_map_n_recv_ghost, dim=1) > 0) &
      allocate(self%recv_buffer_ghost(1:sum(self%comm_map_n_recv_ghost, dim=1)*nv))
   endsubroutine alloc_comm_local_maps_ghost

   subroutine count_bc_numbers(self, tree, fec_bc_faces_number, fec_bc_edges_number, fec_bc_corners_number)
   !< Count faces/edges/corners BC numbers.
   class(maps_object), intent(inout) :: self                   !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   integer(I4P),       intent(out)   :: fec_bc_faces_number    !< BC faces number.
   integer(I4P),       intent(out)   :: fec_bc_edges_number    !< BC edges number.
   integer(I4P),       intent(out)   :: fec_bc_corners_number  !< BC corners number.
   type(tree_node_object), pointer   :: node_ptr               !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I4P)                      :: fec                    !< Counter.

   fec_bc_faces_number = 0_I4P
   fec_bc_edges_number = 0_I4P
   fec_bc_corners_number = 0_I4P
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      if (node_ptr%myrank==mpih%myrank) then
         do fec=1, 26
            if (node_ptr%neighbor(fec)%ntype == NODE_BOUNDARY_CONDITION) then
               if (fec<=6)             fec_bc_faces_number   = fec_bc_faces_number   + 1_I4P
               if (fec>=7.and.fec<=18) fec_bc_edges_number   = fec_bc_edges_number   + 1_I4P
               if (fec>=19)            fec_bc_corners_number = fec_bc_corners_number + 1_I4P
            endif
         enddo
      endif
   enddo
   endsubroutine count_bc_numbers

   subroutine make_comm_map_recv_ghost_cell(self, nv, nijk, ngc)
   !< Make communication receive map of ghost cells in cell order.
   !<
   !< Coarse->fine octant clipping (issue #21 N3.5): out-of-slab octants of
   !< the widened donor range are skipped WITHOUT advancing `recv_ctr` — the
   !< sender applies the identical predicate on the identical walk order, so
   !< the packed buffer holds kept octants only and positions stay in lockstep.
   class(maps_object), intent(inout) :: self               !< The maps.
   integer(I4P),       intent(in)    :: nv                 !< Number of field variables.
   integer(I4P),       intent(in)    :: nijk(1:3)          !< Block interior cell counts [ni,nj,nk].
   integer(I4P),       intent(in)    :: ngc                !< Ghost cells number (octant clip bound).
   integer(I4P)                      :: i, j, k, c, f, v   !< Counter.
   integer(I4P)                      :: iii, jjj, kkk      !< Counter.
   integer(I4P)                      :: ic, jc, kc         !< Counter.
   integer(I4P)                      :: portion            !< Portion of fec updated (0=>whole fec).
   integer(I4P)                      :: b_recv             !< Index of receiving block.
   integer(I4P)                      :: imin               !< Lower limit of i indexes.
   integer(I4P)                      :: jmin               !< Lower limit of j indexes.
   integer(I4P)                      :: kmin               !< Lower limit of j indexes.
   integer(I4P)                      :: imax               !< Upper limit of i indexes.
   integer(I4P)                      :: jmax               !< Upper limit of j indexes.
   integer(I4P)                      :: kmax               !< Upper limit of k indexes.
   integer(I4P)                      :: idelta             !< Delta offset for ghost-inner cells of i.
   integer(I4P)                      :: jdelta             !< Delta offset for ghost-inner cells of j.
   integer(I4P)                      :: kdelta             !< Delta offset for ghost-inner cells of k.
   integer(I4P)                      :: recv_ptr, recv_ctr !< Counter.
   integer(I4P)                      :: r(1:3)             !< Refinement ratio per axis (1 on an unrefined axis, #46).

   r = self%refine_ratio
   if (allocated(self%comm_map_recv_ghost)) self%comm_map_recv_ghost(:,15) = self%comm_map_recv_ghost(:,15) * nv
   if (allocated(self%comm_map_recv_ptr_ghost)) self%comm_map_recv_ptr_ghost = self%comm_map_recv_ptr_ghost * nv
   if (allocated(self%comm_map_recv_ghost_cell)) deallocate(self%comm_map_recv_ghost_cell)
   if (allocated(self%comm_map_recv_ghost)) then
      c = 0
      do f=1, size(self%comm_map_recv_ghost, dim=1)
         portion = self%comm_map_recv_ghost(f, 5 )
         imin    = self%comm_map_recv_ghost(f, 6 )
         jmin    = self%comm_map_recv_ghost(f, 7 )
         kmin    = self%comm_map_recv_ghost(f, 8 )
         imax    = self%comm_map_recv_ghost(f, 9 )
         jmax    = self%comm_map_recv_ghost(f, 10)
         kmax    = self%comm_map_recv_ghost(f, 11)
         if (portion>=0_I4P) then
            ! receiving from a block at the same level or finer than me
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     c = c + 1
                  enddo
               enddo
            enddo
         else
            ! receiving from a block coarser than me
            idelta = self%comm_map_recv_ghost(f, 12)
            jdelta = self%comm_map_recv_ghost(f, 13)
            kdelta = self%comm_map_recv_ghost(f, 14)
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        c = c + 1
                     enddo ; enddo ; enddo
                  enddo
               enddo
            enddo
         endif
      enddo

      ! Nv variables map
      allocate(self%comm_map_recv_ghost_cell(1:c*nv,1:6))
      c = 1
      do f=1, size(self%comm_map_recv_ghost, dim=1)
         b_recv   = self%comm_map_recv_ghost(f, 1 )
         portion  = self%comm_map_recv_ghost(f, 5 )
         imin     = self%comm_map_recv_ghost(f, 6 )
         jmin     = self%comm_map_recv_ghost(f, 7 )
         kmin     = self%comm_map_recv_ghost(f, 8 )
         imax     = self%comm_map_recv_ghost(f, 9 )
         jmax     = self%comm_map_recv_ghost(f, 10)
         kmax     = self%comm_map_recv_ghost(f, 11)
         idelta   = self%comm_map_recv_ghost(f, 12)
         jdelta   = self%comm_map_recv_ghost(f, 13)
         kdelta   = self%comm_map_recv_ghost(f, 14)
         recv_ptr = self%comm_map_recv_ghost(f, 15)
         if (portion>=0_I4P) then
            recv_ctr = 1
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     do v=1, nv
                        self%comm_map_recv_ghost_cell(c, 1 ) = recv_ptr + recv_ctr
                        self%comm_map_recv_ghost_cell(c,2:6) = [b_recv,i,j,k,v]
                        recv_ctr = recv_ctr + 1
                        c = c + 1
                     enddo
                  enddo
               enddo
            enddo
         else
            ! receiving from a block coarser than me
            recv_ctr = 1
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        do v=1, nv
                           self%comm_map_recv_ghost_cell(c, 1 ) = recv_ptr + recv_ctr
                           self%comm_map_recv_ghost_cell(c,2:6) = [b_recv,iii+ic,jjj+jc,kkk+kc,v]
                           recv_ctr = recv_ctr + 1
                           c = c + 1
                        enddo
                     enddo ; enddo ; enddo
                  enddo
               enddo
            enddo
         endif
      enddo
      ! Issue #22 F1: last-writer-wins made explicit (see make_local_map_ghost_cell);
      ! superseded rows simply leave their buffer slots unread — the sender-side
      ! packing and buffer layout are untouched, so cross-rank lockstep is preserved.
      call dedupe_last_writer(map=self%comm_map_recv_ghost_cell, cb=2, ci=3, cj=4, ck=5, stride=nv, ngc=ngc)
   endif
   endsubroutine make_comm_map_recv_ghost_cell

   subroutine make_comm_map_send_ghost_cell(self, nv, nijk, ngc)
   !< Make communication send map of ghost cells in cell order.
   !<
   !< Column 8 (issue #21 N1) carries the packed coarse->fine interpolation
   !< metadata (octant sub-position + shifted anchor positions, see
   !< `seam_meta_pack`) on "sending to finer" rows; 0 elsewhere. Pack-side
   !< interpolation (G5): the donor rank owns footprint and metadata; the
   !< recv map stays a plain buffer unpack. Consumers gate on the flag
   !< column (7), never on the metadata value.
   !<
   !< Coarse->fine octant clipping (issue #21 N3.5): the "sending to finer"
   !< ranges are in the RECEIVER's frame (fec/portion of the receiver, see
   !< populate_comm_local_maps_ghost), so the sender evaluates the receiver's
   !< fine index `2*i + delta + c` and skips out-of-slab octants with the
   !< identical predicate and walk order as the receive side — buffer
   !< positions stay in lockstep without shipping discarded values.
   class(maps_object), intent(inout) :: self                !< The maps.
   integer(I4P),       intent(in)    :: nv                  !< Number of field variables.
   integer(I4P),       intent(in)    :: nijk(1:3)           !< Block interior cell counts [ni,nj,nk].
   integer(I4P),       intent(in)    :: ngc                 !< Ghost cells number (octant clip bound).
   integer(I4P)                      :: i, j, k, c, f, v, n !< Counter.
   integer(I4P)                      :: iii, jjj, kkk       !< Counter.
   integer(I4P)                      :: ic, jc, kc          !< Counter.
   integer(I4P)                      :: sub(1:3)            !< Octant sub-position per direction.
   integer(I4P)                      :: p4(1:3)             !< Tricubic anchor position per direction.
   integer(I4P)                      :: p3(1:3)             !< Compatible anchor position per direction.
   integer(I4P)                      :: p6(1:3)             !< Quintic anchor position per direction.
   integer(I4P)                      :: d, meta             !< Direction counter, packed metadata.
   integer(I4P)                      :: anchor(1:3)         !< Donor anchor cell per direction.
   integer(I4P)                      :: portion             !< Portion of fec updated (0=>whole fec).
   integer(I4P)                      :: b_send              !< Index of sending block.
   integer(I4P)                      :: imin                !< Lower limit of i indexes.
   integer(I4P)                      :: jmin                !< Lower limit of j indexes.
   integer(I4P)                      :: kmin                !< Lower limit of j indexes.
   integer(I4P)                      :: imax                !< Upper limit of i indexes.
   integer(I4P)                      :: jmax                !< Upper limit of j indexes.
   integer(I4P)                      :: kmax                !< Upper limit of k indexes.
   integer(I4P)                      :: idelta              !< Delta offset for ghost-inner cells of i.
   integer(I4P)                      :: jdelta              !< Delta offset for ghost-inner cells of j.
   integer(I4P)                      :: kdelta              !< Delta offset for ghost-inner cells of k.
   integer(I4P)                      :: send_ptr, send_ctr  !< Counter.
   integer(I4P)                      :: r(1:3)              !< Refinement ratio per axis (1 on an unrefined axis, #46).

   r = self%refine_ratio
   if (allocated(self%comm_map_send_ghost)) self%comm_map_send_ghost(:,15) = self%comm_map_send_ghost(:,15) * nv
   if (allocated(self%comm_map_send_ptr_ghost)) self%comm_map_send_ptr_ghost = self%comm_map_send_ptr_ghost * nv
   if (allocated(self%comm_map_send_ghost_cell)) deallocate(self%comm_map_send_ghost_cell)
   if (allocated(self%comm_map_send_ghost)) then
      c = 0
      do f=1, size(self%comm_map_send_ghost, dim=1)
         portion = self%comm_map_send_ghost(f, 5 )
         imin    = self%comm_map_send_ghost(f, 6 )
         jmin    = self%comm_map_send_ghost(f, 7 )
         kmin    = self%comm_map_send_ghost(f, 8 )
         imax    = self%comm_map_send_ghost(f, 9 )
         jmax    = self%comm_map_send_ghost(f, 10)
         kmax    = self%comm_map_send_ghost(f, 11)
         if (portion>=0_I4P) then
            ! sending to a block at my level or to a block coarser than me
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     c = c + 1
                  enddo
               enddo
            enddo
         else
            ! sending to a block finer than me
            idelta = self%comm_map_send_ghost(f, 12)
            jdelta = self%comm_map_send_ghost(f, 13)
            kdelta = self%comm_map_send_ghost(f, 14)
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        c = c + 1
                     enddo ; enddo ; enddo
                  enddo
               enddo
            enddo
         endif
      enddo
      ! Nv variables map
      allocate(self%comm_map_send_ghost_cell(1:c*nv,1:8))
      c = 1
      do f=1, size(self%comm_map_send_ghost, dim=1)
         b_send    = self%comm_map_send_ghost(f, 2 )
         portion   = self%comm_map_send_ghost(f, 5 )
         imin      = self%comm_map_send_ghost(f, 6 )
         jmin      = self%comm_map_send_ghost(f, 7 )
         kmin      = self%comm_map_send_ghost(f, 8 )
         imax      = self%comm_map_send_ghost(f, 9 )
         jmax      = self%comm_map_send_ghost(f, 10)
         kmax      = self%comm_map_send_ghost(f, 11)
         idelta    = self%comm_map_send_ghost(f, 12)
         jdelta    = self%comm_map_send_ghost(f, 13)
         kdelta    = self%comm_map_send_ghost(f, 14)
         send_ptr  = self%comm_map_send_ghost(f, 15)
         if (portion==0_I4P) then
            ! sending to a block at my level
            send_ctr = 1
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     do v=1, nv
                        self%comm_map_send_ghost_cell(c, 1:4) = [b_send,i+idelta,j+jdelta,k+kdelta]
                        self%comm_map_send_ghost_cell(c,  5 ) = v
                        self%comm_map_send_ghost_cell(c,  6 ) = send_ptr + send_ctr
                        self%comm_map_send_ghost_cell(c,  7 ) = 1
                        self%comm_map_send_ghost_cell(c,  8 ) = 0
                        send_ctr = send_ctr + 1
                        c = c + 1
                     enddo
                  enddo
               enddo
            enddo
         elseif (portion<0_I4P) then ! Beware! This is < 0 because the reference is the receiver
            ! sending to a block finer than me
            if (any(nijk < 4_I4P .and. r == 2_I4P)) &
               call mpih%error_stop(msg=': seam ghost interpolation needs ni,nj,nk >= 4 along the refined axes '// &
                                        '(coarse->fine footprint cannot fit the donor block)')
            if (self%seam_ghost_fill >= SEAM_FILL_QUINTIC .and. any(nijk < 6_I4P .and. r == 2_I4P)) & ! 6-point fills
               call mpih%error_stop(msg=': [amr] seam_ghost_fill = quintic|weno6|quintic-mp needs ni,nj,nk >= 6 along '// &
                                        'the refined axes '// &
                                        '(the 6-point coarse->fine footprint must fit the donor block, issue #68 D1)')
            send_ctr = 1
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     anchor = [i, j, k]
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do n=1,product(r)
                        ! octant order must match the recv-side unpack loops (kc,jc,ic with ic fastest)
                        ic = mod(n - 1, r(1))
                        jc = mod((n - 1) / r(1), r(2))
                        kc = (n - 1) / (r(1) * r(2))
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        sub = [ic, jc, kc] + 1_I4P
                        where (r == 1_I4P) sub = SEAM_SUB_COINCIDENT ! the fine ghost and the donor share the cell
                        do d=1, 3
                           if (r(d) == 1_I4P) then
                              ! identity weight at the anchor: centred, the unread nodes stay within the ghost layers
                              p4(d) = 2_I4P
                              p3(d) = 2_I4P
                              p6(d) = seam_quintic_centered_pos(sub(d)) ! only the anchor is read
                              cycle
                           endif
                           p4(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_tricubic_centered_pos(sub(d)), footprint_n=4_I4P)
                           p3(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_compatible_centered_pos(sub(d)), footprint_n=3_I4P)
                           ! in 1..6 for any block size; inside the block when the quintic guard (n >= 6) holds
                           p6(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_quintic_centered_pos(sub(d)), footprint_n=6_I4P)
                        enddo
                        meta = seam_meta_pack(sub=sub, p4=p4, p3=p3, p6=p6)
                        do v=1, nv
                           self%comm_map_send_ghost_cell(c, 1:4) = [b_send,i,j,k]
                           self%comm_map_send_ghost_cell(c,  5 ) = v
                           self%comm_map_send_ghost_cell(c,  6 ) = send_ptr + send_ctr
                           if (self%seam_ghost_fill == SEAM_FILL_INJECTION) then
                              self%comm_map_send_ghost_cell(c, 7) = 1
                           else
                              self%comm_map_send_ghost_cell(c, 7) = 4
                           endif
                           self%comm_map_send_ghost_cell(c,  8 ) = meta
                           send_ctr = send_ctr + 1
                           c = c + 1
                        enddo
                     enddo
                  enddo
               enddo
            enddo
         else
            ! sending to a block coarser than me, loop is over the coarser grid
            send_ctr = 1
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do v=1, nv
                        self%comm_map_send_ghost_cell(c, 1:4) = [b_send,iii,jjj,kkk]
                        self%comm_map_send_ghost_cell(c,  5 ) = v
                        self%comm_map_send_ghost_cell(c,  6 ) = send_ptr + send_ctr
                        self%comm_map_send_ghost_cell(c,  7 ) = 8 ! the restriction of the r(1) r(2) r(3) finer cells
                        self%comm_map_send_ghost_cell(c,  8 ) = self%restriction_meta(first=[iii, jjj, kkk], &
                                                                                       nijk=nijk, r=r)
                        send_ctr = send_ctr + 1
                        c = c + 1
                     enddo
                  enddo
               enddo
            enddo
         endif
      enddo
   endif
   endsubroutine make_comm_map_send_ghost_cell

   subroutine make_local_map_ghost_cell(self, nijk, ngc)
   !< Make local map of ghost cells in cell order.
   !<
   !< Column 10 (issue #21 N1) carries the packed coarse->fine interpolation
   !< metadata (octant sub-position + shifted anchor positions, see
   !< `seam_meta_pack`) on "receiving from coarser" rows; 0 elsewhere.
   !< Consumers gate on the flag column (9), never on the metadata value.
   !<
   !< Coarse->fine octant clipping (issue #21 N3.5): the widened donor range
   !< ((ngc+1)/2 coarse layers, see `ijk_mmd_ghost`) generates one fine octant
   !< per donor pair that falls outside the ghost slab for odd ngc; count and
   !< fill loops skip it with the same predicate (fine index within
   !< [1-ngc, nijk+ngc] per direction).
   class(maps_object), intent(inout) :: self          !< The maps.
   integer(I4P),       intent(in)    :: nijk(1:3)     !< Block interior cell counts [ni,nj,nk].
   integer(I4P),       intent(in)    :: ngc           !< Ghost cells number (octant clip bound).
   integer(I4P)                      :: i, j, k, c, f !< Counter.
   integer(I4P)                      :: iii, jjj, kkk !< Counter.
   integer(I4P)                      :: ic, jc, kc    !< Counter.
   integer(I4P)                      :: sub(1:3)      !< Octant sub-position per direction.
   integer(I4P)                      :: p4(1:3)       !< Tricubic anchor position per direction.
   integer(I4P)                      :: p3(1:3)       !< Compatible anchor position per direction.
   integer(I4P)                      :: p6(1:3)       !< Quintic anchor position per direction.
   integer(I4P)                      :: d             !< Direction counter.
   integer(I4P)                      :: anchor(1:3)   !< Donor anchor cell per direction.
   integer(I4P)                      :: portion       !< Portion of fec updated (0=>whole fec).
   integer(I4P)                      :: b_recv        !< Index of receiving block.
   integer(I4P)                      :: b_send        !< Index of sending block.
   integer(I4P)                      :: imin          !< Lower limit of i indexes.
   integer(I4P)                      :: jmin          !< Lower limit of j indexes.
   integer(I4P)                      :: kmin          !< Lower limit of j indexes.
   integer(I4P)                      :: imax          !< Upper limit of i indexes.
   integer(I4P)                      :: jmax          !< Upper limit of j indexes.
   integer(I4P)                      :: kmax          !< Upper limit of k indexes.
   integer(I4P)                      :: idelta        !< Delta offset for ghost-inner cells of i.
   integer(I4P)                      :: jdelta        !< Delta offset for ghost-inner cells of j.
   integer(I4P)                      :: kdelta        !< Delta offset for ghost-inner cells of k.
   integer(I4P)                      :: r(1:3)        !< Refinement ratio per axis (1 on an unrefined axis, issue #46).

   r = self%refine_ratio
   if (allocated(self%local_map_ghost_cell)) deallocate(self%local_map_ghost_cell)
   if (allocated(self%local_map_ghost)) then
      c = 0
      do f=1, size(self%local_map_ghost, dim=1)
         portion = self%local_map_ghost(f, 4 )
         imin    = self%local_map_ghost(f, 5 )
         jmin    = self%local_map_ghost(f, 6 )
         kmin    = self%local_map_ghost(f, 7 )
         imax    = self%local_map_ghost(f, 8 )
         jmax    = self%local_map_ghost(f, 9 )
         kmax    = self%local_map_ghost(f, 10)
         if (portion>=0) then
            ! receiving from a block with the same refinement or finer than me
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     c = c + 1
                  enddo
               enddo
            enddo
         else
            ! receiving from a block coarser than me
            idelta  = self%local_map_ghost(f, 11)
            jdelta  = self%local_map_ghost(f, 12)
            kdelta  = self%local_map_ghost(f, 13)
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        c = c + 1
                     enddo ; enddo ; enddo
                  enddo
               enddo
            enddo
         endif
      enddo
      allocate(self%local_map_ghost_cell(1:c,1:10))
      c = 1
      do f=1, size(self%local_map_ghost, dim=1)
         b_recv  = self%local_map_ghost(f, 1 )
         b_send  = self%local_map_ghost(f, 2 )
         portion = self%local_map_ghost(f, 4 )
         imin    = self%local_map_ghost(f, 5 )
         jmin    = self%local_map_ghost(f, 6 )
         kmin    = self%local_map_ghost(f, 7 )
         imax    = self%local_map_ghost(f, 8 )
         jmax    = self%local_map_ghost(f, 9 )
         kmax    = self%local_map_ghost(f, 10)
         idelta  = self%local_map_ghost(f, 11)
         jdelta  = self%local_map_ghost(f, 12)
         kdelta  = self%local_map_ghost(f, 13)
         if     (portion==0) then
            ! receiving from a block with the same refinement
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     self%local_map_ghost_cell(c,1:2) = [b_send, b_recv]
                     self%local_map_ghost_cell(c,3:5) = [i+idelta, j+jdelta, k+kdelta]
                     self%local_map_ghost_cell(c,6:8) = [i, j, k]
                     self%local_map_ghost_cell(c, 9 ) = 1
                     self%local_map_ghost_cell(c, 10) = 0
                     c = c + 1
                  enddo
               enddo
            enddo
         elseif (portion>0) then
            ! receiving from a block finer than me
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     self%local_map_ghost_cell(c,1:2) = [b_send, b_recv]
                     self%local_map_ghost_cell(c,3:5) = [iii, jjj, kkk]
                     self%local_map_ghost_cell(c,6:8) = [i, j, k]
                     self%local_map_ghost_cell(c, 9 ) = 8 ! the restriction of the r(1) r(2) r(3) finer cells
                     self%local_map_ghost_cell(c, 10) = self%restriction_meta(first=[iii, jjj, kkk], nijk=nijk, r=r)
                     c = c + 1
                  enddo
               enddo
            enddo
         else
            ! receiving from a block coarser than me
            if (any(nijk < 4_I4P .and. r == 2_I4P)) &
               call mpih%error_stop(msg=': seam ghost interpolation needs ni,nj,nk >= 4 along the refined axes '// &
                                        '(coarse->fine footprint cannot fit the donor block)')
            if (self%seam_ghost_fill >= SEAM_FILL_QUINTIC .and. any(nijk < 6_I4P .and. r == 2_I4P)) & ! 6-point fills
               call mpih%error_stop(msg=': [amr] seam_ghost_fill = quintic|weno6|quintic-mp needs ni,nj,nk >= 6 along '// &
                                        'the refined axes '// &
                                        '(the 6-point coarse->fine footprint must fit the donor block, issue #68 D1)')
            do k=kmin, kmax
               do j=jmin, jmax
                  do i=imin, imax
                     kkk = r(3) * k + kdelta
                     jjj = r(2) * j + jdelta
                     iii = r(1) * i + idelta
                     anchor = [i, j, k]
                     do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
                        if (iii+ic < 1-ngc .or. iii+ic > nijk(1)+ngc) cycle
                        if (jjj+jc < 1-ngc .or. jjj+jc > nijk(2)+ngc) cycle
                        if (kkk+kc < 1-ngc .or. kkk+kc > nijk(3)+ngc) cycle
                        sub = [ic, jc, kc] + 1_I4P
                        where (r == 1_I4P) sub = SEAM_SUB_COINCIDENT ! the fine ghost and the donor share the cell
                        do d=1, 3
                           if (r(d) == 1_I4P) then
                              ! identity weight at the anchor: centred, the unread nodes stay within the ghost layers
                              p4(d) = 2_I4P
                              p3(d) = 2_I4P
                              p6(d) = seam_quintic_centered_pos(sub(d)) ! only the anchor is read
                              cycle
                           endif
                           p4(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_tricubic_centered_pos(sub(d)), footprint_n=4_I4P)
                           p3(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_compatible_centered_pos(sub(d)), footprint_n=3_I4P)
                           ! in 1..6 for any block size; inside the block when the quintic guard (n >= 6) holds
                           p6(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d), &
                                                         p_centered=seam_quintic_centered_pos(sub(d)), footprint_n=6_I4P)
                        enddo
                        self%local_map_ghost_cell(c,1:2) = [b_send, b_recv]
                        self%local_map_ghost_cell(c,3:5) = [i, j, k]
                        self%local_map_ghost_cell(c,6:8) = [iii+ic,  jjj+jc, kkk+kc]
                        if (self%seam_ghost_fill == SEAM_FILL_INJECTION) then
                           self%local_map_ghost_cell(c, 9) = 1
                        else
                           self%local_map_ghost_cell(c, 9) = 4
                        endif
                        self%local_map_ghost_cell(c, 10) = seam_meta_pack(sub=sub, p4=p4, p3=p3, p6=p6)
                        c = c + 1
                     enddo ; enddo ; enddo
                  enddo
               enddo
            enddo
         endif
      enddo
      ! Issue #22 F1: make the sequential last-writer-wins semantics explicit so the
      ! GPU consumers (acc parallel loop over rows) cannot race on duplicate receivers.
      call dedupe_last_writer(map=self%local_map_ghost_cell, cb=2, ci=6, cj=7, ck=8, stride=1, ngc=ngc)
   endif
   endsubroutine make_local_map_ghost_cell

   function restriction_meta(self, first, nijk, r) result(meta)
   !< Return the meta column of a fine->coarse restriction row (issue #68 C1, C3): 0 under the mean; under the 6-point
   !< Lagrange or the WENO the packed per-direction codes of `seam_restriction_code` (the footprint shifted inside the
   !< donor block) and the regime, or 0, the mean, for a row whose fine pair is not inside the donor block (counted in
   !< `seam_restriction_fallbacks`).
   !< The restriction rows are told from the other kinds by their flag column (8), never by the meta.
   class(maps_object), intent(inout) :: self      !< The maps.
   integer(I4P),       intent(in)    :: first(1:3) !< First fine cell of the restricted pair per direction (donor index).
   integer(I4P),       intent(in)    :: nijk(1:3)  !< Block interior cell counts [ni,nj,nk].
   integer(I4P),       intent(in)    :: r(1:3)     !< Refinement ratio per direction.
   integer(I8P)                      :: meta       !< Row meta.
   integer(I4P)                      :: code(1:3)  !< Restriction code per direction.
   integer(I4P)                      :: d          !< Direction counter.

   meta = 0_I8P
   if (self%seam_restriction == SEAM_RESTRICT_MEAN) return
   if (any(nijk < 6_I4P .and. r == 2_I4P)) &
      call mpih%error_stop(msg=': [amr] seam_restriction = lagrange6|weno6 needs ni,nj,nk >= 6 along the refined axes '// &
                               '(the 6-point footprint must fit the donor block, issue #68 B3)')
   do d=1, 3
      code(d) = seam_restriction_code(first=first(d), n_cells=nijk(d), ratio=r(d))
   enddo
   if (any(code < 0_I4P)) then
      self%seam_restriction_fallbacks = self%seam_restriction_fallbacks + 1_I4P
      return
   endif
   meta = int(seam_restriction_meta_pack(code=code, regime=self%seam_restriction), I8P)
   endfunction restriction_meta

   function ijk_mmd(self, grid, fec, neighbor_bc_fec) result(ijk_min_max_delta)
   !< Return IJK min/max/delta.
   class(maps_object), intent(in) :: self                   !< The maps.
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),       intent(in) :: fec                    !< Current fec number.
   integer(I4P),       intent(in) :: neighbor_bc_fec        !< Neighbors fec for BC.
   integer(I8P)                   :: ijk_min_max_delta(1:9) !< IJK min/max/delta.
   integer(I4P)                   :: ijkmin(3)              !< Lower limit of ijk indexes.
   integer(I4P)                   :: ijkmax(3)              !< Upper limit of ijk indexes.
   integer(I4P)                   :: ijkdelta(3)            !< Delta offset for ghost-inner cells mapping same refinement.
   integer(I4P)                   :: ijkdelta_global(3)     !< Delta offset for ghost-inner cells mapping same refinement.
   integer(I4P)                   :: nijk(3)                !< Ni, Nj , Nk stored in array.
   integer(I4P)                   :: i                      !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc)
   nijk = [ni, nj, nk]

   ijkdelta = FEC_TO_DELTA(1:3, fec)
   ijkdelta_global = FEC_TO_DELTA(1:3, neighbor_bc_fec)

   do i=1, 3
      if     (ijkdelta(i)==1) then
         ijkmin(i) = nijk(i) + 1
         ijkmax(i) = nijk(i) + ngc
      elseif (ijkdelta(i)==-1) then
         ijkmin(i) = 0
         ijkmax(i) = 1 - ngc
      elseif (ijkdelta(i)==0) then
         ijkmin(i) = 1
         ijkmax(i) = nijk(i)
      endif
   enddo
   ijk_min_max_delta = [ijkmin, ijkmax, ijkdelta_global]
   endassociate
   endfunction ijk_mmd

   subroutine dedupe_last_writer(map, cb, ci, cj, ck, stride, ngc)
   !< Remove duplicate-receiver rows from a ghost-cell map, keeping the LAST row per
   !< receiver cell (issue #22 F1).
   !<
   !< Ghost-cell maps can carry several rows writing the SAME ghost cell (overlapping
   !< face/edge/corner fec regions). The CPU consumers process rows sequentially, so
   !< the last writer wins deterministically; the GPU consumers execute rows under
   !< `!$acc parallel loop independent`, so duplicate writers RACE. On uniform grids
   !< the duplicates agree in value (benign); at a 2:1 coarse-fine seam they disagree
   !< (different donors/levels) — observed as run-to-run nondeterministic seam
   !< divergences on FNL. Making last-writer-wins explicit at build time removes the
   !< race structurally: CPU results are bit-identical (that row was winning anyway),
   !< GPU becomes deterministic and CPU-equal, and both backends do less work.
   !< Rows for one receiver cell always appear as CONTIGUOUS runs of `stride` rows
   !< (stride = 1 for the cell-level local map, nv for the per-variable MPI recv map,
   !< whose `do v=1,nv` loop is innermost in every build branch) — so the survivor
   !< test is `last_row(cell) - row < stride`, and the winner table is keyed on the
   !< CELL only (no nv factor in its size).
   integer(I8P), allocatable, intent(inout) :: map(:,:) !< Ghost-cell map (rows compacted in place).
   integer(I4P),              intent(in)    :: cb       !< Column of the receiver block index.
   integer(I4P),              intent(in)    :: ci       !< Column of the receiver i index.
   integer(I4P),              intent(in)    :: cj       !< Column of the receiver j index.
   integer(I4P),              intent(in)    :: ck       !< Column of the receiver k index.
   integer(I4P),              intent(in)    :: stride   !< Rows per receiver cell (1 = cell-level map, nv = per-variable map).
   integer(I4P),              intent(in)    :: ngc      !< Ghost cells number (index offset for the key).
   integer(I8P), allocatable                :: compact(:,:) !< Deduplicated rows.
   integer(I4P), allocatable                :: winner(:)    !< Last row index per receiver cell key.
   integer(I8P), allocatable                :: key(:)       !< Linearized receiver cell key per row.
   integer(I8P)                             :: si, sj, sk   !< Key spans.
   integer(I4P)                             :: n, m, r      !< Counters.

   if (.not.allocated(map)) return
   n = size(map, dim=1)
   if (n == 0) return
   si = maxval(map(:,ci)) + ngc
   sj = maxval(map(:,cj)) + ngc
   sk = maxval(map(:,ck)) + ngc
   allocate(key(1:n))
   do r=1, n
      key(r) = (((map(r,cb) - 1)*sk + (map(r,ck) + ngc - 1))*sj + (map(r,cj) + ngc - 1))*si + &
               (map(r,ci) + ngc - 1) + 1
   enddo
   allocate(winner(1:int(maxval(key), I8P))) ; winner = 0
   do r=1, n
      winner(key(r)) = r
   enddo
   m = 0
   do r=1, n
      if (winner(key(r)) - r < stride) m = m + 1
   enddo
   if (m == n) return ! no duplicate receivers
   call mpih%print_message('ghost-map dedupe: kept '//trim(str(m))//' of '//trim(str(n))//' rows (last-writer-wins)')
   allocate(compact(1:m, 1:size(map, dim=2)))
   m = 0
   do r=1, n
      if (winner(key(r)) - r < stride) then
         m = m + 1
         compact(m,:) = map(r,:)
      endif
   enddo
   call move_alloc(from=compact, to=map)
   endsubroutine dedupe_last_writer

   function ijk_mmd_ghost(self, grid, fec, portion) result(ijk_min_max_delta)
   !< Return IJK min/max/delta, ghost maps.
   class(maps_object), intent(in) :: self                   !< The maps.
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),       intent(in) :: fec                    !< Current fec number.
   integer(I8P),       intent(in) :: portion                !< Current portion.
   integer(I8P)                   :: ijk_min_max_delta(1:9) !< IJK min/max/delta.
   integer(I4P)                   :: abs_portion            !< ABS of current portion.
   integer(I4P)                   :: portion_cur            !< Current portion of fec updated (0=>whole fec).
   integer(I4P)                   :: ijkmin(3)              !< Lower limit of ijk indexes.
   integer(I4P)                   :: ijkmax(3)              !< Upper limit of ijk indexes.
   integer(I4P)                   :: ijkdelta(3)            !< Delta offset for ghost-inner cells mapping same refinement.
   integer(I4P)                   :: delta(3)               !< Neighbor delta of current fec.
   integer(I4P)                   :: nijk(3)                !< Ni, Nj , Nk stored in array.
   integer(I4P)                   :: portion_array(3)       !< Portion array binary useful for less refined case.
   integer(I4P)                   :: i                      !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc)
   nijk = [ni, nj, nk]

   abs_portion = abs(portion)
   delta = FEC_TO_DELTA(1:3, fec)

   if     (portion==0) then
      do i=1, 3
         if     (delta(i)==1) then
            ijkmin(i) = nijk(i) + 1
            ijkmax(i) = nijk(i) + ngc
            ijkdelta(i) = -nijk(i)
         elseif (delta(i)==-1) then
            ijkmin(i) = 1 - ngc
            ijkmax(i) = 0
            ijkdelta(i) = nijk(i)
         elseif (delta(i)==0) then
            ijkmin(i) = 1
            ijkmax(i) = nijk(i)
            ijkdelta(i) = 0
         endif
      enddo
   elseif (portion>0) then
      do i=1, 3
         if     (delta(i)==1) then
            ijkmin(i) = nijk(i) + 1
            ijkmax(i) = nijk(i) + ngc
            ijkdelta(i) = -1 - 2 * nijk(i)
         elseif (delta(i)==-1) then
            ijkmin(i) = 1 - ngc
            ijkmax(i) = 0
            ijkdelta(i) = -1 + nijk(i)
         elseif (delta(i)==0 .and. self%refine_ratio(i)==1) then
            ! an unrefined axis: the finer neighbour spans it, cell for cell (no portion bit)
            ijkmin(i) = 1
            ijkmax(i) = nijk(i)
            ijkdelta(i) = 0
         elseif (delta(i)==0) then
            portion_cur = mod(abs_portion-1, 2)
            abs_portion = 2 * portion_cur + (abs_portion - 1) / 2 + 1
            ijkmin(i) = portion_cur * nijk(i) / 2 + 1
            ijkmax(i) = ijkmin(i) + nijk(i) / 2 - 1
            ijkdelta(i) = -2 * ijkmin(i) + 1
         endif
      enddo
   else
      portion_array(1) = mod(abs_portion-1,2)
      portion_array(2) = mod((abs_portion-1)/2,2)
      portion_array(3) = mod((abs_portion-1)/4,2)
      do i=1, 3
         ! Coarse->fine donor depth: (ngc+1)/2 coarse layers cover all ngc fine
         ! ghost layers (issue #21 N3.5). The former ngc/2 (floor) left fine
         ! ghost layer ngc NEVER refreshed for odd ngc — the stale-layer defect
         ! isolated by the E0' gate. The widened range emits one out-of-slab
         ! fine octant per donor pair; the map builders clip it symmetrically
         ! on both sides of the exchange, so the packed count per fec equals
         ! grid%weight_neighbor exactly (the full-slab allotment).
         if     (delta(i)==1) then
            ijkmin(i) = nijk(i) / 2 * portion_array(i) + 1
            ijkmax(i) = ijkmin(i) + (ngc + 1) / 2 - 1
            ijkdelta(i) = - nijk(i) * portion_array(i) + nijk(i) - 1
         elseif (delta(i)==-1) then
            ijkmin(i) = nijk(i) / 2 + nijk(i) / 2 * portion_array(i) + 1 - (ngc + 1) / 2
            ijkmax(i) = ijkmin(i) + (ngc + 1) / 2 - 1
            ijkdelta(i) = - nijk(i) -  nijk(i) * portion_array(i) - 1
         elseif (delta(i)==0 .and. self%refine_ratio(i)==1) then
            ! an unrefined axis: the coarser neighbour spans it, cell for cell
            ijkmin(i) = 1
            ijkmax(i) = nijk(i)
            ijkdelta(i) = 0
         elseif (delta(i)==0) then
            ijkmin(i) = nijk(i) / 2 * portion_array(i) + 1
            ijkmax(i) = ijkmin(i) + nijk(i) / 2 - 1
            ijkdelta(i) = - nijk(i) * portion_array(i) - 1
         endif
      enddo
   endif
   ijk_min_max_delta = [ijkmin, ijkmax, ijkdelta]
   endassociate
   endfunction ijk_mmd_ghost

   subroutine populate_comm_local_maps_ghost(self, tree, grid)
   !< Populate communication/local maps of ghost cells, `local_map_ghost, comm_map_send_ghost, comm_map_recv_ghost`.
   class(maps_object), intent(inout) :: self                       !< The maps.
   type(tree_object),  intent(in) :: tree !< Tree (sibling realm component, threaded in).
   type(grid_object),     intent(in)              :: grid !< Grid (sibling realm component, threaded in).
   type(tree_node_object), pointer   :: node_ptr                   !< Pointer to current node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I8P), allocatable         :: neighbor(:)                !< List of code neighbors.
   type(tree_node_object), pointer   :: neigh                      !< Pointer to node neighbor.
   integer(I4P)                      :: neighbor_type              !< Neighbors type.
   integer(I4P)                      :: neighbor_portion           !< Neighbors portion.
   integer(I4P)                      :: fec, mf, rf, sf, n         !< Counter.
   integer(I4P)                      :: weight_reduction           !< Neighbor weight reduction for send/recv at different level.
   integer(I4P), allocatable         :: comm_map_send_ctr_ghost(:) !< Communication map, counters to send.
   integer(I4P), allocatable         :: comm_map_recv_ctr_ghost(:) !< Communication map, counters to recv.

   comm_map_send_ctr_ghost = self%comm_map_send_ptr_ghost
   comm_map_recv_ctr_ghost = self%comm_map_recv_ptr_ghost
   sf = 0
   rf = 0
   mf = 0
   iter%b = 1_I4P ; iter%p => null()
   do while(tree%loop(iter, node_ptr=node_ptr))
      do fec=1, 26
         ! the tangential axes the tree refines halve the ghost slab of a finer neighbour (issue #46)
         weight_reduction = 2 ** count(FEC_TO_DELTA(:, fec)==0_I4P .and. self%refine_ratio==2_I4P, dim=1)
         if (allocated(node_ptr%neighbor(fec)%codes)) then
            neighbor         = node_ptr%neighbor(fec)%codes
            neighbor_type    = node_ptr%neighbor(fec)%ntype
            neighbor_portion = node_ptr%neighbor(fec)%portion
            if (neighbor_type /= NODE_BOUNDARY_CONDITION) then
               do n=1, size(neighbor, dim=1)
                  neigh => tree%node(code=neighbor(n))
                  if     ((mpih%myrank == neigh%myrank).and.(mpih%myrank == node_ptr%myrank)) then
                     mf = mf + 1
                     self%local_map_ghost(mf, 1) = node_ptr%block_index
                     self%local_map_ghost(mf, 2) = neigh%block_index
                     self%local_map_ghost(mf, 3) = fec
                     if     (neighbor_type==NODE_STANDARD) then
                        self%local_map_ghost(mf, 4) = 0
                     elseif (neighbor_type==NODE_MORE_REFINED) then
                        self%local_map_ghost(mf, 4) = n
                     elseif (neighbor_type==NODE_LESS_REFINED) then
                        self%local_map_ghost(mf, 4) = -neighbor_portion
                     endif
                     self%local_map_ghost(mf, 5:13)=self%ijk_mmd_ghost(grid=grid, fec=fec, portion=self%local_map_ghost(mf, 4))
                  elseif ((mpih%myrank /= neigh%myrank).and.(mpih%myrank == node_ptr%myrank)) then
                     rf = rf + 1
                     self%comm_map_recv_ghost(rf, 15) = comm_map_recv_ctr_ghost(neigh%myrank)
                     self%comm_map_recv_ghost(rf, 1) = node_ptr%block_index
                     self%comm_map_recv_ghost(rf, 2) = neigh%block_index
                     self%comm_map_recv_ghost(rf, 3) = neigh%myrank
                     self%comm_map_recv_ghost(rf, 4) = fec
                     if     (neighbor_type==NODE_STANDARD) then
                        self%comm_map_recv_ghost(rf, 5) = 0
                        comm_map_recv_ctr_ghost(neigh%myrank) = comm_map_recv_ctr_ghost(neigh%myrank) + &
                                                                grid%weight_neighbor(fec)
                     elseif (neighbor_type==NODE_MORE_REFINED) then
                        self%comm_map_recv_ghost(rf, 5) = n
                        comm_map_recv_ctr_ghost(neigh%myrank) = comm_map_recv_ctr_ghost(neigh%myrank) + &
                                                                grid%weight_neighbor(fec) / weight_reduction
                     elseif (neighbor_type==NODE_LESS_REFINED) then
                        self%comm_map_recv_ghost(rf, 5) = -neighbor_portion
                        comm_map_recv_ctr_ghost(neigh%myrank) = comm_map_recv_ctr_ghost(neigh%myrank) + &
                                                                grid%weight_neighbor(fec)
                     endif
                     self%comm_map_recv_ghost(rf, 6:14)=self%ijk_mmd_ghost(grid=grid, fec=fec, &
                                                         portion=self%comm_map_recv_ghost(rf, 5))
                  elseif ((mpih%myrank == neigh%myrank).and.(mpih%myrank /= node_ptr%myrank)) then
                     sf = sf + 1
                     self%comm_map_send_ghost(sf, 15) = comm_map_send_ctr_ghost(node_ptr%myrank)
                     self%comm_map_send_ghost(sf, 1) = node_ptr%block_index
                     self%comm_map_send_ghost(sf, 2) = neigh%block_index
                     self%comm_map_send_ghost(sf, 3) = node_ptr%myrank
                     self%comm_map_send_ghost(sf, 4) = fec
                     if     (neighbor_type==NODE_STANDARD) then
                        self%comm_map_send_ghost(sf, 5) = 0
                        comm_map_send_ctr_ghost(node_ptr%myrank) = comm_map_send_ctr_ghost(node_ptr%myrank) + &
                                                                   grid%weight_neighbor(fec)
                     elseif (neighbor_type==NODE_MORE_REFINED) then
                        self%comm_map_send_ghost(sf, 5) = n
                        comm_map_send_ctr_ghost(node_ptr%myrank) = comm_map_send_ctr_ghost(node_ptr%myrank) + &
                                                                   grid%weight_neighbor(fec) / weight_reduction
                     elseif (neighbor_type==NODE_LESS_REFINED) then
                        self%comm_map_send_ghost(sf, 5) = -neighbor_portion
                        comm_map_send_ctr_ghost(node_ptr%myrank) = comm_map_send_ctr_ghost(node_ptr%myrank) + &
                                                                   grid%weight_neighbor(fec)
                     endif
                     self%comm_map_send_ghost(sf, 6:14)=self%ijk_mmd_ghost(grid=grid, fec=fec, &
                                                         portion=self%comm_map_send_ghost(sf, 5))
                  endif
               enddo
            endif
         endif
      enddo
   enddo
   endsubroutine populate_comm_local_maps_ghost

   ! non TBP
   function bc_cells_number(local_map_bc, null, nijk) result(cells_number)
   !< Return BC cells number, without the cells beyond a null axis (issue #146).
   integer(I8P), intent(in) :: local_map_bc(:,:) !< Local map for BC ghost cells.
   logical,      intent(in) :: null(3)           !< Null axes of the grid.
   integer(I4P), intent(in) :: nijk(3)           !< Cells of a block along each axis.
   integer(I8P)             :: f, i, j, k        !< Counter.
   integer(I8P)             :: imin              !< Lower limit of ijk indexes.
   integer(I8P)             :: jmin              !< Lower limit of ijk indexes.
   integer(I8P)             :: kmin              !< Lower limit of ijk indexes.
   integer(I8P)             :: imax              !< Upper limit of ijk indexes.
   integer(I8P)             :: jmax              !< Upper limit of ijk indexes.
   integer(I8P)             :: kmax              !< Upper limit of ijk indexes.
   integer(I4P)             :: cells_number      !< Number of BC cells.

   cells_number = 0
   do f=1, size(local_map_bc, dim=1)
      imin    = local_map_bc(f, 3 )
      jmin    = local_map_bc(f, 4 )
      kmin    = local_map_bc(f, 5 )
      imax    = local_map_bc(f, 6 )
      jmax    = local_map_bc(f, 7 )
      kmax    = local_map_bc(f, 8 )
      do k=kmin, kmax, sign(1_I8P, kmax-kmin)
         do j=jmin, jmax, sign(1_I8P, jmax-jmin)
            do i=imin, imax, sign(1_I8P, imax-imin)
               if (beyond_null_axis(ijk=[i, j, k], null=null, nijk=nijk)) cycle
               cells_number = cells_number + 1
            enddo
         enddo
      enddo
   enddo
   endfunction bc_cells_number

   subroutine populate_local_map_bc_crown(local_map_bc, local_map_bc_crown, c_crown, null, nijk)
   !< Populate map of BC cells in crown order, without the cells beyond a null axis (issue #146).
   integer(I8P), intent(in)    :: local_map_bc(1:,1:)          !< Local map for BC ghost cells.
   integer(I8P), intent(inout) :: local_map_bc_crown(1:,1:,1:) !< Local map for face BC ghost cells, crown order.
   integer(I4P), intent(inout) :: c_crown(1:)                  !< Counter.
   logical,      intent(in)    :: null(3)                      !< Null axes of the grid.
   integer(I4P), intent(in)    :: nijk(3)                      !< Cells of a block along each axis.
   integer(I8P)                :: f, i, j, k, b                !< Counter.
   integer(I8P)                :: imin                         !< Lower limit of ijk indexes.
   integer(I8P)                :: jmin                         !< Lower limit of ijk indexes.
   integer(I8P)                :: kmin                         !< Lower limit of ijk indexes.
   integer(I8P)                :: imax                         !< Upper limit of ijk indexes.
   integer(I8P)                :: jmax                         !< Upper limit of ijk indexes.
   integer(I8P)                :: kmax                         !< Upper limit of ijk indexes.
   integer(I8P)                :: idelta                       !< IJK delta step for extrapolation.
   integer(I8P)                :: jdelta                       !< IJK delta step for extrapolation.
   integer(I8P)                :: kdelta                       !< IJK delta step for extrapolation.
   integer(I8P)                :: bc_type                      !< Boundary condition type.
   integer(I8P)                :: crown                        !< Crown counter.
   integer(I8P)                :: fec                          !< Boundary condition fec.

   do f=1, size(local_map_bc, dim=1)
      b       = local_map_bc(f, 1 )
      fec     = local_map_bc(f, 2 )
      imin    = local_map_bc(f, 3 )
      jmin    = local_map_bc(f, 4 )
      kmin    = local_map_bc(f, 5 )
      imax    = local_map_bc(f, 6 )
      jmax    = local_map_bc(f, 7 )
      kmax    = local_map_bc(f, 8 )
      idelta  = local_map_bc(f, 9 )
      jdelta  = local_map_bc(f, 10)
      kdelta  = local_map_bc(f, 11)
      bc_type = local_map_bc(f, 12)
      do k=kmin, kmax, sign(1_I8P, kmax-kmin)
         do j=jmin, jmax, sign(1_I8P, jmax-jmin)
            do i=imin, imax, sign(1_I8P, imax-imin)
               if (beyond_null_axis(ijk=[i, j, k], null=null, nijk=nijk)) cycle
               crown = maxval([abs(i-imin), abs(j-jmin), abs(k-kmin)], mask=[imin/=1, jmin/=1, kmin/=1]) + 1
               local_map_bc_crown(c_crown(crown), 1, crown) = b
               local_map_bc_crown(c_crown(crown), 2, crown) = i
               local_map_bc_crown(c_crown(crown), 3, crown) = j
               local_map_bc_crown(c_crown(crown), 4, crown) = k
               local_map_bc_crown(c_crown(crown), 5, crown) = idelta
               local_map_bc_crown(c_crown(crown), 6, crown) = jdelta
               local_map_bc_crown(c_crown(crown), 7, crown) = kdelta
               local_map_bc_crown(c_crown(crown), 8, crown) = bc_type
               local_map_bc_crown(c_crown(crown), 9, crown) = fec
               c_crown(crown) = c_crown(crown) + 1
            enddo
         enddo
      enddo
   enddo
   endsubroutine populate_local_map_bc_crown

   pure function beyond_null_axis(ijk, null, nijk) result(beyond)
   !< Return true if the cell `ijk` is a ghost cell beyond a null axis of the grid (issue #146).
   integer(I8P), intent(in) :: ijk(3)  !< Cell indexes.
   logical,      intent(in) :: null(3) !< Null axes of the grid.
   integer(I4P), intent(in) :: nijk(3) !< Cells of a block along each axis.
   logical                  :: beyond  !< True if the cell is beyond a null axis.

   beyond = any(null .and. (ijk < 1_I8P .or. ijk > int(nijk, I8P)))
   endfunction beyond_null_axis

   subroutine set_local_map_bc(fec, block_index, neighbor_bc_fec, ijk_min_max_delta, fec_bc_type, local_map_bc)
   !< Set data into faces/edges/corners local map BC.
   integer(I4P), intent(in)    :: fec                    !< Current fec.
   integer(I8P), intent(in)    :: block_index            !< Block index in field blocks array.
   integer(I8P), intent(in)    :: neighbor_bc_fec        !< Neighbors fec for BC.
   integer(I8P), intent(in)    :: ijk_min_max_delta(1:9) !< IJK min/max/delta.
   integer(I8P), intent(in)    :: fec_bc_type            !< BC type.
   integer(I8P), intent(inout) :: local_map_bc(1:,1:)    !< Local map BC data.

   local_map_bc(fec,1)    = block_index
   local_map_bc(fec,2)    = neighbor_bc_fec
   local_map_bc(fec,3:11) = ijk_min_max_delta
   local_map_bc(fec,12)   = fec_bc_type
   endsubroutine set_local_map_bc
   subroutine make_restricted_ghost_maps(self, parent, ngc, keep)
   !< Make `self` the ghost-cell maps of `parent` restricted to the receiving ghost cells flagged in `keep` (#156 L2).
   !<
   !< The local rows (`local_map_ghost_cell`) and the MPI rows (`comm_map_{send,recv}_ghost_cell`, one per cell and
   !< variable) whose receiving cell is flagged are kept, in their order, with their donors, flags and metadata, so a
   !< ghost update through `self` gives every flagged cell the value the update through `parent` gives (bitwise) and
   !< leaves every other ghost cell untouched. The receiver alone knows its mask: each rank flags the slots of its
   !< receive buffer and sends them back to the senders (one exchange), and both sides renumber the kept slots in
   !< buffer order, segment by segment, so the compacted send and receive buffers stay matched. The seam settings and
   !< the refinement ratio are copied; the boundary-condition and inter-realm maps are not (they stay unallocated).
   !< Collective (every rank calls it, with or without flagged cells).
   class(maps_object), intent(inout) :: self                     !< The restricted maps (built here).
   type(maps_object),  intent(in)    :: parent                   !< The realm's full maps.
   integer(I4P),       intent(in)    :: ngc                      !< Ghost cells number.
   logical,            intent(in)    :: keep(1:,1-ngc:,1-ngc:,1-ngc:) !< Receiving ghost cells to fill [nb, i, j, k].
   integer(I4P), allocatable         :: flag_recv(:), flag_send(:)    !< Kept buffer slots, receive and send side.
   integer(I4P), allocatable         :: new_recv(:), new_send(:)      !< New slot of a kept old slot (0: dropped).
   integer(I4P), allocatable         :: req(:)                        !< MPI requests.
   integer(I4P)                      :: procs, p, c, r, n, ierr       !< Counters, sizes, MPI status.

   procs = mpih%procs_number
   call destroy_restricted(self)
   self%seam_ghost_fill  = parent%seam_ghost_fill
   self%seam_density_var = parent%seam_density_var
   self%seam_restriction = parent%seam_restriction
   self%refine_ratio     = parent%refine_ratio
   self%parent_build     = parent%ghost_maps_build
   ! local rows: [b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv, flag, meta]
   if (allocated(parent%local_map_ghost_cell)) then
      n = 0
      do r=1, size(parent%local_map_ghost_cell, dim=1)
         if (is_kept(parent%local_map_ghost_cell(r,2), parent%local_map_ghost_cell(r,6), &
                     parent%local_map_ghost_cell(r,7), parent%local_map_ghost_cell(r,8))) n = n + 1
      enddo
      if (n > 0) then
         allocate(self%local_map_ghost_cell(1:n, 1:size(parent%local_map_ghost_cell, dim=2)))
         n = 0
         do r=1, size(parent%local_map_ghost_cell, dim=1)
            if (is_kept(parent%local_map_ghost_cell(r,2), parent%local_map_ghost_cell(r,6), &
                        parent%local_map_ghost_cell(r,7), parent%local_map_ghost_cell(r,8))) then
               n = n + 1
               self%local_map_ghost_cell(n,:) = parent%local_map_ghost_cell(r,:)
            endif
         enddo
      endif
   endif
   ! MPI rows
   allocate(self%comm_map_send_ptr_ghost(0:procs), self%comm_map_recv_ptr_ghost(0:procs))
   self%comm_map_send_ptr_ghost = 0_I4P
   self%comm_map_recv_ptr_ghost = 0_I4P
   if (.not.(allocated(parent%comm_map_recv_ptr_ghost) .and. allocated(parent%comm_map_send_ptr_ghost))) then
      self%restricted_uncovered = .true. ; self%restricted_derived = .true. ! no MPI maps: keep the full BC and blend
      return
   endif
   allocate(flag_recv(1:max(1_I4P, parent%comm_map_recv_ptr_ghost(procs))), source=0_I4P)
   allocate(flag_send(1:max(1_I4P, parent%comm_map_send_ptr_ghost(procs))), source=0_I4P)
   ! recv rows: [slot, b, i, j, k, v]
   if (allocated(parent%comm_map_recv_ghost_cell)) then
      do r=1, size(parent%comm_map_recv_ghost_cell, dim=1)
         if (is_kept(parent%comm_map_recv_ghost_cell(r,2), parent%comm_map_recv_ghost_cell(r,3), &
                     parent%comm_map_recv_ghost_cell(r,4), parent%comm_map_recv_ghost_cell(r,5))) &
            flag_recv(parent%comm_map_recv_ghost_cell(r,1)) = 1_I4P
      enddo
   endif
   ! the receive flags go back to the senders, into their send slots
   allocate(req(0:2*procs-1), source=MPI_REQUEST_NULL)
   do p=0, procs-1
      n = parent%comm_map_send_ptr_ghost(p+1) - parent%comm_map_send_ptr_ghost(p)
      if (n > 0) call MPI_IRECV(flag_send(parent%comm_map_send_ptr_ghost(p)+1), n, MPI_INTEGER, p, 156, &
                                MPI_COMM_WORLD, req(p), ierr)
   enddo
   do p=0, procs-1
      n = parent%comm_map_recv_ptr_ghost(p+1) - parent%comm_map_recv_ptr_ghost(p)
      if (n > 0) call MPI_ISEND(flag_recv(parent%comm_map_recv_ptr_ghost(p)+1), n, MPI_INTEGER, p, 156, &
                                MPI_COMM_WORLD, req(procs+p), ierr)
   enddo
   call MPI_WAITALL(2*procs, req, MPI_STATUSES_IGNORE, ierr)
   ! new slots: the kept slots of each segment, in order
   call renumber(ptr=parent%comm_map_recv_ptr_ghost, flag=flag_recv, new_ptr=self%comm_map_recv_ptr_ghost, &
                 new_slot=new_recv)
   call renumber(ptr=parent%comm_map_send_ptr_ghost, flag=flag_send, new_ptr=self%comm_map_send_ptr_ghost, &
                 new_slot=new_send)
   if (allocated(parent%comm_map_recv_ghost_cell)) then
      n = count(new_recv(parent%comm_map_recv_ghost_cell(:,1)) > 0)
      if (n > 0) then
         allocate(self%comm_map_recv_ghost_cell(1:n, 1:size(parent%comm_map_recv_ghost_cell, dim=2)))
         c = 0
         do r=1, size(parent%comm_map_recv_ghost_cell, dim=1)
            if (new_recv(parent%comm_map_recv_ghost_cell(r,1)) > 0) then
               c = c + 1
               self%comm_map_recv_ghost_cell(c,:) = parent%comm_map_recv_ghost_cell(r,:)
               self%comm_map_recv_ghost_cell(c,1) = new_recv(parent%comm_map_recv_ghost_cell(r,1))
            endif
         enddo
      endif
   endif
   ! send rows: [b, i, j, k, v, slot, flag, meta]
   if (allocated(parent%comm_map_send_ghost_cell)) then
      n = count(new_send(parent%comm_map_send_ghost_cell(:,6)) > 0)
      if (n > 0) then
         allocate(self%comm_map_send_ghost_cell(1:n, 1:size(parent%comm_map_send_ghost_cell, dim=2)))
         c = 0
         do r=1, size(parent%comm_map_send_ghost_cell, dim=1)
            if (new_send(parent%comm_map_send_ghost_cell(r,6)) > 0) then
               c = c + 1
               self%comm_map_send_ghost_cell(c,:) = parent%comm_map_send_ghost_cell(r,:)
               self%comm_map_send_ghost_cell(c,6) = new_send(parent%comm_map_send_ghost_cell(r,6))
            endif
         enddo
      endif
   endif
   allocate(self%send_buffer_ghost(1:max(1_I4P, self%comm_map_send_ptr_ghost(procs))), source=0._R8P)
   allocate(self%recv_buffer_ghost(1:max(1_I4P, self%comm_map_recv_ptr_ghost(procs))), source=0._R8P)
   call set_restricted_flags
   contains
      subroutine set_restricted_flags
      !< Which parts of a ghost update the kept rows need besides the copies: the boundary conditions when some flagged
      !< cell of this rank is filled by no kept row; the positivity blend when some kept row of any rank is not a plain
      !< copy (flag 1), since the blend touches only inadmissible ghosts and a copy of an admissible state is admissible.
      logical, allocatable :: covered(:,:,:,:) !< Flagged cells filled by a kept row.
      logical              :: derived          !< This rank's kept rows include a non-copy.

      allocate(covered, mold=keep)
      covered = .false.
      derived = .false.
      if (allocated(self%local_map_ghost_cell)) then
         do r=1, size(self%local_map_ghost_cell, dim=1)
            covered(self%local_map_ghost_cell(r,2), self%local_map_ghost_cell(r,6), self%local_map_ghost_cell(r,7), &
                    self%local_map_ghost_cell(r,8)) = .true.
            if (self%local_map_ghost_cell(r,9) /= 1_I8P) derived = .true.
         enddo
      endif
      if (allocated(self%comm_map_recv_ghost_cell)) then
         do r=1, size(self%comm_map_recv_ghost_cell, dim=1)
            covered(self%comm_map_recv_ghost_cell(r,2), self%comm_map_recv_ghost_cell(r,3), &
                    self%comm_map_recv_ghost_cell(r,4), self%comm_map_recv_ghost_cell(r,5)) = .true.
         enddo
      endif
      if (allocated(self%comm_map_send_ghost_cell)) then
         if (any(self%comm_map_send_ghost_cell(:,7) /= 1_I8P)) derived = .true.
      endif
      self%restricted_uncovered = any(keep .and. .not.covered)
      call MPI_ALLREDUCE(derived, self%restricted_derived, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
      endsubroutine set_restricted_flags

      logical function is_kept(b, i, j, k)
      !< Whether the receiving cell of a row is flagged.
      integer(I8P), intent(in) :: b, i, j, k !< Cell.

      is_kept = keep(b, i, j, k)
      endfunction is_kept

      subroutine renumber(ptr, flag, new_ptr, new_slot)
      !< New slots of the flagged slots, segment by segment in order, and the new segment pointers.
      integer(I4P),              intent(in)    :: ptr(0:)      !< Old segment pointers.
      integer(I4P),              intent(in)    :: flag(1:)     !< Flagged slots (1).
      integer(I4P),              intent(inout) :: new_ptr(0:)  !< New segment pointers.
      integer(I4P), allocatable, intent(out)   :: new_slot(:)  !< New slot of each old slot (0: dropped).
      integer(I4P)                             :: q, s, m      !< Counters.

      allocate(new_slot(1:size(flag)), source=0_I4P)
      new_ptr(0) = 0_I4P
      m = 0
      do q=0, size(ptr)-2
         do s=ptr(q)+1, ptr(q+1)
            if (flag(s) == 1_I4P) then
               m = m + 1
               new_slot(s) = m
            endif
         enddo
         new_ptr(q+1) = m
      enddo
      endsubroutine renumber
   endsubroutine make_restricted_ghost_maps

   subroutine destroy_restricted(maps)
   !< Free the arrays make_restricted_ghost_maps builds.
   type(maps_object), intent(inout) :: maps !< The restricted maps.

   if (allocated(maps%local_map_ghost_cell))     deallocate(maps%local_map_ghost_cell)
   if (allocated(maps%comm_map_send_ptr_ghost))  deallocate(maps%comm_map_send_ptr_ghost)
   if (allocated(maps%comm_map_recv_ptr_ghost))  deallocate(maps%comm_map_recv_ptr_ghost)
   if (allocated(maps%comm_map_send_ghost_cell)) deallocate(maps%comm_map_send_ghost_cell)
   if (allocated(maps%comm_map_recv_ghost_cell)) deallocate(maps%comm_map_recv_ghost_cell)
   if (allocated(maps%send_buffer_ghost))        deallocate(maps%send_buffer_ghost)
   if (allocated(maps%recv_buffer_ghost))        deallocate(maps%recv_buffer_ghost)
   endsubroutine destroy_restricted
endmodule adam_maps_object
