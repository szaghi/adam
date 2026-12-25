# Performance: GPU and CPU nodes, uniform-grid scaling

What a GPU node buys over a CPU node, what sets the cost of a cell on an A30 and on an H100, and how FLUME scales inside
a node and across nodes, on two machines: medooza (4 A30 per node, no GPUDirect RDMA) and ESA SpaceHPC (4 H100 per node,
GPUDirect RDMA). **Scaling is measured and claimed on uniform 3-D grids only.** Runtime AMR (the host regrid, 2:1 seams,
reflux, the runtime rank layout) and the 2-D quadtree path (ghost layers along the null axis) are implemented for
accuracy and not yet optimised for performance: their timings are kept as baselines at the end of the page
([The accuracy-first paths](#the-accuracy-first-paths-runtime-amr-and-2-d)), with no scaling claim.

The measurements are the speedup matrix of [#133](https://github.com/szaghi/adam/issues/133) and its grid study; the
harness, the protocol and every table are in
[`src/tests/flume/speedup/README.md`](https://github.com/szaghi/adam/blob/develop/src/tests/flume/speedup/README.md),
the raw tables in its `results/2026-11-23/`, `results/2026-11-24/` and (the H100 nodes) `results/2026-11-25-spacehpc/`. The kernel-level profile of one GPU (where a
step's time goes inside the A30) is the companion study
[`profile-couette3d`](https://github.com/szaghi/adam/blob/develop/src/tests/flume/speedup/profile-couette3d/README.md).

## The matrix

Three flows (*legs*), each on a uniform grid and on two AMR grids that refine to the uniform grid's spacing, so that
the solution where the AMR grid is finest and the global time step are the same: the per-step ratio is the
time-to-solution ratio.

| Leg | Flow | Grid | Scheme | Uniform cells |
|---|---|---|---|---|
| 1 | Woodward–Colella Mach 3 forward-facing step, three realms glued by `auto` seams | 2-D quadtrees, h = 1/1280 (L4), runtime AMR from L1 | WENO-7 characteristic, SSP-54 | 4.13 M |
| 2 | Mach 2 shock diffraction over a sphere, immersed boundary (Euler wall) | 3-D octree, 24³ blocks, h = 1/384 (L4), runtime AMR from L2 | WENO-5 characteristic, SSP-33 | 56.6 M |
| 3 | Coleman–Kim–Moser channel, M_b 1.5, Re_b 3000, isothermal walls, Re_τ ≈ 202 | 3-D octree, 32×24×16 blocks, L3, runtime AMR from L2 (`r = h/η` marker) | `hybrid-kep-weno`, viscous, SSP-54 | 6.29 M |

Each leg has three cases: **uniform** (U), **runtime AMR** (R: regrid every 10 steps) and **frozen AMR** (F: R's grid
and state with `[amr] frequency = 0`). Every backend and rank count starts from the same restart dump (written once,
repartitioned for the reading rank count). A step cost is the median over three repetitions of
$(T_{\rm loop}(110) - T_{\rm loop}(10))/100$, every output off; the grind time is
$g = \text{step cost} \times \text{devices} / N$ (ns per cell-step, devices = GPUs or cores).

The scaling cases are the uniform sphere (2a and the grid study's `wg-*` cases, the same flow on other grids) and
the uniform channel (3a).

**Hardware.** medooza `prod-gn`: a node holds 4 NVIDIA A30 (24 GB) and two Intel Xeon Gold 6338 (64 cores, 4 NUMA
nodes). A *GPU node* is 4 A30 with one MPI rank per GPU (FNL, OpenACC); a *CPU node* is 64 MPI ranks (CPU backend).

## GPU node against CPU node

T(CPU node) / T(GPU node) on the uniform grids:

| Case | Grid | Blocks | GPU node / CPU node |
|---|---|---|---|
| 2a sphere (3-D, WENO-5, IB, SSP-33) | 56.6 M cells, L4 | 4096 of 24³ | 13.8 since #156 lever 2 (11.4 before it; 16.3 before the CPU build flushed subnormals) |
| 3a channel (3-D, hybrid, viscous, SSP-54) | 6.29 M cells, L3 | 512 of 32×24×16 | 14.4 with the CPU fix of [#161](https://github.com/szaghi/adam/issues/161) (16.2 at HEAD before it, 13.8 before the GPU's C4) |
| sphere, grid study | 7.08 M cells, L3 | 512 of 24³ | 11.9 |
| sphere, grid study | 28.1 M cells, L3 | 512 of 38³ | 12.6 |

A GPU node runs the uniform 3-D flows 11 to 14 times faster than a CPU node; on the same flow the factor moves with
the grid. On the CPU node the sphere costs 14.4 µs per cell-step per core on 2a, 12.4 on the 24³ grid and 10.2 on the
38³ grid. The 2a figure is inflated by subnormal arithmetic in its developed state, which slows a few CPU ranks and
not the GPU ([What does not scale](#what-does-not-scale-and-why)): with flush to zero 2a costs 8.74 µs, the cold 24³
grid 8.81–9.54. The two grid-study grids load the GPU node with 1.8 and 7.0 M cells per A30, below 2a's
14.2 M ([what a cell costs](#what-a-cell-costs-on-one-a30)). Larger blocks make both nodes cheaper per cell.
The channel's CPU node was 8-20 % slower per step at HEAD than with the build of the first table (the same node, the
executables alternated): the CPU ghost exchange without its barrier, located and fixed in
[#161](https://github.com/szaghi/adam/issues/161) (see [What does not scale](#what-does-not-scale-and-why), lever 4).
With the fix it costs 3.20 s per step, 1.0 % above the #133 build;
the step case did not slow down (1.26 → 1.22 s with flush to zero).

**On the H100 node** (ESA SpaceHPC; [#160](https://github.com/szaghi/adam/issues/160)): the same comparison inside one
machine, the CPU backend on its 2 AMD EPYC 9454 (96 cores, gfortran 16.2.0 with flush to zero, the medooza CPU leg's
toolchain) against its 4 H100, from the same window dumps:

| Case | CPU node (s) | GPU node (s) | GPU node / CPU node | medooza |
|---|---|---|---|---|
| 2a sphere | 3.90 | 0.187 | 20.8 | 14.2 |
| 3a channel | 1.47 | 0.0609 | 24.2 | 14.4 |
| step (2-D) | 0.578 | 0.0863 | 6.7 | 5.7 |

The H100 node runs the 3-D flows 21–24 times faster than its own CPUs: the H100 is 2.5–3.6 times the A30, the EPYC
node 2.0–2.3 times the Xeon node (1.35–1.53 per core). GPU costs of the C4 tree, as the medooza column here. The
channel's CPU costs are those of the #161 fix on both machines; on the EPYC node the fix is neutral (HEAD ran as fast in
the same job), on medooza's Xeon nodes it removed the slowdown.

## What a cell costs on one A30

![Grind time of the uniform sphere against the block edge: on 1 A30, and the same grids on 1, 2 and 4 A30](/flume/perf-grid-study.png)

The uniform sphere on grids of 2.1 to 28.1 M cells, 1 A30, from 20-step cold starts (the per-cell cost does not
depend on the flow state: 0.5 %, measured on 2a):

| Block edge b (L3, 512 blocks) | 16 | 20 | 24 | 28 | 32 | 36 | 38 | 40 |
|---|---|---|---|---|---|---|---|---|
| cells | 2.10 M | 4.10 M | 7.08 M | 11.2 M | 16.8 M | 23.9 M | 28.1 M | 32.8 M |
| g, ns per cell-step | 63.1 | 54.4 | 51.0 | 47.7 | 46.2 | 44.4 | 43.9 | does not fit |

- **The block size sets the cost of a cell.** The same 192³ grid costs 66.0 ns per cell-step as 4096 blocks of 12³,
  51.0 as 512 of 24³ and 44.0 as 64 of 48³: a block of b³ cells stores (b + 6)³ (WENO-5, 3 ghost layers), and the
  ghost cells are filled and partly computed every stage. Above a few million cells per A30 the load itself matters
  little: 7.1 M cells in 48³ blocks cost what 28.1 M cells in 38³ blocks cost.
- **The matrix's 24³ blocks leave ~16 % on the table**: 51.0 against 43.9–44.0 ns with 38³–48³ blocks.
- **An A30 holds 28.1 M cells of the sphere** (38³ blocks, 88 % of the blocks budget); 32.8 M is refused at
  initialisation (the budget, 0.85 of the 25.2 GB the A30 reports, holds 510 blocks of 46³ stored cells, 512 needed).

## Inside a GPU node

The same grids on 1, 2 and 4 A30 of one node (the right panel of the figure above):

| b | 16 | 20 | 24 | 28 | 32 | 36 | 38 |
|---|---|---|---|---|---|---|---|
| g, 2 A30 / g, 1 A30 | 1.09 | 1.05 | 1.04 | 1.03 | 1.02 | 1.02 | 1.02 |
| g, 4 A30 / g, 2 A30 | 1.30 | 1.25 | 1.22 | 1.18 | 1.19 | 1.16 | 1.13 |

Two A30 cost 2–9 % more per cell than one; four cost another 13–30 %. The node explains the step: its A30 are
NVLink-bridged in pairs (GPU 0–1 and GPU 2–3, 4 × 25 GB/s each way), while between the pairs, and from every GPU to
the InfiniBand card, the path is PCIe plus the inter-socket link. The four GPUs hang off NUMA nodes 0, 1, 3 and 3.

**Rank placement is not the cause.** The default launch leaves three of the four ranks on host cores away from their
GPU's NUMA node (ranks 1 and 3 on NUMA 2, which has no GPU). Pinning each rank to its GPU, to 8 cores of that GPU's NUMA
node and to its memory changes the grind time by −0.8 to 0 % on one and on two nodes (2a, and the 24³ and 38³ grids),
inside the spreads. The halo exchange posts MPI on device buffers (no host staging), so the host core is off its path,
and the cost of the fourth A30 is the link between the NVLink pairs. Pinning does one useful thing: unpinned, every rank
also opens a context on GPU 0, which then has 0.9 GB less free memory than the others; pinned, all four have the same.

## Scaling across nodes

**Strong scaling of the uniform sphere** (2a, 56.6 M cells, 24³ blocks; step cost in s, efficiency against one node):

| Node | 1 | 2 | 4 | 8 |
|---|---|---|---|---|
| GPU nodes (4 A30 each) | 0.780 | 0.491 | 0.260 | 0.167 |
| efficiency | 1 | 0.79 | 0.75 | 0.58 |
| **GPU nodes, since #156 lever 2** | **0.5745** | **0.311** | **0.160** | **0.0852** |
| efficiency | 1 | **0.92** | **0.90** | **0.84** |
| cells per A30 | 14.2 M | 7.08 M | 3.54 M | 1.77 M |
| CPU nodes (64 cores each), gradual underflow | 12.7 | 6.48 | 3.24 | 2.31 |
| efficiency | 1 | 0.98 | 0.98 | 0.69 |
| CPU nodes, linked with `-mdaz-ftz` | 8.92 | – | – | 1.22 |
| efficiency | 1 | – | – | 0.91 |
| **CPU nodes, `-mdaz-ftz`, since #156 lever 2** | **7.9** | – | – | **1.17** |
| efficiency | 1 | – | – | ~0.84 |

Since #156 lever 2 (2026-11-26, the immersed body's ghost exchanges cut from 12 to 3 full ones per step, the other
6 restricted to the cells its eikonal sweeps read) one node runs the sphere 26 % faster and 8 nodes keep 0.84 of
its throughput instead of 0.58: on medooza, without GPUDirect RDMA, the body's exchanges were most of the multi-node
loss. What remains at 8 nodes is mostly the load: 1.77 M cells per A30 in 24³ blocks is where the one-node curve
already rises. The CPU node gains too (8.92 → 7.9 s, the same fewer exchanges), but its runs scatter: two jobs of 3
repetitions each gave 7.7–8.3 s on one node and 1.04–1.19 s on 8, so its efficiency (~0.84 against 0.91) is within
that noise. The largest run is the L5 sphere, 453 M cells on 32 A30 (8 nodes), at 0.604 s per step (0.98 before).

**Weak scaling of the uniform sphere** (g in ns per cell-step; inter-node efficiency = g on one 4-A30 node / g on
8 nodes at the same cells per A30 and the same blocks: an octree level is 8 times the cells, so 4 A30 pair with 32):

| Cells per A30 | Blocks | One node, 4 A30 | 8 nodes, 32 A30 | Inter-node efficiency |
|---|---|---|---|---|
| 14.2 M | 24³ | 55.1 (2a, 56.6 M cells) | 69.3 (L5, 453 M cells) | 0.80 |
| 7.02 M | 38³ | 50.5 (L3, 28.1 M cells) | 67.0 (L4, 225 M cells) | 0.75 |
| 7.02 M, no body | 38³ | 37.1 | 41.3 | 0.90 |
| **14.2 M, since #156 lever 2** | 24³ | **40.6** | **42.7** | **0.95** |
| **7.02 M, since #156 lever 2** | 38³ | **38.4** | **41.4** | **0.93** |

- **The multi-node loss followed the ghost exchanges.** Without the immersed body the same 8-node pair kept 0.90. In
  both runs leaving the node cost 9.7–9.8 ms per ghost exchange; the body's eikonal extension exchanged the ghosts
  4 times per stage instead of once (12 exchanges per step against 3), so it lost 4 times as much. Since #156 lever 2
  the extension's exchanges fill only the few block faces next to the body: with the body the pairs now keep 0.95
  and 0.93, and a cell of the sphere costs 26–24 % less on one node.
- **Leaving the node cost 20–25 % per cell on 8 nodes** with the immersed body at 7–14 M cells per A30 before #156
  lever 2, 5–7 % since. The pair at 38³
  blocks loses more than the one at 24³ although its blocks carry fewer ghost cells: its cells are 15 % cheaper, and at
  half the load per A30 the same exchange weighs more. In throughput the two 8-node runs are equal (478 and 462 M
  cell-steps per second).
- **The weak efficiencies of the first version (0.72–0.73 at 3.5–7 M cells per A30) mixed two costs**: their 1- and
  2-A30 references left out the cross-pair cost of the fourth A30 (13–22 % at those loads), which belongs to the node,
  not to the network.
- **The CPU node scales to 8 nodes since its builds flush subnormal numbers** (2a: strong 0.91 from 1 to 8 nodes, weak
  1.01). Before that it lost half on 8 nodes (weak 0.53, strong 0.69) to subnormal arithmetic on a few ranks, not to
  the network ([What does not scale](#what-does-not-scale-and-why)).

## What does not scale, and why

A measurement-only build timed 22 phases of the step on both backends: face fluxes, local ghost fill, MPI ghost
exchange (pack, post, wait, barriers, unpack), boundary conditions, immersed boundary, integrator, reductions. It
compared one node with 8 at the same load per device.

**On the GPU the multi-node loss is the MPI ghost exchange, all of it** (ms per step, 7.02 M cells per A30, 38³ blocks):

| Phase | 1 node, no body | 8 nodes, no body | 1 node, sphere | 8 nodes, sphere |
|---|---|---|---|---|
| step | 260.5 | 289.0 | 355.3 | 467.0 |
| face fluxes | 208.5 | 208.0 | 207.4 | 208.4 |
| MPI ghost exchange | 12.7 | 43.7 | 50.0 | 172.2 |
| ... waiting for the data | 10.3 | 36.0 | 40.7 | 144.2 |
| ... the two barriers | 0.3 | 3.8 | 0.8 | 12.5 |
| local ghost fill + boundary conditions | 16.7 | 14.4 | 66.7 | 57.4 |

Every compute phase is flat from 1 to 8 nodes; the exchange's growth is 109 % of the step's, nearly all of it waiting
for the data. The reason is the transport: medooza has no GPUDirect RDMA, so the GPU halos travel between nodes at **1.5
GB/s**, against **23.5 GB/s** for the same messages from host memory over the same InfiniBand link (`ucx_perftest`; no
UCX setting tried exceeds 1.9 GB/s). Inside a node, GPU to GPU is 88.5 GB/s across an NVLink pair and 17.7 GB/s between
the pairs. The immersed body makes it worse: its eikonal extension refreshes the ghosts 4 times per stage, 12 exchanges
per step instead of 3, so with the sphere on 8 nodes the ghost update is 49 % of the step, more than the face fluxes.
The two global barriers of each exchange cost 0.4–1.2 % on the GPU.

**On the CPU the culprit is subnormal arithmetic, not the exchange.** The developed state of the sphere holds 745,771
subnormal values (below 2.2 · 10⁻³⁰⁸, in the transverse momenta ahead of the shock) on 76 of 512 ranks. x86 cores handle
them many times slower, so those ranks compute twice as long, and every other rank waits for them at the barriers and
reductions. With flush to zero the same 8-node run drops from 1988 to 1044 ms per step (−47 %), the weak efficiency
rises from 0.51 to 0.93–1.0 (perfect within the CPU node's spread), and one node of 64 ranks runs the 56.6 M-cell sphere
in 7.73 s instead of 11.83 (−35 %). The GPU node / CPU node factor of 16.3 on that case therefore overstated the GPU:
with the CPU build flushing subnormals it is 11.4.

**Ranked, with proposals** (the first applied):

| # | Cost | Gain | Proposal |
|---|---|---|---|
| 1 | subnormal arithmetic (CPU) | −35 to −47 % per step on developed states | **applied**: the GNU builds link with `-mdaz-ftz`, flush to zero from the start ([build notes](/start/install)) |
| 2 | GPU halo between nodes at 1.5 GB/s | up to ~9 ms of the ~12 ms per exchange (estimate) | GPUDirect RDMA on the cluster: on the H100 nodes, which have it, an exchange between nodes waits 0.9–1.4 ms ([below](#another-machine-h100-nodes-with-gpudirect-rdma)); host staging in the code was declined as specific to medooza |
| 3 | 12 ghost exchanges per step with an immersed body | up to 9 of the 12 | **applied** (2026-11-25/26, bitwise): no exchange after the last eikonal sweep (12 → 9), then the two remaining eikonal exchanges restricted to the ghost cells the sweeps read; over both, the step −16 % on 4 H100 and −26 % on 32, the sphere −39 % on 32, and the body no longer costs a multi-node loss (on one H100 node those, not MPI, carry the body's cost; on 8 H100 nodes the MPI exchange is its largest part); [#156](https://github.com/szaghi/adam/issues/156) |
| 4 | two global barriers per ghost exchange | 0.4–1.2 % on the A30 nodes, 0.1–2.5 % on the H100 nodes (timed off on 8 nodes: −1.3 %); on the CPU a loss | **applied** to the GPU exchange (2026-11-25, `update_ghost_mpi_gpu`; suites bitwise). **Reverted on the CPU** ([#161](https://github.com/szaghi/adam/issues/161), 2026-11-27): without them the CPU channel was 9–20 % slower per step, the time spent in the exchange's `MPI_WAITALL` (its messages go by rendezvous, which advances only while both ranks are inside MPI), so `update_ghost_mpi` keeps one barrier before its posts |
| 5 | the link between the NVLink pairs (17.7 GB/s) | part of the 13–30 % of the third and fourth A30 | place neighbouring subdomains on the same NVLink pair (medooza only: the H100 nodes join every pair by NVLink and show no such step) |

## Another machine: H100 nodes with GPUDirect RDMA

The same uniform sphere on ESA SpaceHPC (2026-11-25): 4 NVIDIA H100 per node, **every GPU pair joined by NVLink**
(124.8 GB/s GPU to GPU, all pairs alike), **one 400 Gb/s InfiniBand card per GPU**, and **GPUDirect RDMA working**: GPU
to GPU between nodes at 52.4 GB/s, 34 times medooza's 1.53 (9.8 GB/s with GPUDirect RDMA switched off). The toolchain
is nvfortran 26.3 with CUDA 12.9; every job checked first that no GPU was throttled.

- **A cell costs 2.5–3.0 times less than on an A30** at equal blocks (15–25 ns per cell-step against 44–63), 3.1
  times on the 4-GPU node with the 56.6 M-cell sphere (0.254 s per step against 0.780; since #156 lever 2, 0.195 s
  against 0.575, 2.9 times). An H100 holds at least 147 M cells of this case (an A30 28.1 M).
- **The block size weighs more**: 24³ blocks cost 30 % more per cell than 64³ (on the A30, 24³ against 38³, 16 %). The
  per-cell compute fell 5.5 times, the cost of the stored ghost cells only 2.2 times.
- **Inside a node there is no penalty for the third and fourth GPU**: above ~14 M cells per H100, four GPUs keep
  0.97–0.98 of one GPU's throughput. Below ~2 M cells per H100 a quarter or more is lost: a load that keeps an A30 busy
  is a light one for an H100.
- **Across nodes the sphere keeps 0.99, 0.95 and 0.92 of its throughput per GPU on 2, 4 and 8 nodes** since #156
  lever 2 (re-measured 2026-11-26; before it 0.93, 0.81 and 0.69; the A30 nodes since lever 2: 0.92, 0.90 and 0.84),
  and the 225 M-cell grid 0.99, 0.98 and 0.95 (before: 0.96, 0.90 and 0.83). On 8 nodes the sphere has 1.8 M cells per
  H100 and loses 1.2 ns per cell-step (15.0 against 13.8); before lever 2 it lost 8.1, of which 5.9 came from the small
  load, most of it the body's ghost work that lever 2 removed.
- **At a fixed load, leaving the node costs 2–3 %** since #156 lever 2: from one node to eight (32 H100) the sphere
  keeps 0.98 at 14 M cells per GPU (453 M cells) and 0.97 at 7 M in 38³ blocks (before lever 2: 0.92 and 0.91, 0.97
  without the body; the A30 nodes since lever 2: 0.95 and 0.93). An exchange between nodes costs ~1 ms (medooza: ~10 ms
  on the same loads).
- **The immersed body's cost is ghost work**: on one node it adds 152 ms to a 710 ms step, of which the local ghost fill
  85, boundary conditions 36, the MPI exchange 14 (mostly packing), its own kernels 10; on 8 nodes it adds 40 % (37 ms
  on 93), the MPI exchange the largest part (15), and it takes the strong efficiency of the 225 M-cell grid from 0.955
  to 0.83. Cutting its 12 exchanges per step has to cut the local fills and the boundary conditions too. The first
  cuts are applied (bitwise): the exchange after the last eikonal sweep was redundant (12 → 9 per step), and the two
  exchanges left around the sweeps now fill only the ghost cells the sweeps read (a few block faces next to the body).
  On 8 nodes the body's extra cost fell from 36 to 2 ms per step, and the 225 M-cell grid keeps 0.959 of one node's
  throughput on 32 H100 instead of 0.837; the step is 16 % cheaper on one node and 26 % on 8, the sphere 39 % on 8.
- **Neither barriers nor adapters are the limit**: the two barriers per exchange, already removed from the GPU exchange, cost
  1.3 % on 8 nodes (as on the A30 nodes); using all four network adapters instead of the site's two changes nothing.

The tables, the jobs and the method are in the speedup README's "ESA SpaceHPC" section.
How far the ghost fill itself is from the GPU's memory floor (10–16 % of the copy rate today, 43–57 % with structured
slab copies, 3–5.5 times faster) is measured in the [ghost-fill benchmark](/developer/ghost-fill-benchmark), and so is
the 2:1 fill of an AMR grid, whose density guard now runs once per fine ghost (20–43 % faster on the H100,
[#157](https://github.com/szaghi/adam/issues/157)).

## Device memory

FNL allocates every block-sized device array at the block capacity that its budget computes from the device memory
(`memory_fraction` × memory / realms / (fields × 8 B × stored cells per block)), not at the blocks in use. Measured
with three values of `ADAM_MEMORY_FRACTION` per case on 4 A30 (`nvidia-smi` peaks; the peak is a straight line in the
stored-cell slots of the capacity, residuals below 5 MiB):

| Case | Bytes per stored-cell slot (doubles) | Budget's fields per slot | Memory outside the capacity, per GPU | Needed per A30 at its layout |
|---|---|---|---|---|
| step (3 realms, WENO-7, SSP-54) | 404.9 B (50.6) | 64 | 3.40 GiB | 7.7 GiB (1a, 4 A30) |
| sphere (IB, WENO-5, SSP-33) | 392.4 B (49.1) | 54 | 1.95 GiB | 12.1 GiB (2a, 4 A30) |
| channel (hybrid, viscous, SSP-54) | 493.4 B (61.7) | 69 | 0.75 GiB | 6.7 GiB (3a, 1 A30) |

The budget overestimates a slot by 10–26 % (it counts the face fluxes as full stored blocks), and at its default
fraction 0.85 an A30 keeps 2.5–4.9 GiB free. GPU 0 holds 0.87 GiB more than the others in every run (not identified).
The budget, not the device, sets the sphere's ceiling of 28.1 M cells per A30.

## The accuracy-first paths: runtime AMR and 2-D

Runtime AMR and the 2-D quadtrees are implemented for accuracy; their performance is not optimised yet, and the numbers
below are baselines for that work, not scaling results. Their CPU timings were measured before the GNU builds flushed
subnormal numbers (2026-11-23), so on the developed flows they include that slowdown.

![Step cost of the AMR grids over the uniform grid's, split inside and outside the time steps](/flume/perf-amr-decomposition.png)

| Leg | Node | AMR speedup T(U)/T(R) | Ideal N(U)/N(R) | Frozen grid T(U)/T(F) | Grid efficiency | T(R)/T(F) − 1 |
|---|---|---|---|---|---|---|
| 1 | GPU (4 A30) | 1.04 | 1.59 | 1.40 | 0.89 | 34 % |
| 1 | CPU (64) | 1.06 | 1.59 | 1.42 | 0.90 | 34 % |
| 2 | GPU (4 A30) | 1.48 | 4.02 | 2.04 | 0.51 | 38 % |
| 2 | GPU (4 A30), since [#157](https://github.com/szaghi/adam/issues/157) | 1.73 | 4.02 | 2.37 | 0.59 | 37 % |
| 2 | CPU (64) | 2.20 | 4.02 | 2.73 | 0.68 | 24 % |
| 3 | GPU (4 A30) | 1.25 | 1.78 | 1.60 | 0.90 | 29 % |
| 3 | CPU (64) | 1.03 | 1.78 | 1.43 | 0.81 | 39 % |

The grid efficiency is $[T(U)\,N(F)/N(U)]/T(F)$: 1 when an AMR cell costs what a uniform cell costs. Where the AMR
cost goes:

- **A cell of the sphere's AMR grid costs twice a uniform cell on the A30** (grid efficiency 0.51): at the same
  254–256 blocks per GPU the face fluxes cost the same on both grids, while the intra-rank ghost fill (one map-driven
  kernel that copies same-level ghosts and, on the AMR grid, also interpolates coarse-to-fine and restricts
  fine-to-coarse ones) costs 5.6 times as much: 96 % of the difference. Most of it was the density guard of the
  coarse-to-fine fill, recomputed for every variable of every fine ghost ([ghost-fill benchmark](/developer/ghost-fill-benchmark#amr-neighbourhoods-2-1-seams));
  **since [#157](https://github.com/szaghi/adam/issues/157) it runs once per ghost: the frozen AMR step is 14 % cheaper
  (0.382 → 0.328 s), the runtime step 11 %, the grid efficiency 0.59 and the AMR speedup 1.73** (the same node, the same
  window dumps, before and after alternated; the other legs and every uniform grid unchanged within 1.6 %; on 4 H100
  the frozen step is 11 % cheaper, the grid efficiency 0.46 → 0.52, and the unchanged host regrid is 29 % of the
  runtime step). The fill still costs four times the uniform grid's: the coarse-to-fine arithmetic itself.
- **On the GPU node the runtime overhead is the regrid, which runs on the host** at every regrid step (0.26–1.4 s
  when the grid does not change, 2.0–2.5 s when it does); it scales with the blocks per GPU and stays 22–27 % of a
  runtime step.
- **On the CPU node the regrid is cheap** (1.3 % of the sphere's runtime step) **but the runtime layout is not**: a
  runtime regrid distributes whole sibling sets and splits every realm from rank 0, so the busiest rank keeps the
  uniform grid's load (the step's runtime case: 64,512 cells against a mean of 40,680). The runtime step then costs
  what the uniform step costs, and does not shrink with more ranks (1.19 s on 64, 128 and 256 ranks).
- **The 2-D step's cell costs 1.60 cells of the same step extruded in 3-D** at the same order and load (202 against
  126 ns per cell-step): the boundary-condition kernel refills the `ngc` ghost layers along the null axis at every
  stage (59 % of the 2-D kernel time). The same ghosts cap the step at about 1.7 M cells per A30. A GPU node runs the
  step 5.8 times faster than a CPU node (uniform 5.83, frozen 5.75, runtime 5.72; uniform 5.67 with the CPU flushing
  subnormals), against 11–16 on the 3-D uniform grids.

Timings of these paths on more nodes (baselines; step cost in s on 4 / 8 / 16 / 32 A30 and 64 / 128 / 256 cores):

| Case | GPU nodes 1 / 2 / 4 / 8 | CPU nodes 1 / 2 / 4 |
|---|---|---|
| 1a step uniform (2-D) | 0.216 / 0.119 / 0.070 / – | 1.26 / 0.642 / 0.328 |
| 1b step frozen | 0.154 / 0.089 / 0.057 / – | 0.887 / 0.544 / 0.334 |
| 1c step runtime | 0.207 / 0.119 / 0.076 / – | 1.19 / 1.18 / 1.18 |
| 2b sphere runtime | 0.526 / 0.350 / 0.312 / 0.188 | 5.76 / 3.95 / 3.06 |
| 2c sphere frozen | 0.381 / 0.284 / 0.257 / 0.161 | 4.64 / 3.13 / 1.97 |

![Grind time against cells per device, every case of the matrix](/flume/perf-grind.png)

## What the measurements say about the hypotheses of the plan

The plan of [#133](https://github.com/szaghi/adam/issues/133) stated four hypotheses before the runs, three of them on
the accuracy-first paths:

| Hypothesis | Verdict | The measurement |
|---|---|---|
| H1: on the step, runtime AMR falls well short of its ideal on GPUs (launch floor), and comes close on CPUs | **reformulated** | short of the ideal on both nodes (1.04 and 1.06 of 1.59); no launch floor (the step scales to 0.26 M cells per A30); the losses are the AMR grid and the host regrid on the GPU node, the runtime layout on the CPU node |
| H2: a 2-D cell costs more than two thirds of a 3-D cell at the same order, by the null-axis ghosts | **confirmed** | at the same order and 1.03 M cells per A30 a 2-D cell costs 1.60 3-D cells (202 against 126 ns); the boundary-condition kernel, which refills the null axis's ghost layers every stage, takes 59 % of the 2-D step's kernel time against 10 % in 3-D |
| H3: on the sphere, the GPU runtime overhead is the regrid's host round trip; on the CPU it stays a few percent | **confirmed** | 38 % on 4 A30, all outside the steps, paid at every regrid step (1.4 s) whether or not the grid changes; 1.3 % on the CPU node, whose runtime overhead is inside the steps (half of it the runtime layout) |
| H4: on the channel, T(runtime) ≈ T(frozen) + regrid, the gain from the core alone | **confirmed on the GPU node, refuted on the CPU node** | 4 A30: 0.1432 + 0.0414 = 0.1846 s against 0.1842; the grid coarsens the core only. 64 cores: the runtime layout leaves the busiest rank with the uniform grid's load (gain 1.03) |

## The Riemann and flux-splitting face kernels on RUTH

[#167](https://github.com/szaghi/adam/issues/167) replaced the ideal-gas Euler solvers and system layer by
[RUTH](https://github.com/szaghi/RUTH)'s per-width instances, bitwise (every FLUME regression case, A against B, CPU and
FNL). Their cost, develop (`e47afa81`) against the swap, both built clean on medooza:

**One A30** (`iac_nvf`, LTO, no FMA contraction; one rank, Nsight Systems, the mean per launch; 4 rounds with the order
alternating, the spread of each set of rounds at most 0.22 %; job 1371567):

| Kernel | Case | develop | RUTH | RUTH / develop |
|---|---|---|---|---|
| flux splitting, width 5 | couette `medium`, refined walls | 21.960 ms | 21.951 ms | 0.9996 |
| HLLC (`weno-riemann`), width 5 | `sod-hllc` made 3-D, 512 blocks of 32³ | 35.402 ms | 35.426 ms | 1.0007 |
| HLLC, width 10 (`euler-de`, 2 passive scalars) | the same, blocks of 24³ | 45.049 ms | 45.061 ms | 1.0003 |
| flux splitting, width 10 | the same, `weno` | 66.458 ms | 66.419 ms | 0.9994 |

The device link inlines RUTH's routines into the fused face kernels as it inlined ADAM's: the HLLC kernel keeps 244
registers (255 at width 10) and its stack.

**One CPU node** (`iac_gnu`, `-O2`, 16 ranks, the forest loop, 3 rounds alternating; job 1371570): couette `medium`
uniform 320.3 s against 325.4 s (1.016), `sod-hllc` 3-D 512 blocks of 16³ 18.22 s against 18.46 s (1.013). The CPU
build has no link-time optimisation: gfortran inlined ADAM's `compute_flux` and `compute_eigenvalues` into
`compute_face_split_fluxes` (the same module), and calls RUTH's (another module); the 1–2 % is those calls.

**The barotropic, isothermal and MHD solvers on RUTH** (the remaining wiring of #167; one A30, the same method, 512
blocks of the regression input made 3-D, 4 rounds, spreads at most 0.34 %; jobs 1371654, 1371655, 1371658):

| Kernel | Case | RUTH / develop |
|---|---|---|
| MHD-GLM flux splitting | `orszag-tang`, 32³ | 1.0011 |
| isothermal MHD flux splitting | `iso-mhd-tube2`, 24³ | 0.9993 / 1.0002 |
| barotropic Euler HLLC | `baro-collide-hllc`, 32³ | 0.9724 |
| barotropic MHD-GLM HLLD | `baro-mhd-glm-hlld`, 24³ | 1.0042 |
| ideal MHD HLLD | `rj2a-hlld`, 24³ | **1.0347 / 1.0349** (forest loop 1.023); accepted, #176 D2, below |

The ideal-MHD HLLD face kernel is the one that moved, and the only kernel of its run that did: the same floating-point
operations, local loads and stores and calls in both executables (registers 255, stack 4688 against 4672 bytes), about a
fifth of the instructions scheduled in another order. Writing RUTH's zero ties as one compare per term changed nothing.

**The other MHD face kernels on RUTH, and the ideal HLLD accepted**
([#176](https://github.com/szaghi/adam/issues/176) 2.1, 2.2; one A30, the same method: develop 634b1c39 against the swap,
`rj2a-hlld` made 3-D with 512 blocks of 24³ and each overlay, 4 rounds alternating, the mean time per launch of the
face kernel; job 1373557):

| Face kernel | develop | RUTH | RUTH / develop | spread over the rounds | forest loop |
|---|---|---|---|---|---|
| ideal MHD HLLD (the control) | 31.780 ms | 32.848 ms | 1.0336 | 0.83 % | 1.014 |
| MHD-GLM HLLD | 43.829 ms | 43.410 ms | 0.9904 | 0.56 % | 0.989 |
| MHD-EGLM HLLD | 44.977 ms | 44.639 ms | 0.9925 | 0.23 % | 0.992 |
| ideal MHD LLF | 29.727 ms | 29.737 ms | 1.0003 | 0.29 % | 0.992 |
| ideal MHD HLL | 30.249 ms | 30.238 ms | 0.9996 | 0.31 % | 1.002 |

RUTH's `frame_hlld` runs faster than ADAM's own under the GLM and EGLM wrappers, and the LLF and HLL kernels are even:
the ideal HLLD's 3.4 % (1.0347 in the first measure, 1.0336 here) is the schedule of that one kernel, not RUTH's HLLD.
It is **accepted** (#176 D2 A, 2026-12-14: its rule, all four other kernels within 1.03, taken in the night on the
owner's behalf): about 1.4 % of the ideal-MHD forest loop of this case, for one source of the solver (#167 D1).

**The barotropic libraries on RUTH's pieces, on the CPU** ([#176](https://github.com/szaghi/adam/issues/176) 3.1-3.3:
`mhd_frame_indexes` and `mhd_sum3` now RUTH's, in another module, which gfortran without link-time optimisation does
not inline; one CPU node of medooza, `iac_gnu`, `-O2`, the job holding the node's 64 cores, 16 ranks bound to cores,
the forest loop of the regression input made 3-D, 512 blocks of $8^3$; jobs 1373663, 1373669, 2026-12-14):

| Case | head / develop 9cd7d262 | head / head without 3.1 |
|---|---|---|
| `iso-mhd-tube2` (isothermal MHD split), 3 rounds | 1.026 | |
| the same, 5 rounds | 1.016 (fastest runs 1.018) | **1.004** (fastest runs 1.009) |
| `baro-collide-hllc` (barotropic HLLC), 3 rounds | 0.996 | |
| `iso-collide-hllc` (isothermal HLLC), 3 rounds | 0.979 | |

3.1's own cost, the head against the head with the three barotropic MHD library files of 9cd7d262, is 0.4 % of the
loop (0.9 % on the fastest runs), within its 1 % gate; the rest of the difference to 9cd7d262 is already there without
3.1 (1.012), from the other commits since or the code layout of another build, not resolved further. Spreads over the
rounds 0.7 to 1.4 % (3 rounds) and 1.1 to 2.3 % (5 rounds). On the A30 (device link-time optimisation inlines across
modules) the same kernels are within 0.1 % (job 1373561).

**RUTH's run-time dispatcher** (`ruth_euler_riemann(id, nv, ...)`, RUTH's D4) in the fused HLLC kernel instead of the
named instance, the id a run-time value: 0.980 of the named instance at width 5 and 0.989 at width 10 (4 rounds,
spreads ≤ 0.4 %, results bitwise; job 1371576). FLUME keeps the named instances (D2 R); the dispatcher costs nothing
here.

## The sharp immersed-boundary closure on an A30

The sharp closure (`[solids] closure = silw`, the default since [#178](https://github.com/szaghi/adam/issues/178) 3.4;
on the FNL backend since 4.1) against the legacy one (the eikonal sweeps and the inversion), `shock-sphere-stl` and
`shock-sphere-stl-silw` (32³ cells, a FOSSIL sphere of radius 0.13), 100 steps, 1 rank on one A30, `nsys` kernel
summaries of the official `iac_nvf` builds (the legacy closure: medooza job 1375689; the sharp closure at 924cf389 and
after the night 2026-12-20: jobs 1376558 and 1376969):

![The immersed boundary's share of the device time on an A30](/flume/ib-share.png)

| Closure | device kernel time | IB kernels | share |
|---|---|---|---|
| legacy | 0.877 s | 0.026 s (the sweeps and the inversion) | 2.9 % |
| sharp, 924cf389 | 3.081 s | 2.697 s (the finish 2.675, the sums 0.021, the scatter 0.001) | 87.5 % |
| sharp, now | 0.459 s | 0.056 s (the sums 0.023, the finish 0.032, the scatter 0.001) | 12.2 % |

The sharp closure's run now costs half the legacy one's on the device: its immersed-boundary kernels cost twice the
sweeps', the rest of its step 0.40 s against 0.85 s (not investigated here). The legacy row counts
the sweep kernels only, not their restricted ghost exchanges.

How it got there. The device fill first ran one thread per ghost point that summed its cloud (about a hundred nodes)
and finished the ghost value. In the night 2026-12-19 ([#178](https://github.com/szaghi/adam/issues/178)) the cloud's
sums were spread over 16 lanes per ghost point, reduced in lane order, and the finish (the ten extrapolations, the
eigenvectors, the 5 x 5 solves, the Hermite fills, the positivity loop) ran in a second kernel, one thread per ghost
point. In the night 2026-12-20 the finish was profiled with Nsight Compute and rewritten. Measured the same way
(medooza jobs 1374344, 1375689, 1375883, 1376558, 1376575, 1376780, 1376783 and 1376969):

| build | device kernel time | the fill's kernels |
|---|---|---|
| one kernel (the 4.1 tree) | 3.306 s | 2.921 s |
| sums in lanes, then the finish | 3.158-3.166 s | finish 2.751-2.758 s, sums 0.021 s |
| the finish in gangs of 32, its arguments contiguous (924cf389) | 3.084-3.086 s | finish 2.677-2.678 s, sums 0.021 s |
| the linear weights without the smoothness indicators | 1.368-1.386 s | finish 0.956-0.969 s, sums 0.022 s |
| the finish in four kernels, a component per thread | 1.022-1.033 s | finish 0.61 s (extrapolations 0.290-0.297 s each), sums 0.022 s |
| the smoothness integrals bounded by the polynomials' degrees | 1.008-1.024 s | finish 0.59-0.60 s (extrapolations 0.283-0.292 s each), sums 0.022 s |
| no device heap temporaries in the MR-WENO extrapolation | 0.459-0.461 s | finish 0.032 s (extrapolations 0.003-0.004 s each), sums 0.023 s |

Two profiles found the cost; the first was read wrongly, and the record keeps both:

- Profile 1 (job 1376465, the 924cf389 tree built with `-gpu=lineinfo`, one finish launch): about 300 ghost points
  (the sums' grid: 37 gangs of 128 threads at 16 per point), so the finish ran 10 warps on a GPU of 56
  multiprocessors (1.6 % achieved occupancy, 0.09 instructions per cycle, the multiprocessors idle for 85 % of the
  kernel's 13.6 ms under the profiler's clocks), each warp about 918 thousand instructions for one ghost point. The
  kernel's own instructions showed the MR-WENO smoothness integrals' FP64 divisions (182 per extrapolation, ten
  extrapolations per ghost point), and the night took them for the cost: the first three rows above remove
  divisions or spread them over threads (the linear weights skip the indicators they never read; the four kernels
  run two extrapolations per thread instead of ten; the integrals stop at each polynomial's degree), all bit for bit.
- Profile 2 (job 1376876, the per-component kernels): one warp was active for the whole kernel (1.18 million cycles,
  95711 instructions) while the average warp needed 94 thousand cycles, and the kernel's code has no loop: the
  instructions were in calls out of it, to the device heap. The nonlinear MR-WENO path asked `malloc` for a 40-byte
  temporary (five doubles) and freed it, at four places per extrapolation, all of them one statement: the array
  expression `q(:,0) - q(:,l)` passed to `integral_square` in the loop over the candidate polynomials, which the
  compiler unrolled ([#184](https://github.com/szaghi/adam/issues/184): nvfortran makes an array expression actual a
  device heap temporary). The device heap serialises its callers; every warp holding a ghost point with the nonlinear
  weights (36 of 47) went through it, and the slowest one set the kernel's time. The argument is a local array now: no
  call leaves the finish's kernels (`cuobjdump`), the same ghost values bit for bit, the extrapolation kernels about 80
  times faster. The same commit (4a84d4b8) also made `interpolant` and `derivative` subroutines, taken that night for
  two more temporaries; they were not (array-valued function results, `dq = derivative(dq)` included, allocate nothing:
  #184's reproducer), and the change is harmless, bit for bit. Both builds made the temporaries: the A30's (CUDA 12.9)
  and the workstation's (CUDA 13.3, sm_89: #184's check on the workstation build of that night lists the same loop
  eight times); this page said before that the workstation's did not, from one unrepeated reading of a local build.

On the CPU the same closure is cheaper than the sweeps (the three solid regression cases, 2 ranks: 53, 50 and 5 s
against 149, 113 and 6 s). The share falls on larger grids (the fill grows with the wall's surface, the rest with the
volume).

## Device heap temporaries in the face kernels

The flux-splitting face routines of every FLUME physics set the Lax-Friedrichs speeds of the conservative variant
(`reconstruction_variables = conservative`) with `alpha = alpha(1)`, a whole array assigned from one of its own
elements, which nvfortran 26.9 compiles into a device heap temporary: a `malloc` and a `free` per face, on a heap that
serialises its callers ([#184](https://github.com/szaghi/adam/issues/184), the rule in
[the FNL notes](/developer/fnl#device-heap-temporaries-of-nvfortran)). The speed is now kept in a scalar (F2), and the
reflux positivity limiter reads its corrected state component by component (F3, with FOSSIL's fix of its 2-D cut
cells in the same build). Three builds compared: 4a84d4b8 (before), after F2, after F3.

**The Couette channel** (`profile-couette3d` medium, 20 steps, 300 launches of the face kernel; one A30, `iac_nvf`, one
rank, Nsight Systems; the three builds on the same GPU in 3 rounds of alternating order, the values below by round;
job 1377253):

| | 4a84d4b8 | after F2 | after F3 |
|---|---|---|---|
| conservative: face kernel, ms per launch | 1592.8, 1590.4, 1591.2 | 20.85, 20.83, 20.82 | 20.37, 20.42, 20.36 |
| conservative: device time of the run, s | 484.9, 484.2, 484.4 | 13.50, 13.51, 13.48 | 13.36, 13.41, 13.35 |
| characteristic: face kernel, ms per launch | 21.94, 21.87, 21.92 | 22.23, 22.24, 22.23 | 21.87, 21.90, 21.89 |
| characteristic: device time of the run, s | 13.90, 13.85, 13.91 | 13.98, 14.00, 14.00 | 13.87, 13.90, 13.91 |

With conservative variables the face kernel is 76 times faster after F2 (78 after F3) and the run's device time 36
times shorter; another job on the same node, not alternated, measured the same (face kernel 475.8 and 476.1 s against
6.24 and 6.23 s, job 1377252). Before the fix the conservative variant ran 73 times slower than the characteristic one;
it is now 5-7 % faster, as its missing projection predicts. With characteristic variables, the default of every
committed input, the branch never ran: the call sat in the kernel unexecuted. After F3 the kernel's time is that of
4a84d4b8. After F2 alone it is 1.5 % longer (the means of the rounds), with the same face kernel as after F3,
instruction for instruction: that 1.5 % belongs to where that build's device link placed the code, not to the change.

**The sharp-wall sphere** (`shock-sphere-stl-silw`, 100 steps, characteristic variables, 900 launches of the face
kernel; two runs per build, 4a84d4b8 and after F2 in one job, after F3 in another job on another node; jobs 1377245,
1377247):

| | 4a84d4b8 | after F2 | after F3 |
|---|---|---|---|
| face kernel, s | 0.137, 0.140 | 0.142, 0.138 | 0.141, 0.138 |
| sharp-closure kernels, s | 0.055, 0.056 | 0.057, 0.055 | 0.056, 0.055 |
| device time of the run, s | 0.451, 0.460 | 0.465, 0.455 | 0.461, 0.453 |

**The code** (the FLUME FNL executable built from each tree):

| | 4a84d4b8 | after F2 | after F3 |
|---|---|---|---|
| device heap call sites (`check-device-heap-calls.sh`; jobs 1377244, 1377245, 1377247) | 159 | 29 | 0 |
| Euler face kernel `compute_face_fluxes_s3_dev`: instructions, calls (`cuobjdump -sass`, job 1377255) | 3128, 38 | 3040, 34 | 3040, 34 |

The 29 left after F2 are FOSSIL's 24 and the reflux limiter's 5; the count after F3 is that of a build with FOSSIL's
fix in its dependencies. After F2 the stack of each of the 65 face kernels is 16 bytes smaller (44 kernels) or 32 (21);
their registers move from 10 fewer to 8 more, 37 unchanged (`cuobjdump -res-usage`, job 1377253). The results
are the same bit for bit in every build: every regression case, and 11 flux-splitting cases run with conservative
variables, CPU and A30.

**Not measured:** the reflux positivity limiter (F3; neither timed case runs the positivity limiter), FOSSIL's 2-D cut
cells, conservative variables in any case but the Euler Couette channel (MHD, isothermal and barotropic gases), the CPU
(the fixes are checked there only for identical results), several GPUs, the H100.

## Face-kernel registers and local memory on an AMD GPU

[#175](https://github.com/szaghi/adam/issues/175) measures every face-kernel instance's registers and stack before and
after each of its steps. On the NVIDIA builds the gate is `resource-usage.sh` (cuobjdump); on the AMD builds it is
`src/tests/flume/speedup/resource-usage-amd.py`, which reads the AMDGPU metadata of the code object embedded in the
executable (`llvm-readelf --notes`): VGPRs, SGPRs, the private segment (the stack, bytes per thread: the private arrays
and callee frames that did not fit in registers, i.e. the kernel's scratch traffic) and the spill counts, with no GPU.
The tables below are one MI355X (gfx950, AFAR drop 23.2.1 of flang, OpenMP offload, `--varset "thera_amd gfx950"`), the
branch `amd_performance_175` against its base (develop `9cd7d262`), clean builds, the two executables alternated on the
same node; the committed tables are in `src/tests/flume/speedup/results/2026-12-14-i175-amd/`.

**Step 2.2, the private stencils sized by `S`** (`perf(flume): size the face kernels' private stencils by S instead of
S_MAX`): the stencil arrays of the kernel bodies and the explicit-shape dummies of the library routines take `1-S:S`
(`1-S:S-1` for the split and interpolation fields) from the `S` of the kernel instance; the CPU bodies, the 104
adapter modules and the unit tests follow, since the library interface is one.

| kernel instance (gfx950) | VGPR base → 2.2 | stack B base → 2.2 |
|---|---|---|
| Euler flux splitting, WENO-1 (`s1`) | 130 → 130 | 2568 → 1128 |
| Euler flux splitting, WENO-5 (`s3`) | 162 → 162 | 2712 → 1976 |
| Euler flux splitting, WENO-9 (`s5`) | 164 → 164 | 2712 → 2744 |
| Euler HLLC (`weno-riemann`), WENO-5 | 172 → 172 | 3176 → 2480 |
| Euler HLLC, WENO-9 | 180 → 180 | 3176 → 3248 |
| Euler-de with 2 passive scalars, flux splitting, WENO-5 | 132 → 134 | 7040 → 5288 |
| MHD EGLM flux splitting, WENO-5 | 136 → 136 | 7704 → 6560 |
| MHD GLM HLLD, WENO-5 | 142 → 142 | 5736 → 4872 |

412 of the 992 kernel instances of the executable have a smaller stack; the WENO-9 instances, whose arrays were already
`S_MAX`-sized, move by +32 to +250 B with the compiler's layout, and a few barotropic instances gain 4 to 14 VGPRs.
Time: the Couette `medium` uniform profile (one GPU, step 2, two traces each) gives the face kernels 114.7 → 117.2 ms
and the device busy 210.2 → 212.6 ms; the one-GPU windows `wg-b24` 0.1192 → 0.1182 s and `wg-b54` 0.8857 → 0.8922 s
per step (two passes): neutral within 1 %. Bitwise: the 10-step restarts of both windows and the digests and logs of
71 of the 72 FLUME regression cases are identical to the base's (the 72nd, `glm-pulse`, hit the intermittent device
hang of [#168](https://github.com/szaghi/adam/issues/168) in the base run and passed its golden in the step run); the
same 65 cases pass the committed goldens on both builds, the same 7 stop on `ELISHA_ERR_NO_FFT` (the AMD mode links no
FFT library).

**Step 2.5, the Riemann fallback reduction only in the HLLD modules** (`perf(flume): Riemann fallback reduction only
where a solver can fall back`): the `weno-riemann` face kernels of LLF, HLL and HLLC compile without the
`reduction(+:fallbacks)` (the seven HLLD modules define `FNL_RIEMANN_FALLBACKS` and keep it), and the FNL object
reports the count at the residual-log cadence instead of at every stage. On this toolchain the reduction was never a
separate kernel: the Euler HLLC WENO-5 kernel loses its epilogue (2267 → 1880 instructions, registers and stack
unchanged), the launch counts of a step are the same, and the Couette profile on HLLC (`roofline/input-hllc.ini`)
gives face kernels 1.138 of the base against 1.113 for 2.2 alone, i.e. neutral within the trace spread. The two HLLD
regression cases print the same (empty) fallback report, 72 of 72 digests are bitwise.

The HLLC profile also shows the AMD side of 2.2: with the pipeline not inlined, the S-sized explicit-shape dummies of
the library routines carry run-time strides (`compute_face_interpolation_fields` 1076 → 1139 instructions, 146 → 174
scratch accesses) and the HLLC face kernel is 1.11 of the base's, where the flux-splitting profile moved +2 %.

**Step 2.4, the WENO descaler only when `weno_sigma /= 0`** (`perf(flume): skip the WENO descaler when weno_sigma = 0`):
the library's split and interpolation routines take `with_mu`; false skips the state magnitudes, the `a` accumulation
and the `mu` reduction and returns `mu = 1`, and the kernels pass `rmu = 1` to SETH's kernel, which is exactly what
`0 / mu + 1` gave. On the default link the guards sit inside the inner loops of called routines and cost time (flux
splitting 1.075, HLLC 1.27 of the base); on the inlined link, with `with_mu` a constant, the branch state 2.2 + 2.5 +
2.4 is 0.885 (flux splitting) and 0.936 (HLLC) of the inlined base and the windows 0.94 (the table above). Bitwise is
read on no-FMA builds (`-ffp-contract=off` on both executables): with contraction on, `tgv-small` (the one regression
case with `weights = si`) moved in the last digit of its field maxima, the contraction pattern following the code shape,
as the plan's risk table says.

**Step 2.3, the compile-time direction in the flux-splitting routines** (`perf(flume): compile-time direction in the
flux-splitting face routines`): the seven split routines of the libraries dispatch `select case(d)` once, each case
calling the body with a literal direction; the seven interpolation routines of `weno-riemann` keep the run-time `d`.
Against the inlined base (branch state 2.2 + 2.5 + 2.4 + the dispatchers): Euler WENO-5 flux splitting 2432 → 1152 B
of stack per thread and 263 → 212 VGPRs, the `euler-de` with 2 scalars instance 512 → 340 VGPRs and 5400 → 2072 B,
MHD EGLM 512 → 136 VGPRs; Couette face kernels 102.6 → 70.0 ms (flux splitting, 0.68) and 106.7 → 105.1 ms (HLLC,
0.985); `wg-b24` 0.1085 → 0.0889 s and `wg-b54` 0.8086 → 0.603 s per step (0.82 and 0.75); 72 of 72 regression cases
bitwise on the no-FMA builds, restarts identical. With the interpolation routines dispatched too, the HLLC kernel went
to 350 VGPRs (one wave per SIMD instead of two) and 1.16 of its time while the flux-splitting numbers stayed the same:
the Riemann path keeps the run-time direction until its kernel is instantiated per direction.

**The per-face work as device routines** (`perf(flume): the face kernels' per-face work as device routines, no array in
the kernels`; the AMD step of #175, for LCOMPILER-3473): the four face kernels (flux splitting, `weno-riemann`, their
gravity-edge twins) call a device routine per stencil width, `face_flux_point_s<N>` and `riemann_face_point_s<N>`,
whose locals are the stencil, the split or interpolated fields, the face states and the flux vectors; the kernels keep
only launch-uniform scalars and the device arrays in their clauses. flang maps a `private` array of a target region to
and from the host at every launch and keeps it in scratch; a local of a device routine it keeps in registers where the
constant bounds allow. Against the inlined base (the branch state through 2.3 plus this step), one MI355X:

| measurement | base | device routines | ratio |
|---|---|---|---|
| Euler WENO-5 flux-splitting kernel, stack per thread | 2432 B | 0 B | |
| Euler HLLC WENO-5 kernel, stack per thread | 2688 B | 1160 B | |
| face kernels, flux-splitting Couette 24^3, step 2 | 100.8 ms | 13.0 ms | 0.13 |
| face kernels, HLLC Couette | 102.1 ms | 48.1 ms | 0.47 |
| device busy, flux splitting | 196.2 ms | 107.9 ms | 0.55 |
| `wg-b16` step (2.1e6 cells) | 0.0578 s | 0.0394 s | 0.68 |
| `wg-b24` step (7.1e6 cells) | 0.1087 s | 0.0524 s | 0.48 |
| `wg-b54` step (8.1e7 cells) | 0.8106 s | 0.1962 s | 0.24 |

Restarts bitwise on the three windows, 72 of 72 regression cases bitwise on the no-FMA builds (two hang re-runs). The
flux-splitting kernel's HBM write stream, 61 times its payload in the roofline of #168, was the scratch of its private
arrays; with the arrays in registers the kernel runs at about a third of the FP64 roof. Against develop's default link
the `wg-b54` step is 0.869 → 0.196 s, 4.4 times faster, and the one-GPU grind cost 10.3 → 2.4 ns per cell-step.

**Step 3.1, the residual written into SELAH's register** (`perf(adam): residuals written into SELAH's register, no
per-stage copy`, FLUME FNL): the stage residual goes straight into `rhs_register()`; the per-stage `selah_copy` launch
and its field pass are gone (the Couette profile: the SELAH copy launches 18 → 3 per 3-step run, the copy and ghost-fill group 11 → 6 launches and
2.48 → 1.53 ms per step; `wg-b54` 0.1962 → 0.1891 s, `wg-b24` 0.0524 → 0.0510 s); 72 of 72 regression cases bitwise on
the no-FMA suite, restarts identical. PRISM FNL keeps `set_rhs` until its own pass.

**Step 3.2, the hybrid sensor with one component** (`perf(flume): one-component hybrid sensor and its ghost
exchange`): `psi_gpu` holds one component instead of `nv`; the local ghost fill sizes itself on the array and the MPI
fill skips the rows of the other variables (`v_count = 1`), so the sensor's device traffic is 1/nv of the state's (the
messages keep the state's layout until the comm maps are built per field). tgv-hybrid bitwise against the base on the
no-FMA suite (72 of 72); the non-hybrid profiles unchanged.

**Step 3.3, the hybrid scheme skips WENO on the central faces** (`perf(flume): hybrid skips WENO on central faces`):
the sensor is computed before the face kernels, and for the Euler model without gravity the face kernel skips the
faces the central-flux overwrite writes afterwards, through the predicate both kernels share. On the Couette profile
on `hybrid-kep-weno` (a smooth flow, every face central) the WENO face kernels go from about 13 ms (the device-routine
step) to 2.3 ms per step, the overwrite 28.7 ms and the sensor 1.7 ms stay; tgv-hybrid and the other 71 regression
cases bitwise against the base on the no-FMA suite; the non-hybrid profiles and windows unchanged.

**Stratified hybrid central skip and CPU 1-component sensor** ([#186](https://github.com/szaghi/adam/issues/186) 2.2):
the CPU `psi` buffer is shrunk from `nv` components to `1` (`update_ghost_mpi` bounded by `size(q, 1)`, `fields_number`
overhead $+1$ instead of $+5$); under `[gravity] equilibrium = atmosphere` the density-jump sensor evaluates
$\rho' = \rho - \rho_{\mathrm{eq}}$ against the ghost-filled equilibrium density rather than raw vertical stratification;
and `overwrite_central_fluxes` is ordered before `close_noslip_fluxes` and `compute_gravity_correction` with hybrid edge
kernels (`add_gravity_edge_correction_hybrid{,_dev}`) so `skip_central` runs on both CPU and FNL with external gravity
active (`tgv-hybrid` and `strat2d-amr-balanced` bitwise; $10.5\times$ WENO face-kernel / $1.78\times$ total GPU speedup
on NVIDIA A30 `--varset iac_nvf`, and $27.7\times$ WENO face-kernel / $4.39\times$ total GPU speedup on RTX 4070
`--varset local_nvf`, measured by `nsys` on a $128\times 128\times 128$ 3-D stratified column spanning $6.3$ pressure
decades).

**Why the stack of the kernel is not the whole story on AMD.** The base image keeps `compute_face_split_fluxes`,
`compute_face_interpolation_fields`, RUTH's solvers and SETH's WENO kernels as separate device functions: the Euler
WENO-5 face kernel is 936 instructions with one call, and the split routine alone holds 198 scratch instructions, HLLC
363. The device link of the AMD toolchain does not inline the face pipeline into the kernels, where nvfortran's
`-gpu=lto` does (the +33 % to +65 % of the per-width kernels measured on the A30, the `-35 %` of the device LTO). The
same base source linked with `-Xoffload-linker -mllvm -Xoffload-linker -inline-threshold=100000` inlines it (the face
kernels have no call left, 2583 instructions for the Euler WENO-5 one, VGPRs 162 → 263, stack 2712 → 2432 B, the MHD
EGLM instance at 512 VGPRs with 235 spills, the executable +22 %, the link 1242 s instead of 1018 s): face kernels
112.9 → 102.6 ms (0.91), device busy 206.5 → 198.0 ms, `wg-b24` 0.1181 → 0.1080 s and `wg-b54` 0.8687 → 0.8102 s per
step (0.91 and 0.93), restarts bitwise. On this toolchain the inlining of the device link is the first lever of the
face kernels, and since `build(amd): the device link inlines the face pipeline` it is the AMD template's link line
(`fobos.d/templates.fobos`, `[template-omp-amd]`): the steps of #175 are read against the base linked the same way. With
it, the branch state after 2.2, 2.5 and 2.4 gives face kernels 0.885 (flux splitting) and 0.936 (HLLC) of the inlined
base, `wg-b24` 0.1084 → 0.1017 s and `wg-b54` 0.8074 → 0.761 s per step (0.94), restarts bitwise: the same steps that
cost time on the default link (2.2 alone HLLC 1.11, 2.4 flux splitting 1.075) deliver once `S` and the descaler switch
are constants inside the inlined library code. Euler WENO-5 flux splitting 2712 → 1664 B of stack per thread, Euler
HLLC 3176 → 1920 B, MHD EGLM 7704 → 3360 B. Open: the width-10 instances (`euler-de` with 2 passive scalars) reach the
512-VGPR ceiling under this threshold (the HLLC one with 805 spills), measured separately.

## A checkpoint: one file or one per rank

A field save writes one HDF5 file per rank by default, or with `[IO] shared_file = .true.` one file for all the ranks
([IO6](/cookbook/io#one-file-or-many), [#185](https://github.com/szaghi/adam/issues/185)). What each costs, on medooza's
NFSv4 file system (`/ifs`) and on ESA SpaceHPC's Lustre, CPU backend (gfortran 16.2.0, Open MPI 5.0.11), 64 ranks per
node on 1 and 4 nodes, 3 repetitions, layouts alternating. Two cases of about 0.6 GB a save, each run for 3 steps with
a save at every one (4 saves): the sphere (`make_sphere.py --base-level 3`, 512 blocks of 24³, 7.1 M cells) and the
Couette profile case (`profile-couette3d/input-medium.ini`, 512 blocks of 32³, 16.8 M cells). The time of a save is the
one FLUME prints after it, from the barrier before the first file is opened to the one after the last is closed.
Layouts: a file per rank; one file with the default MPI-IO settings (on NFS, Open MPI's file lock); one file aligned
(`shared_file_align` 4096 on NFS with the lock off, `OMPI_MCA_fs_ufs_lock_algorithm=1`; 1 MiB, the stripe, on Lustre;
`shared_file_threshold` 1 on both). A run was capped at 30 min (15 min for the default lock on 4 NFS nodes).

![The cost of a checkpoint in each layout, medooza NFS and SpaceHPC Lustre](/flume/checkpoint-layouts.png)

| File system | Case | Nodes x ranks | A file per rank | One file, default | One file, aligned |
|---|---|---|---|---|---|
| Lustre | sphere | 1 x 64 | 0.104 s (0.099–0.48) | 1.06 s (0.90–1.58) | 1.23 s (0.87–1.42) |
| Lustre | sphere | 4 x 64 | 0.177 s (0.092–0.23) | 2.90 s (2.52–3.25) | 3.42 s (2.80–4.10) |
| Lustre | couette | 1 x 64 | 0.123 s (0.106–0.141) | 1.30 s (1.13–1.82) | 1.56 s (1.31–2.08) |
| Lustre | couette | 4 x 64 | 0.092 s (0.083–0.30) | 3.25 s (2.82–3.55) | 4.06 s (3.19–4.37) |
| NFS | sphere | 1 x 64 | 0.563 s (0.50–0.63) | 185 s (126–215); 2 of 3 runs capped | 2.75 s (2.42–259) |
| NFS | sphere | 4 x 64 | 0.573 s (0.52–0.65) | no save in 15 min (1 run) | 85 s (2.7–254) of the 8 saves done; 3 of 3 runs capped |
| NFS | couette | 1 x 64 | 0.723 s (0.63–0.91) | 188 s (156–250); 1 of 3 runs capped | 4.67 s (4.31–190) |
| NFS | couette | 4 x 64 | 0.759 s (0.63–0.82) | no save in 15 min (1 run) | 4.7 s (3.9–44.5) of the 4 saves done; 2 of 2 runs capped |

Seconds per save, the median over every save of every repetition, with the range. Files and bytes of every run, and the
statistics: `src/tests/flume/speedup/results/2026-12-22-i185-checkpoint/` (the table and the figure by
`checkpoint_plot.py`, the runs by `checkpoint_layouts.sh`; medooza jobs 1377352 and 1377390, SpaceHPC PBS jobs 201243
and 201275).

- **A file per rank is the fastest everywhere**: 0.09–0.18 s a save on Lustre, 0.56–0.76 s on NFS, the same on 1 and 4
  nodes.
- **On Lustre one file costs 10 to 35 times as much** (1.1–1.6 s on one node, 2.9–4.1 s on four; aligned 12 to 44
  times) and needs no setting:
  written without any lock from 2 nodes it reads back bit for bit (`sod-x`, PBS job 201285). Aligning to the stripe
  with threshold 1 gains no time and pads every dataset to 1 MiB: 4.3 GB a save for the sphere's 0.55 GB, 11.8 GB for
  the Couette case's 0.6 GB (each block field is under 1 MiB).
- **On NFS one file is impractical.** With the default lock a save takes about three minutes on one node (260 to 330
  times a file per rank) and none finished in 15 minutes on four. With the lock off and aligned to the page it takes 2.4–4.9 s
  on one node, but waits of 120–260 s came in 4 saves of 24, and on four nodes no run finished in 30 minutes.
  These are MOTIOn's measures again ([performance guide](https://szaghi.github.io/MOTIOn/guide/performance#one-file-on-nfs)),
  now with ADAM's checkpoints. The aligned files read back bit for bit (A/B of the first repetition on one node, and
  of FLUME `sod-x` and `rotor` on 2 nodes, job 1377351).
- Caveats: medooza's `/ifs` is shared with other users, and this night's regression jobs wrote to it during the runs;
  the 4-node default-lock cells are one run each.

**Where each layout pays.** Keep the default, a file per rank, for checkpoints on both file systems. Choose one file
when a single file is worth 10 to 35 times the save on Lustre (archiving, moving, reading the whole field with one
handle), there without alignment; on NFS only on one node, with the lock off and aligned, and only if waits of minutes
are acceptable.

## Batched vertical HEVI-IMEX column solver

On thin stratified planetary atmospheres (`ratio = 4` full-height quadtree columns, $n_i = n_j = 16$, $n_k = 120$,
$\Delta x / \Delta z \in [5, 40]$; [#186](https://github.com/szaghi/adam/issues/186) step `3.3`), explicit time
stepping is throttled by the vertical acoustic CFL across $\Delta z \ll \Delta x$. Activating
[`[hevi] active = .true.`](./numerics#vertically-implicit-hevi-imex-column-solver-hevi) removes the vertical flux
divergence and vertical gravity work from the explicit residual (`z` WENO5 sweep skipped) and solves the 1-D vertical
acoustic-gravity system implicitly per `(b, i, j)` column (`hevi_solve_columns_dev`, `b` innermost on
`q_gpu(b, i, j, k, v)`, zero inter-block communication, zero device heap calls) inside SELAH's L-stable Ascher–Ruuth–Spiteri
pairs (`ars-222`, `ars-232`, `ars-343`).

![Batched vertical HEVI-IMEX temporal convergence, Klemp top sponge, and A30 wall-clock cost per physical Saturn hour](/flume/hevi-imex-speedup.png)

**One NVIDIA A30** (`iac_nvf`, full device LTO, `-gpu=cc80,cuda12.9,lto,nofma`; 1 MPI rank, 64 blocks of
$16 \times 16 \times 120 = 1.97\ \mathrm{M}$ cells, `[numerics] scheme_space = weno`, `weno-u-5` characteristic,
$\mathrm{CFL} = 0.70$, Saturn `M1` scaling $\Delta z = 3.5\ \mathrm{km}$, $c_0 = 820\ \mathrm{m\,s^{-1}}$, 3
repetitions of $(T_{\mathrm{loop}}(50) - T_{\mathrm{loop}}(10))/40$ at $\Delta x / \Delta z = 20$; `medooza` job
`1378391` on `gnode21`):

| Scheme | $\Delta x / \Delta z = 5$ ($\Delta t$ ratio $3.5\times$) | $\Delta x / \Delta z = 10$ ($6.0\times$) | $\Delta x / \Delta z = 20$ ($11.0\times$, step ms, step / exp-stage) | $\Delta x / \Delta z = 40$ ($21.0\times$) |
|---|---|---|---|---|
| Explicit `runge-kutta-ssp-33` | $100.45\ \mathrm{s/hr}$ ($1.00\times$) | $86.25\ \mathrm{s/hr}$ ($1.00\times$) | $77.21\ \mathrm{s/hr}$ ($58.26\ \mathrm{ms}$, $19.42\ \mathrm{ms/stage}$, $1.00\times$) | $72.60\ \mathrm{s/hr}$ ($1.00\times$) |
| HEVI `ars-222` (2nd-order, 4 regs) | $17.54\ \mathrm{s/hr}$ ($5.73\times$) | $8.80\ \mathrm{s/hr}$ ($9.81\times$) | $4.55\ \mathrm{s/hr}$ ($37.74\ \mathrm{ms}$, **$1.94\times$**, **$16.98\times$**) | $2.38\ \mathrm{s/hr}$ (**$30.57\times$**) |
| HEVI `ars-232` (2nd-order, 6 regs) | $24.15\ \mathrm{s/hr}$ ($4.16\times$) | $12.09\ \mathrm{s/hr}$ ($7.14\times$) | $6.15\ \mathrm{s/hr}$ ($51.01\ \mathrm{ms}$, $2.63\times$, **$12.56\times$**) | $3.16\ \mathrm{s/hr}$ (**$22.95\times$**) |
| HEVI `ars-343` (3rd-order, 10 regs) | $34.04\ \mathrm{s/hr}$ ($2.95\times$) | $17.02\ \mathrm{s/hr}$ ($5.07\times$) | $8.35\ \mathrm{s/hr}$ ($69.30\ \mathrm{ms}$, $3.57\times$, **$9.25\times$**) | $4.06\ \mathrm{s/hr}$ (**$17.90\times$**) |

- **Skipping the vertical WENO5 sweep offsets the column implicit solve.** At $\Delta x / \Delta z = 20$, a complete
  `ars-222` HEVI step ($2$ horizontal WENO5 evaluations + $2$ batched 2-sweep pentadiagonal column solves) costs
  $37.74\ \mathrm{ms}$ — $35\%$ cheaper per step than 3-stage explicit `runge-kutta-ssp-33` ($58.26\ \mathrm{ms}$) and
  $1.94\times \le 2.0\times$ a single 3-D explicit stage ($19.42\ \mathrm{ms}$). On 16 Intel Xeon Gold 6338 CPU ranks
  (`iac_gnu`, 16 blocks, $0.49\ \mathrm{M}$ cells, same job `1378391`), `ars-222`, `ars-232`, and `ars-343` cost
  $1.59\times$, $2.27\times$, and $3.06\times$ an explicit stage and deliver $20.74\times$, $14.56\times$, and
  $10.78\times$ physical-time speedups at $\Delta x / \Delta z = 20$.
- **Physical-time speedup scales linearly with $\Delta x / \Delta z$.** Because $\Delta t_{\mathrm{HEVI}} / \Delta t_{\mathrm{exp}} = 1 + (\Delta x / \Delta z) / 2$
  on an isotropic horizontal grid, third-order L-stable `ars-343` reaches $5.07\times$ on A30 already at
  $\Delta x / \Delta z = 10$, $9.25\times$ at $\Delta x / \Delta z = 20$, and $17.90\times$ at $\Delta x / \Delta z = 40$
  ($30.57\times$ with `ars-222`), while holding a 1 000-step hydrostatic column at $\mathrm{CFL}_{\mathrm{ac}, z} = 20$
  to `0.0` drift, achieving $p_{\mathrm{obs}} = 1.985$ (`ars-232`) and $2.967$ (`ars-343`), and reflecting $0.038\% \le 1\%$
  of upward acoustic packet energy from the Klemp $\sin^2$ top sponge (`src/tests/flume/polar/check_step33.py`).

## Limits

- Two machines: the full matrix on medooza (A30, Xeon Gold 6338), the uniform sphere only on ESA SpaceHPC (H100, no
  CPU node measured there); the AMD MI300X node of the plan is not measured yet.
- The matrix and its multi-node runs use 24³ blocks; the grid study shows 38³–48³ blocks are ~16 % cheaper per cell
  on one A30, so the multi-node numbers are not the best this hardware gives.
- Up to 8 nodes on both machines (32 A30, the most medooza schedules; 32 H100).
- The windows are short (110 steps); two residual biases were measured and are not in these numbers: printing the
  progress lines on every rank costs nothing measurable, and computing the conservation integrals every step costs
  0.9 % on 4 A30.

## Open issues found

| Cost | Where it shows | Proposal |
|---|---|---|
| The regrid runs on the host at every regrid step | 22–27 % of a runtime step on 4 A30, also when the grid does not change | per-phase timers, then marking on the device |
| The runtime layout keeps sibling sets whole and splits every realm from rank 0 | the CPU runtime step stops at 64 ranks; legs 1 and 3 gain nothing from runtime AMR on the CPU node | offset or joint split of the realms, weighted by cells; split sibling sets between regrids |
| A cell of the sphere's AMR grid costs twice a uniform cell on the A30 | grid efficiency 0.51 on 4 A30 | [#157](https://github.com/szaghi/adam/issues/157): the density guard once per fine ghost, **applied** (the 2:1 fill 20–43 % faster on the H100 benchmark, 3–50 % on the A30; the sphere's frozen AMR step 14 % cheaper on 4 A30, grid efficiency 0.51 → 0.59); one kernel per kind of row, measured, not applied (slower on the H100); the copy rows packed and sorted with the receiving block fastest in their own launch, **applied** (C4, bitwise: the copies 3.5–4x faster, the tricubic 2:1 fill −37 % on the H100 and −34 % on the A30 benchmark; [ghost-fill benchmark](/developer/ghost-fill-benchmark#applied-the-copy-rows-in-their-own-launch); the step 2.3–4.6 % cheaper on the sphere and the channel on 4 H100 and 2.4–3.8 % on 4 A30, the launch-bound step unchanged), the guard once per ghost in the inter-realm seam pack too (B4: at the ~1000 rows of a pack of the step its second launch costs more than it saves, the seam fills +0.2 ms per step, the step unchanged); a cooperative prolongation planned (D) |
| A 2-D block stores ghost layers along its null axis; realms share the device equally | the step fits ~1.7 M cells per A30 | no ghosts on a null axis; device share in proportion to stored cells |
| The FNL job's free-memory check sees the batch node only | multi-node jobs | check every node |

*Measured: ADAM `0bcdf870` + the night-2026-11-22 tree (since committed, `6f5e57a1`..`b06f02d3`), CPU gfortran 16.2.0 +
Open MPI 5.0.11 (`iac_gnu`) on medooza (Intel Xeon Gold 6338, 64 ranks per node), FNL nvfortran 26.9, CUDA 12.9, LTO
(`iac_nvf`) on NVIDIA A30 (4 per node): the matrix 2026-11-23 (jobs 1369400-1369597, 1369616), the grid study and the
rank placement 2026-11-24 (jobs 1369668-1369679, 1369687-1369691), the CPU weak pairs (1369694-1369698);
`speedup/run.sh` windows, `analyze.py`, `matrix_plot.py` and `grid_study_plot.py`. H100: ESA SpaceHPC, nvfortran 26.3,
CUDA 12.9, LTO (`spacehpc_nvf`), NVIDIA H100 (4 per node), the 2026-11-24 tree (`2a67b16c`), jobs 183592-183633; #156 lever 2: d68d5f97, 4a029436 and the second part, jobs 184501-184691; the re-measure after lever 2 (HEAD 0984b5f5): jobs 184703-184706 and 184730, `results/2026-11-26-remeasure-l2/spacehpc/`.*
