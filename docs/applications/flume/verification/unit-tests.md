# Unit tests

The unit tests pin the building blocks below the solver: the eigensystems, the fluxes and Riemann solvers, the
positivity limiter, the WENO tables and weights, and the library pieces FLUME relies on (the tree lookup, the quadtree
seam exchange, the Poisson solvers). Each device twin (`_fnl`) also asserts the device result equal to the host one.

## FLUME

Sources in `src/tests/flume/unit/`.

| Test | What it pins |
|---|---|
| `test_flume_euler_library` (+ `_fnl`) | Euler eigensystem, flux, Roe average, split consistency; RS(q, q) = f(q) for LLF/HLL/HLLC, HLLC exact on a contact, positive first-order updates; the `si` descaler of planar and static states within $10^8$ of the largest (host); device = host |
| `test_flume_mhd_library` (+ `_fnl`) | MHD, GLM and EGLM eigensystems (including degenerate states), fluxes, auxiliary variables, cyclic invariance; the `si` descaler of planar, field-free and static states within $10^8$ of the largest; $\alpha_f$, $\alpha_s$ to full relative accuracy at high and low β with $\mathbf{B}$ near the normal, against quadruple precision ([#79](https://github.com/szaghi/adam/issues/79)) (host); device = host |
| `test_flume_mhd_riemann` (+ `_fnl`) | MHD LLF/HLL/HLLD without cleaning, with GLM and with EGLM: consistency, HLLD exact on contact, tangential and rotational discontinuities, cyclic invariance bitwise, positive updates, EGLM = GLM bitwise at $\psi = 0$; device = host |
| `test_flume_mirror_riemann [--3d]` | the mirror symmetry of LLF, HLL and HLLD, bit for bit ([#138](https://github.com/szaghi/adam/issues/138), [#166](https://github.com/szaghi/adam/issues/166)): $F(Pq_R, Pq_L) = -P F(q_L, q_R)$ under four mirrors, 200 000 random pairs, MHD, GLM, EGLM and isothermal; 2-D states, or every component with `--3d` | 0 mismatches in both; before #166 3446 to 10 145 per solver in 3-D |
| `test_flume_mirror_projection [--3d]` | the mirror symmetry of the characteristic projection, bit for bit (#166): right eigenvectors, projected fields, descaler, back-projected states and fluxes of 20 000 random stencils and their images; Euler, MHD, GLM, EGLM and isothermal | 0 mismatches in 2-D and 3-D; before #166 the back-projection alone, 493 819 (2-D) and 807 995 (3-D) in all |
| `test_flume_positivity` | PV-0, the limiter on random admissible states with perturbed fluxes (Euler, MHD, EGLM): every limited update positive and above the relative floor, the limiter needed and acting; a NaN or infinite high-order flux replaced by the backbone flux; inadmissible face ghosts blended above the floors, every other value untouched; a cell with a 2:1 seam face (mean donor-state backbone) admissible for any seam factor up to its own, and not without the limiter |
| `test_flume_weno_weights` | NV-1 of issue [#49](https://github.com/szaghi/adam/issues/49), on SETH's kernels through the adapter since [#139](https://github.com/szaghi/adam/issues/139) S6: with `[weno] weights = si`, WENO($2^n v$) = $2^n$ WENO($v$) bitwise for every scheme, reconstruction and interpolation, random stencils from $10^{-12}$ to $10^{12}$; the `js` weights fail it (negative control); quadratic data reproduced by both; zero data stay zero |

```bash
fobis build --mode test-flume-<name>-gnu                         # host
fobis build --mode test-flume-<name>-fnl-nvf --varset local_nvf  # device twin
```

## Library tests used by the FLUME cases

| Test | Sources | What it pins | Case |
|---|---|---|---|
| `test_tree_closest_block` | `src/tests/amr/` | the tree lookup of the seam peers on binary trees, quadtrees and octrees, including a single-block tree ([#54](https://github.com/szaghi/adam/issues/54)) | [multi-realm runs](./euler/multi-realm) |
| `test_quadtree_seam_ghost` (+ `-fnl-nvf`) | `src/tests/amr/` | the 2:1 seam exchange on a linear field: octree, quadtree `nk = 4` and `nk = 1`, 1 to 3 ranks; the device exchange equal to the CPU one, bit for bit ([#46](https://github.com/szaghi/adam/issues/46)) | [quadtree AMR](./mhd/quadtree-amr) |
| `test_elliptic_adapter` (+ `-fnl-nvf`, `_xfail`) | `src/tests/elliptic/` | the elliptic adapter ([#136](https://github.com/szaghi/adam/issues/136)): ADAM's grid and field onto ELISHA's solver against the discrete residual, the continuum potential and the two paths on one problem; the regrid rebuild; the fixed V-cycle (D9) and non-convergence as a warning (D11); `_xfail`: a refused setup stops with ELISHA's code. The solvers' own verification is [ELISHA's](https://szaghi.github.io/ELISHA/verification/) | [FFT Poisson solver](./self-gravity/fft-poisson) |
| `test_seth_smoke` (+ `-fnl-nvf`, `-fnl-omp-amd`) | `src/tests/seth/` | the SETH dependency ([#139](https://github.com/szaghi/adam/issues/139) S1): every WENO-JS width with its weights ratios and the scale-invariant descaler, 4096 faces, on the host and in one device loop; bitwise in the CPU build, within 8 eps on the device (the device compiler contracts other products into FMAs: 5 eps measured on an RTX 4070) | every WENO case, from #139 S3 |
| `test_ib_fossil_query` (+ `-fnl-nvf`) | `src/tests/ib/` | the FOSSIL dependency ([#170](https://github.com/szaghi/adam/issues/170) 0.1): an icosphere STL (1280 facets) loaded by FOSSIL, watertight, its signed distance at 1000 points within the sagitta of the analytic sphere's ($2.26\times10^{-3}$ R; measured $2.23\times10^{-3}$), unit normals, feet on the faceted surface; on the device the same queries, bitwise equal to the host's. The `-fnl-nvf` mode builds with `-Mnofma` on the host too, in its own object directories: with the template's `-fast` the host contracts to FMAs and differs from the device by one ulp at 662 of the 1000 points | the FOSSIL solids (#170) |
| `test_stepper_object` | `src/tests/rk/` | the SELAH adapter ([#132](https://github.com/szaghi/adam/issues/132)): the scheme mapping, the stored fields, one step of $y' = -y$ per scheme on an ADAM-shaped field (unmasked, masked, both layouts), the stage weights and times, the scratch registers. The tableaux themselves (order conditions, SSP coefficients, bitwise ADAM's former ones) are SELAH's tests | every case (the time integrator) |

Build modes: `test-tree-closest-block-gnu`, `test-quadtree-seam-ghost-gnu` (`-fnl-nvf`), `test-elliptic-adapter-gnu`
(`-fnl-nvf`), `test-elliptic-adapter-xfail-gnu`, `test-seth-smoke-gnu` (`-fnl-nvf`, `-fnl-omp-amd`),
`test-stepper-object-gnu`, `test-ib-fossil-query-gnu` (`-fnl-nvf`).

## FLUME tests run by the verification legs

Host programs called by a leg of a verification `check.sh`, with the sources next to the case.

| Test | Sources | What it pins | Case |
|---|---|---|---|
| `test_sgs` | `src/tests/flume/verification/turbulence/` | the pointwise subgrid-scale formulas (Vreman, WALE, Sigma) for velocity gradients read on stdin, compared by `sgs_oracle.py` with its own computation ([#119](https://github.com/szaghi/adam/issues/119), T1) | [SGS models](./turbulence/sgs-models), leg sg1 |
| `test_kep` | `src/tests/flume/verification/turbulence/` | the central flux of the hybrid scheme on periodic lines along x, y, z: order $\ge 5.5$ on every component (n = 32, 64, 128), the discrete kinetic energy identity within $10^{-12}$ of its scale, pressure equilibrium across a 100:1 step within $10^{-12}$ ([#119](https://github.com/szaghi/adam/issues/119), T2) | [hybrid scheme](./turbulence/hybrid-scheme), leg hy3 |
| `test_wall_model` | `src/tests/flume/verification/turbulence/` | the wall models pointwise: the laminar limit, the log layer against a fine quadrature, the Crocco relation with $Pr = Pr_t$, the same under Sutherland's law, and the inverse-transformation model ([#119](https://github.com/szaghi/adam/issues/119), T3.4, T3.5) | [channel](./turbulence/channel), leg wm2 |
| `test_inflow_df` | `src/tests/flume/verification/turbulence/` | the digital-filter inflow generator on its plane alone: the prescribed Reynolds stresses (layer sums within 3 %, every node within 10 %), the temporal and spanwise correlations, a periodic span, a bitwise restart ([#119](https://github.com/szaghi/adam/issues/119), T3.7) | [boundary layer](./turbulence/boundary-layer), leg tb1 |
| `test_flume_user_criterion` | `src/tests/flume/verification/regrid/` | the FLUME CPU driver plus a registered refinement criterion (`[amr_marker_N] mode = 6`) that reproduces the built-in box marker ([#110](https://github.com/szaghi/adam/issues/110), P4) | [multi-realm under runtime AMR](./runtime-amr/multi-realm), leg 10 |

Build modes: `test-sgs-gnu`, `test-kep-gnu`, `test-wm-gnu`, `test-df-gnu`, `test-flume-user-criterion-cpu-gnu`.
