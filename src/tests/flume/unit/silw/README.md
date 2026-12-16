# SILW stability lab (1-D eigenvalue analysis) and MR-WENO extrapolation checks

Two standalone Python scripts (numpy only, no ADAM build) that reproduce the published stability analyses of the
simplified inverse Lax-Wendroff (SILW) boundary treatment, extend them to the integrators SELAH gives FLUME, and check
the multi-resolution WENO extrapolation used for boundary extrapolation. Nothing here is wired into ADAM: it is
the evidence base for choosing `k_d`, `alpha` and the integrator before a FLUME implementation.

| File | What it checks |
|---|---|
| `silw_scan.py` | eigenvalue ("fixed eigenvalue") stability of the new SILW (Liu et al. 2024), the original SILW, and the diffusion SILW (Li, Shu, Zhang 2017), for Euler, SSP(2,2), SSP(3,3) and SELAH's SSP(5,4) |
| `mr_weno_extrap.py` | the MR-WENO extrapolation of Lu, Shu, Tan, Zhang 2021: order, behaviour at a jump, scaling invariance |
| `results-*.txt` | the outputs of the runs below (committed so the tables can be checked without rerunning) |

## Sources

* **L24**: S. Liu, T. Li, Z. Cheng, Y. Jiang, C.-W. Shu, M. Zhang, *A new type of simplified inverse Lax-Wendroff
  boundary treatment I: hyperbolic conservation laws*, J. Comput. Phys. 514 (2024) 113259, arXiv:2402.10152v1.
  Followed: section 2 (eq. 2.2 grid, Algorithm 1 original SILW, Algorithm 2 new SILW), section 2.3 (linear upwind
  schemes, matrix form `dU/dt = Q U / dx`, homogeneous Dirichlet data, fixed eigenvalues, eq. 2.8), Tables 2.1-2.4,
  Appendix A.
* **LSZ17**: T. Li, C.-W. Shu, M. Zhang, *Stability analysis of the inverse Lax-Wendroff boundary treatment for high
  order central difference schemes for diffusion equations*, J. Sci. Comput. 70 (2017) 576-607. The journal copy is
  closed access; the authors' preprint was read from the Tsinghua MathSciDoc archive
  (`archive.ymsc.tsinghua.edu.cn/pacm_download/113/1120-paper.pdf`). Followed: section 2.1 (central schemes),
  2.2.1-2.2.2 (SILW for Dirichlet and Neumann, Approaches I and II, the threshold `alpha`), 3.1.2 (fixed eigenvalues,
  right ghosts set to 0), 3.2 (fully discrete), Tables 3.1-3.3.
* **LSTZ21**: J. Lu, C.-W. Shu, S. Tan, M. Zhang, *An inverse Lax-Wendroff procedure for hyperbolic conservation laws
  with changing wind direction on the boundary*, J. Comput. Phys. 426 (2021) 109940. No arXiv copy exists; the NSF-PAR
  preprint (`par.nsf.gov/servlets/purl/10226005`) was read, section 2.1, eqs. (2.11)-(2.15) (page 10 checked as an
  image for the exponents of `tau`).
* SSP(5,4): the Shu-Osher coefficients are **parsed at run time** from
  `src/third_party/SELAH/src/lib/selah_schemes.F90`, `case(SCHEME_SSP_54)` (Spiteri-Ruuth 2002, 15 digits of
  Isherwood-Grant-Gottlieb 2018), converted to Butcher form, and `R(z) = 1 + sum_k z^k b^T A^(k-1) 1`. The tableau
  is printed at the top of `results-reproduce.txt` and `results-all-integrators.txt`; `R` matches `1/k!` to 5.6e-16
  for `k <= 4` and has `z^5` coefficient 4.4777e-3.

## How to run

```bash
cd src/tests/flume/unit/silw
python3 silw_scan.py --check                       # ~2 min: exit 1 unless d=5 kd=2 RK3 window = [0.92, 5.11] +-0.02
python3 silw_scan.py --reproduce                   # ~15 min: L24 Tables 2.1, 2.2, 2.3
python3 silw_scan.py --table24                     # ~30 s: L24 Table 2.4 rows vs the eigenvalue verdict
python3 silw_scan.py --all-integrators --kds 2 3   # ~15 min per kd: d=5 windows per integrator and CFL
python3 silw_scan.py --viscous --viscous-all-orders  # ~5 min: LSZ17 Tables 3.1-3.3 + per-integrator kd=1
python3 silw_scan.py --tableau                     # the SSP(5,4) tableau read from SELAH
python3 silw_scan.py --order 5 --kd 3 --alpha 0.88 --cfl 0.8 --rk SSP54   # one point, + semi-discrete max Re s
python3 silw_scan.py --order 5 --kd 2 --cfl 0.8 --rk SSP54                # one window search
python3 mr_weno_extrap.py                          # seconds; exit 0 if the paper-consistent criteria pass
```

Every mode takes `--output FILE`. `--sizes N1 N2` and `--recheck-sizes N3 N4` change the matrix sizes (below);
`--right extrap` replaces the zero right ghosts by order-`d` outflow extrapolation. The scripts pin BLAS to one
thread (batched small eigenproblems run ~10x faster that way); run several modes in parallel instead.
Lint: `ruff check` and `ruff format --check` (default configuration) are clean.

## Method (silw_scan.py)

* Grid `x_j = -1 + (C_a + j) dx`; in units of `dx` the boundary is at `xi = 0`, `x_j` at `C_a + j`, ghosts at
  `C_a - p`.
* Interior: the upwind-biased scheme of odd order `d` on offsets `-k..k-1` (`d = 2k - 1`), derived as exact
  rationals and **asserted equal to L24's printed coefficients** (d = 3, 5, 7, 9); the diffusion schemes likewise
  against LSZ17 section 2.1 (orders 2-10).
* New SILW (L24 Algorithm 2) with zero ILW data: `q(xi) = xi^kd r(xi)`, `r` the degree `d-1-kd` interpolant of
  `p(k alpha)/(k alpha)^kd` at `k = 1..d-kd`, written in `eta = xi/alpha` (well conditioned for any `alpha`).
  Original SILW (Algorithm 1): Taylor terms `k >= kd` from `p`, the rest 0.
* Stability: eigenvalues of `Q` for `N = 60` and `N = 90`; an eigenvalue of `Q_60` within `1e-7 (1 + |s|)` of one
  of `Q_90` is "fixed". Stable iff every fixed `s` has `|R(CFL s)| <= 1 + 1e-10`. Where `Q_60` has an unmatched
  eigenvalue with `|R| > 1` the closure is analysed again with `N = 240, 360` (a boundary mode that decays slowly
  into the interior converges too slowly in `N` to be matched at 60/90; without the recheck the LSZ17 2nd-order
  Dirichlet edge came out 0.478 instead of 0.491). The recheck is skipped when the interior itself is unstable.
* `C_a` grid: `[0, 1)` by `1e-3`, 20 log-spaced points `1e-8..1e-3`, and 20 points `1 - (1e-8..1e-3)` (1060 points).
* `alpha` windows: coarse scan (`alpha` by 0.02 to 3, by 0.05 to 10; coarse `C_a` grid), then bisection of each edge to
  `1e-4` on the full `C_a` grid. A window ending at 10.000 is stable up to the scan limit (L24 also scans `[0, 10]`).
* Viscous `alpha` (LSZ17): Approach I for `C_a < alpha`, II for `C_a >= alpha`; the range is
  `(sup C_a where II fails, inf C_a where I fails]`, each edge bisected in `C_a` to `1e-5`.

## Results

### L24 Table 2.2: periodic CFL limit with RK3

| d | 3 | 5 | 7 | 9 |
|---|---|---|---|---|
| paper | 1.62 | 1.43 | 1.24 | 1.12 |
| computed | 1.6259 | 1.4350 | 1.2438 | 1.1272 |

The paper's values are the computed ones truncated to 2 digits; the scans below use the paper's values.

### L24 Table 2.1: original SILW, minimal `k_d` (RK3, CFL of Table 2.2)

| d | 3 | 5 | 7 | 9 |
|---|---|---|---|---|
| paper | 2 | 3 | 4 | 6 |
| computed | **2** | **3** | **4** | **6** |

### L24 Table 2.3: new SILW, minimal `k_d` and `alpha` window (RK3, CFL of Table 2.2)

| d | paper `(k_d)min` | paper window | computed `(k_d)min` | computed window (`k_d)min`) | next `k_d` |
|---|---|---|---|---|---|
| 3 | 2 | [0.61, 10] | **2** | **[0.607, 10.000]** | - |
| 5 | 2 | [0.92, 5.11] | **2** | **[0.919, 5.115]** | `k_d=3`: [0.893, 10.000] |
| 7 | 2 | [1.34, 1.99] | **2** | **[1.335, 1.992]** | `k_d=3`: [0.979, 5.205] |
| 9 | 3 | [1.29, 2.43] | **3** | **[1.285, 2.436]** | `k_d=4`: [1.202, 5.605] |

`k_d = 1` has no window for any `d`, nor `k_d = 2` for `d = 9` (least unstable `max|R|` 1.42). The edge witnesses
(`results-reproduce.txt`) match L24 Table 2.4 / Appendix A: `d=5` fails at `alpha = 0.9192, C_a = 0.422` and
`alpha = 5.1154, C_a = 0.704` (the paper's inset is at `C_a` 0.69-0.72). The `--check` window is the same with
`--right extrap` and with `N = 120/180, recheck 400/600` (`results-check.txt`).

### L24 Table 2.4 (time-marching verification) against the eigenvalue verdict

All 11 rows agree (`results-table24.txt`): e.g. `d=5, alpha=0.91, C_a=0.38` unstable (`max|R| = 1.0057`),
`alpha=1.00` stable for every `C_a` (`max|R| = 0.852`), `alpha=5.12, C_a=0.70` unstable (1.0013);
`d=9, alpha=2.44, C_a=0.03` unstable (1.0006).

### d = 5, new SILW: windows per integrator (`results-all-integrators.txt`)

Periodic CFL limits of the `d = 5` interior (`|R| <= 1 + 1e-10`): Euler 0, SSP(2,2) 0.0996, SSP(3,3) 1.4350,
SSP(5,4) 1.9896.

| integrator | CFL | interior | `k_d = 2` window | `k_d = 3` window |
|---|---|---|---|---|
| Euler | 1.43 | unstable (`max|R|-1` = 1.34) | [1.377, 1.891] | [0.907, 10] |
| Euler | 0.8 | unstable (0.49) | [1.377, 1.891] | [0.893, 10] |
| Euler | own max | no positive CFL | - | - |
| SSP(2,2) | 1.43 | unstable (1.32) | [1.377, 1.891] | [0.907, 10] |
| SSP(2,2) | 0.8 | unstable (7.6e-2) | [0.672, 7.093] | [0.893, 10] |
| SSP(2,2) | 0.0996 (*) | stable to 1e-10 | [0.363, 10] | [0.893, 10] |
| SSP(3,3) | 1.43 | stable | **[0.919, 5.115]** | [0.893, 10] |
| SSP(3,3) | 0.8 | stable | [0.634, 10] | [0.893, 10] |
| SSP(3,3) | 1.4350 | stable | [0.928, 5.070] | [0.893, 10] |
| SSP(5,4) | 1.43 | stable | [0.604, 10] | [0.893, 10] |
| SSP(5,4) | 0.8 | stable | [0.508, 10] | [0.893, 10] |
| SSP(5,4) | 1.9896 | stable | [1.028, 10] | [0.893, 10] |

"interior unstable" = the periodic scheme alone is unstable at that CFL (interior-limited); the window column then
says only which `alpha` keep the *boundary* (fixed) eigenvalues inside the region, and is no recommendation.
(*) SSP(2,2) with the 5th-order upwind scheme is unstable for every CFL > 0 in exact arithmetic
(`|R(iy)|^2 = 1 + y^4/4` beats the `theta^6` dissipation near `theta = 0`); 0.0996 is where the excess drops below
the 1e-10 tolerance, not a stability limit.

Two kinds of boundary instability, told apart by `--alpha` single-point runs (they print the largest real part of
the fixed eigenvalues):

* `k_d = 2`: every fixed eigenvalue has `Re s < -0.29` for `alpha` in `[0.6, 7.2]` (semi-discrete stable); the window
  edges are fully discrete (`|R(CFL s)| > 1` at large `|s|`), so they move with CFL and integrator. SSP(5,4) at
  FLUME's CFL 0.8 gives the widest window, `[0.508, 10]`.
* `k_d = 3`: the lower edge 0.893 is a **semi-discrete** instability: a real fixed eigenvalue crosses 0 at
  `C_a = 0.157` (`Re s = +3.2e-2` at `alpha = 0.88`, `-2.4e-3` at 0.894). It is the same for every integrator and
  CFL and cannot be cured by `dt`.

### LSZ17 Tables 3.1-3.3: diffusion SILW (`results-viscous.txt`)

Table 3.1 (RK3 CFL `dt/dx^2`): paper 0.628 / 0.471 / 0.415 / 0.386 / 0.368, computed 0.6282 / 0.4711 / 0.4157 /
0.3865 / 0.3681 (orders 2-10). Ranges at the paper's CFL (computed at the exact CFL in the results file):

| order, `k_d` | Dirichlet paper | Dirichlet computed | Neumann paper | Neumann computed |
|---|---|---|---|---|
| 2, 1 | [0.50, 1.00] | [0.491, 1.000] | [0, 0.99] | [0, 1.000] |
| 4, 1 | [0.67, 0.96] | [0.661, 0.963] | [0.27, 0.94] | [0.261, 0.944] |
| 4, 2 | [0.65, 0.99] | [0.647, 0.990] | [0.22, 0.94] | [0.212, 0.942] |
| 6, 1 | [0.59, 0.83] | [0.584, 0.838] | [0.25, 0.90] | [0.246, 0.904] |
| 8, 1 | none | none | [0.20, 0.86] | [0.198, 0.869] |
| 10, 1 | none | none | [0.17, 0.84] | [0.165, 0.845] |

All 30 entries of Tables 3.2-3.3 are in the results file; every computed edge is within 0.01 of the paper, the
lower edges never above it (0.0003-0.01 low). At the exact CFL instead of the 3-digit one the lower edges rise by up
to 0.014 (e.g. 2nd-order Dirichlet 0.496, whose analytic edge is 0.5 exactly at the exact CFL: the fixed mode is
`kappa = C_a/(C_a-1)`, `s = kappa + 1/kappa - 2`, which reaches the end of the symbol range at `C_a = 0.5`).

Per integrator, `k_d = 1`, each at its own periodic CFL limit (Euler 0.5 / 0.375, SSP22 0.5 / 0.375, SSP33 0.6282 /
0.4711, SSP54 1.3329 / 0.9997 for orders 2 / 4): the ranges are **identical for all four integrators**,
Dirichlet [0.496, 1.000] and [0.665, 0.961], Neumann [0, 1.000] and [0.264, 0.944]. The binding fixed eigenvalues
are real and negative, and each integrator's CFL limit maps the end of the (real) symbol range onto its own
real-axis stability limit, so the criterion reduces to "fixed eigenvalue >= minimum of the symbol" for every one.
The brief's "about 0.8 (4th-order Dirichlet), 0.6 (Neumann)" are the `alpha` LSZ17 *used in its numerical tests*
(Tables 4.3 and 4.6: 0.82, 0.60), not range edges; both lie inside the computed ranges.

### MR-WENO extrapolation (`mr_weno_extrap.py`, `results-mr-weno.txt`)

| test | criterion | result |
|---|---|---|
| (a) order, `sin`, `exp`, `C_b` = 0.5, 0.999, `h = 2^-4..2^-9` | value >= 4.8 | min **5.01** PASS |
| | derivative >= 4.8 (brief) | min 4.01 **FAIL by design** |
| | derivative >= 3.8 (LSTZ21: `m`-th derivative is order `5 - m`) | PASS |
| (b) jump in `(x_{N-1}, x_N)`, `c_0 = 0.1` | rel. dev. from `v_N` <= 1e-6 (brief) | 4.0e-5 **FAIL** |
| (b) jump in `(x_{N-2}, x_{N-1})`, `c_0 = 0.1` | same | 1.4e-4 **FAIL** (weights 0.914 on `p_0`, 0.086 on `p_1`) |
| (b) same, `c_0 = 0.01` | | 4.1e-9 (last-cell jump), 9.1e-5 (one cell further) |
| (c) data scaled by `2^k` | bitwise equal weights (brief) | **FAIL**: max `|d omega|` 1.5e-2 smooth, 0.85 jump |
| (c') `dx` scaled by `2^k`, paper's L2 norm | bitwise equal weights | FAIL (8.5e-5) |
| (c') same, norm in the unit variable | bitwise equal weights | PASS (0 difference) |

## Assumptions and discrepancies (marked)

* **[A1]** L24 does not say what closes the right end in its eigenvalue analysis. Default: right ghosts 0 (LSZ17
  section 3.1.2 does this "to eliminate the influence ... from the right boundary"). Order-`d` Lagrange outflow
  extrapolation (`--right extrap`) gives the same `d = 5` window to 4 digits.
* **[A2]** L24 does not give the `N` used to find fixed eigenvalues. 60/90 with a 240/360 recheck; 120/180 with a
  400/600 recheck gives the same `d = 5` window.
* **[A3]** "Fixed" = within `1e-7 (1 + |s|)` between the two sizes. Eigenvalues whose mode decays slowly (`|kappa|`
  near 1) can still be missed close to a window edge; the observed effect is at most ~0.01 in an edge (LSZ17
  2nd-order Dirichlet: 0.491 computed vs the analytic 0.4916 at CFL 0.628).
* **[A4]** The paper's 2-digit CFL values (Table 2.2, Table 3.1) are used for the reproductions; windows at the exact
  CFL are reported too (they differ: SSP33 `d=5 k_d=2` at 1.4350 is [0.928, 5.070]).
* **[A5]** Viscous Approach II at `C_a = 0` is skipped: its boundary node coincides with `x_0`.
* **[A6]** The `C_a` grid adds 20 points near 1 (`1 - 1e-8..1 - 1e-3`) to the brief's grid; L24 Table 2.4 tests
  `C_a = 1 - 1e-6` for `d = 13`.
* **[A7]** MR-WENO norm: LSTZ21 writes "the standard L2 norm on `(x_{N-1}, x_{N+1})`", which carries a `sqrt(dx)`
  and so contradicts the paper's own claim that the weights are independent of `dx` (self-similar). The script
  implements the printed norm by default (`norm="paper"`) and the `dx`-free reading (`norm="reference"`); only the
  latter is self-similar, bitwise.
* **[D1]** Brief vs LSTZ21: the extrapolated first derivative is 4th order (eq. 2.15, "order `5 - m`"), so the
  brief's ">= 4.8 for the derivative" cannot hold; observed 4.01.
* **[D2]** Brief vs LSTZ21: the weights cannot be invariant under data scaling, bitwise or not: `epsilon = 1e-4` is
  absolute, and `tau` adds a term quadratic in the data (`|beta_l - beta_4|`) to a cubic one (`||q_0 - q_l||^3`).
  Invariance holds only under `dx` scaling, test (c').
* **[D3]** Brief vs LSTZ21: with the paper's `c_0 = 0.1` the extrapolation "tends to" the constant one (weight
  0.9998 on `p_0` for a last-cell jump) but stays 4e-5 away, not 1e-6; `c_0 <= 0.03` is needed for the brief's
  bound. For a jump one cell further, `p_1` (2-point, on the smooth side) keeps weight ~0.06-0.09 whatever `c_0`:
  the result is close to the linear extrapolation of the two smooth points, which is the better answer there.
* **[D4]** Brief: "the k_d = 1 viscous ILW ... the alpha (their parameter)": in LSZ17 `alpha` is the threshold
  between Approaches I and II, not an auxiliary-point distance as in L24; the two `alpha`s are unrelated.
* **[D5]** The brief writes the MR-WENO hierarchy as "p_r on {P0..P_r} plus q0"; LSTZ21 defines `q_r` on
  `S_r = {x_{N-r}..x_N}` and `p_r` by eq. (2.11). The script follows the paper.
* Not done: L24 `d = 11, 13` (not requested); a GKS (normal-mode) analysis independent of the matrix size; the
  time-marching runs of L24 Table 2.4 (the eigenvalue verdicts at its points are compared instead).
