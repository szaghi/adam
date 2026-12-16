#!/usr/bin/env python3
"""Eigenvalue stability lab for the new simplified inverse Lax-Wendroff (SILW) boundary treatment.

Model problem and method follow Liu, Li, Cheng, Jiang, Shu, Zhang, "A new type of simplified inverse
Lax-Wendroff boundary treatment I: hyperbolic conservation laws", J. Comput. Phys. 514 (2024) 113259,
arXiv:2402.10152 (cited below as L24):

* u_t + u_x = 0 on (-1, 1), inflow at x = -1, grid x_j = -1 + (C_a + j) dx (L24 eq. 2.2);
* interior: the linear upwind-biased conservative scheme of odd order d (L24 section 2.3), the linear
  prototype of WENO; its coefficients are derived here (exact rationals) and checked against L24's list;
* left ghosts: the new SILW (L24 Algorithm 2): p interpolates x_0..x_{d-1}; q has q^(k)(-1) = ILW data for
  k < k_d and q(-1 + k alpha dx) = p(-1 + k alpha dx) for 1 <= k <= d - k_d; u_{-p} = q(x_{-p});
  the original SILW (L24 Algorithm 1) is available as ``--classic``;
* homogeneous Dirichlet data g = 0 (L24 section 2.3), so every ILW derivative is 0 and dU/dt = Q U / dx;
* stability: the "fixed" eigenvalues s of Q (those that do not move when N changes, L24 section 2.3) must
  satisfy |R(CFL s)| <= 1 + 1e-10 for the Runge-Kutta stability polynomial R.

The viscous branch (``--viscous``) follows Li, Shu, Zhang, "Stability analysis of the inverse Lax-Wendroff
boundary treatment for high order central difference schemes for diffusion equations", J. Sci. Comput. 70
(2017) 576-607 (cited as LSZ17): u_t = u_xx, central schemes of even order, SILW with Approach I / II
selected by the threshold alpha (LSZ17 section 2.2), right ghosts set to 0 (LSZ17 section 3.1.2).

Every assumption the papers leave open is listed in README.md next to this file.
"""

from __future__ import annotations

import argparse
import os
import sys
import time

# One BLAS thread: the batched eigenvalue problems are small (N <= 360); threading them is 10x slower here.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
from collections.abc import Sequence  # noqa: E402
from dataclasses import dataclass  # noqa: E402
from fractions import Fraction  # noqa: E402
from math import factorial  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from numpy.typing import NDArray  # noqa: E402

FloatArray = NDArray[np.float64]
ComplexArray = NDArray[np.complex128]

STABILITY_TOL = 1.0e-10  # |R(z)| <= 1 + STABILITY_TOL counts as stable (brief)
FIXED_TOL = 1.0e-7  # two eigenvalues of Q_N1, Q_N2 are "the same" if |s1 - s2| < FIXED_TOL (1 + |s1|)
DEFAULT_SIZES = (60, 90)  # N of the two matrices compared to find the fixed eigenvalues
RECHECK_SIZES = (
    240,
    360,
)  # N used again where an unmatched eigenvalue of Q_N1 has |R| > 1 (slowly decaying mode)
ALPHA_MAX = 10.0  # L24 scans alpha in [0, 10]
SELAH_SCHEMES = (
    Path(__file__).resolve().parents[4]
    / "third_party"
    / "SELAH"
    / "src"
    / "lib"
    / "selah_schemes.F90"
)

# L24 section 2.3: the linear upwind-biased schemes, coefficients of f_{j-k} .. f_{j+k-1} in
# L_h(u)_j = -(1/dx) sum_m c_m f_{j+m}; d = 11, 13 are not used here.
PAPER_UPWIND: dict[int, tuple[str, ...]] = {
    3: ("1/6", "-1", "1/2", "1/3"),
    5: ("-1/30", "1/4", "-1", "1/3", "1/2", "-1/20"),
    7: ("1/140", "-7/105", "3/10", "-1", "1/4", "3/5", "-1/10", "1/105"),
    9: ("-1/630", "1/56", "-2/21", "1/3", "-1", "1/5", "2/3", "-1/7", "1/42", "-1/504"),
}
# LSZ17 section 2.1: the central schemes for u_xx, coefficients of u_{j-d/2} .. u_{j+d/2}.
PAPER_CENTRAL: dict[int, tuple[str, ...]] = {
    2: ("1", "-2", "1"),
    4: ("-1/12", "4/3", "-5/2", "4/3", "-1/12"),
    6: ("1/90", "-3/20", "3/2", "-49/18", "3/2", "-3/20", "1/90"),
    8: ("-1/560", "8/315", "-1/5", "8/5", "-205/72", "8/5", "-1/5", "8/315", "-1/560"),
    10: (
        "1/3150",
        "-5/1008",
        "5/126",
        "-5/21",
        "5/3",
        "-5269/1800",
        "5/3",
        "-5/21",
        "5/126",
        "-5/1008",
        "1/3150",
    ),
}
# L24 Table 2.2 (RK3 periodic CFL limit), Table 2.1 (original SILW), Table 2.3 (new SILW).
PAPER_CFL_RK3: dict[int, float] = {3: 1.62, 5: 1.43, 7: 1.24, 9: 1.12}
PAPER_TABLE_21: dict[int, int] = {3: 2, 5: 3, 7: 4, 9: 6}
PAPER_TABLE_23: dict[int, tuple[int, float, float]] = {
    3: (2, 0.61, 10.0),
    5: (2, 0.92, 5.11),
    7: (2, 1.34, 1.99),
    9: (3, 1.29, 2.43),
}
# LSZ17 Table 3.1 (RK3 periodic CFL dt/dx^2), Tables 3.2 (Dirichlet) and 3.3 (Neumann): alpha ranges.
PAPER_CFL_VISCOUS_RK3: dict[int, float] = {
    2: 0.628,
    4: 0.471,
    6: 0.415,
    8: 0.386,
    10: 0.368,
}
PAPER_TABLE_32: dict[tuple[int, int], tuple[float, float] | None] = {
    (2, 1): (0.5, 1.0), (4, 1): (0.67, 0.96), (4, 2): (0.65, 0.99), (6, 1): (0.59, 0.83), (6, 2): (0.52, 0.90),
    (6, 3): (0.61, 0.90), (8, 1): None, (8, 2): (0.33, 0.85), (8, 3): (0.51, 0.85), (8, 4): (0.49, 0.85),
    (10, 1): None, (10, 2): (0.27, 0.83), (10, 3): (0.47, 0.82), (10, 4): (0.41, 0.82), (10, 5): (0.41, 0.82),
}  # fmt: skip
PAPER_TABLE_33: dict[tuple[int, int], tuple[float, float] | None] = {
    (2, 1): (0.0, 0.99), (4, 1): (0.27, 0.94), (4, 2): (0.22, 0.94), (6, 1): (0.25, 0.90), (6, 2): (0.21, 0.88),
    (6, 3): (0.24, 0.88), (8, 1): (0.20, 0.86), (8, 2): (0.12, 0.82), (8, 3): (0.22, 0.82), (8, 4): (0.21, 0.82),
    (10, 1): (0.17, 0.84), (10, 2): (0.07, 0.76), (10, 3): (0.21, 0.77), (10, 4): (0.17, 0.77), (10, 5): (0.18, 0.77),
}  # fmt: skip
FLUME_CFL = 0.8
CHECK_WINDOW = (0.92, 5.11)
CHECK_TOL = 0.02


class SilwLabError(RuntimeError):
    """Raised when an input of the lab is inconsistent (missing tableau, unknown scheme, ...)."""


# --------------------------------------------------------------------------------------------------------------------
# Interior schemes
# --------------------------------------------------------------------------------------------------------------------
def fd_weights_exact(offsets: Sequence[int], derivative: int) -> list[Fraction]:
    """Exact finite-difference weights of the given derivative on integer offsets (unit spacing).

    Parameters
    ----------
    offsets : sequence of int
        Stencil offsets m of u_{j+m}.
    derivative : int
        Order of the derivative approximated at offset 0.

    Returns
    -------
    list of Fraction
        Weights w_m with sum_m w_m m^k = k! delta_{k,derivative} for k < len(offsets).
    """
    n = len(offsets)
    mat = [
        [Fraction(o) ** k for o in offsets]
        + [Fraction(factorial(k) if k == derivative else 0)]
        for k in range(n)
    ]
    for col in range(n):  # Gauss-Jordan in exact arithmetic
        piv = next(r for r in range(col, n) if mat[r][col] != 0)
        mat[col], mat[piv] = mat[piv], mat[col]
        pivot = mat[col][col]
        mat[col] = [v / pivot for v in mat[col]]
        for r in range(n):
            if r != col and mat[r][col] != 0:
                factor = mat[r][col]
                mat[r] = [a - factor * b for a, b in zip(mat[r], mat[col], strict=True)]
    return [mat[r][n] for r in range(n)]


def upwind_coefficients(order: int) -> tuple[NDArray[np.int64], FloatArray]:
    """Offsets and coefficients c_m of the linear upwind-biased scheme, u_x(x_j) ~ sum_m c_m u_{j+m} / dx.

    The scheme of odd order d = 2k - 1 uses offsets -k .. k - 1 (L24 section 2.3); the exact weights are
    compared with L24's printed list, and a mismatch raises.
    """
    if order % 2 == 0:
        raise SilwLabError(f"upwind-biased order must be odd, got {order}")
    k = (order + 1) // 2
    offsets = list(range(-k, k))
    weights = fd_weights_exact(offsets, 1)
    if order in PAPER_UPWIND and weights != [Fraction(s) for s in PAPER_UPWIND[order]]:
        raise SilwLabError(
            f"derived upwind weights of order {order} differ from L24 section 2.3: {weights}"
        )
    return np.array(offsets, dtype=np.int64), np.array([float(w) for w in weights])


def central_coefficients(order: int) -> tuple[NDArray[np.int64], FloatArray]:
    """Offsets and coefficients of the central scheme for u_xx of even order (LSZ17 section 2.1)."""
    if order % 2 == 1:
        raise SilwLabError(f"central order must be even, got {order}")
    half = order // 2
    offsets = list(range(-half, half + 1))
    weights = fd_weights_exact(offsets, 2)
    if order in PAPER_CENTRAL and weights != [
        Fraction(s) for s in PAPER_CENTRAL[order]
    ]:
        raise SilwLabError(
            f"derived central weights of order {order} differ from LSZ17 section 2.1: {weights}"
        )
    return np.array(offsets, dtype=np.int64), np.array([float(w) for w in weights])


def lagrange_weights(nodes: FloatArray, x: float) -> FloatArray:
    """Weights w_l with p(x) = sum_l w_l u_l for the interpolant p of (nodes_l, u_l)."""
    w = np.ones(nodes.size)
    for i in range(nodes.size):
        for j in range(nodes.size):
            if i != j:
                w[i] *= (x - nodes[j]) / (nodes[i] - nodes[j])
    return w


def monomial_matrix(conditions: FloatArray) -> FloatArray:
    """Inverse of a square condition matrix: rows of the result map the data to monomial coefficients."""
    return np.linalg.inv(conditions)


# --------------------------------------------------------------------------------------------------------------------
# Ghost-point closures (all lengths in units of dx, xi = (x - x_b) / dx, boundary at xi = 0, x_j at xi = C_a + j)
# --------------------------------------------------------------------------------------------------------------------
def ghosts_new_silw(order: int, kd: int, alpha: float, ca: float) -> FloatArray:
    """Ghost weights of the new SILW (L24 Algorithm 2) for homogeneous inflow data.

    Returns G of shape (k, d), u_{-p} = sum_l G[p-1, l] u_l, k = (d + 1) / 2 ghosts. With zero ILW data
    the extrapolant is q(xi) = xi^kd r(xi), r of degree d - 1 - kd; r is written in the variable
    eta = xi / alpha on the nodes eta = 1 .. d - kd, which keeps the system well conditioned for any alpha.
    """
    k = (order + 1) // 2
    nodes = ca + np.arange(order, dtype=float)
    n_aux = order - kd
    aux = np.arange(1, n_aux + 1, dtype=float)  # eta of the auxiliary points
    interp = np.array(
        [lagrange_weights(nodes, a * alpha) for a in aux]
    )  # u*_a = p(a alpha)
    ghosts = np.zeros((k, order))
    for p in range(1, k + 1):
        eta = (ca - p) / alpha
        ghosts[p - 1] = ((eta**kd) * lagrange_weights(aux, eta) / aux**kd) @ interp
    return ghosts


def ghosts_classic_silw(order: int, kd: int, ca: float) -> FloatArray:
    """Ghost weights of the original SILW (L24 Algorithm 1): Taylor terms k >= kd taken from p, the rest 0."""
    k = (order + 1) // 2
    nodes = ca + np.arange(order, dtype=float)
    coef = monomial_matrix(
        np.vander(nodes, order, increasing=True)
    )  # coef[m] . u = m-th monomial coefficient
    ghosts = np.zeros((k, order))
    for p in range(1, k + 1):
        xi = ca - p
        ghosts[p - 1] = sum(coef[m] * xi**m for m in range(kd, order))
    return ghosts


def ghosts_viscous(
    order: int, kd: int, ca: float, bc: str, approach: str
) -> tuple[FloatArray, int]:
    """Ghost weights of the diffusion SILW (LSZ17 sections 2.2.1-2.2.2) for homogeneous boundary data.

    Parameters
    ----------
    order : int
        Even order d of the central scheme.
    kd : int
        Number of ILW terms: Dirichlet, the even derivatives 0, 2, .., 2 kd - 2; Neumann, the odd ones
        1, 3, .., 2 kd - 1 (all 0 here). Every other Taylor term comes from the interpolant.
    ca : float
        Cut fraction of the first grid point.
    bc : {"dirichlet", "neumann"}
        Boundary condition.
    approach : {"I", "II"}
        Approach I interpolates grid values only; Approach II adds the boundary datum (Dirichlet: the
        value 0 at xi = 0; Neumann: P'(0) = 0) and drops the farthest grid point.

    Returns
    -------
    tuple of (ndarray, int)
        G of shape (d/2, n_used) and n_used, the number of grid values the ghosts depend on.
    """
    half = order // 2
    if bc == "dirichlet":
        degree = order - 1  # Taylor and interpolant of degree d - 1 (LSZ17 eq. 2.7)
        ilw = {2 * b for b in range(kd)}
        if approach == "I":
            n_used = order
            cond = np.vander(
                ca + np.arange(n_used, dtype=float), degree + 1, increasing=True
            )
            data_rows = slice(0, n_used)
        else:
            n_used = order - 1
            nodes = np.concatenate(([0.0], ca + np.arange(n_used, dtype=float)))
            cond = np.vander(nodes, degree + 1, increasing=True)
            data_rows = slice(1, n_used + 1)
    elif bc == "neumann":
        degree = order  # Taylor and interpolant of degree d (LSZ17 eq. 2.8)
        ilw = {2 * b + 1 for b in range(kd)}
        if approach == "I":
            n_used = order + 1
            cond = np.vander(
                ca + np.arange(n_used, dtype=float), degree + 1, increasing=True
            )
            data_rows = slice(0, n_used)
        else:
            n_used = order
            deriv_row = np.zeros(degree + 1)
            deriv_row[1] = 1.0  # P'(0)
            cond = np.vstack(
                (
                    deriv_row,
                    np.vander(
                        ca + np.arange(n_used, dtype=float), degree + 1, increasing=True
                    ),
                )
            )
            data_rows = slice(1, n_used + 1)
    else:
        raise SilwLabError(f"unknown boundary condition {bc!r}")
    coef = monomial_matrix(cond)[
        :, data_rows
    ]  # monomial coefficients from the grid values (boundary datum 0)
    ghosts = np.zeros((half, n_used))
    for p in range(1, half + 1):
        xi = ca - p
        ghosts[p - 1] = sum(coef[m] * xi**m for m in range(degree + 1) if m not in ilw)
    return ghosts, n_used


# --------------------------------------------------------------------------------------------------------------------
# Semi-discrete matrices and fixed eigenvalues
# --------------------------------------------------------------------------------------------------------------------
def toeplitz_part(offsets: NDArray[np.int64], coeffs: FloatArray, n: int) -> FloatArray:
    """Interior operator on n unknowns with every out-of-range neighbour dropped (zero ghosts)."""
    q = np.zeros((n, n))
    for m, c in zip(offsets, coeffs, strict=True):
        q += c * np.eye(n, k=int(m))
    return q


def right_extrapolation(
    order: int, offsets: NDArray[np.int64], coeffs: FloatArray, n: int
) -> FloatArray:
    """Correction for outflow ghosts u_{N+p} filled by degree d - 1 Lagrange extrapolation from x_{N-d+1}..x_N."""
    corr = np.zeros((n, n))
    nodes = np.arange(-order + 1, 1, dtype=float)
    for j in range(n - int(offsets.max()), n):
        for m, c in zip(offsets, coeffs, strict=True):
            p = j + int(m) - (n - 1)
            if p > 0:
                corr[j, n - order :] += c * lagrange_weights(nodes, float(p))
    return corr


def left_ghost_rows(
    offsets: NDArray[np.int64], coeffs: FloatArray, ghosts: FloatArray
) -> FloatArray:
    """Rows j = 0 .. k-1 of Q contributed by the left ghosts: shape (batch, n_rows, n_used)."""
    n_rows = int(-offsets.min())
    out = np.zeros((ghosts.shape[0], n_rows, ghosts.shape[2]))
    for j in range(n_rows):
        for m, c in zip(offsets, coeffs, strict=True):
            if j + m < 0:
                out[:, j, :] += c * ghosts[:, -(j + int(m)) - 1, :]
    return out


def fixed_eigenvalues(
    qs: Sequence[NDArray[np.float64]],
) -> tuple[ComplexArray, NDArray[np.bool_]]:
    """Eigenvalues of the first batch of matrices that recur, within FIXED_TOL, in every other batch.

    Parameters
    ----------
    qs : sequence of ndarray, each of shape (batch, n_i, n_i)
        The same closure for different N.

    Returns
    -------
    tuple of (ndarray, ndarray)
        Eigenvalues of qs[0], shape (batch, n_0), and the mask of the fixed ones.
    """
    eig0 = np.linalg.eigvals(qs[0])
    mask = np.ones(eig0.shape, dtype=bool)
    for q in qs[1:]:
        other = np.linalg.eigvals(q)
        dist = np.abs(eig0[:, :, None] - other[:, None, :]).min(axis=2)
        mask &= dist < FIXED_TOL * (1.0 + np.abs(eig0))
    return eig0, mask


class ClosureMatrices:
    """Interior operators of several sizes plus the left-closure rows: assembles and analyses Q.

    Subclasses set ``offsets``, ``ops`` (the coefficients of dU/dt = Q U / dx) and ``right``.
    """

    offsets: NDArray[np.int64]
    ops: FloatArray
    order: int
    right: str = "zero"
    sizes: tuple[int, ...] = DEFAULT_SIZES

    def base(self, n_pts: int) -> FloatArray:
        """Interior operator on N + 1 = n_pts + 1 unknowns with the right-end treatment (cached)."""
        cache: dict[int, FloatArray] = self.__dict__.setdefault("_base_cache", {})
        if n_pts not in cache:
            q = toeplitz_part(self.offsets, self.ops, n_pts + 1)
            if self.right == "extrap":
                q += right_extrapolation(self.order, self.offsets, self.ops, n_pts + 1)
            elif self.right != "zero":
                raise SilwLabError(f"unknown right-end treatment {self.right!r}")
            cache[n_pts] = q
        return cache[n_pts]

    def interior_stable(self, rk: Integrator, cfl: float) -> bool:
        """True if the periodic interior scheme is stable at this CFL (cached).

        When it is not, the non-fixed eigenvalues of Q_N lie outside the stability region too, and the
        slow-mode recheck would fire on every closure for nothing.
        """
        cache: dict[tuple[str, float], bool] = self.__dict__.setdefault(
            "_interior_cache", {}
        )
        key = (rk.name, cfl)
        if key not in cache:
            cache[key] = (
                interior_excess(symbol(self.offsets, self.ops, 1.0), rk, cfl)
                <= STABILITY_TOL
            )
        return cache[key]

    def amplification(
        self, rows: FloatArray, rk: Integrator, cfl: float
    ) -> tuple[FloatArray, ComplexArray, NDArray[np.bool_]]:
        """max |R(cfl s)| over the fixed eigenvalues for each closure in the batch ``rows``.

        Where Q_N1 has an unmatched eigenvalue with |R| > 1 + tol and no fixed one beyond it, the closure
        is analysed again with RECHECK_SIZES: a boundary mode that decays slowly into the interior
        (|kappa| close to 1) converges too slowly in N to be matched at the default sizes.
        """
        eig, mask = fixed_eigenvalues(
            [assemble(self.base(n), rows) for n in self.sizes]
        )
        r = rk.amplification(cfl * eig)
        amp = np.where(mask, r, 0.0).max(axis=1)
        suspect = np.nonzero(
            ((~mask) & (r > 1.0 + STABILITY_TOL)).any(axis=1)
            & (amp <= 1.0 + STABILITY_TOL)
        )[0]
        if suspect.size and RECHECK_SIZES and self.interior_stable(rk, cfl):
            eig2, mask2 = fixed_eigenvalues(
                [assemble(self.base(n), rows[suspect]) for n in RECHECK_SIZES]
            )
            amp[suspect] = np.maximum(
                amp[suspect],
                np.where(mask2, rk.amplification(cfl * eig2), 0.0).max(axis=1),
            )
        return amp, eig, mask


def assemble(base: FloatArray, rows: FloatArray) -> FloatArray:
    """Batch of matrices: the interior operator plus the left-closure rows."""
    q = np.repeat(base[None], rows.shape[0], axis=0)
    q[:, : rows.shape[1], : rows.shape[2]] += rows
    return q


# --------------------------------------------------------------------------------------------------------------------
# Runge-Kutta stability polynomials
# --------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Integrator:
    """An explicit Runge-Kutta scheme by its stability polynomial R(z) = sum_k coef[k] z^k."""

    name: str
    coef: tuple[float, ...]

    def amplification(self, z: ComplexArray) -> FloatArray:
        """Return |R(z)|."""
        return np.abs(np.polynomial.polynomial.polyval(z, np.array(self.coef)))


def read_selah_ssp54(path: Path = SELAH_SCHEMES) -> tuple[FloatArray, FloatArray]:
    """Shu-Osher (alpha, beta) of SELAH's ``ssp-54`` read from the Fortran source (case(SCHEME_SSP_54))."""
    if not path.is_file():
        raise SilwLabError(f"SELAH source not found: {path}")
    text = path.read_text().splitlines()
    start = next(
        i
        for i, line in enumerate(text)
        if line.strip().startswith("case(SCHEME_SSP_54)")
    )
    alpha = np.zeros((6, 5))
    beta = np.zeros((6, 5))
    for line in text[start + 1 :]:
        stripped = line.strip()
        if stripped.startswith("case("):
            break
        for stmt in stripped.split(";"):
            stmt = stmt.strip()
            if not stmt.startswith(("so%alpha(", "so%beta(")):
                continue
            lhs, rhs = stmt.split("=")
            name, idx = lhs.strip()[3:].split("(")
            i, j = (int(v) for v in idx.rstrip(") ").split(","))
            value = float(rhs.strip().replace("_R_P", ""))
            (alpha if name == "alpha" else beta)[i - 1, j - 1] = value
    if not np.allclose(alpha.sum(axis=1)[1:], 1.0, atol=1e-14):
        raise SilwLabError("SELAH ssp-54: rows of alpha do not sum to 1")
    return alpha, beta


def butcher_from_shu_osher(
    alpha: FloatArray, beta: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """Butcher (A, b) of a Shu-Osher form Y_i = sum_j alpha_ij Y_j + dt beta_ij F(Y_j), Y_1 = u^n.

    Y_i = u^n + dt sum_j a_ij F(Y_j) with a_i = beta_i + sum_k alpha_ik a_k (rows 2 .. s + 1).
    """
    s = alpha.shape[1]
    a_full = np.zeros((s + 1, s))
    for i in range(1, s + 1):
        a_full[i] = beta[i] + alpha[i, :s] @ a_full[:s]
    return a_full[:s], a_full[s]


def ssp54_integrator() -> tuple[Integrator, str]:
    """SSP(5,4) of Spiteri and Ruuth from SELAH's coefficients, with a printable report of the tableau."""
    alpha, beta = read_selah_ssp54()
    a_mat, b_vec = butcher_from_shu_osher(alpha, beta)
    s = b_vec.size
    coef = [1.0] + [
        float(b_vec @ np.linalg.matrix_power(a_mat, k - 1) @ np.ones(s))
        for k in range(1, s + 1)
    ]
    lines = [f"SSP(5,4) from {SELAH_SCHEMES} (case(SCHEME_SSP_54), Shu-Osher form):"]
    for i in range(1, s + 1):
        nz = [
            f"a{i + 1}{j + 1}={alpha[i, j]:.15f}"
            for j in range(s)
            if alpha[i, j] != 0.0
        ]
        nz += [
            f"b{i + 1}{j + 1}={beta[i, j]:.15f}" for j in range(s) if beta[i, j] != 0.0
        ]
        lines.append("  Y" + str(i + 1) + ": " + ", ".join(nz))
    lines.append("Butcher tableau derived from it (A, b, c = A 1):")
    for i in range(s):
        lines.append(
            "  "
            + " ".join(f"{v:18.15f}" for v in a_mat[i])
            + f" | c = {a_mat[i].sum():.15f}"
        )
    lines.append("  " + " ".join(f"{v:18.15f}" for v in b_vec) + " | b")
    taylor = [1.0 / factorial(k) for k in range(s + 1)]
    lines.append("R(z) coefficients: " + ", ".join(f"{c:.15e}" for c in coef))
    lines.append("1/k! for reference : " + ", ".join(f"{c:.15e}" for c in taylor))
    lines.append(
        f"max |coef_k - 1/k!| for k <= 4: {max(abs(coef[k] - taylor[k]) for k in range(5)):.2e}"
    )
    return Integrator("SSP54", tuple(coef)), "\n".join(lines)


def integrators() -> tuple[dict[str, Integrator], str]:
    """Forward Euler, SSP(2,2), SSP(3,3) and SELAH's SSP(5,4), with the SSP(5,4) tableau report."""
    ssp54, report = ssp54_integrator()
    table = {
        "Euler": Integrator("Euler", (1.0, 1.0)),
        "SSP22": Integrator("SSP22", (1.0, 1.0, 0.5)),
        "SSP33": Integrator("SSP33", (1.0, 1.0, 0.5, 1.0 / 6.0)),
        "SSP54": ssp54,
    }
    return table, report


# --------------------------------------------------------------------------------------------------------------------
# Periodic (Cauchy) analysis of the interior scheme
# --------------------------------------------------------------------------------------------------------------------
def symbol(
    offsets: NDArray[np.int64], coeffs: FloatArray, sign: float, n_theta: int = 20001
) -> ComplexArray:
    """Fourier symbol sign * sum_m c_m e^{i m theta}, theta in [0, pi] (the rest is the conjugate)."""
    theta = np.linspace(0.0, np.pi, n_theta)
    return sign * (coeffs[None, :] * np.exp(1j * np.outer(theta, offsets))).sum(axis=1)


def interior_excess(sym: ComplexArray, rk: Integrator, cfl: float) -> float:
    """max over theta of |R(cfl s(theta))| - 1: > STABILITY_TOL means the interior scheme alone is unstable."""
    return float(rk.amplification(cfl * sym).max() - 1.0)


def periodic_max_cfl(sym: ComplexArray, rk: Integrator, cfl_hi: float = 4.0) -> float:
    """Largest CFL with every smaller CFL stable for the periodic problem (scan by 1e-3, then bisection)."""
    grid = np.arange(1e-3, cfl_hi, 1e-3)
    bad = next((c for c in grid if interior_excess(sym, rk, c) > STABILITY_TOL), None)
    if bad is None:
        return cfl_hi
    lo, hi = bad - 1e-3, bad
    if lo <= 0.0:
        return 0.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (
            (mid, hi) if interior_excess(sym, rk, mid) <= STABILITY_TOL else (lo, mid)
        )
    return lo


# --------------------------------------------------------------------------------------------------------------------
# Scans
# --------------------------------------------------------------------------------------------------------------------
def ca_grid(near_one: bool = True) -> FloatArray:
    """C_a samples: [0, 1) by 1e-3, 20 log-spaced points 1e-8 .. 1e-3 and (optionally) 20 points 1 - (1e-8 .. 1e-3)."""
    parts = [np.arange(0.0, 1.0, 1e-3), np.logspace(-8.0, -3.0, 20)]
    if near_one:
        parts.append(1.0 - np.logspace(-8.0, -3.0, 20))
    return np.unique(np.concatenate(parts))


def ca_grid_coarse() -> FloatArray:
    """Coarse C_a samples used to locate the alpha windows before the full-grid refinement."""
    return np.unique(
        np.concatenate(
            (
                np.arange(0.0, 1.0, 0.02),
                np.logspace(-8.0, -2.0, 7),
                1.0 - np.logspace(-8.0, -2.0, 7),
            )
        )
    )


@dataclass
class HyperbolicSetup(ClosureMatrices):
    """A configuration of the hyperbolic lab: interior order, ILW terms, closure kind and right end."""

    order: int
    kd: int
    classic: bool = False
    right: str = "zero"

    def __post_init__(self) -> None:
        """Interior coefficients; dU/dt = -(1/dx) sum_m c_m u_{j+m}."""
        self.offsets, coeffs = upwind_coefficients(self.order)
        self.ops = -coeffs

    def ghosts(self, alpha: float, ca: float) -> FloatArray:
        """Ghost weights of the configured closure."""
        if self.classic:
            return ghosts_classic_silw(self.order, self.kd, ca)
        return ghosts_new_silw(self.order, self.kd, alpha, ca)

    def max_amplification(
        self, alpha: float, cas: FloatArray, rk: Integrator, cfl: float
    ) -> tuple[FloatArray, ComplexArray, NDArray[np.bool_]]:
        """max |R(cfl s)| over the fixed eigenvalues s, for every C_a (0 when no fixed eigenvalue exists)."""
        g = np.array([self.ghosts(alpha, ca) for ca in cas])
        return self.amplification(left_ghost_rows(self.offsets, self.ops, g), rk, cfl)


def first_unstable(
    setup: HyperbolicSetup,
    alpha: float,
    cas: FloatArray,
    rk: Integrator,
    cfl: float,
    chunk: int = 256,
) -> tuple[float, float] | None:
    """(C_a, max|R|) of the worst C_a in the first unstable chunk of ``cas``, or None if all are stable."""
    for start in range(0, cas.size, chunk):
        part = cas[start : start + chunk]
        amp, _, _ = setup.max_amplification(alpha, part, rk, cfl)
        if amp.max() > 1.0 + STABILITY_TOL:
            i = int(amp.argmax())
            return float(part[i]), float(amp[i])
    return None


@dataclass
class Window:
    """A stable alpha interval [lo, hi] and the C_a that bounds it on each side."""

    lo: float
    hi: float
    lo_witness: str
    hi_witness: str


def alpha_windows(
    setup: HyperbolicSetup,
    rk: Integrator,
    cfl: float,
    alpha_tol: float = 1e-4,
    verbose: bool = False,
) -> tuple[list[Window], tuple[float, float, float]]:
    """Stable alpha windows in (0, ALPHA_MAX] on the full C_a grid.

    A coarse scan (alpha by 0.02 up to 3, by 0.05 up to 10; coarse C_a grid) locates candidate intervals;
    each edge is then bisected to ``alpha_tol`` on the full C_a grid. Returns the windows and, for the
    least unstable coarse alpha, (alpha, worst C_a, max|R|), which describes an empty result.
    """
    alphas = np.unique(
        np.concatenate(
            (np.arange(0.02, 3.0, 0.02), np.arange(3.0, ALPHA_MAX + 1e-9, 0.05))
        )
    )
    coarse = ca_grid_coarse()
    full = ca_grid()
    worst = np.zeros(alphas.size)
    worst_ca = np.zeros(alphas.size)
    for i, a in enumerate(alphas):
        amp, _, _ = setup.max_amplification(float(a), coarse, rk, cfl)
        worst[i] = amp.max()
        worst_ca[i] = coarse[int(amp.argmax())]
    ok = worst <= 1.0 + STABILITY_TOL
    best = int(worst.argmin())
    least = (float(alphas[best]), float(worst_ca[best]), float(worst[best]))
    windows: list[Window] = []
    i = 0
    while i < alphas.size:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j + 1 < alphas.size and ok[j + 1]:
            j += 1
        # find a full-grid stable alpha inside the coarse interval, nearest its middle first
        cands = sorted(range(i, j + 1), key=lambda t: abs(t - 0.5 * (i + j)))
        anchor = next(
            (
                float(alphas[t])
                for t in cands
                if first_unstable(setup, float(alphas[t]), full, rk, cfl) is None
            ),
            None,
        )
        if anchor is None:
            i = j + 1
            continue
        lo_bad = float(alphas[i - 1]) if i > 0 else 0.0
        hi_bad = float(alphas[j + 1]) if j + 1 < alphas.size else None
        lo, lo_w = bisect_edge(
            setup, rk, cfl, full, bad=lo_bad, good=anchor, tol=alpha_tol
        )
        if hi_bad is None:
            hi, hi_w = ALPHA_MAX, f"stable up to the scan limit {ALPHA_MAX}"
        else:
            hi, hi_w = bisect_edge(
                setup, rk, cfl, full, bad=hi_bad, good=anchor, tol=alpha_tol
            )
        windows.append(Window(lo, hi, lo_w, hi_w))
        if verbose:
            print(f"    window [{lo:.4f}, {hi:.4f}]  ({lo_w}; {hi_w})", flush=True)
        i = j + 1
    return merge_windows(windows), least


def bisect_edge(
    setup: HyperbolicSetup,
    rk: Integrator,
    cfl: float,
    cas: FloatArray,
    bad: float,
    good: float,
    tol: float,
) -> tuple[float, str]:
    """Bisect between an unstable and a stable alpha; returns the stable edge and the C_a that fails beyond it."""
    witness = "alpha -> 0 (auxiliary points degenerate)" if bad == 0.0 else ""
    if bad > 0.0:
        hit = first_unstable(setup, bad, cas, rk, cfl)
        if (
            hit is None
        ):  # the coarse scan missed: the window extends past `bad`; report it at coarse resolution
            return bad, "coarse-scan edge (full grid stable here)"
        witness = f"alpha={bad:.4f} fails at Ca={hit[0]:.3g} |R|={hit[1]:.6f}"
    while abs(good - bad) > tol:
        mid = 0.5 * (good + bad)
        if mid <= 0.0:
            break
        hit = first_unstable(setup, mid, cas, rk, cfl)
        if hit is None:
            good = mid
        else:
            bad = mid
            witness = f"alpha={mid:.4f} fails at Ca={hit[0]:.3g} |R|={hit[1]:.6f}"
    return good, witness


def merge_windows(windows: list[Window]) -> list[Window]:
    """Merge windows whose refined edges touch (two coarse intervals separated by a coarse-scan miss)."""
    windows = sorted(windows, key=lambda w: w.lo)
    merged: list[Window] = []
    for w in windows:
        if merged and w.lo <= merged[-1].hi + 1e-3:
            if w.hi > merged[-1].hi:
                merged[-1].hi, merged[-1].hi_witness = w.hi, w.hi_witness
        else:
            merged.append(w)
    return merged


def classic_verdict(
    order: int, kd: int, rk: Integrator, cfl: float, right: str
) -> tuple[float, float] | None:
    """First unstable (C_a, max|R|) of the original SILW with kd ILW terms, or None if stable for every C_a."""
    setup = HyperbolicSetup(order, kd, classic=True, right=right)
    return first_unstable(setup, 1.0, ca_grid(), rk, cfl)


def fmt_windows(windows: list[Window]) -> str:
    """Windows as text."""
    if not windows:
        return "none"
    return " U ".join(f"[{w.lo:.3f}, {w.hi:.3f}]" for w in windows)


# --------------------------------------------------------------------------------------------------------------------
# Viscous branch
# --------------------------------------------------------------------------------------------------------------------
@dataclass
class ViscousSetup(ClosureMatrices):
    """A configuration of the diffusion lab (LSZ17): order, ILW terms, boundary condition; right ghosts 0."""

    order: int
    kd: int
    bc: str

    def __post_init__(self) -> None:
        """Interior coefficients; dU/dt = (1/dx^2) sum_m c_m u_{j+m} (LSZ17 section 3.1.2: u_{N+p} = 0)."""
        self.offsets, self.ops = central_coefficients(self.order)
        self.right = "zero"

    def max_amplification(
        self, approach: str, cas: FloatArray, rk: Integrator, cfl: float
    ) -> FloatArray:
        """max |R(cfl s)| over the fixed eigenvalues for every C_a with the given approach."""
        g = np.array(
            [
                ghosts_viscous(self.order, self.kd, float(ca), self.bc, approach)[0]
                for ca in cas
            ]
        )
        return self.amplification(left_ghost_rows(self.offsets, self.ops, g), rk, cfl)[
            0
        ]


def refine_threshold(
    setup: ViscousSetup,
    approach: str,
    rk: Integrator,
    cfl: float,
    bad: float,
    good: float,
    tol: float = 1e-5,
) -> float:
    """Bisect in C_a between an unstable and a stable sample; returns the stable end."""
    while abs(good - bad) > tol:
        mid = 0.5 * (good + bad)
        amp = setup.max_amplification(approach, np.array([mid]), rk, cfl)[0]
        if amp > 1.0 + STABILITY_TOL:
            bad = mid
        else:
            good = mid
    return good


def viscous_window(
    setup: ViscousSetup, rk: Integrator, cfl: float
) -> tuple[float, float] | None:
    """The alpha range [lo, hi] of LSZ17: Approach I stable for C_a < alpha, Approach II for C_a >= alpha.

    lo is the C_a above which Approach II is stable (0 if it is stable everywhere), hi the first C_a where
    Approach I fails (1 if it never does); None when lo > hi (no alpha works). Approach II at C_a = 0 is
    skipped: its boundary node and x_0 coincide (LSZ17 never uses it there: C_a = 0 >= alpha only if
    alpha = 0, where the paper's Approach II plots start at C_a > 0).
    """
    cas = ca_grid()
    amp_i = setup.max_amplification("I", cas, rk, cfl)
    cas_ii = cas[cas > 0.0]
    amp_ii = setup.max_amplification("II", cas_ii, rk, cfl)
    bad_i = np.nonzero(amp_i > 1.0 + STABILITY_TOL)[0]
    bad_ii = np.nonzero(amp_ii > 1.0 + STABILITY_TOL)[0]
    if bad_i.size:
        k = int(bad_i[0])
        hi = (
            cas[k]
            if k == 0
            else refine_threshold(
                setup, "I", rk, cfl, bad=float(cas[k]), good=float(cas[k - 1])
            )
        )
    else:
        hi = 1.0
    if bad_ii.size:
        k = int(bad_ii[-1])
        lo = (
            1.0
            if k + 1 >= cas_ii.size
            else refine_threshold(
                setup, "II", rk, cfl, bad=float(cas_ii[k]), good=float(cas_ii[k + 1])
            )
        )
    else:
        lo = 0.0
    return None if lo > hi else (float(lo), float(hi))


# --------------------------------------------------------------------------------------------------------------------
# Modes
# --------------------------------------------------------------------------------------------------------------------
def emit(lines: list[str], text: str) -> None:
    """Print a line and keep it for the results file."""
    print(text, flush=True)
    lines.append(text)


def mode_reproduce(rks: dict[str, Integrator], right: str, out: list[str]) -> bool:
    """L24 Tables 2.1, 2.2 and 2.3 with RK3. Returns True if the d = 5, kd = 2 window matches the check."""
    rk3 = rks["SSP33"]
    emit(
        out, "== L24 Table 2.2: periodic max CFL with RK3 (paper value vs computed) =="
    )
    for d, paper in PAPER_CFL_RK3.items():
        offs, c = upwind_coefficients(d)
        emit(
            out,
            f"  d={d}: paper {paper:.2f}  computed {periodic_max_cfl(symbol(offs, c, -1.0), rk3):.4f}",
        )
    emit(
        out,
        f"== L24 Table 2.1: original SILW, minimal kd stable for every C_a, RK3, CFL of Table 2.2, right={right} ==",
    )
    for d, paper_kd in PAPER_TABLE_21.items():
        cfl = PAPER_CFL_RK3[d]
        verdicts = []
        kd_min = None
        for kd in range(1, d + 1):
            hit = classic_verdict(d, kd, rk3, cfl, right)
            verdicts.append(
                f"kd={kd}:"
                + (
                    "stable"
                    if hit is None
                    else f"fails Ca={hit[0]:.3g} |R|={hit[1]:.4f}"
                )
            )
            if hit is None:
                kd_min = kd
                break
        emit(
            out,
            f"  d={d}: paper (kd)min={paper_kd}  computed (kd)min={kd_min}   [{'; '.join(verdicts)}]",
        )
    emit(
        out,
        f"== L24 Table 2.3: new SILW, minimal kd and alpha window, RK3, CFL of Table 2.2, right={right} ==",
    )
    passed = False
    for d, (paper_kd, plo, phi) in PAPER_TABLE_23.items():
        cfl = PAPER_CFL_RK3[d]
        kd_min = None
        for kd in range(1, d):
            t0 = time.time()
            windows, least = alpha_windows(
                HyperbolicSetup(d, kd, right=right), rk3, cfl
            )
            line = f"  d={d} kd={kd}: computed {fmt_windows(windows)}"
            if not windows:
                line += f" (least unstable alpha={least[0]:.2f}: Ca={least[1]:.3g}, max|R|={least[2]:.5f})"
            else:
                line += f"   edges: {windows[0].lo_witness}; {windows[-1].hi_witness}"
            emit(out, line + f"  [{time.time() - t0:.0f} s]")
            if windows and kd_min is None:
                kd_min = kd
                if d == 5 and kd == 2:
                    w = windows[0]
                    passed = (
                        len(windows) == 1
                        and abs(w.lo - CHECK_WINDOW[0]) <= CHECK_TOL
                        and abs(w.hi - CHECK_WINDOW[1]) <= CHECK_TOL
                    )
            if kd_min is not None and kd > kd_min:
                break
        emit(
            out,
            f"  d={d}: paper (kd)min={paper_kd} window [{plo:.2f}, {phi:.2f}]   computed (kd)min={kd_min}",
        )
    emit(
        out,
        f"CHECK d=5 kd=2 RK3 window vs [{CHECK_WINDOW[0]}, {CHECK_WINDOW[1]}] +-{CHECK_TOL}: {'PASS' if passed else 'FAIL'}",
    )
    return passed


# L24 Table 2.4 rows: (d, alpha, C_a, expected stable); "all tested C_a" is replaced by the full C_a grid.
PAPER_TABLE_24: tuple[tuple[int, float, float | None, bool], ...] = (
    (3, 0.60, 1e-6, False),
    (3, 1.00, None, True),
    (5, 0.91, 0.38, False),
    (5, 1.00, None, True),
    (5, 5.12, 0.70, False),
    (7, 1.33, 0.40, False),
    (7, 1.50, None, True),
    (7, 2.00, 0.40, False),
    (9, 1.28, 0.85, False),
    (9, 1.50, None, True),
    (9, 2.44, 0.03, False),
)


def mode_table24(rks: dict[str, Integrator], right: str, out: list[str]) -> bool:
    """L24 Table 2.4 (time-marching verification) checked against the eigenvalue verdict at the same points.

    The eigenvalue verdict is evaluated at the paper's C_a and at the worst C_a of the full grid; the row
    agrees when the verdict at the paper's C_a (or, for "all tested C_a", on the whole grid) matches.
    """
    emit(
        out,
        f"== L24 Table 2.4: RK3 at the CFL of Table 2.2, Table 2.3 kd, right={right} ==",
    )
    agree = True
    for d, alpha, ca, stable in PAPER_TABLE_24:
        setup = HyperbolicSetup(d, PAPER_TABLE_23[d][0], right=right)
        cfl = PAPER_CFL_RK3[d]
        cas = ca_grid()
        amp, _, _ = setup.max_amplification(alpha, cas, rks["SSP33"], cfl)
        i = int(amp.argmax())
        if ca is None:
            got = bool(amp[i] <= 1.0 + STABILITY_TOL)
            where = "all C_a"
            at = f"worst Ca={cas[i]:.3g} max|R|={amp[i]:.6f}"
        else:
            a1, _, _ = setup.max_amplification(alpha, np.array([ca]), rks["SSP33"], cfl)
            got = bool(a1[0] <= 1.0 + STABILITY_TOL)
            where = f"Ca={ca:g}"
            at = f"max|R|={a1[0]:.6f} at Ca={ca:g}; worst Ca={cas[i]:.3g} max|R|={amp[i]:.6f}"
        ok = got == stable
        agree &= ok
        paper = "stable" if stable else "unstable"
        mine = "stable" if got else "unstable"
        emit(
            out,
            f"  d={d} alpha={alpha:.2f} {where:9s}: paper {paper:8s} computed {mine:8s} ({at}) {'' if ok else '<-- DIFFERS'}",
        )
    emit(out, f"Table 2.4 agreement: {'ALL ROWS' if agree else 'NOT ALL ROWS'}")
    return agree


def mode_check(rks: dict[str, Integrator], right: str, out: list[str]) -> bool:
    """Only the d = 5, kd = 2, RK3 window at CFL 1.43."""
    windows, least = alpha_windows(
        HyperbolicSetup(5, 2, right=right), rks["SSP33"], PAPER_CFL_RK3[5]
    )
    emit(
        out,
        f"d=5 kd=2 RK3 CFL={PAPER_CFL_RK3[5]} right={right}: {fmt_windows(windows)}",
    )
    for w in windows:
        emit(out, f"  lo edge: {w.lo_witness}\n  hi edge: {w.hi_witness}")
    ok = (
        len(windows) == 1
        and abs(windows[0].lo - CHECK_WINDOW[0]) <= CHECK_TOL
        and abs(windows[0].hi - CHECK_WINDOW[1]) <= CHECK_TOL
    )
    if not windows:
        emit(
            out,
            f"  least unstable alpha={least[0]:.2f}: Ca={least[1]:.3g} max|R|={least[2]:.6f}",
        )
    emit(
        out,
        f"CHECK vs [{CHECK_WINDOW[0]}, {CHECK_WINDOW[1]}] +-{CHECK_TOL}: {'PASS' if ok else 'FAIL'}",
    )
    return ok


def mode_all_integrators(
    rks: dict[str, Integrator],
    right: str,
    out: list[str],
    order: int = 5,
    kds: Sequence[int] = (2, 3),
) -> None:
    """Per-integrator alpha windows of the new SILW for d = 5, kd = 2 and 3, at three CFL choices."""
    offs, c = upwind_coefficients(order)
    sym = symbol(offs, c, -1.0)
    cfl_max = {name: periodic_max_cfl(sym, rk) for name, rk in rks.items()}
    emit(
        out,
        f"== periodic max CFL of the d={order} interior per integrator (|R| <= 1 + {STABILITY_TOL:g}) ==",
    )
    for name, v in cfl_max.items():
        emit(out, f"  {name}: {v:.4f}")
    for kd in kds:
        emit(out, f"== d={order} kd={kd} new SILW, right={right} ==")
        for name, rk in rks.items():
            cfls = [
                ("paper RK3 CFL", PAPER_CFL_RK3[order]),
                ("FLUME CFL", FLUME_CFL),
                ("own periodic max", cfl_max[name]),
            ]
            for label, cfl in cfls:
                head = f"  {name:5s} {label:16s} CFL={cfl:.4f}:"
                if cfl < 1e-3:
                    emit(
                        out,
                        f"{head} interior-limited: no positive CFL is stable for the periodic problem",
                    )
                    continue
                excess = interior_excess(sym, rk, cfl)
                interior = (
                    "interior stable"
                    if excess <= STABILITY_TOL
                    else f"INTERIOR-UNSTABLE (max|R|-1={excess:.2e})"
                )
                t0 = time.time()
                windows, least = alpha_windows(
                    HyperbolicSetup(order, kd, right=right), rk, cfl
                )
                if windows:
                    boundary = f"boundary window {fmt_windows(windows)}"
                else:
                    boundary = (
                        f"boundary-unstable for every alpha (least unstable alpha={least[0]:.2f}: "
                        f"Ca={least[1]:.3g}, max|R|={least[2]:.5f})"
                    )
                emit(out, f"{head} {interior}; {boundary}  [{time.time() - t0:.0f} s]")


def mode_viscous(
    rks: dict[str, Integrator], out: list[str], orders: Sequence[int], all_kd: bool
) -> None:
    """LSZ17 Tables 3.1-3.3 with RK3, then the 2nd and 4th order kd = 1 ranges for every integrator."""
    rk3 = rks["SSP33"]
    emit(
        out, "== LSZ17 Table 3.1: periodic max CFL dt/dx^2, RK3 (paper vs computed) =="
    )
    for d in orders:
        offs, c = central_coefficients(d)
        emit(
            out,
            f"  order {d}: paper {PAPER_CFL_VISCOUS_RK3[d]:.3f}  computed {periodic_max_cfl(symbol(offs, c, 1.0), rk3):.4f}",
        )
    exact_cfl = {
        d: periodic_max_cfl(symbol(*central_coefficients(d), 1.0), rk3) for d in orders
    }
    for bc, table in (("dirichlet", PAPER_TABLE_32), ("neumann", PAPER_TABLE_33)):
        num = "3.2" if bc == "dirichlet" else "3.3"
        emit(
            out,
            f"== LSZ17 Table {num} ({bc}): alpha range, RK3; at the CFL of Table 3.1 and at the computed max ==",
        )
        for d in orders:
            for kd in range(1, (d // 2 if all_kd else 1) + 1):
                paper = table.get((d, kd))
                ptxt = "-" if paper is None else f"[{paper[0]:.2f}, {paper[1]:.2f}]"
                texts = []
                for cfl in (PAPER_CFL_VISCOUS_RK3[d], exact_cfl[d]):
                    rng = viscous_window(ViscousSetup(d, kd, bc), rk3, cfl)
                    texts.append(
                        "none" if rng is None else f"[{rng[0]:.4f}, {rng[1]:.4f}]"
                    )
                emit(
                    out,
                    f"  order {d} kd={kd}: paper {ptxt:14s} computed {texts[0]:18s} (CFL {PAPER_CFL_VISCOUS_RK3[d]}) "
                    f"{texts[1]:18s} (CFL {exact_cfl[d]:.5f})",
                )
    emit(out, "== kd=1 alpha range per integrator, each at its own periodic max CFL ==")
    for d in (2, 4):
        offs, c = central_coefficients(d)
        sym = symbol(offs, c, 1.0)
        for name, rk in rks.items():
            cfl = periodic_max_cfl(sym, rk)
            for bc in ("dirichlet", "neumann"):
                rng = viscous_window(ViscousSetup(d, 1, bc), rk, cfl)
                ctxt = (
                    "none (no alpha works)"
                    if rng is None
                    else f"[{rng[0]:.4f}, {rng[1]:.4f}]"
                )
                emit(out, f"  order {d} {bc:9s} {name:5s} CFL={cfl:.4f}: {ctxt}")


def mode_single(
    args: argparse.Namespace, rks: dict[str, Integrator], out: list[str]
) -> None:
    """One configuration: the alpha window (or, with --alpha, the worst C_a at that alpha)."""
    rk = rks[args.rk]
    setup = HyperbolicSetup(args.order, args.kd, classic=args.classic, right=args.right)
    if args.alpha is not None or args.classic:
        alpha = 1.0 if args.alpha is None else args.alpha
        cas = ca_grid()
        amp, eig, mask = setup.max_amplification(alpha, cas, rk, args.cfl)
        i = int(amp.argmax())
        verdict = "stable" if amp[i] <= 1.0 + STABILITY_TOL else "UNSTABLE"
        re_fixed = np.where(mask, eig.real, -np.inf).max(axis=1)
        k = int(re_fixed.argmax())
        emit(
            out,
            f"semi-discrete: max Re s over the fixed eigenvalues = {re_fixed[k]:+.4e} at Ca={cas[k]:.6g} "
            f"({'boundary-unstable for every dt' if re_fixed[k] > 0.0 else 'no growing semi-discrete mode'})",
        )
        emit(
            out,
            f"d={args.order} kd={args.kd} alpha={alpha} {args.rk} CFL={args.cfl}: max|R|={amp[i]:.8f} at Ca={cas[i]:.6g} -> {verdict}",
        )
        return
    windows, least = alpha_windows(setup, rk, args.cfl, verbose=True)
    emit(
        out,
        f"d={args.order} kd={args.kd} {args.rk} CFL={args.cfl} right={args.right}: windows {fmt_windows(windows)}",
    )
    if not windows:
        emit(
            out,
            f"  least unstable alpha={least[0]:.2f}: Ca={least[1]:.3g} max|R|={least[2]:.6f}",
        )


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Command line."""
    p = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--reproduce", action="store_true", help="L24 Tables 2.1-2.3 with RK3"
    )
    g.add_argument(
        "--all-integrators",
        action="store_true",
        help="d=5, kd=2/3 windows for Euler, SSP22, SSP33, SSP54",
    )
    g.add_argument(
        "--viscous",
        action="store_true",
        help="LSZ17 Tables 3.1-3.3 and per-integrator kd=1 ranges",
    )
    g.add_argument(
        "--check",
        action="store_true",
        help="exit 1 unless the d=5 kd=2 RK3 window is [0.92, 5.11] +-0.02",
    )
    g.add_argument(
        "--table24",
        action="store_true",
        help="L24 Table 2.4: max|R| at the (alpha, C_a) pairs of the paper's numerical verification",
    )
    g.add_argument(
        "--tableau",
        action="store_true",
        help="print the SSP(5,4) tableau read from SELAH and exit",
    )
    p.add_argument(
        "--order", type=int, default=5, help="interior order d (single mode)"
    )
    p.add_argument(
        "--kd", type=int, default=2, help="number of ILW terms (single mode)"
    )
    p.add_argument(
        "--alpha",
        type=float,
        default=None,
        help="evaluate one alpha instead of searching the window",
    )
    p.add_argument("--cfl", type=float, default=1.43, help="CFL = dt/dx (single mode)")
    p.add_argument(
        "--rk",
        choices=("Euler", "SSP22", "SSP33", "SSP54"),
        default="SSP33",
        help="integrator (single mode)",
    )
    p.add_argument(
        "--classic",
        action="store_true",
        help="original SILW (L24 Algorithm 1) instead of the new one",
    )
    p.add_argument(
        "--right",
        choices=("zero", "extrap"),
        default="zero",
        help="right-end ghosts: 0 or order-d extrapolation",
    )
    p.add_argument(
        "--sizes",
        type=int,
        nargs="+",
        default=list(DEFAULT_SIZES),
        help="N of the matrices compared",
    )
    p.add_argument(
        "--kds",
        type=int,
        nargs="+",
        default=[2, 3],
        help="kd values of --all-integrators",
    )
    p.add_argument(
        "--recheck-sizes",
        type=int,
        nargs="*",
        default=list(RECHECK_SIZES),
        help="N for the slow-mode recheck",
    )
    p.add_argument(
        "--viscous-all-orders",
        action="store_true",
        help="viscous: orders 2..10 and every kd (else 2, 4)",
    )
    p.add_argument(
        "--output",
        type=Path,
        default=None,
        help="also write the printed lines to this file",
    )
    return p.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point."""
    args = parse_args(argv)
    ClosureMatrices.sizes = tuple(args.sizes)
    global RECHECK_SIZES  # noqa: PLW0603 - a run-wide setting
    RECHECK_SIZES = tuple(args.recheck_sizes)
    rks, tableau = integrators()
    out: list[str] = []
    emit(
        out,
        f"# silw_scan.py  sizes N={ClosureMatrices.sizes} recheck N={RECHECK_SIZES}  fixed-eigenvalue tol={FIXED_TOL:g}  stability tol={STABILITY_TOL:g}",
    )
    status = 0
    t0 = time.time()
    if args.tableau:
        emit(out, tableau)
    elif args.reproduce:
        emit(out, tableau)
        if not mode_reproduce(rks, args.right, out):
            status = 1
    elif args.table24:
        status = 0 if mode_table24(rks, args.right, out) else 1
    elif args.check:
        status = 0 if mode_check(rks, args.right, out) else 1
    elif args.all_integrators:
        emit(out, tableau)
        mode_all_integrators(rks, args.right, out, kds=args.kds)
    elif args.viscous:
        orders = (2, 4, 6, 8, 10) if args.viscous_all_orders else (2, 4)
        mode_viscous(rks, out, orders, all_kd=True)
    else:
        mode_single(args, rks, out)
    emit(out, f"# elapsed {time.time() - t0:.0f} s")
    if args.output is not None:
        args.output.write_text("\n".join(out) + "\n")
    return status


if __name__ == "__main__":
    sys.exit(main())
