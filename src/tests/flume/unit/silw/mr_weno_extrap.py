#!/usr/bin/env python3
"""Multi-resolution WENO extrapolation of Lu, Shu, Tan, Zhang (2021) and three property tests.

Source: J. Lu, C.-W. Shu, S. Tan, M. Zhang, "An inverse Lax-Wendroff procedure for hyperbolic conservation
laws with changing wind direction on the boundary", J. Comput. Phys. 426 (2021) 109940; NSF-PAR preprint
https://par.nsf.gov/servlets/purl/10226005 (no arXiv copy was found), section 2.1, eqs. (2.11)-(2.15):

* stencil S = {x_{N-4}, .., x_N}, sub-stencils S_r = {x_{N-r}, .., x_N}, interpolants q_r of degree r;
* hierarchy p_0 = q_0, p_r = sum_{m<=r} (d_m/d_r) q_r - sum_{m<r} (d_m/d_r) p_m, so q_4 = sum_r d_r p_r;
* linear weights d = (1/15, 2/15, 1/5, 4/15, 1/3);
* beta_r = sum_{l=1}^r dx^(2l-1) int_{x_{N-1}}^{x_{N+1}} (q_r^(l))^2 dx (r >= 1), beta_0 = c0 beta_1, c0 = 0.1;
* tau = (max_{1<=l<=3} (beta_l - beta_4)^2)^(1/2) + max_{1<=l<=4} ||q_0 - q_l||^3, L2 norm on (x_{N-1}, x_{N+1});
* alpha_r = d_r (1 + (tau / (eps + beta_r))^4), eps = 1e-4, omega_r = alpha_r / sum_s alpha_s;
* p(x) = sum_r omega_r p_r(x); the m-th derivative of p at the boundary approximates u^(m) to order 5 - m.

The paper places the stencil at an outflow (right) boundary x_b = x_N + C_b dx; the lab does the same.
The arithmetic is written so that every operation is covariant under a power-of-two scaling of x
(divided differences, Horner evaluation, exact polynomial integrals), which test (c') relies on.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial as npoly
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]

LINEAR_WEIGHTS = np.array([1.0 / 15.0, 2.0 / 15.0, 1.0 / 5.0, 4.0 / 15.0, 1.0 / 3.0])
EPS = 1.0e-4
C0 = 0.1


@dataclass(frozen=True)
class MrWenoResult:
    """Nonlinear weights, smoothness indicators, tau and the hierarchy polynomials (coefficients in x - x_N)."""

    omega: FloatArray
    beta: FloatArray
    tau: float
    p_coef: list[FloatArray]

    def poly(self) -> FloatArray:
        """Coefficients of p(x) = sum_r omega_r p_r(x)."""
        out = np.zeros(5)
        for w, c in zip(self.omega, self.p_coef, strict=True):
            out[: c.size] += w * c
        return out


def newton_monomial(x: FloatArray, v: FloatArray) -> FloatArray:
    """Monomial coefficients (increasing powers) of the interpolant of (x_i, v_i) via divided differences."""
    n = x.size
    dd = v.astype(float).copy()
    for level in range(1, n):
        dd[level:] = (dd[level:] - dd[level - 1 : -1]) / (x[level:] - x[: n - level])
    coef = np.array([dd[n - 1]])
    for i in range(n - 2, -1, -1):  # coef <- coef * (x - x_i) + dd_i
        coef = npoly.polyadd(
            npoly.polymul(coef, np.array([-x[i], 1.0])), np.array([dd[i]])
        )
    return coef


def integral_sq(coef: FloatArray, a: float, b: float) -> float:
    """Exact integral of the square of a polynomial over (a, b)."""
    anti = npoly.polyint(npoly.polymul(coef, coef))
    return float(npoly.polyval(b, anti) - npoly.polyval(a, anti))


def mr_weno(
    v: FloatArray,
    h: float,
    c0: float = C0,
    eps: float = EPS,
    norm: str = "paper",
    linear: bool = False,
) -> MrWenoResult:
    """MR-WENO extrapolation weights on the stencil x_N - 4h .. x_N (coordinates relative to x_N).

    Parameters
    ----------
    v : ndarray, shape (5,)
        Values at x_{N-4}, .., x_N.
    h : float
        Grid spacing dx.
    c0, eps : float
        beta_0 = c0 beta_1 and the regularisation of the weights (paper: 0.1 and 1e-4).
    norm : {"paper", "reference"}
        "paper": the L2 norm on (x_{N-1}, x_{N+1}) as printed; "reference": the same norm in the unit
        variable (x - x_N)/dx, i.e. divided by sqrt(dx), which makes tau independent of dx.
    linear : bool
        Return the linear weights (omega = d) instead of the nonlinear ones.

    Returns
    -------
    MrWenoResult
    """
    x = -h * np.arange(4, -1, -1, dtype=float)  # x_{N-4} .. x_N relative to x_N
    q = [newton_monomial(x[4 - r :], v[4 - r :]) for r in range(5)]
    d = LINEAR_WEIGHTS
    p: list[FloatArray] = [q[0]]
    for r in range(1, 5):
        acc = npoly.polymul(np.array([d[: r + 1].sum() / d[r]]), q[r])
        for m in range(r):
            acc = npoly.polysub(acc, npoly.polymul(np.array([d[m] / d[r]]), p[m]))
        p.append(np.pad(acc, (0, 5 - acc.size)))
    p[0] = np.pad(p[0], (0, 4))
    beta = np.zeros(5)
    for r in range(1, 5):
        beta[r] = sum(
            h ** (2 * ll - 1) * integral_sq(npoly.polyder(q[r], ll), -h, h)
            for ll in range(1, r + 1)
        )
    beta[0] = c0 * beta[1]
    scale = 1.0 / h if norm == "reference" else 1.0
    if norm not in ("paper", "reference"):
        raise ValueError(f"unknown norm {norm!r}")
    dist = [
        np.sqrt(scale * integral_sq(npoly.polysub(q[0], q[ll]), -h, h))
        for ll in range(1, 5)
    ]
    tau = float(
        np.sqrt(max((beta[ll] - beta[4]) ** 2 for ll in range(1, 4)))
        + max(t**3 for t in dist)
    )
    if linear:
        omega = d.copy()
    else:
        alpha = d * (1.0 + (tau / (eps + beta)) ** 4)
        omega = alpha / alpha.sum()
    return MrWenoResult(omega, beta, tau, p)


def extrapolate(
    v: FloatArray, h: float, cb: float, deriv: int = 0, **kw: object
) -> float:
    """The deriv-th derivative of p at the boundary x_b = x_N + cb h."""
    res = mr_weno(v, h, **kw)  # type: ignore[arg-type]
    coef = res.poly()
    for _ in range(deriv):
        coef = npoly.polyder(coef)
    return float(npoly.polyval(cb * h, coef))


# --------------------------------------------------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------------------------------------------------
def emit(out: list[str], text: str) -> None:
    """Print and keep a line."""
    print(text, flush=True)
    out.append(text)


def sample(f: Callable[[FloatArray], FloatArray], xn: float, h: float) -> FloatArray:
    """f at x_{N-4} .. x_N with x_N = xn."""
    return f(xn - h * np.arange(4, -1, -1, dtype=float))


def test_order(out: list[str], norm: str) -> tuple[float, float]:
    """(a) observed order of p(x_b) and p'(x_b) on smooth data; returns the minimum orders seen."""
    funcs: dict[
        str, tuple[Callable[[FloatArray], FloatArray], Callable[[float], float]]
    ] = {
        "sin(x)": (np.sin, np.cos),
        "exp(x)": (np.exp, np.exp),
    }
    hs = [2.0**-k for k in range(2, 10)]
    xn = 1.0
    min_val, min_der = np.inf, np.inf
    emit(
        out,
        f"(a) observed orders, norm={norm}, x_N = 1, h = 2^-2 .. 2^-9 (orders between consecutive h);",
    )
    emit(
        out,
        "    the minimum is taken over the pairs with h <= 2^-4; the value at Cb = 0 is the datum v_N (exact)",
    )
    for name, (f, fp) in funcs.items():
        for cb in (0.0, 0.5, 0.999):
            ev, ed = [], []
            for h in hs:
                v = sample(f, xn, h)
                xb = xn + cb * h
                ev.append(
                    abs(extrapolate(v, h, cb, 0, norm=norm) - float(f(np.array(xb))))
                )
                ed.append(abs(extrapolate(v, h, cb, 1, norm=norm) - fp(xb)))
            od = np.log2(np.array(ed[:-1]) / np.array(ed[1:]))
            min_der = min(min_der, float(od[2:].min()))
            if cb > 0.0:
                ov = np.log2(np.array(ev[:-1]) / np.array(ev[1:]))
                min_val = min(min_val, float(ov[2:].min()))
                emit(
                    out,
                    f"  {name} Cb={cb}: value err {ev[-1]:.2e}, orders "
                    + " ".join(f"{o:.2f}" for o in ov),
                )
            emit(
                out,
                f"  {name} Cb={cb}: deriv err {ed[-1]:.2e}, orders "
                + " ".join(f"{o:.2f}" for o in od),
            )
    w = mr_weno(sample(np.sin, xn, hs[-1]), hs[-1], norm=norm).omega
    emit(
        out,
        f"  weights at h=2^-8 (sin): {np.array2string(w, precision=12)}  vs d={np.array2string(LINEAR_WEIGHTS, precision=12)}",
    )
    return min_val, min_der


def test_jump(out: list[str], norm: str) -> dict[tuple[str, float], float]:
    """(b) a jump inside the stencil: deviation of p(x_b) from the constant extrapolation v_N."""
    h, xn, cb = 1.0 / 64.0, 1.0, 0.5
    res: dict[tuple[str, float], float] = {}
    emit(
        out,
        f"(b) jump of size 1 on smooth data 2 + sin(x), h=1/64, Cb={cb}, norm={norm}: |p(x_b) - v_N| / |v_N|",
    )
    for where, k in (("(x_{N-1}, x_N)", 1), ("(x_{N-2}, x_{N-1})", 2)):
        v = sample(lambda x: 2.0 + np.sin(x), xn, h)
        v[5 - k :] += 1.0  # the last k points are on the far side of the jump
        for c0 in (0.1, 0.03, 0.01):
            r = mr_weno(v, h, c0=c0, norm=norm)
            rel = abs(npoly.polyval(cb * h, r.poly()) - v[4]) / abs(v[4])
            res[(where, c0)] = rel
            emit(
                out,
                f"  jump in {where:20s} c0={c0:<5}: rel dev {rel:.3e}  omega={np.array2string(r.omega, precision=3)}",
            )
    return res


def test_scaling(out: list[str]) -> tuple[float, bool, bool]:
    """(c) weights under data scaling by 2^k; (c') weights under dx scaling by 2^k, both norms."""
    h, xn = 1.0 / 32.0, 1.0
    smooth = sample(np.sin, xn, h)
    jumpy = smooth.copy()
    jumpy[3:] += 1.0
    worst = 0.0
    emit(
        out,
        "(c) data scaled by 2^k, k = -10..10 (norm=paper): max |omega(2^k v) - omega(v)|",
    )
    for name, v in (("smooth", smooth), ("jump", jumpy)):
        ref = mr_weno(v, h).omega
        dev = max(
            float(np.abs(mr_weno(2.0**k * v, h).omega - ref).max())
            for k in range(-10, 11)
        )
        bitwise = all(
            np.array_equal(mr_weno(2.0**k * v, h).omega, ref) for k in range(-10, 11)
        )
        worst = max(worst, dev)
        emit(out, f"  {name}: max dev {dev:.3e}  bitwise invariant: {bitwise}")
    emit(
        out,
        "(c') dx scaled by 2^k, k = -6..6, same point values (self-similarity): omega bitwise equal?",
    )
    flags = {}
    for norm in ("paper", "reference"):
        ok = True
        dev = 0.0
        for v in (smooth, jumpy):
            ref = mr_weno(v, h, norm=norm).omega
            for k in range(-6, 7):
                w = mr_weno(v, h * 2.0**k, norm=norm).omega
                ok &= bool(np.array_equal(w, ref))
                dev = max(dev, float(np.abs(w - ref).max()))
        flags[norm] = ok
        emit(out, f"  norm={norm:9s}: bitwise {ok}  max dev {dev:.3e}")
    return worst, flags["paper"], flags["reference"]


def main(argv: Sequence[str] | None = None) -> int:
    """Run the three tests; exit 1 if a paper-consistent criterion fails (brief-only failures are reported)."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--output",
        type=Path,
        default=None,
        help="also write the printed lines to this file",
    )
    args = ap.parse_args(argv)
    out: list[str] = []
    status = 0
    for norm in ("paper", "reference"):
        mv, md = test_order(out, norm)
        a_brief = mv >= 4.8 and md >= 4.8
        a_paper = mv >= 4.8 and md >= 3.8
        emit(out, f"  min order value {mv:.2f}, derivative {md:.2f}: brief (both >= 4.8) {'PASS' if a_brief else 'FAIL'}; "
             f"paper (value >= 4.8, derivative >= 3.8, eq. 2.15: order 5 - m) {'PASS' if a_paper else 'FAIL'}")  # fmt: skip
        status |= 0 if a_paper else 1
    jumps = test_jump(out, "paper")
    b_brief = all(v <= 1e-6 for (w, c0), v in jumps.items() if c0 == 0.1)
    b_paper = all(v <= 1e-3 for (w, c0), v in jumps.items() if c0 == 0.1)
    emit(out, f"  brief (rel dev <= 1e-6 with c0 = 0.1): {'PASS' if b_brief else 'FAIL'}; "
         f"tends to constant (rel dev <= 1e-3 with c0 = 0.1): {'PASS' if b_paper else 'FAIL'}")  # fmt: skip
    status |= 0 if b_paper else 1
    worst, paper_bitwise, ref_bitwise = test_scaling(out)
    emit(out, f"  brief (bitwise under data scaling): {'PASS' if worst == 0.0 else 'FAIL'} (max dev {worst:.2e}); "
         f"self-similarity under dx scaling: paper norm {'PASS' if paper_bitwise else 'FAIL'}, "
         f"reference norm {'PASS' if ref_bitwise else 'FAIL'}")  # fmt: skip
    status |= 0 if ref_bitwise else 1
    emit(
        out,
        f"exit status {status} (paper-consistent criteria only; brief-only failures are listed above)",
    )
    if args.output is not None:
        args.output.write_text("\n".join(out) + "\n")
    return status


if __name__ == "__main__":
    sys.exit(main())
