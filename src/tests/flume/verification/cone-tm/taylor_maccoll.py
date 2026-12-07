#!/usr/bin/env python3
"""Taylor-Maccoll solution of the supersonic flow over a sharp cone at zero incidence (issue #170, step 4.2).

The flow between the attached conical shock (angle beta) and the cone (semi-vertex angle theta_c) depends on the polar
angle psi from the axis only. With the velocity scaled by its maximum, V = (V_r, V_psi), the Taylor-Maccoll equation

    dV_r/dpsi   = V_psi
    dV_psi/dpsi = [V_r V_psi^2 - k (1 - V_r^2 - V_psi^2) (2 V_r + V_psi cot psi)] / [k (1 - V_r^2 - V_psi^2) - V_psi^2]

(k = (gamma - 1) / 2) is integrated (classical RK4) from the shock, where the state is the oblique-shock state of the
free stream for the angle beta, towards the cone until V_psi = 0: that angle is the cone of this beta. The beta of a
given cone is found by bisection. Pressures follow from V by the isentropic relation behind the shock (the flow
between shock and cone is isentropic) and the normal-shock total-pressure ratio.

Usage (a report): taylor_maccoll.py --mach 1.96 --cone 22.5 [--gamma 1.4]
Module: solve(mach, cone_deg, gamma) -> TaylorMaccoll (beta, profile p(psi)/p_inf, surface Mach and Cp).
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass


@dataclass
class TaylorMaccoll:
    """A Taylor-Maccoll solution: shock angle, surface state, the pressure profile between shock and cone."""

    mach: float
    gamma: float
    cone: float  # degrees
    beta: float  # degrees
    psi: list[float]  # degrees, from the shock (decreasing) to the cone
    p: list[float]  # p / p_inf at psi
    mach_surface: float
    p_surface: float  # p / p_inf on the cone
    cp_surface: float

    def p_at(self, psi_deg: float) -> float:
        """p / p_inf at the polar angle psi (degrees): p_inf outside the shock, the cone value inside the cone."""
        if psi_deg >= self.beta:
            return 1.0
        if psi_deg <= self.cone:
            return self.p_surface
        # psi decreases along the lists
        for i in range(1, len(self.psi)):
            if self.psi[i] <= psi_deg:
                t = (psi_deg - self.psi[i - 1]) / (self.psi[i] - self.psi[i - 1])
                return self.p[i - 1] + t * (self.p[i] - self.p[i - 1])
        return self.p_surface


def _shock_state(mach: float, beta: float, gamma: float):
    """Velocity (scaled by V_max) components behind the oblique shock of angle beta (rad), and the ratios."""
    mn1 = mach * math.sin(beta)
    mn2 = math.sqrt((1.0 + 0.5 * (gamma - 1.0) * mn1**2) / (gamma * mn1**2 - 0.5 * (gamma - 1.0)))
    delta = math.atan(2.0 / math.tan(beta) * (mn1**2 - 1.0) / (mach**2 * (gamma + math.cos(2.0 * beta)) + 2.0))
    m2 = mn2 / math.sin(beta - delta)
    v = 1.0 / math.sqrt(2.0 / ((gamma - 1.0) * m2**2) + 1.0)
    p21 = 1.0 + 2.0 * gamma / (gamma + 1.0) * (mn1**2 - 1.0)
    return v * math.cos(beta - delta), -v * math.sin(beta - delta), p21, m2


def _rhs(psi: float, vr: float, vp: float, gamma: float):
    k = 0.5 * (gamma - 1.0)
    a = k * (1.0 - vr * vr - vp * vp)
    return vp, (vr * vp * vp - a * (2.0 * vr + vp / math.tan(psi))) / (a - vp * vp)


def _march(mach: float, beta: float, gamma: float, n: int = 4000):
    """Integrate from the shock until V_psi = 0; return the cone angle (rad) and the (psi, V) samples."""
    vr, vp, p21, _ = _shock_state(mach, beta, gamma)
    h = -beta / n
    psi = beta
    out = [(psi, vr, vp)]
    while vp < 0.0 and psi > 1.0e-6:
        k1 = _rhs(psi, vr, vp, gamma)
        k2 = _rhs(psi + 0.5 * h, vr + 0.5 * h * k1[0], vp + 0.5 * h * k1[1], gamma)
        k3 = _rhs(psi + 0.5 * h, vr + 0.5 * h * k2[0], vp + 0.5 * h * k2[1], gamma)
        k4 = _rhs(psi + h, vr + h * k3[0], vp + h * k3[1], gamma)
        vr_n = vr + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        vp_n = vp + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        if vp_n >= 0.0:  # the cone lies inside this step: linear interpolation of V_psi = 0
            t = vp / (vp - vp_n)
            psi_c = psi + t * h
            out.append((psi_c, vr + t * (vr_n - vr), 0.0))
            return psi_c, out, p21
        psi, vr, vp = psi + h, vr_n, vp_n
        out.append((psi, vr, vp))
    return psi, out, p21


def solve(mach: float, cone_deg: float, gamma: float = 1.4) -> TaylorMaccoll:
    """The Taylor-Maccoll solution of a cone of semi-vertex angle cone_deg at Mach mach."""
    target = math.radians(cone_deg)
    lo = math.asin(1.0 / mach) + 1.0e-9  # the Mach wave: zero cone
    hi = math.radians(89.0)
    # the cone angle grows with beta up to the detachment angle: bracket the weak branch on a scan
    prev_b, prev_c = lo, 0.0
    b = lo
    found = False
    for i in range(1, 400):
        b = lo + (hi - lo) * i / 400.0
        c, _, _ = _march(mach, b, gamma, 800)
        if c >= target:
            found = True
            break
        if c < prev_c:  # past the maximum cone angle
            break
        prev_b, prev_c = b, c
    if not found:
        raise ValueError(f"the shock detaches: cone {cone_deg} deg above the maximum at Mach {mach}")
    a, z = prev_b, b
    for _ in range(60):
        m = 0.5 * (a + z)
        c, _, _ = _march(mach, m, gamma, 800)
        if c < target:
            a = m
        else:
            z = m
    beta = 0.5 * (a + z)
    psi_c, samples, p21 = _march(mach, beta, gamma, 8000)
    if abs(math.degrees(psi_c) - cone_deg) > 1.0e-4:  # e.g. a cone so thin that the scan's first step brackets nothing
        raise ValueError(f"no convergence: cone {math.degrees(psi_c)} deg for the requested {cone_deg} deg")
    # isentropic between shock and cone: p / p_0,2 = (1 - V^2)^(gamma / (gamma - 1)); p_0,2 / p_inf from the shock state
    _, _, _, m2 = _shock_state(mach, beta, gamma)
    g1 = gamma / (gamma - 1.0)
    p02_over_pinf = p21 * (1.0 + 0.5 * (gamma - 1.0) * m2**2) ** g1
    psis, ps = [], []
    for psi, vr, vp in samples:
        psis.append(math.degrees(psi))
        ps.append(p02_over_pinf * (1.0 - vr * vr - vp * vp) ** g1)
    vc = samples[-1][1]
    mc = math.sqrt(2.0 / (gamma - 1.0) * vc * vc / (1.0 - vc * vc))
    pc = ps[-1]
    cp = (pc - 1.0) / (0.5 * gamma * mach**2)
    return TaylorMaccoll(mach, gamma, math.degrees(psi_c), math.degrees(beta), psis, ps, mc, pc, cp)


def main() -> None:
    """Print a solution."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mach", type=float, required=True)
    ap.add_argument("--cone", type=float, required=True, help="semi-vertex angle, degrees")
    ap.add_argument("--gamma", type=float, default=1.4)
    a = ap.parse_args()
    s = solve(a.mach, a.cone, a.gamma)
    print(f"Mach {s.mach}, cone {s.cone:.4f} deg, gamma {s.gamma}: shock {s.beta:.4f} deg, surface Mach "
          f"{s.mach_surface:.4f}, p_c/p_inf {s.p_surface:.5f}, Cp {s.cp_surface:.5f}")


if __name__ == "__main__":
    main()
