"""Geometry of the 3-D Album cases (IRIS figs. 259 and 261), numpy only: the bodies' meridian profiles, with or without
their flat bases, and the photographs' windows measured on the llm-wiki's traces (fluid-motion-album, figures
fig-259-p160-a.svg, fig-261-p161-a.svg)."""

import numpy as np

R = 0.5  # the calibre is the length unit
CONE = 12.5  # fig. 259 semi-vertex angle (printed)
OGIVE = 2.05  # fig. 261 tangent ogive length (D7)
BASE = {"fig259": 2.255 + 2.44, "fig260": 2.87 + 1.49, "fig261": 6.85}  # the flat bases, x from the tip (traces)
FIG260 = dict(L=2.81, n=1.585, x1=2.1, x2=2.87)  # fig. 260's power-law nose and blend (make_bodies.py power-cylinder)

# the photographs' windows (x from the tip, r up / down from the axis) and credits
PLATES = {
    "fig259": dict(x=(-0.10, 5.65), down=1.43, up=2.12, photo="fig-259-p160-a.svg", credit="A. C. Charters"),
    "fig260": dict(x=(-0.09, 7.28), down=4.22, up=4.50, photo="fig-260-p160-b.svg",
                   credit="Transonic Range, U.S. Army Ballistic Research Laboratory"),
    "fig261": dict(x=(-0.10, 9.00), down=4.54, up=4.38, photo="fig-261-p161-a.svg",
                   credit="Aerodynamics Range Facility, U.S. Army Ballistic Research Laboratory"),
}


def profile(case: str, base: bool) -> np.ndarray:
    """The body's meridian profile (x, r), closed along the axis; without base fig. 259's cylinder runs to x = 10.3
    (through the outflow of the runs without base)."""
    if case == "fig259":
        lc = R / np.tan(np.radians(CONE))
        xe = BASE["fig259"] if base else 10.3
        x, r = [0.0, lc, xe, xe], [0.0, R, R, 0.0]
    elif case == "fig260":
        g = FIG260
        r1, s1, h = R * (g["x1"] / g["L"]) ** g["n"], g["n"] * R * (g["x1"] / g["L"]) ** g["n"] / g["x1"], g["x2"] - g["x1"]
        xs = np.linspace(0.0, g["x2"], 400)
        t = np.clip((xs - g["x1"]) / h, 0.0, 1.0)
        herm = (2 * t**3 - 3 * t**2 + 1) * r1 + (t**3 - 2 * t**2 + t) * h * s1 + (-2 * t**3 + 3 * t**2) * R
        rs = np.where(xs < g["x1"], R * (xs / g["L"]) ** g["n"], herm)
        x, r = list(xs) + [BASE["fig260"], BASE["fig260"]], list(rs) + [R, 0.0]
    else:
        rho = (R**2 + OGIVE**2) / (2 * R)
        xs = np.linspace(0, OGIVE, 80)
        x = list(xs) + [OGIVE + 4.2, OGIVE + 4.8, OGIVE + 4.8]
        r = list(np.sqrt(rho**2 - (OGIVE - xs) ** 2) - (rho - R)) + [R, R - 0.6 * np.tan(np.radians(2)), 0.0]
    return np.column_stack([x, r])


def radius(case: str, base: bool, x: np.ndarray) -> np.ndarray:
    """The body's radius at x (0 outside it)."""
    pr = profile(case, base)
    xb = pr[-1, 0]
    return np.where((x >= 0.0) & (x <= xb), np.interp(x, pr[:-1, 0], pr[:-1, 1]), 0.0)
