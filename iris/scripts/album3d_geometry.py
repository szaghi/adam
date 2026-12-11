"""Geometry of the 3-D Album cases (IRIS figs. 257 to 261), numpy only: the bodies' meridian profiles, with or without
their flat bases, and the photographs' windows measured on the llm-wiki's traces (fluid-motion-album, figures
fig-257-p159-a.svg ... fig-261-p161-a.svg).

Figs. 257 and 258 are wind-tunnel models: a cone (semi-vertex 22.5 and 60 deg, printed) whose flat annular base steps down
to a cylindrical sting running out of the window. Measured on the traces rasterised at 1820 px (2026-12-09; the cone
angles printed, the base diameter D the length unit): fig. 257 axis row ~940, base corner (400, 785): R ~150 px; sting
top 870: sting radius ~70 px (0.46 D); the tip behind the window frame, x ~40 px (the lower conical shock, ~42 deg,
extended to the axis). Fig. 258 axis ~992, base corner (287, 797): R ~195 px; sting radius ~77 px (0.40 D); the tip at
287 - R / tan 60 ~ 174 px when computed from the corner, but the trace's visible apex is at ~205 px; the bow wave's
vertex at x ~150-157 px: a standoff of 0.12-0.14 D from the visible apex (0.06 D from the computed one, which the
level-5 run, 0.149-0.165 D, does not support: #170, 2026-12-11). Uncertainty a few pixels (~2 %).
The plates are schlieren with a horizontal knife edge (the vertical density-gradient component: `kind`)."""

import numpy as np

R = 0.5  # the calibre is the length unit
CONE = 12.5  # fig. 259 semi-vertex angle (printed)
OGIVE = 2.05  # fig. 261 tangent ogive length (D7)
CONE_STING = {"fig257": dict(angle=22.5, sting=0.23, end=7.6), "fig258": dict(angle=60.0, sting=0.20, end=5.6)}
BASE = {"fig259": 2.255 + 2.44, "fig260": 2.87 + 1.49, "fig261": 6.85,  # the flat bases, x from the tip (traces)
        **{k: R / np.tan(np.radians(v["angle"])) for k, v in CONE_STING.items()}}
FIG260 = dict(L=2.81, n=1.585, x1=2.1, x2=2.87)  # fig. 260's power-law nose and blend (make_bodies.py power-cylinder)

# the photographs' windows (x from the tip, r up / down from the axis) and credits
PLATES = {
    "fig257": dict(x=(-0.13, 5.86), down=3.30, up=3.09, photo="fig-257-p159-a.svg", kind="schlieren_y",
                   credit="A. W. Sharp, courtesy of N. Johannesen"),
    "fig258": dict(x=(-0.45, 4.22), down=2.34, up=2.54, photo="fig-258-p159-b.svg", kind="schlieren_y",
                   credit="A. W. Sharp, courtesy of N. Johannesen"),
    "fig259": dict(x=(-0.10, 5.65), down=1.43, up=2.12, photo="fig-259-p160-a.svg", credit="A. C. Charters"),
    "fig260": dict(x=(-0.09, 7.28), down=4.22, up=4.50, photo="fig-260-p160-b.svg",
                   credit="Transonic Range, U.S. Army Ballistic Research Laboratory"),
    "fig261": dict(x=(-0.10, 9.00), down=4.54, up=4.38, photo="fig-261-p161-a.svg",
                   credit="Aerodynamics Range Facility, U.S. Army Ballistic Research Laboratory"),
}


def profile(case: str, base: bool) -> np.ndarray:
    """The body's meridian profile (x, r), closed along the axis; without base fig. 259's cylinder runs to x = 10.3
    (through the outflow of the runs without base)."""
    if case in CONE_STING:  # the cone, its annular base, the sting through the outflow (closed beyond it)
        c = CONE_STING[case]
        lc = BASE[case]
        x, r = [0.0, lc, lc, c["end"], c["end"]], [0.0, R, c["sting"], c["sting"], 0.0]
    elif case == "fig259":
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
