#!/usr/bin/env python3
"""Write a 3-D MHD input symmetric under the inversion about the centre of the box (issue #166, G3).

The inversion (x -> -x, u -> -u, B -> B, psi -> -psi, an exact symmetry of ideal MHD: B is a pseudovector) of the periodic
unit cube: uniform B with three non-zero components, a hot central box, and pairs of boxes mirrored about the centre with
opposite velocities of three non-zero components. Every edge is dyadic, so a cell and its image are in mirrored boxes exactly.
It is the 3-D analogue of the rotor's 180 degrees rotation: u.B and |u|^2 carry three non-zero terms, where mhd_sum3 acts.

Usage: make_mirror3d.py <template.ini> <out.ini> [--cells 32] [--control glm] [--cfl 0.4] [--it-max 10]
"""

from __future__ import annotations

import argparse
import configparser
from pathlib import Path

B0 = (0.75, 0.5, 0.3125)
# (centre offset from 1/2, half width, velocity, density, pressure): each box also gets its image with the velocity reversed
BOXES = (
    ((0.1875, 0.125, 0.0625), 0.09375, (0.5, -0.25, 0.375), 2.0, 1.0),
    ((-0.125, 0.1875, 0.15625), 0.0625, (-0.375, 0.5, 0.1875), 0.5, 0.75),
    ((0.0625, -0.21875, 0.1875), 0.0625, (0.25, 0.4375, -0.5625), 1.5, 1.25),
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("template", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cells", type=int, default=32)
    ap.add_argument("--control", default="glm")
    ap.add_argument("--cfl", default="0.4")
    ap.add_argument("--it-max", type=int, default=10)
    args = ap.parse_args()
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",))
    ini.optionxform = str
    ini.read(args.template)
    for sec in [k for k in ini.sections() if k.startswith("initial_conditions_region_")]:
        ini.remove_section(sec)
    n = args.cells // 2
    for k, v in (("ni", n), ("nj", n), ("nk", n), ("ngc", 3)):
        ini["grid"][k] = str(v)
    for a in "xyz":
        ini["grid"][f"emin_{a}"], ini["grid"][f"emax_{a}"] = "0.0", "1.0"
        ini[f"bc_{a}_min"] = {"type": "periodic"}
        ini[f"bc_{a}_max"] = {"type": "periodic"}
        ini["grid"][f"null_{a}"] = ".false."
    ini["amr"].update({"max_level": "1", "iu_ref_levels": "1", "ratio": "8"})
    ini["IO"].update({"output_basename": "mirror3d", "it_save": str(args.it_max), "restart_save": "0"})
    ini["time"] = {"it_max": str(args.it_max), "time_max": "10.0", "CFL": args.cfl}
    ini["physics"]["physical_model"] = "mhd-ideal"
    ini["mhd"] = {"divergence_control": args.control, "divb_tol": "0.0", "divb_error": ".false.", "rho_floor": "0.0", "p_floor": "0.0"}
    if args.control != "none":
        ini["mhd"].update({"glm_ch": "6.0", "glm_alpha": "0.18", "glm_damping_length": "1.0", "glm_ch_check": "warning"})
    ini["fdv"] = {"fdv_scheme": "fd", "fdv_order": "2"}  # MHD only: the div(B) stencil
    ini["numerics"]["scheme_space"] = "weno"
    ini["numerics"]["reconstruction_variables"] = "characteristic"
    ini["initial_conditions"] = {"type": "riemann-problem", "amr_iterations": "0"}
    # the first region that holds a cell wins: the pairs, the hot central box, the background last
    regions = []
    for off, half, vel, r, p in BOXES:
        regions.append((off, half, vel, r, p))
        regions.append((tuple(-o for o in off), half, tuple(-v for v in vel), r, p))
    regions += [((0.0, 0.0, 0.0), 0.0625, (0.0, 0.0, 0.0), 1.0, 4.0), ((0.0, 0.0, 0.0), 0.5, (0.0, 0.0, 0.0), 1.0, 1.0)]
    for i, (off, half, vel, r, p) in enumerate(regions, 1):
        sec = {"u": vel[0], "v": vel[1], "w": vel[2], "bx": B0[0], "by": B0[1], "bz": B0[2], "r": r, "p": p}
        for a, o in zip("xyz", off, strict=True):
            sec[f"emin_{a}"] = 0.5 + o - half
            sec[f"emax_{a}"] = 0.5 + o + half
        ini[f"initial_conditions_region_{i}"] = {k: repr(v) for k, v in sec.items()}
    with args.out.open("w") as f:
        ini.write(f)


if __name__ == "__main__":
    main()
