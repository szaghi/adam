#!/usr/bin/env python3
"""Inputs of the FOSSIL flow legs of fossil-geometry/check.sh (issue #170, G2), from the shock-over-a-cylinder input.

circle DIR T N...   DIR/analytic.ini (the analytic circle), DIR/curve-<N>.ini and DIR/curve-<N>.loop for each N
                    (an N-gon written by make_bodies.py): the shock over the cylinder up to the time T.
sphere DIR T S...   DIR/analytic.ini (the analytic sphere), DIR/stl-<S>.ini and DIR/stl-<S>.stl for each sagitta S
                    (an icosphere): the same setup in 3-D on a uniform 32^3 grid (no AMR, slip walls on y and z),
                    sphere of radius 0.13 at the centre, up to the time T. `--cells N` (a multiple of 4) sets the
                    grid to N^3 (blocks of (N/4)^3 on the same two levels): 128 resolves the sphere by 16.6 cells of
                    radius, the 32^3 default by 4.2.

The runs stop at a time, not after a number of steps: the time step reads the solid cells too (#170 risk R-4), whose
extended states depend on the wall normals, so runs that differ only by the faceting take slightly different steps,
and after a fixed number of steps they would stand at different times.

Every input differs from its analytic twin only by `[solid_1]`. The body is centred on the domain's mid-planes (cell
faces), so the setup is mirror-symmetric about y = 0.5 (and z = 0.5 in 3-D).
"""

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "shock-cylinder" / "shock-cylinder.ini"
BODIES = HERE.parents[1] / "geometry" / "make_bodies.py"


def set_key(text, section, key, value):
    """Set `key = value` in `[section]` (the key must exist)."""
    pat = re.compile(r"(\[" + re.escape(section) + r"\][^\[]*?\n)(" + re.escape(key) + r"\s*=)[^\n]*", re.S)
    if not pat.search(text):
        sys.exit(f"make_flow_inputs: no {key} in [{section}]")
    return pat.sub(lambda m: m.group(1) + m.group(2) + " " + value, text, count=1)


def solid(text, body):
    """Replace the [solid_1] section."""
    return re.sub(r"\[solid_1\][^\[]*", "[solid_1]\n" + body + "\n", text)


def main():
    """Entry point."""
    argv = sys.argv[1:]
    cells = 32
    if "--cells" in argv:
        i = argv.index("--cells")
        cells = int(argv[i + 1])
        del argv[i : i + 2]
        if cells % 4:
            sys.exit("make_flow_inputs: --cells must be a multiple of 4")
    kind, out, t_end, *levels = argv
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    s = BASE.read_text()
    s = set_key(s, "time", "it_max", "-1")
    s = set_key(s, "time", "time_max", t_end)
    if kind == "sphere":
        nb = str(cells // 4)
        for k, v in (("ni", nb), ("nj", nb), ("nk", nb), ("null_z", ".false.")):
            s = set_key(s, "grid", k, v)
        for k, v in (("max_level", "2"), ("markers_number", "0"), ("frequency", "0")):
            s = set_key(s, "amr", k, v)
        s = re.sub(r"\[amr_marker_1\][^\[]*", "", s)
        s = set_key(s, "bc_z_min", "type", "wall-inviscid")
        s = set_key(s, "bc_z_max", "type", "wall-inviscid")
        analytic = ("name = sphere\nbc_type = 2\ndefinition = analytical_sphere\nsphere_center_x = 0.5\n"
                    "sphere_center_y = 0.5\nsphere_center_z = 0.5\nsphere_radius = 0.13\n")
    else:
        analytic = None  # the base input's analytic circle
    (out / "analytic.ini").write_text(s if analytic is None else solid(s, analytic))
    for lev in levels:
        if kind == "sphere":
            geo = out / f"stl-{lev}.stl"
            subprocess.run([sys.executable, str(BODIES), "sphere", "--radius", "0.13", "--x0", "0.5", "--y0", "0.5",
                            "--z0", "0.5", "--sagitta", lev, "--out", str(geo)], check=True, capture_output=True)
            body = f"name = sphere\nbc_type = 2\ndefinition = stl\nfile = {geo.name}\n"
            (out / f"stl-{lev}.ini").write_text(solid(s, body))
        else:
            geo = out / f"curve-{lev}.loop"
            subprocess.run([sys.executable, str(BODIES), "circle", "--radius", "0.13", "--x0", "0.5", "--y0", "0.5",
                            "--segments", lev, "--out", str(geo)], check=True, capture_output=True)
            body = f"name = cylinder\nbc_type = 2\ndefinition = curve\nfile = {geo.name}\n"
            (out / f"curve-{lev}.ini").write_text(solid(s, body))


if __name__ == "__main__":
    main()
