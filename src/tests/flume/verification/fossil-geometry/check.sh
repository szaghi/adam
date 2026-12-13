#!/usr/bin/env bash
# FLUME verification: the FOSSIL geometry of the immersed solids (issue #170).
#
# Why: a FOSSIL solid is only as good as its facets. Before any flow is computed, the geometry error of every body of
# the FOSSIL cases must be known and bounded: make_bodies.py writes each body inscribed in its analytic surface within a
# sagitta target s (vertices on the surface, mirror-symmetric meshes, checked by the generator itself), and
# test_ib_fossil_bodies loads it with FOSSIL and checks what FOSSIL sees.
#
# Legs:
#   bodies  (G1) the default set of make_bodies.py at three sagittae (2e-3, 5e-4, 1.25e-4): every STL watertight,
#           manifold and a volume, every curve valid (closed, counter-clockwise, not self-intersecting), the faceted
#           volume (area) V_h within 0 <= (V - V_h) / V <= 2 s / R of the exact one.
#   load    (2.1) the [solid_N] input of FOSSIL solids: an STL and a curve load, eight refused inputs stop with their
#           message (load.sh: missing file, open STL, clockwise curve, curve axis, STL on a
#           2-D grid, curve on a 3-D grid, zero scale, file.off).
#   phi     (2.2) the distance function of a FOSSIL solid against its analytic twin on two levels of blocks
#           (test_ib_fossil_phi): an icosphere STL (radius 0.25, scale 2, translated) against the analytic sphere, and an
#           N-gon curve (translated) against the analytic circle on a 2-D grid: band cells within the sagitta, capped
#           blocks on the right side and beyond the band, signs and solid-marker votes equal away from the surface.
#   normals (2.3) the stored wall normals of the FOSSIL solids: a wedge curve (test_ib_fossil_wedge) mirror-symmetric
#           within 1e-14, exact face normals, the bisector normal on the medial-axis tie of its symmetry line, a capped
#           block with zero normals left unchanged by the inversion; and the inversion on a vanishing gradient of an
#           analytic circle stays finite (test_ib_invert_guard: NaN before 2.3).
#   marker  (2.4) the FOSSIL AMR marker (ib_object%mark_fossil, test_ib_fossil_phi): band 0 marks every block where phi
#           changes sign (also checked by leg phi on the sphere and the circle), and feature_band 0.05 every block
#           holding a sharp feature: the base edge of a cone STL, the three corners of a wedge curve.
#   circle  (G2) the shock over the cylinder (to t = 0.1, 2 ranks) with the cylinder an N-gon curve, N = 64, 256, 1024,
#           against N = 4096 (fossil_flow_oracle.py): the L1 density difference falls with a fitted order >= 0.9 in the
#           facet size, fitted over the runs whose faceting flips no cell centre (inside the analytic body, outside the
#           faceted one); every run mirror-symmetric within 1e-10 and positive; the analytic circle's difference is
#           reported (normals, D3).
#   sphere  (G2) the same in 3-D on 128^3 cells (16.6 cells of radius, to t = 0.15) with icospheres of 20480, 81920,
#           327680 facets (sagitta 6.25e-5, 1.6e-5, 4e-6) against 1310720 (1e-6), mirror symmetry about y and z. A
#           medooza leg: FLUME_NP=64 on one node, and the reference needs more than 200 GB there (FOSSIL holds the
#           whole surface on every rank; it ran with 900 GB). The coarser icospheres (1e-3, 2.5e-4) flip 192 centres
#           each: they are the documented flip regime, not part of the leg.
#   loads   (4.3) the wall loads of a closed FOSSIL body in a gas at rest (fossil_loads_oracle.py): the regression cases
#           shock-sphere-stl (icosphere STL) and shock-cylinder-curve (256-gon curve) with every state at rest (rho 1.4,
#           p 1), `loads = .true.`, two steps saved: every sample found, its pressure p_inf to 1e-12, and the total
#           force |F| <= 1e-10 p_inf A (the facet areas times their normals close).
#
# Usage: ./check.sh [--build] [--legs LIST]   LIST: bodies, load, phi, normals, marker, circle, sphere, loads or all
#                                             (default: bodies load phi normals marker; the flow legs take minutes)
# Environment: FLUME_EXE (the executable), FLUME_NP (ranks of the flow and loads legs, default 2), KEEP=1 (keep the
# work directories), REPORT_DIR (the flow legs also write the oracle's report to REPORT_DIR/<leg>.txt: the figure of
# make_doc_figures.py --only fossil-flow reads it).
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
GEOM_DIR="$REPO_ROOT/src/tests/flume/geometry"
BODIES_EXE="$REPO_ROOT/exe/test_ib_fossil_bodies"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
NP="${FLUME_NP:-2}"
BUILD=0
source "$VERIF_DIR/legs.sh"
legs_declare "bodies load phi normals marker circle sphere loads" "bodies load phi normals marker"

while [[ $# -gt 0 ]]; do
   case "$1" in
      --build) BUILD=1 ; shift ;;
      --legs)  legs_select "$2" ; shift 2 ;;
      *)       echo "check.sh: unknown argument '$1' (accepted: --build, --legs LIST)" >&2 ; exit 2 ;;
   esac
done
legs_resolve check.sh

if [[ $BUILD -eq 1 ]]; then
   (cd "$REPO_ROOT" && fobis build --mode test-ib-fossil-bodies-gnu && fobis build --mode test-ib-fossil-load-gnu && \
                     fobis build --mode test-ib-fossil-phi-gnu && fobis build --mode test-ib-fossil-wedge-gnu && \
                     fobis build --mode test-ib-invert-guard-gnu)
fi

if has_leg bodies; then
   if [[ ! -x "$BODIES_EXE" ]]; then
      echo "check.sh: '$BODIES_EXE' not found (build test-ib-fossil-bodies-gnu or use --build)" >&2
      exit 2
   fi
   for s in 2e-3 5e-4 1.25e-4; do
      work="$CASE_DIR/work-bodies-s$s"
      rm -rf "$work"
      echo ">> bodies: make_bodies.py --all --sagitta $s"
      python3 "$GEOM_DIR/make_bodies.py" --all "$work" --sagitta "$s"
      "$BODIES_EXE" "$work/manifest.txt"
      rm -rf "$work"
   done
   echo "fossil-geometry leg bodies PASSED"
fi

if has_leg load; then
   "$CASE_DIR/load.sh" "$REPO_ROOT/exe/test_ib_fossil_load"
   echo "fossil-geometry leg load PASSED"
fi

if has_leg phi; then
   work="$CASE_DIR/work-phi"
   rm -rf "$work" && mkdir -p "$work"
   # 3-D: an icosphere of radius 0.25 at the origin, scaled by 2 and translated onto the analytic sphere
   sp=$(python3 "$GEOM_DIR/make_bodies.py" sphere --radius 0.25 --sagitta 5e-4 --out "$work/sphere.stl" | \
        sed -E 's/.*sagitta ([^,]+),.*/\1/')
   s3=$(python3 -c "print(2.0 * $sp)")
   cat > "$work/sphere.ini" << EOF2
[test]
ngc = 3
cells = 8
blocks0 = 4
sagitta = $s3
[solids]
n_eikonal = 2
[solid_1]
name = fossil-sphere
bc_type = 2
definition = stl
file = $work/sphere.stl
scale = 2.0
translate_x = 0.1
translate_y = -0.2
translate_z = 0.3
[solid_2]
name = analytic-sphere
bc_type = 2
definition = analytical_sphere
sphere_center_x = 0.1
sphere_center_y = -0.2
sphere_center_z = 0.3
sphere_radius = 0.5
EOF2
   # 2-D: a 256-gon of radius 0.5 at the origin, translated onto the analytic circle
   sc=$(python3 "$GEOM_DIR/make_bodies.py" circle --radius 0.5 --segments 256 --out "$work/circle.dat" | \
        sed -E 's/.*sagitta ([^,]+),.*/\1/')
   cat > "$work/circle.ini" << EOF2
[test]
null_z = .true.
ngc = 3
cells = 16
blocks0 = 4
sagitta = $sc
[solids]
n_eikonal = 2
[solid_1]
name = fossil-circle
bc_type = 2
definition = curve
file = $work/circle.dat
translate_x = 0.1
translate_y = -0.2
[solid_2]
name = analytic-circle
bc_type = 2
definition = analytical_circle
circle_center_x = 0.1
circle_center_y = -0.2
circle_center_z = 0.0
circle_radius = 0.5
circle_axis = z
EOF2
   for c in sphere circle; do
      echo ">> phi: $c"
      "$REPO_ROOT/exe/test_ib_fossil_phi" "$work/$c.ini" | grep -E 'compute_phi|blocks:|max |marker|FAILED|test_ib'
   done
   rm -rf "$work"
   echo "fossil-geometry leg phi PASSED"
fi

if has_leg normals; then
   work="$CASE_DIR/work-normals"
   rm -rf "$work" && mkdir -p "$work"
   python3 "$GEOM_DIR/make_bodies.py" wedge --x0 -0.5 --y0 0 --half-angle 27.2 --chord 1.0 --out "$work/wedge.dat" > /dev/null
   for axis in .false. .true.; do
      cat > "$work/wedge.ini" << EOF2
[test]
on_axis = $axis
apex_x = -0.5
half_angle = 27.2
chord = 1.0
[solids]
n_eikonal = 2
[solid_1]
name = wedge
bc_type = 2
definition = curve
file = $work/wedge.dat
EOF2
      "$REPO_ROOT/exe/test_ib_fossil_wedge" "$work/wedge.ini" | grep -E 'on_axis|FAILED|test_ib'
   done
   "$REPO_ROOT/exe/test_ib_invert_guard" | grep -E 'FAILED|test_ib'
   rm -rf "$work"
   echo "fossil-geometry leg normals PASSED"
fi

if has_leg marker; then
   work="$CASE_DIR/work-marker"
   rm -rf "$work" && mkdir -p "$work"
   python3 "$GEOM_DIR/make_bodies.py" cone --semi-angle 12.5 --length 1.0 --x0 -0.5 --out "$work/cone.stl" > /dev/null
   python3 "$GEOM_DIR/make_bodies.py" wedge --x0 -0.5 --y0 0 --half-angle 27.2 --chord 1.0 --out "$work/wedge.dat" > /dev/null
   rr=$(python3 -c "import math; print(math.tan(math.radians(12.5)))")
   cat > "$work/cone.ini" << EOF2
[test]
ngc = 3
cells = 8
blocks0 = 4
sagitta = 2e-3
feature_band = 0.05
feature = ring
ring_x = 0.5
ring_y = 0.0
ring_z = 0.0
ring_radius = $rr
[solids]
n_eikonal = 2
[solid_1]
name = cone
bc_type = 2
definition = stl
file = $work/cone.stl
EOF2
   cat > "$work/wedge.ini" << EOF2
[test]
null_z = .true.
ngc = 3
cells = 16
blocks0 = 4
sagitta = 0.0
feature_band = 0.05
feature = wedge
apex_x = -0.5
apex_y = 0.0
half_angle = 27.2
chord = 1.0
[solids]
n_eikonal = 2
[solid_1]
name = wedge
bc_type = 2
definition = curve
file = $work/wedge.dat
EOF2
   for c in cone wedge; do
      echo ">> marker: $c"
      "$REPO_ROOT/exe/test_ib_fossil_phi" "$work/$c.ini" | grep -E 'compute_phi|marker|FAILED|test_ib'
   done
   rm -rf "$work"
   echo "fossil-geometry leg marker PASSED"
fi

flow_leg() { # flow_leg <circle|sphere> <end time> <levels> <reference> <make_flow_inputs options> <oracle options>
   local kind=$1 tend=$2 levels=$3 ref=$4 inputs=$5 ; shift 5
   local work="$CASE_DIR/work-$kind-$(basename "$EXE")" run r
   [[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
   rm -rf "$work" && mkdir -p "$work"
   python3 "$CASE_DIR/make_flow_inputs.py" $inputs "$kind" "$work" "$tend" $levels $ref
   for run in "$work"/*.ini; do
      r="${run%.ini}" ; mkdir -p "$r" ; mv "$run" "$r/" ; for g in "$r".stl "$r".loop; do [[ -f $g ]] && mv "$g" "$r/" ; done
      echo ">> $kind: $(basename "$r") (mpirun -np $NP $(basename "$EXE"))"
      (cd "$r" && mpirun -np "$NP" "$EXE" "$(basename "$run")" > log.txt 2>&1) || { echo "check.sh: run $r failed" >&2 ; exit 1 ; }
      # the time of the last checkpoint (the residuals' time column is the time at the start of a step)
      echo "   steps $(tail -1 "$r"/*-residuals.dat | awk '{print $1+0}'), time $(ls "$r"/*.xdmf | tail -1 | \
            xargs grep -m1 -o 'Time Value="[^"]*' | cut -d'"' -f2)"
   done
   local runs=() pre=curve
   [[ $kind == sphere ]] && pre=stl
   for r in $levels; do runs+=("$work/$pre-$r"); done
   local report=/dev/null
   [[ -n ${REPORT_DIR:-} ]] && mkdir -p "$REPORT_DIR" && report="$REPORT_DIR/$kind.txt"
   "$VENV_PY" "$CASE_DIR/fossil_flow_oracle.py" --reference "$work/$pre-$ref" --runs "${runs[@]}" \
      --analytic "$work/analytic" "$@" | tee "$report"
   [[ ${KEEP:-0} == 1 ]] || rm -rf "$work"
   echo "fossil-geometry leg $kind PASSED"
}
if has_leg circle || has_leg sphere || has_leg loads; then
   VENV_PY="$REPO_ROOT/exe/.regression-venv/bin/python"
   "$VENV_PY" -c 'import h5py, numpy' 2>/dev/null || { echo "check.sh: the oracle venv $VENV_PY lacks h5py/numpy" >&2 ; exit 2 ; }
fi
if has_leg circle; then
   flow_leg circle 0.1 "64 256 1024" 4096 "" --center 0.5 0.5 --radius 0.13
fi
if has_leg sphere; then
   flow_leg sphere 0.15 "6.25e-5 1.6e-5 4e-6" 1e-6 "--cells 128" --center 0.5 0.5 0.5 --radius 0.13 --mirror-z
fi
if has_leg loads; then
   [[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
   for c in shock-sphere-stl shock-cylinder-curve; do
      work="$CASE_DIR/work-loads-$c-$(basename "$EXE")"
      rm -rf "$work" && mkdir -p "$work"
      cp "$REPO_ROOT/src/tests/flume/regression/$c/input.ini" "$work/"
      for g in "$REPO_ROOT/src/tests/flume/regression/$c"/*.stl "$REPO_ROOT/src/tests/flume/regression/$c"/*.loop; do
         if [[ -f $g ]]; then cp "$g" "$work/"; fi
      done
      # every state at rest (inflow, both regions), two steps, both saved, the loads on
      python3 - "$work/input.ini" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
def sect(name, f):
    global s
    m = re.search(r"(\[" + re.escape(name) + r"\][^\[]*)", s)
    s = s[:m.start()] + f(m.group(1)) + s[m.end():]
rest = lambda t: re.sub(r"(?m)^(r\s*=).*$", r"\1 1.4", re.sub(r"(?m)^(u\s*=).*$", r"\1 0.0", re.sub(r"(?m)^(p\s*=).*$", r"\1 1.0", t)))
for name in ("bc_x_min", "initial_conditions_region_1", "initial_conditions_region_2"):
    sect(name, rest)
s = re.sub(r"(?m)^it_max\s*=.*$", "it_max   = 2", s)
s = re.sub(r"(?m)^time_max\s*=.*$", "time_max = 10.0", s)
s = re.sub(r"(?m)^it_save\s*=.*$", "it_save                = 1", s)
s = re.sub(r"(\[solid_1\]\n)", r"\1loads = .true.\n", s)
open(p, "w").write(s)
PY
      echo ">> loads: $c at rest (mpirun -np $NP $(basename "$EXE"))"
      (cd "$work" && mpirun -np "$NP" "$EXE" input.ini > log.txt 2>&1) || { echo "check.sh: run $work failed" >&2 ; exit 1 ; }
      "$VENV_PY" "$CASE_DIR/fossil_loads_oracle.py" "$work" --p-inf 1.0
      [[ ${KEEP:-0} == 1 ]] || rm -rf "$work"
   done
   echo "fossil-geometry leg loads PASSED"
fi
