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
#
# Usage: ./check.sh [--build] [--legs LIST]   LIST: bodies or all (default bodies)
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
GEOM_DIR="$REPO_ROOT/src/tests/flume/geometry"
BODIES_EXE="$REPO_ROOT/exe/test_ib_fossil_bodies"
BUILD=0
source "$VERIF_DIR/legs.sh"
legs_declare "bodies"

while [[ $# -gt 0 ]]; do
   case "$1" in
      --build) BUILD=1 ; shift ;;
      --legs)  legs_select "$2" ; shift 2 ;;
      *)       echo "check.sh: unknown argument '$1' (accepted: --build, --legs LIST)" >&2 ; exit 2 ;;
   esac
done
legs_resolve check.sh

if [[ $BUILD -eq 1 ]]; then
   (cd "$REPO_ROOT" && fobis build --mode test-ib-fossil-bodies-gnu)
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
