#!/usr/bin/env bash
# The [solid_N] input of FOSSIL solids (issue #170, step 2.1): two valid inputs load, eight refused inputs stop with
# their message. Usage: load.sh [exe]   (default exe/test_ib_fossil_load). Exit 0 when every case behaves.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../../../../.." && pwd)"
EXE="${1:-$REPO/exe/test_ib_fossil_load}"
W="$(mktemp -d)"
trap 'rm -rf "$W"' EXIT
python3 "$REPO/src/tests/flume/geometry/make_bodies.py" cone --out "$W/cone.stl" > /dev/null
python3 "$REPO/src/tests/flume/geometry/make_bodies.py" wedge --out "$W/wedge.dat" > /dev/null
# an open STL: the cone without its last facet
awk -v n="$(grep -c 'facet normal' "$W/cone.stl")" '/facet normal/ {f++} f<n || /endsolid/ {print}' "$W/cone.stl" > "$W/open.stl"
# a clockwise wedge: the solid on the right of its segments
{ head -1 "$W/wedge.dat"; tail -n +2 "$W/wedge.dat" | tac; } > "$W/cw.dat"

solid() { # solid <definition> <file> [extra lines]: one [solid_1] section
   printf '[solids]\nnumber = 1\n[solid_1]\nname = body\nbc_type = 2\ndefinition = %s\nfile = %s\n' "$1" "$2"
   shift 2
   for l in "$@"; do printf '%s\n' "$l"; done
}
TWO_D=$'[test]\nnull_z = .true.'
pass=0 ; fail=0
run() { # run <name> <expect: ok | message> <ini text>
   printf '%s\n' "$3" > "$W/$1.ini"
   out="$("$EXE" "$W/$1.ini" 2>&1)" ; rc=$?
   if [[ $2 == ok ]]; then
      if [[ $rc -eq 0 && $out == *"LOADED 1 solids"* ]]; then pass=$((pass+1)); echo "ok    $1"
      else fail=$((fail+1)); echo "FAIL  $1 (exit $rc)"; echo "$out" | tail -3; fi
   else
      if [[ $rc -ne 0 && $out == *"$2"* ]]; then pass=$((pass+1)); echo "ok    $1 (refused: $2)"
      else fail=$((fail+1)); echo "FAIL  $1 (exit $rc, expected a refusal with '$2')"; echo "$out" | tail -3; fi
   fi
}
run stl-3d         ok                               "$(solid stl "$W/cone.stl" 'scale = 2.0' 'translate_x = 0.5')"
run curve-2d       ok                               "$(solid curve "$W/wedge.dat")"$'\n'"$TWO_D"
run missing-file   'not found'                      "$(solid stl "$W/none.stl")"
run open-stl       'is not a closed volume'         "$(solid stl "$W/open.stl")"
run clockwise      'is not a valid solid'           "$(solid curve "$W/cw.dat")"$'\n'"$TWO_D"
run curve-axis     "is not the grid's null axis"    "$(solid curve "$W/wedge.dat" 'normal_axis = x')"$'\n'"$TWO_D"
run stl-on-2d      'needs a 3-D grid'               "$(solid stl "$W/cone.stl")"$'\n'"$TWO_D"
run curve-on-3d    'needs a 2-D grid'               "$(solid curve "$W/wedge.dat")"
run zero-scale     'must be positive'               "$(solid stl "$W/cone.stl" 'scale = 0.0')"
run off-file       'an OFF surface'                 "$(solid file.off "$W/cone.stl")"
echo "test_ib_fossil_load: $pass passed, $fail failed"
[[ $fail -eq 0 ]]
