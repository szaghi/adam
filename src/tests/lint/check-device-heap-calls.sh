#!/usr/bin/env bash
# Device heap-call gate (issue #184): an FNL executable whose device code calls malloc or free fails.
#
# nvfortran 26.9 (CUDA 12.9, cc80, with or without -gpu=lto) gives conforming source a device heap temporary in two
# patterns: (A) a whole array assigned from one of its own elements, `alpha = alpha(1)` (write the element into a
# scalar first: `a1 = alpha(1) ; alpha = a1`, or keep the value in a scalar from the start); (B) an array expression
# as the actual argument of an array dummy, `f(q + d)`, `sq(a(:,0) - a(:,l))` (compute it into a fixed-size local
# array and pass that; an automatic local `qt(n)` is a heap array too, so for a dummy of run-time extent read the
# expression component by component in the callee). Each temporary is a malloc/free pair per thread on the device
# heap, which is serialised: in the sharp closure's MR-WENO extrapolation it made the finish 84x slower (#178, fixed in
# 4a84d4b8). A non-contiguous section passed to an explicit-shape dummy is copied in and out, through the heap when its
# shape is not fixed at compile time (RUTH's `el(1:nv,1:nv)` of a larger array, a strided `dev(:,i,:)`: RUTH's
# verification, device.md). Contiguous sections, array-valued function results, `max(array, scalar)` and array
# constructors allocate nothing with nvfortran (flang does allocate for variable constructors:
# check-device-array-constructors.sh).
#
# The source cannot tell which statements the compiler lowers through the heap; the device code can. The gate
# extracts every device ELF of the executable (`cuobjdump -xelf all`), disassembles it (`nvdisasm`) and lists each call
# to malloc or free with the device function that makes it. A call through a register (no callee name, as a small
# -gpu=lto program can show) is listed too and fails: its callee cannot be checked. vprintf (the device runtime's
# error messages) passes. The list gives the source line of every call when the device code carries a line table, as
# the -gpu=lto builds do without `-gpu=lineinfo` (the line of an included `.INC` is reported with the parent `.F90` file
# name and the `.INC`'s own line number).
#
# Invoked by the FNL regression sweeps (FLUME and PRISM run.sh fnl) on the executables they run; standalone:
#   ./src/tests/lint/check-device-heap-calls.sh exe/adam_flume_fnl [more executables]
# Exit 0 none, 1 heap calls found, 2 usage or tool error. cuobjdump and nvdisasm are taken from PATH, else from the
# NVIDIA HPC SDK of the nvfortran on PATH.
set -euo pipefail

if [[ $# -lt 1 ]]; then
   echo "Usage: $0 <executable> [<executable> ...]" >&2
   exit 2
fi

tool() {                                     # path of a CUDA tool: PATH, else the SDK of the nvfortran on PATH
   local t="$1" nvf sdk
   if command -v "$t" > /dev/null 2>&1; then command -v "$t"; return 0; fi
   nvf="$(command -v nvfortran 2> /dev/null || true)"
   if [[ -n "$nvf" ]]; then
      sdk="$(cd "$(dirname "$(readlink -f "$nvf")")/../.." && pwd)"
      if [[ -x "$sdk/cuda/bin/$t" ]]; then echo "$sdk/cuda/bin/$t"; return 0; fi
   fi
   return 1
}
CUOBJDUMP="$(tool cuobjdump)" || { echo "ERROR: cuobjdump not found (PATH, or the SDK of nvfortran)" >&2; exit 2; }
NVDISASM="$(tool nvdisasm)" || { echo "ERROR: nvdisasm not found (PATH, or the SDK of nvfortran)" >&2; exit 2; }

status=0
for exe in "$@"; do
   if [[ ! -f "$exe" ]]; then
      echo "ERROR: executable $exe not found" >&2
      exit 2
   fi
   exe_abs="$(readlink -f "$exe")"
   work="$(mktemp -d)"
   (cd "$work" && "$CUOBJDUMP" -xelf all "$exe_abs" > /dev/null 2>&1) || true
   shopt -s nullglob
   cubins=("$work"/*.cubin)
   shopt -u nullglob
   if [[ ${#cubins[@]} -eq 0 ]]; then
      rm -rf "$work"
      echo "ERROR: no device code in $exe (cuobjdump -xelf all extracted no cubin)" >&2
      exit 2
   fi
   # one line per call: device function, callee (malloc, free, vprintf, ... or "register"), source line if any
   for c in "${cubins[@]}"; do "$NVDISASM" --print-line-info "$c" 2> /dev/null || true; done | awk '
      /\.text\./ { if (match($0, /\.text\.[A-Za-z0-9_$.]+/)) { f = substr($0, RSTART + 6, RLENGTH - 6) ; loc = "" } }
      /\/\/## File/ { loc = $0 ; sub(/.*\/src\//, "src/", loc) ; gsub(/"/, "", loc) ; sub(/, line /, ":", loc)
                      sub(/[[:space:]].*$/, "", loc) }
      /CALL\.ABS/ { m = $0
                    if (m ~ /`\(/) { sub(/.*`\(/, "", m) ; sub(/\).*/, "", m) } else m = "register"
                    print f "\t" m "\t" (loc == "" ? "-" : loc) }' > "$work/calls.tsv"
   rm -f "$work"/*.cubin
   nbad="$(awk -F'\t' '$2 == "malloc" || $2 == "free" || $2 == "register"' "$work/calls.tsv" | wc -l)"
   if [[ $nbad -eq 0 ]]; then
      echo "check-device-heap-calls: $exe: no device heap calls ($(wc -l < "$work/calls.tsv") device calls, none to malloc/free)"
   else
      status=1
      echo "check-device-heap-calls: $exe: FAIL, device calls to malloc $(awk -F'\t' '$2 == "malloc"' "$work/calls.tsv" | wc -l), free $(awk -F'\t' '$2 == "free"' "$work/calls.tsv" | wc -l), through a register $(awk -F'\t' '$2 == "register"' "$work/calls.tsv" | wc -l), in $(awk -F'\t' '$2 == "malloc" || $2 == "free" || $2 == "register" {print $1}' "$work/calls.tsv" | sort -u | wc -l) device functions"
      echo "  calls by source line (count, callee, line; '-' where the device code has no line table):"
      awk -F'\t' '$2 == "malloc" || $2 == "register" {print $2 "\t" $3}' "$work/calls.tsv" | sort | uniq -c | sort -k1,1rn -k2 \
         | awk '{printf "    %5d  %-8s %s\n", $1, $2, $3}'
      echo "  device functions (count of malloc and register calls):"
      awk -F'\t' '$2 == "malloc" || $2 == "register" {print $1}' "$work/calls.tsv" | sort | uniq -c | sort -k1,1rn -k2 \
         | awk '{printf "    %5d  %s\n", $1, $2}'
   fi
   rm -rf "$work"
done
exit $status
