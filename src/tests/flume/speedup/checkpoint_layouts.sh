#!/usr/bin/env bash
# The cost of a FLUME checkpoint, a file per rank against one file for all the ranks (issue #185, 3.2).
#
# Runs two cases for 3 steps with a field save at every step (4 saves) and appends one line per run to RESULTS:
#   <case> <layout> <nodes> <rep> <rc> <save seconds, comma-separated | none> <bytes of the .h5 files> <.h5 files>
# the seconds being those FLUME prints after each save ("saved HDF5 files in N s"). checkpoint_plot.py reads the file.
#   sphere   make_sphere.py --base-level 3 --it-save 1, it_max 3: 512 blocks of 24^3, 7.1 M cells, about 0.55 GB a save
#   couette  profile-couette3d/input-medium.ini, it_save 1, it_max 3: 512 blocks of 32^3, 16.8 M cells, about 0.6 GB
# Layouts: pr (a file per rank), shared (one file, the default MPI-IO settings: on NFS, Open MPI's file lock), aligned
# (one file, [IO] shared_file_align = ALIGN and shared_file_threshold 1; with LOCK_OFF=1 also OMPI_MCA_fs_ufs_lock_algorithm=1).
# Each run is capped at CAP seconds (a run that hits it: rc 124, its saves before the cap recorded); the .h5 files are
# deleted after each run.
#
# Usage (inside a job that holds NODES nodes):
#   EXE=exe/adam_flume_cpu RESULTS=times.txt [NODES="1 4"] [PPN=64] [REPS=3] [CAP=1800] [ALIGN=4096] [LOCK_OFF=1] \
#   [MPIRUN_ARGS="..."] [WORK=checkpoint-work] src/tests/flume/speedup/checkpoint_layouts.sh
# The measures of 2026-12-22 (results/2026-12-22-i185-checkpoint/):
#   medooza, NFSv4 /ifs, gfortran 16.2 + Open MPI 5.0.11 (iac_gnu), 4 prod-gn nodes: ALIGN=4096 LOCK_OFF=1 (jobs
#     1377352, 1377390; the default lock capped at 900 s on 4 nodes, once);
#   ESA SpaceHPC, Lustre, the same toolchain (spacehpc_gnu), 4 cpu_std nodes: ALIGN=1048576, MPIRUN_ARGS="-machinefile
#     $PBS_NODEFILE --mca btl_tcp_if_include 172.23.0.0/16" (TCP over bond0: the toolchain has no UCX, and over ib0 a rank
#     had no route to another; PBS jobs 201243, 201275).
set -uo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
EXE=${EXE:?EXE, the FLUME executable}; RESULTS=${RESULTS:?RESULTS, the results file}
NODES=${NODES:-1 4}; PPN=${PPN:-64}; REPS=${REPS:-3}; CAP=${CAP:-1800}; ALIGN=${ALIGN:-4096}; LOCK_OFF=${LOCK_OFF:-0}
MPIRUN_ARGS=${MPIRUN_ARGS:-}; WORK=${WORK:-$PWD/checkpoint-work}
mkdir -p "$WORK/inputs"
python3 "$HERE/make_sphere.py" "$WORK/inputs/sphere.ini" --base-level 3 --it-save 1 > /dev/null
sed -i 's/^it_max   = -1/it_max   = 3/' "$WORK/inputs/sphere.ini"
sed -e 's/^it_save                = 0/it_save                = 1/' -e 's/^it_max   = 20/it_max   = 3/' \
    "$HERE/profile-couette3d/input-medium.ini" > "$WORK/inputs/couette.ini"
echo "# case layout nodes rep rc save_seconds bytes files ($(hostname), $(date -Is), ALIGN $ALIGN, LOCK_OFF $LOCK_OFF)" >> "$RESULTS"

run1() { # case layout nodes rep
   local c=$1 L=$2 n=$3 r=$4 d="$WORK/$1-$2-n$3-r$4" k='' env='' rc times
   rm -rf "$d"; mkdir -p "$d"; cp "$WORK/inputs/$c.ini" "$d/input.ini"
   case $L in
      shared)  k='shared_file = .true.' ;;
      aligned) k="shared_file = .true.\nshared_file_align = $ALIGN\nshared_file_threshold = 1"
               [[ $LOCK_OFF == 1 ]] && env='-x OMPI_MCA_fs_ufs_lock_algorithm=1' ;;
   esac
   [[ -n $k ]] && sed -i "s/^\[IO\]\s*$/[IO]\n$k/" "$d/input.ini"
   # shellcheck disable=SC2086
   (cd "$d" && timeout "$CAP" mpirun -np $((PPN * n)) --map-by ppr:"$PPN":node $MPIRUN_ARGS $env "$EXE" input.ini \
       > run.log 2>&1 < /dev/null); rc=$?
   times=$(grep -a "saved HDF5 files in" "$d/run.log" | sed 's/.* in \([0-9.]*\) s/\1/' | tr '\n' ',' | sed 's/,$//')
   echo "$c $L $n $r $rc ${times:-none} $(du -cb "$d"/*.h5 2>/dev/null | tail -1 | cut -f1) $(ls "$d"/*.h5 2>/dev/null | wc -l)" \
      | tee -a "$RESULTS"
   rm -f "$d"/*.h5
}

for c in sphere couette; do
   for n in $NODES; do
      for r in $(seq 1 "$REPS"); do
         for L in pr shared aligned; do run1 "$c" "$L" "$n" "$r"; done
      done
   done
done
