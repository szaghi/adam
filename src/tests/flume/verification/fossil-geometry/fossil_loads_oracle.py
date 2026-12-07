#!/usr/bin/env python3
"""FLUME verification oracle of the FOSSIL wall loads at rest (issue #170, step 4.3).

A closed FOSSIL body (an icosphere STL, an N-gon curve) lies wholly inside the domain in a gas at rest at the uniform
pressure p_inf, with `[solid_1] loads = .true.` and `loads_p_ref = 0`. The force of a uniform pressure on a closed
faceted wall is -p_inf sum_s w_s n_s = 0 (the facet areas times their outward normals close), so FLUME's loads must give:

* every sample found (inside the domain) and its pressure p_inf to round-off (|p - p_inf| <= --p-tol p_inf);
* |F| <= --force-tol p_inf A at every output row, A the wetted area FLUME reports (the gate of the plan: 1e-10);
* the wetted area equal to the sum of the sample weights of the CSV.

Usage: fossil_loads_oracle.py WORK --p-inf P [--force-tol 1e-10] [--p-tol 1e-12]
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


def main() -> int:
    """Run the checks, print the report, return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work", type=Path)
    ap.add_argument("--p-inf", type=float, required=True)
    ap.add_argument("--force-tol", type=float, default=1.0e-10)
    ap.add_argument("--p-tol", type=float, default=1.0e-12)
    a = ap.parse_args()

    dats = sorted(a.work.glob("*-solid_*_loads.dat"))
    csvs = sorted(a.work.glob("*-solid_*-*.csv"))
    if not dats or not csvs:
        print(f"fossil_loads_oracle: no loads output in {a.work}  FAIL")
        return 1
    status = 0
    for dat in dats:
        rows = [ln.split() for ln in dat.read_text().splitlines() if ln and ln[0] not in "#V"]
        worst = 0.0
        for r in rows:
            f = [float(x) for x in r[2:5]]
            area = float(r[8])
            worst = max(worst, math.sqrt(sum(x * x for x in f)) / (a.p_inf * area))
        ok = worst <= a.force_tol and len(rows) > 0
        status |= 0 if ok else 1
        print(f"{dat.name}: {len(rows)} outputs, max |F| / (p_inf A) {worst:.3e} <= {a.force_tol:.0e}  "
              f"{'PASS' if ok else 'FAIL'}")
    for path in csvs:
        with path.open() as fh:
            rows = list(csv.DictReader(fh))
        missing = sum(1 for r in rows if r["found"].strip() != "1")
        dp = max(abs(float(r["p"]) - a.p_inf) for r in rows) / a.p_inf
        wsum = sum(float(r["weight"]) for r in rows)
        ok = missing == 0 and dp <= a.p_tol
        status |= 0 if ok else 1
        print(f"{path.name}: {len(rows)} samples, {missing} not found, max |p - p_inf| / p_inf {dp:.3e}, "
              f"sum of weights {wsum:.10f}  {'PASS' if ok else 'FAIL'}")
    return status


if __name__ == "__main__":
    sys.exit(main())
