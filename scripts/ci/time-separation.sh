#!/usr/bin/env bash
# No Runge-Kutta combination written in src/app or src/lib: the time integrators are SELAH's (#132, 6.2, #134). The
# check's self-test first (each planted kind caught, a plain dt product not, exemptions and waivers), then the sources,
# then the same for the docs (--docs).
cd "$(dirname "$0")/../.." || exit 2
python3 scripts/check_time_separation.py --self-test && python3 scripts/check_time_separation.py || exit 1
# the docs (#134 2.3): no page describes one of the deleted integrators as present
python3 scripts/check_time_separation.py --docs --self-test && exec python3 scripts/check_time_separation.py --docs
