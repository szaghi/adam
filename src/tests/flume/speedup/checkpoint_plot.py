#!/usr/bin/env python3
"""Plot and tabulate the cost of a FLUME checkpoint in the two layouts of issue #185 (3.2).

The timing jobs (`jobs/medooza-checkpoint.sh`, `jobs/spacehpc-checkpoint.pbs`) run each case for 3 steps with a field save
at every step (4 saves) and write one line per run:

    <case> <layout> <nodes> <rep> <rc> <save seconds, comma-separated | none> <bytes of the .h5 files> <.h5 files>

where the seconds are those FLUME prints after each save ("saved HDF5 files in N s": from the barrier before the first
file is opened to the barrier after the last is closed). Layouts: `pr` one file per rank; `lock`/`shared` one file for
all the ranks with the default MPI-IO settings (Open MPI's file lock on NFS); `aligned` one file, the lock off on NFS
and the datasets aligned (`shared_file_align`). A run stopped by the time cap of the job script (rc 124) is reported as
not finished, its saves before the cap counted; a run that failed before any save with another code (a launch that
failed) is left out, with a line on stderr.

The statistic of a (site, case, layout, nodes) cell is the median over every save of every repetition, with the range.
The figure has one panel per case, the sites and node counts along x, a bar per layout, seconds on a log axis.

Needs matplotlib (WSL: the regression venv, or `python3 -I`).

Usage:
    checkpoint_plot.py SITE=RESULTS.txt [SITE=RESULTS.txt ...] [--out checkpoint-layouts.png]
"""

from __future__ import annotations

import argparse
import statistics
import sys
from pathlib import Path

# `lock` (medooza's runs) and `shared` (SpaceHPC's) are one layout: a shared file with the default MPI-IO settings, which on
# NFS means Open MPI's file lock
LAYOUT_OF = {"pr": "pr", "lock": "shared", "shared": "shared", "aligned": "aligned"}
LAYOUT_NAME = {"pr": "a file per rank", "shared": "one file, default MPI-IO (NFS: file lock)",
               "aligned": "one file, aligned (NFS: lock off)"}
LAYOUT_COLOUR = {"pr": "#4C72B0", "shared": "#C44E52", "aligned": "#DD8452"}


def load(site: str, path: Path) -> list[dict]:
    """Return the runs of one results file."""
    runs = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("A/B"):
            continue
        case, layout, nodes, rep, rc, times, nbytes, files = line.split()[:8]
        seconds = [] if times == "none" else [float(x) for x in times.split(",") if x]
        if int(rc) not in (0, 124) and not seconds:  # it never ran (a launch that failed), not a save that did not end
            print(f"{site}: excluded, rc {rc} before any save: {line.strip()}", file=sys.stderr)
            continue
        runs.append({"site": site, "case": case, "layout": LAYOUT_OF[layout], "nodes": int(nodes), "rep": int(rep), "rc": int(rc),
                     "seconds": seconds, "bytes": int(nbytes), "files": int(files)})
    return runs


def cells(runs: list[dict]) -> dict[tuple, dict]:
    """Return the statistic of every (site, case, layout, nodes) cell."""
    out: dict[tuple, dict] = {}
    for r in runs:
        key = (r["site"], r["case"], r["layout"], r["nodes"])
        c = out.setdefault(key, {"seconds": [], "runs": 0, "unfinished": 0, "bytes": 0, "files": 0})
        c["runs"] += 1
        if r["rc"] != 0 or len(r["seconds"]) == 0:
            c["unfinished"] += 1
        c["seconds"] += r["seconds"]
        if r["rc"] == 0:  # the files of a finished run: a capped one leaves a part of them
            c["bytes"] = max(c["bytes"], r["bytes"])
            c["files"] = max(c["files"], r["files"])
    for c in out.values():
        s = c["seconds"]
        c["median"] = statistics.median(s) if s else None
        c["lo"], c["hi"] = (min(s), max(s)) if s else (None, None)
    return out


def table(stats: dict[tuple, dict]) -> str:
    """Return the Markdown table of the cells."""
    rows = ["| Site | Case | Nodes x ranks | Layout | Save, median (range) | Saves | Files per save | Bytes per save |",
            "|---|---|---|---|---|---|---|---|"]
    for (site, case, layout, nodes), c in sorted(stats.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][3], kv[0][2])):
        if c["median"] is None:
            t = f"not finished ({c['unfinished']} of {c['runs']} runs)"
        else:
            t = f"{c['median']:.3g} s ({c['lo']:.3g} to {c['hi']:.3g})"
            if c["unfinished"]:
                t += f"; {c['unfinished']} of {c['runs']} runs not finished"
        per_save = c["bytes"] / 4 if c["bytes"] else 0
        files = f"{c['files'] // 4}" if c["files"] else "-"
        size = f"{per_save / 1e6:.0f} MB" if per_save else "-"
        rows.append(f"| {site} | {case} | {nodes} x 64 | {LAYOUT_NAME.get(layout, layout)} | {t} | {len(c['seconds'])} "
                    f"| {files} | {size} |")
    return "\n".join(rows)


def plot(stats: dict[tuple, dict], out: Path) -> None:
    """Draw one panel per case: the sites and node counts along x, a bar per layout, seconds on a log axis."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = sorted({k[1] for k in stats})
    groups = sorted({(k[0], k[3]) for k in stats})
    layouts = [lay for lay in ("pr", "shared", "aligned") if any(k[2] == lay for k in stats)]
    fig, axes = plt.subplots(1, len(cases), figsize=(6.0 * len(cases), 4.2), squeeze=False)
    width = 0.8 / len(layouts)
    for ax, case in zip(axes[0], cases):
        for j, lay in enumerate(layouts):
            for i, (site, nodes) in enumerate(groups):
                c = stats.get((site, case, lay, nodes))
                if c is None:
                    continue
                x = i - 0.4 + (j + 0.5) * width
                if c["median"] is None:
                    ax.text(x, 0.03, "not finished", ha="center", va="bottom", fontsize=7, rotation=90,
                            color=LAYOUT_COLOUR[lay], transform=ax.get_xaxis_transform())
                    continue
                ax.bar(x, c["median"], width, color=LAYOUT_COLOUR[lay], label=LAYOUT_NAME[lay])
                ax.errorbar(x, c["median"], yerr=[[c["median"] - c["lo"]], [c["hi"] - c["median"]]], color="black",
                            capsize=2, linewidth=0.8)
                if c["unfinished"]:  # runs stopped by the cap: their saves before it are in the bar
                    ax.annotate(f"{c['unfinished']}/{c['runs']}\ncapped", (x, c["hi"]), textcoords="offset points",
                                xytext=(0, 3), ha="center", fontsize=6, color=LAYOUT_COLOUR[lay])
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels([f"{site}\n{nodes} node{'s' if nodes > 1 else ''}, {64 * nodes} ranks" for site, nodes in groups],
                           fontsize=8)
        ax.set_yscale("log")
        ax.set_ylabel("seconds per checkpoint (median, range)")
        ax.set_title(case)
        handles, labels = ax.get_legend_handles_labels()
        uniq = dict(zip(labels, handles))
        ax.legend(uniq.values(), uniq.keys(), fontsize=8)
        ax.grid(axis="y", which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out, dpi=150)


def main(argv: list[str]) -> int:
    """Read the results files, print the table, draw the figure."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", nargs="+", help="SITE=RESULTS.txt")
    parser.add_argument("--out", type=Path, default=Path("checkpoint-layouts.png"))
    args = parser.parse_args(argv[1:])
    runs = []
    for item in args.results:
        site, _, path = item.partition("=")
        runs += load(site, Path(path))
    stats = cells(runs)
    print(table(stats))
    plot(stats, args.out)
    print(f"figure: {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
