"""Render a completed benchmark without re-running the simulations."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABELS = {"linear_vdw": "Linear + vdW", "welded_vdw": "Welded + vdW",
          "quartz": "Wada · quartz", "carbon": "Wada · carbon",
          "linear_none": "Linear only", "welded_none": "Welded only"}
COLORS = ["#006da8", "#c55500", "#148375", "#754899"]
MARKERS = ["o", "s", "^", "D"]


def plot(folder):
    meta = json.loads((folder / "run.json").read_text())
    if not meta["complete"]:
        raise ValueError("Incomplete benchmark")
    with (folder / "summary.csv").open() as stream:
        rows = {(r["model"], int(r["particles"]), int(r["threads"])): r
                for r in csv.DictReader(stream) if r["revision"] == "candidate"}
    sizes, threads = meta["sizes"], meta["threads"]
    fig = plt.figure(figsize=(max(11, len(sizes)*3.8), 8.2), facecolor="white")
    grid = fig.add_gridspec(2, len(sizes), left=.085, right=.965, bottom=.15,
                            top=.815, hspace=.86, wspace=.3)
    fig.text(.055, .935, "DECCO   /   Interaction benchmarks", size=21, weight="bold", color="#153450")
    fig.text(.055, .895, f"{meta['cpu']}    ·    {meta['repeats']} samples per configuration    ·    "
             f"{meta['reference'][:7]} → {meta['candidate'][:7]}", size=11, color="#47596b")
    fig.text(.055, .843, "Single-thread speedup over the reference", weight="bold", size=13)
    top = fig.add_subplot(grid[0, :])
    for j, model in enumerate(list(LABELS)[:4]):
        x = [i + (j-1.5)*.2 for i in range(len(sizes))]
        heights = [float(rows[model, n, 1]["refactor_speedup"]) for n in sizes]
        bars = top.bar(x, heights, width=.176, color=COLORS[j], label=LABELS[model])
        top.bar_label(bars, fmt="%.2f×", padding=3, fontsize=9)
    top.set_xticks(range(len(sizes)), [f"N = {n:,}" for n in sizes])
    top.set_ylim(0, max(1, top.get_ylim()[1])*1.17)
    top.axhline(1, color="#33475b", lw=.9, ls="--")
    top.legend(loc="upper center", bbox_to_anchor=(.5, -.14), ncol=4, frameon=False)
    top.set_ylabel("Reference time / current time")
    fig.text(.055, .455, "OpenMP speedup over one thread in the current build", size=13, weight="bold")
    for i, n in enumerate(sizes):
        ax = fig.add_subplot(grid[1, i])
        ax.set_title(f"N = {n:,}", size=11)
        ax.axhline(1, color="#33475b", lw=.9, ls="--")
        for j, model in enumerate(("linear_vdw", "welded_vdw", "linear_none", "welded_none")):
            values = [float(rows[model, n, t]["thread_speedup"]) for t in threads]
            ax.plot(threads, values, marker=MARKERS[j], markersize=5, color=COLORS[j],
                    label=LABELS[model], lw=1.6, ls="-" if j < 2 else "--")
        ax.set_xticks(threads)
        ax.set_ylim(bottom=0)
        if not i:
            ax.set_ylabel("Speedup (×)")
        ax.set_xlabel("Threads")
    fig.legend(*ax.get_legend_handles_labels(), ncol=4, loc="lower center",
               bbox_to_anchor=(.5,.035), frameon=False)
    for ax in fig.axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", color="#dde5eb")
        ax.set_axisbelow(True)
    fig.text(.055, .015, "Median integration times. Dashed horizontal lines mark 1×. "
             "Wada runs on one thread. Setup and file output are excluded.", size=9, color="#47596b")
    fig.savefig(folder / "benchmark.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
