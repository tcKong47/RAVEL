#!/usr/bin/env python3
"""Plot overall Precision/Recall/F1 above Recall by original injected truth type.

Run from run_demo: python3 02_evaluation/eval_fig.py
Requires matplotlib; the numerical evaluation itself uses the standard library.
"""
import argparse
import csv
from pathlib import Path


TYPES = ("FRAGMENT_INDEL", "MISJOIN", "INVERSION", "COLLAPSE", "DUPLICATION", "CENSAT")
LABELS = ("Indel", "Misjoin", "Inversion", "Collapse", "Duplication", "CenSat")


def plot_recall(metrics, output, summary=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.ticker import PercentFormatter

    summary = Path(summary) if summary else Path(metrics).with_name("summary.tsv")
    with summary.open(newline="", encoding="utf-8") as handle:
        overall = {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}
    scores = [float(overall[name]) for name in ("precision", "recall", "f1")]
    if any(not 0 <= score <= 1 for score in scores):
        raise ValueError("Precision, Recall and F1 must be between 0 and 1")

    rows = {}
    with open(metrics, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            category = row["truth_type"]
            if category not in TYPES or category in rows:
                raise ValueError(f"Unexpected or duplicate truth type: {category}")
            total, detected = int(row["truth_events"]), int(row["detected_truth_events"])
            if not 0 <= detected <= total:
                raise ValueError(f"Invalid event counts for {category}")
            rows[category] = (total, detected)
    if set(rows) != set(TYPES):
        raise ValueError("Recall table must contain all six original truth types")

    # Same truncated Blues palette and type order as the simulation heatmaps.
    colors = plt.get_cmap("Blues")([.18 + .57*i/255 for i in range(256)])
    cmap = LinearSegmentedColormap.from_list("recall_blue", colors)
    cmap.set_bad("#eeeeee")
    values = [rows[t][1]/rows[t][0] if rows[t][0] else float("nan") for t in TYPES]
    fig = plt.figure(figsize=(9.5, 6.4))
    bars_ax = fig.add_axes([.12, .52, .76, .32])
    bars_ax.bar(range(3), scores, width=.48, color="#3B6491", zorder=3)
    for i, score in enumerate(scores):
        bars_ax.text(i, score + .025, f"{score:.2%}", ha="center", va="bottom", fontsize=11)
    bars_ax.set_xticks(range(3))
    bars_ax.set_xticklabels(["Precision", "Recall", "F1"], fontsize=11)
    bars_ax.set_ylim(0, 1.13)
    bars_ax.set_xlim(-.65, 2.65)
    bars_ax.set_yticks([0, .25, .5, .75, 1])
    bars_ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    bars_ax.set_ylabel("Score", fontsize=10)
    bars_ax.set_title("A  Overall detection", loc="left", fontsize=12, pad=12)
    bars_ax.spines["top"].set_visible(False)
    bars_ax.spines["right"].set_visible(False)
    bars_ax.grid(axis="y", color="#e6e6e6", linewidth=.6, zorder=0)

    ax = fig.add_axes([.12, .16, .76, .18])
    ax.set_title("B  Recall by original truth type", loc="left", fontsize=12, pad=12)
    im = ax.imshow([values], cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i, category in enumerate(TYPES):
        total, detected = rows[category]
        text = f"{values[i]:.1%}\n({detected}/{total})" if total else "NA\n(0/0)"
        ax.text(i, 0, text, ha="center", va="center", fontsize=11,
                color="white" if total and values[i] >= .72 else "#252525")
    ax.set_xticks(range(len(TYPES)))
    ax.set_xticklabels(LABELS, fontsize=10)
    ax.set_yticks([0])
    ax.set_yticklabels(["RAVEL"], fontsize=11)
    ax.tick_params(length=0, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cax = fig.add_axes([.91, .16, .016, .18])
    colorbar = fig.colorbar(im, cax=cax, ticks=[0, .5, 1])
    colorbar.ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    colorbar.ax.tick_params(labelsize=9)
    colorbar.set_label("Recall", fontsize=10)
    colorbar.outline.set_visible(False)
    fig.suptitle("RAVEL demo evaluation", fontsize=14, y=.97)
    fig.text(.5, .04, "Each heatmap cell: Recall (detected truth events / total truth events)",
             ha="center", fontsize=10, color="#555555")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=200, facecolor="white")
    plt.close(fig)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics", default="02_evaluation/results/recall_by_type.tsv")
    parser.add_argument("--summary", help="Overall summary TSV; defaults to summary.tsv next to --metrics")
    parser.add_argument("--output", default="02_evaluation/results/evaluation_metrics.png")
    args = parser.parse_args()
    try:
        print(f"Evaluation figure: {plot_recall(args.metrics, args.output, args.summary)}")
    except (OSError, ValueError, KeyError, ImportError) as error:
        parser.exit(1, f"ERROR: {error}\n")
