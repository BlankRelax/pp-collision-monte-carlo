#!/usr/bin/env python3
"""Turn the CSV histograms written by ppmc into PNG plots.

Usage:
    python scripts/plot.py [CSV_DIR] [PNG_DIR]

Defaults: CSV_DIR = output, PNG_DIR = same as CSV_DIR. Requires matplotlib
(pip install matplotlib). A CSV in the directory that is not a ppmc histogram is skipped.
"""
import argparse
import csv
import sys
from pathlib import Path

# Histograms that span orders of magnitude read better on a log axis.
LOG_Y = {"dy_mass", "dy_muon_pt", "dijet_pt", "dijet_mass", "dijet_chi"}

# Histograms of a ratio rather than a cross section. Zero is a value like any other for
# them, so their outline must not drop to it at the two ends of the range as a cross
# section's does: for A_FB(M) that draws the asymmetry falling to 0 at both edges of the
# mass window. A bin of theirs with an error of 0 held no events (a bin with events has an
# error above 0, 2/n where they all fell on one side: Histogram::asymmetry), so it is
# left out rather than drawn as a measured 0; and an asymmetry lies within +-1, so the axis
# stops at +-1.1 however far the error bars of thinly populated bins reach (2 for one event).
RATIO = {"dy_afb_mass"}

# The column header Histogram::writeCSV puts after its three '#' lines.
COLUMNS = ["x_low", "x_high", "value", "error"]


def import_matplotlib():
    """matplotlib is the script's only dependency; say so plainly if it is missing."""
    try:
        import matplotlib
    except ImportError:
        sys.exit("scripts/plot.py needs matplotlib: pip install matplotlib")
    matplotlib.use("Agg")  # draw to files, no window needed
    import matplotlib.pyplot as plt
    return plt


def read_histogram(path):
    """Returns (meta, lo, hi, val, err), or None if the file is not a ppmc histogram."""
    meta, lo, hi, val, err = {}, [], [], [], []
    with open(path, newline="") as f:
        rows = [line for line in f]
    for line in rows:
        if line.startswith("#"):
            text = line[1:].strip()
            if text.startswith("x:"):
                meta["x"] = text[2:].strip()
            elif text.startswith("y:"):
                meta["y"] = text[2:].strip()
            else:
                meta["title"] = text
    body = [line for line in rows if not line.startswith("#")]
    reader = csv.DictReader(body)
    if reader.fieldnames != COLUMNS:
        return None
    for r in reader:
        lo.append(float(r["x_low"]))
        hi.append(float(r["x_high"]))
        val.append(float(r["value"]))
        err.append(float(r["error"]))
    if not lo:
        return None
    return meta, lo, hi, val, err


def plot(plt, path, histogram, out_dir):
    meta, lo, hi, val, err = histogram
    ratio = path.stem in RATIO
    if ratio:  # a bin without events, 0 +- 0, is left out (see RATIO)
        val = [v if e > 0 else float("nan") for v, e in zip(val, err)]
    centers = [(a + b) / 2 for a, b in zip(lo, hi)]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    baseline = None if ratio else 0  # None: no closing lines at the ends
    ax.stairs(val, lo + [hi[-1]], baseline=baseline, color="#1f5fa8", linewidth=1.6)
    ax.errorbar(centers, val, yerr=err, fmt="none", ecolor="#1f5fa8", alpha=0.6, linewidth=1)
    ax.set_title(meta.get("title", path.stem))
    ax.set_xlabel(meta.get("x", "x"))
    ax.set_ylabel(meta.get("y", "value"))
    if path.stem in LOG_Y and any(v > 0 for v in val):
        ax.set_yscale("log")
    if ratio or any(v < 0 for v in val):  # a signed quantity: mark zero, keep it in view
        ax.axhline(0, color="black", linewidth=0.8)
    if ratio:  # within the range an asymmetry can take, whatever the error bars reach
        low, high = ax.get_ylim()
        ax.set_ylim(max(low, -1.1), min(high, 1.1))
    ax.grid(alpha=0.25)
    fig.tight_layout()
    out = out_dir / f"{path.stem}.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("csv_dir", nargs="?", default="output", type=Path,
                        help="directory with the CSV histograms written by ppmc (default: output)")
    parser.add_argument("png_dir", nargs="?", type=Path,
                        help="where to write the PNG files (default: the CSV directory)")
    args = parser.parse_args()
    out_dir = args.png_dir if args.png_dir is not None else args.csv_dir
    files = sorted(args.csv_dir.glob("*.csv"))
    if not files:
        sys.exit(f"no CSV files in {args.csv_dir}/ - run ppmc first")
    plt = import_matplotlib()
    out_dir.mkdir(parents=True, exist_ok=True)
    for path in files:
        histogram = read_histogram(path)
        if histogram is None:
            print(f"skipping {path}: not a ppmc histogram")
            continue
        plot(plt, path, histogram, out_dir)


if __name__ == "__main__":
    main()
