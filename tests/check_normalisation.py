#!/usr/bin/env python3
"""Runs ppmc for ctest (the cli_csv_normalisation test in CMakeLists.txt) and requires that the
CSV histograms integrate to the cross section the printout reports.

Section 3 of the README promises that the weights falling into a bin, divided by the number of
events, are the cross section in that bin, and section 5 that `value` is a differential cross
section such as dsigma/dM in pb/GeV. So the sum over the rows of value x (x_high - x_low) must be
the total cross section of the run for every plot whose range holds every event: the mass,
rapidity, pT(mu mu) and cos(theta*) plots of Drell-Yan, twice it for the muon pT plot, which takes
both muons, and twice it for the dijet rapidity plot, which takes both partons. (The muon eta
plot and the dijet pT, mass and chi plots stop short of where a few events reach, so they are
left out.) The asymmetry file holds a ratio instead and must stay between -1 and 1. The physics
test checks a histogram's value against sum(w) / (N width) on its own; nothing read the files a
run writes against the cross section it prints, so a histogram scaled by N twice or not at all,
or filled once instead of once per muon, would have passed the suite.

Usage: check_normalisation.py <ppmc> <output directory>
"""
import csv
import re
import subprocess
import sys
from pathlib import Path

UNITS = {"pb": 1.0, "nb": 1e3, "ub": 1e6}
# The printout rounds the cross section to four significant digits, so the two can differ by up
# to 0.05 %; a missing or doubled division by N, by the bin width or by two is far outside that.
TOLERANCE = 1e-3


def run(ppmc, out_dir, *args):
    """Runs 2,000 events into out_dir and returns the total cross section printed, in pb."""
    command = [ppmc, "--events", "2000", "--quiet", "--show", "0", "--out", str(out_dir), *args]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"{' '.join(command)} exited with {result.returncode}:\n{result.stdout}{result.stderr}")
    match = re.search(r"Total cross section\s*:\s*(\S+) \+- \S+ (pb|nb|ub)", result.stdout)
    if not match:
        sys.exit(f"{' '.join(command)} did not print the total cross section:\n{result.stdout}")
    return float(match.group(1)) * UNITS[match.group(2)]


def rows(path):
    """The rows of a ppmc CSV file, after its three '#' lines, as dictionaries by column."""
    with open(path, newline="") as f:
        body = [line for line in f if not line.startswith("#")]
    return list(csv.DictReader(body))


def expect_integral(path, expected, what):
    """Requires sum of value x (x_high - x_low) over the file's rows to be `expected` pb."""
    got = sum(float(r["value"]) * (float(r["x_high"]) - float(r["x_low"])) for r in rows(path))
    if not abs(got - expected) <= TOLERANCE * abs(expected):
        sys.exit(f"{path.name} integrates to {got:.6g} pb, expected {expected:.6g} pb ({what})")
    print(f"{path.name} integrates to {got:.6g} pb: {what}")


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: check_normalisation.py <ppmc> <output directory>")
    ppmc, out = sys.argv[1], Path(sys.argv[2])

    sigma = run(ppmc, out / "dy")
    for name in ("dy_mass", "dy_rapidity", "dy_ptZ", "dy_costheta"):
        expect_integral(out / "dy" / f"{name}.csv", sigma, "the total cross section")
    expect_integral(out / "dy" / "dy_muon_pt.csv", 2 * sigma, "twice the total cross section, one entry per muon")
    for r in rows(out / "dy" / "dy_afb_mass.csv"):
        if not -1 <= float(r["value"]) <= 1:
            sys.exit(f"dy_afb_mass.csv holds an asymmetry of {r['value']}, outside [-1, 1]")
    print("dy_afb_mass.csv: every asymmetry lies within [-1, 1]")

    sigma = run(ppmc, out / "dijet", "--process", "dijet")
    expect_integral(out / "dijet" / "dijet_rapidity.csv", 2 * sigma, "twice the total cross section, one entry per parton")


if __name__ == "__main__":
    main()
