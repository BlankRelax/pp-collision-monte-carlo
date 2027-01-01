#!/usr/bin/env python3
"""Runs ppmc for ctest (the cli_csv_normalisation test in CMakeLists.txt) and requires that the
CSV histograms agree with the printout: they must integrate to the cross section it reports, their
errors must add up to its statistical error, and the asymmetry file must average to its A_FB.

Section 3 of the README promises that the weights falling into a bin, divided by the number of
events N, are the cross section in that bin, and section 5 that `value` is a differential cross
section such as dsigma/dM in pb/GeV and `error` its statistical uncertainty, sqrt(sum of w^2) /
(N width), w the weight an event puts into the bin. So for every plot whose range holds every
event:
  * the sum over the rows of value x (x_high - x_low) is the total cross section of the run: the
    mass, rapidity, pT(mu mu) and cos(theta*) plots of Drell-Yan, twice it for the muon pT plot,
    which takes both muons, and twice it for the dijet rapidity plot, which takes both partons;
  * the sum over the rows of (error x width)^2 is sum(w^2) / N^2 over the events, which the
    printout also carries: its error is sqrt(sum(w^2) / N^2 - sigma^2 / N). The two must agree to
    the digits printed for the plots that take one value per event. The plots that take two
    enter both values as one entry of weight 2w where they share a bin, so their sum lies between
    2 and 4 times sum(w^2) / N^2; with --kt 0 the two muons of a pair have the same pT and always
    share a bin, and the muon pT plot's sum is exactly 4 times it (2 times, had the two muons
    been counted as independent entries);
  * the asymmetry file holds (F - B) / (F + B) in bins of mass, F and B the weights with the mu-
    forward and backward, so its rows averaged with the cross section in each bin, read from the
    mass plot, give the A_FB of the printout, to the digits printed.
(The muon eta plot and the dijet pT, mass and chi plots stop short of where a few events reach, so
they are left out.) The physics test checks a histogram's value and error against sum(w) / (N
width) and sqrt(sum(w^2)) / (N width) on its own, and the asymmetry of two histograms against a
hand calculation; nothing read the files a run writes against the numbers it prints, so a
histogram scaled by N twice or not at all, or filled once instead of once per muon, an error
column scaled like the weights, or an asymmetry file with F and B swapped, would have passed the
suite.

Usage: check_normalisation.py <ppmc> <output directory>
"""
import csv
import math
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

UNITS = {"fb": 1e-3, "pb": 1.0, "nb": 1e3, "ub": 1e6, "mb": 1e9}
# The printout rounds the cross section to four significant digits, so the two can differ by up
# to 0.05 %; a missing or doubled division by N, by the bin width or by two is far outside that.
TOLERANCE = 1e-3
EVENTS = 2000


def half_unit(text):
    """Half a unit of the last digit printed in `text`: how far the number it shows can be from
    the one it was rounded from (0.0005 for '0.015', 0.5 for '430', 5e-7 for '1.5e-05')."""
    return 0.5 * 10.0 ** Decimal(text).as_tuple().exponent


class Printout:
    """The results of one run: the total cross section and its error in pb, and A_FB for
    Drell-Yan, each with the half unit of its last printed digit."""

    def __init__(self, command, text):
        match = re.search(r"Total cross section\s*:\s*(\S+) \+- (\S+) (fb|pb|nb|ub|mb)", text)
        if not match:
            sys.exit(f"{command} did not print the total cross section:\n{text}")
        unit = UNITS[match.group(3)]
        self.sigma, self.sigma_half_unit = float(match.group(1)) * unit, half_unit(match.group(1)) * unit
        self.error, self.error_half_unit = float(match.group(2)) * unit, half_unit(match.group(2)) * unit
        match = re.search(r"A_FB = (\S+) \+- \S+", text)
        self.afb = (float(match.group(1)), half_unit(match.group(1))) if match else None

    def sum_w2_over_n2(self):
        """sum(w^2) / N^2 over the events, from the printed error sqrt(sum(w^2) / N^2 - sigma^2 / N),
        and how far the printout's rounding of the error and of sigma can move it."""
        value = self.error ** 2 + self.sigma ** 2 / EVENTS
        slack = 2 * self.error * self.error_half_unit + 2 * self.sigma * self.sigma_half_unit / EVENTS
        return value, slack


def run(ppmc, out_dir, *args):
    """Runs EVENTS events into out_dir and returns the Printout."""
    command = [ppmc, "--events", str(EVENTS), "--quiet", "--show", "0", "--out", str(out_dir), *args]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"{' '.join(command)} exited with {result.returncode}:\n{result.stdout}{result.stderr}")
    return Printout(" ".join(command), result.stdout)


def rows(path):
    """The rows of a ppmc CSV file, after its three '#' lines, as dictionaries of floats by column."""
    with open(path, newline="") as f:
        body = [line for line in f if not line.startswith("#")]
    return [{key: float(text) for key, text in r.items()} for r in csv.DictReader(body)]


def expect_integral(path, expected, what):
    """Requires sum of value x (x_high - x_low) over the file's rows to be `expected` pb."""
    got = sum(r["value"] * (r["x_high"] - r["x_low"]) for r in rows(path))
    if not abs(got - expected) <= TOLERANCE * abs(expected):
        sys.exit(f"{path.name} integrates to {got:.6g} pb, expected {expected:.6g} pb ({what})")
    print(f"{path.name} integrates to {got:.6g} pb: {what}")


def sum_of_squared_errors(path):
    """sum of (error x (x_high - x_low))^2 over the file's rows: sum(w^2) / N^2 of its entries."""
    return sum((r["error"] * (r["x_high"] - r["x_low"])) ** 2 for r in rows(path))


def expect_errors(path, printout, factor, what):
    """Requires the file's sum of (error x width)^2 to be `factor` times the sum(w^2) / N^2 of the
    printout, to the digits printed there."""
    expected, slack = printout.sum_w2_over_n2()
    got = sum_of_squared_errors(path)
    if not abs(got - factor * expected) <= factor * slack:
        sys.exit(f"{path.name}: the errors add up to sqrt({got:.6g}) pb, expected sqrt({factor * expected:.6g}) pb"
                 f" +- sqrt({factor * slack:.2g}) from the printout ({what})")
    print(f"{path.name}: the errors add up in quadrature to the printed error: {what}")


def expect_errors_between(path, printout, low, high, what):
    """Requires the file's sum of (error x width)^2 to lie between `low` and `high` times the
    sum(w^2) / N^2 of the printout."""
    expected, slack = printout.sum_w2_over_n2()
    got = sum_of_squared_errors(path)
    if not low * (expected - slack) <= got <= high * (expected + slack):
        sys.exit(f"{path.name}: the errors add up to {got:.6g} pb^2, outside {low} to {high} times"
                 f" the printout's {expected:.6g} pb^2 ({what})")
    print(f"{path.name}: the errors add up to {got / expected:.3f} times the printout's sum of squared weights: {what}")


def expect_asymmetry(afb_path, mass_path, printout):
    """Requires the asymmetry file's rows, averaged with the cross section of each from the mass
    plot, to give the printed A_FB to the digits printed."""
    mass = rows(mass_path)
    weighted, total = 0.0, 0.0
    for r in rows(afb_path):
        # The mass plot's bins are finer; those with their centre inside this row make its cross section.
        sigma = sum(m["value"] * (m["x_high"] - m["x_low"]) for m in mass
                    if r["x_low"] <= 0.5 * (m["x_low"] + m["x_high"]) < r["x_high"])
        weighted += r["value"] * sigma
        total += sigma
    got, (expected, tolerance) = weighted / total, printout.afb
    if not abs(got - expected) <= tolerance:
        sys.exit(f"{afb_path.name} averages to A_FB = {got:.6g}, the printout reports {expected} (+- {tolerance:.1g} from its rounding)")
    print(f"{afb_path.name} averages to the printed A_FB = {expected}")


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: check_normalisation.py <ppmc> <output directory>")
    ppmc, out = sys.argv[1], Path(sys.argv[2])

    dy = run(ppmc, out / "dy")
    for name in ("dy_mass", "dy_rapidity", "dy_ptZ", "dy_costheta"):
        expect_integral(out / "dy" / f"{name}.csv", dy.sigma, "the total cross section")
        expect_errors(out / "dy" / f"{name}.csv", dy, 1, "one entry per event")
    expect_integral(out / "dy" / "dy_muon_pt.csv", 2 * dy.sigma, "twice the total cross section, one entry per muon")
    expect_errors_between(out / "dy" / "dy_muon_pt.csv", dy, 2, 4, "two muons per event, sharing a bin or not")
    for r in rows(out / "dy" / "dy_afb_mass.csv"):
        if not -1 <= r["value"] <= 1:
            sys.exit(f"dy_afb_mass.csv holds an asymmetry of {r['value']}, outside [-1, 1]")
    print("dy_afb_mass.csv: every asymmetry lies within [-1, 1]")
    expect_asymmetry(out / "dy" / "dy_afb_mass.csv", out / "dy" / "dy_mass.csv", dy)

    # Without the kick both muons have the same pT and always share a bin: one entry of weight 2w.
    no_kick = run(ppmc, out / "dy_kt0", "--kt", "0")
    expect_errors(out / "dy_kt0" / "dy_muon_pt.csv", no_kick, 4, "both muons in one bin, as one entry of twice the weight")

    dijet = run(ppmc, out / "dijet", "--process", "dijet")
    expect_integral(out / "dijet" / "dijet_rapidity.csv", 2 * dijet.sigma, "twice the total cross section, one entry per parton")
    expect_errors_between(out / "dijet" / "dijet_rapidity.csv", dijet, 2, 4, "two partons per event, sharing a bin or not")


if __name__ == "__main__":
    main()
