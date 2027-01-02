#!/usr/bin/env python3
"""Check the yields of the model HiggsCouplings:partialWidths at all energies.

It writes a counting datacard to the current directory for each energy and runs
text2workspace.py on it. The yield of each process must then be the nominal one
times the scaling calculated here, for several values of the parameters."""

import math
import os
import subprocess
import sys

import ROOT

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data/lhc-hxswg")
ENERGIES = ["7TeV", "8TeV", "13TeV", "14TeV"]
CHANNELS = ["hgg", "hzz", "hww", "hbb", "htt", "hmm"]
PROCESSES = ["ggH", "qqH", "WH", "ZH", "ttH"]
RATES = {(c, p): 1 + 0.5 * i for i, (c, p) in enumerate((c, p) for c in CHANNELS for p in PROCESSES)}
MASS = 125

# The first point is where the parameters start, which is the SM
PARAMETERS = ["r_WZ", "r_gZ", "r_tZ", "r_bZ", "r_mZ", "r_topglu", "r_Zglu", "c_gluZ"]
POINTS = [(1, 1, 1, 1, 1, 1, 1, 1), (0.5, 1, 1, 1, 1, 1, 1, 1), (0, 1.1, 0.9, 1.2, 0.8, 1.3, 0.7, 1), (0.8, 0.9, 1.3, 0.7, 1.6, 0.6, 1.4, 1.2)]


def ratio_vbf(energy):
    """Cross section of ZZ fusion divided by the one of WW fusion"""
    with open(os.path.join(DATA, f"couplings/R_VBF_{energy}.txt")) as f:
        for line in f.readlines()[1:]:
            row = [float(x) for x in line.split()]
            if row and row[0] == MASS:
                return row[1]
    raise RuntimeError(f"no mass {MASS} for {energy}")


def scalings(energy, r):
    """Scaling of each production and decay, relative to the SM"""
    zz = ratio_vbf(energy)
    production = {
        "ggH": 1,
        "qqH": r["r_Zglu"] ** 2 * (r["r_WZ"] ** 2 + zz) / (1 + zz),
        "WH": r["r_Zglu"] ** 2 * r["r_WZ"] ** 2,
        "ZH": r["r_Zglu"] ** 2,
        "ttH": r["r_topglu"] ** 2,
    }
    decay = {"hgg": r["r_gZ"], "hzz": 1, "hww": r["r_WZ"], "hbb": r["r_bZ"], "htt": r["r_tZ"], "hmm": r["r_mZ"]}
    return {(c, p): r["c_gluZ"] ** 2 * production[p] * decay[c] ** 2 for c in CHANNELS for p in PROCESSES}


def write_card(name, energy):
    columns = [(f"{c}_{energy}", p, i - len(PROCESSES) + 1, RATES[c, p]) for c in CHANNELS for i, p in enumerate(PROCESSES)]
    columns += [(f"{c}_{energy}", "bkg", 1, 100) for c in CHANNELS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write(" ".join(["bin"] + [f"{c}_{energy}" for c in CHANNELS]) + "\nobservation" + " 100" * len(CHANNELS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check(energy):
    card = f"partial_widths_model_{energy}.txt"
    out = f"partial_widths_model_{energy}.root"
    write_card(card, energy)
    cmd = ["text2workspace.py", card, "-o", out, "-m", str(MASS), "-P", "HiggsAnalysis.CombinedLimit.HiggsCouplings:partialWidths"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    start = tuple(w.var(name).getVal() for name in PARAMETERS)
    if start != POINTS[0]:
        errors.append(f"the parameters start at {start}, expected {POINTS[0]}")
    for point in POINTS:
        values = dict(zip(PARAMETERS, point))
        for name, value in values.items():
            w.var(name).setVal(value)
        for (c, p), scale in scalings(energy, values).items():
            expected = RATES[c, p] * scale
            found = w.function(f"n_exp_bin{c}_{energy}_proc_{p}").getVal()
            if not math.isclose(found, expected, rel_tol=1e-6, abs_tol=1e-12):
                errors.append(f"yield of {p} in {c} is {found}, expected {expected} for {values}")
    f.Close()
    return errors


def main():
    failures = []
    for energy in ENERGIES:
        errors = check(energy)
        print(f"{energy}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
        if errors:
            failures.append(energy)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
