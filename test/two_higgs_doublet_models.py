#!/usr/bin/env python3
"""Check the yields of the two-Higgs-doublet models (twohdm in AdditionalModels.py).

It writes a counting datacard to the current directory and runs
text2workspace.py on it for each type. The yield of each process must then be
the nominal one times the scaling calculated here, for several values of the
parameters. The couplings come from the angles alpha and beta, with the
formulas in docs/part2/bsm-higgs-models.md."""

import math
import os
import subprocess
import sys

import ROOT

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data/lhc-hxswg")
CHANNELS = ["hww", "hzz", "hgg", "hzg", "hbb", "htt", "hmm", "hcc", "hgluglu"]
PROCESSES = ["ggH", "ttH", "qqH", "WH", "ZH", "VH"]
RATES = {(c, p): 1 + 0.5 * i for i, (c, p) in enumerate((c, p) for c in CHANNELS for p in PROCESSES)}
MASS = 125

# The first point is where the parameters start. The couplings are the ones of the
# SM for cosbma = 0, and the one of the up-type quarks is negative at the last point.
POINTS = [(0, 1), (0, 0.5), (0, 5), (0.3, 2), (-0.3, 2), (0.9, 0.7), (-0.1, 8), (-0.8, 0.5)]


def read_table(name):
    """Return the row for the mass MASS, without the mass"""
    with open(os.path.join(DATA, name)) as f:
        for line in f.readlines()[1:]:
            row = [float(x) for x in line.split()]
            if row and row[0] == MASS:
                return row[1:]
    raise RuntimeError(f"no mass {MASS} in {name}")


def scale(terms):
    """Sum of c * x * y over the terms (c, x, y), relative to the one for x = y = 1"""
    terms = list(terms)
    return sum(c * x * y for c, x, y in terms) / sum(c for c, x, y in terms)


def couplings(thdmtype, cosbma, tanbeta):
    """Couplings to vector bosons, up-type quarks, down-type quarks and leptons, relative to the SM"""
    beta = math.atan(tanbeta)
    alpha = beta - math.acos(cosbma)
    one = math.cos(alpha) / math.sin(beta)
    other = -math.sin(alpha) / math.cos(beta)
    down, lepton = {1: (one, one), 2: (other, other), 3: (one, other), 4: (other, one)}[thdmtype]
    return math.sin(beta - alpha), one, down, lepton


def scalings(V, u, d, l):
    """Cross sections and branching ratios relative to the SM"""
    ggh = scale(zip(read_table("couplings/ggH_13TeV.txt"), [u, d, u, u, d, u], [u, d, d, u, u, u]))
    production = {"ggH": ggh, "ttH": u**2, "qqH": V**2, "WH": V**2, "ZH": V**2, "VH": V**2}
    loop = ([u, d, V, u, u, d, l, u, d, l], [u, d, V, d, V, V, l, l, l, V])
    widths = {
        "hbb": d**2,
        "htt": l**2,
        "hmm": l**2,
        "hcc": u**2,
        "hss": d**2,
        "hgluglu": scale(zip(read_table("couplings/Gamma_Hgluongluon.txt")[1:], [u, d, u], [u, d, d])),
        "hgg": scale(zip(read_table("couplings/Gamma_Hgammagamma.txt")[1:], *loop)),
        "hzg": scale(zip(read_table("couplings/Gamma_HZgamma.txt")[1:], *loop)),
        "hww": V**2,
        "hzz": V**2,
    }
    columns = ["hbb", "htt", "hmm", "hcc", "hss", "htoptop", "hgluglu", "hgg", "hzg", "hww", "hzz"]
    br = dict(zip(columns, read_table("sm/br/BR4.txt")))
    total = sum(br[x] * widths[x] for x in widths)
    return production, {x: widths[x] / total for x in widths}


def write_card(name):
    columns = [(c + "_13TeV", p, i - len(PROCESSES) + 1, RATES[c, p]) for c in CHANNELS for i, p in enumerate(PROCESSES)]
    columns += [(c + "_13TeV", "bkg", 1, 100) for c in CHANNELS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write(" ".join(["bin"] + [c + "_13TeV" for c in CHANNELS]) + "\nobservation" + " 100" * len(CHANNELS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check(thdmtype):
    out = f"two_higgs_doublet_models_{thdmtype}.root"
    cmd = ["text2workspace.py", "two_higgs_doublet_models.txt", "-o", out, "-m", str(MASS)]
    cmd += ["-P", "HiggsAnalysis.CombinedLimit.AdditionalModels:twohdm", "--PO", f"thdmtype={thdmtype}"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    start = (w.var("cosbma").getVal(), w.var("tanbeta").getVal())
    if start != POINTS[0]:
        errors.append(f"cosbma and tanbeta start at {start}, expected {POINTS[0]}")
    for cosbma, tanbeta in POINTS:
        w.var("cosbma").setVal(cosbma)
        w.var("tanbeta").setVal(tanbeta)
        production, decay = scalings(*couplings(thdmtype, cosbma, tanbeta))
        for (c, p), rate in RATES.items():
            expected = rate * production[p] * decay[c]
            found = w.arg(f"n_exp_bin{c}_13TeV_proc_{p}").getVal()
            # The branching ratios in the table are rounded, their sum is 1.00009
            if cosbma == 0 and not math.isclose(found, rate, rel_tol=1e-4):
                errors.append(f"yield of {p} in {c} is {found}, expected {rate} as in the SM for cosbma=0, tanbeta={tanbeta}")
            if not math.isclose(found, expected, rel_tol=1e-6):
                errors.append(f"yield of {p} in {c} is {found}, expected {expected} for cosbma={cosbma}, tanbeta={tanbeta}")
    f.Close()
    return errors


def main():
    write_card("two_higgs_doublet_models.txt")
    failures = []
    for thdmtype in (1, 2, 3, 4):
        errors = check(thdmtype)
        print(f"type {thdmtype}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
        if errors:
            failures.append(str(thdmtype))
    if failures:
        print("FAILED: type " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
