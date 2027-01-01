#!/usr/bin/env python3
"""Check the yields of the physics models ratioBRSMHiggs and floatingXSBRHiggs.

It writes a counting datacard to the current directory and runs
text2workspace.py on it for each case. All parameters then get different
values, and the yield of each process must be the nominal one times the product
of the parameters that are expected to scale it."""

import math
import subprocess
import sys

import ROOT

PRODUCTIONS = ["ggH", "bbH", "ttH", "tHq", "tHW", "qqH", "VH", "WH", "WPlusH", "WMinusH", "ZH", "ggZH"]
# These are scaled by r_VF in ratioBRSMHiggs
VECTOR = ["qqH", "VH", "WH", "WPlusH", "WMinusH", "ZH", "ggZH"]
# These share one parameter per decay in floatingXSBRHiggs
ASSOCIATED = ["VH", "WH", "WPlusH", "WMinusH", "ZH", "ggZH"]
DECAYS = ["hww", "hzz", "hgg", "hbb"]

SIGNALS = [(p, d) for p in PRODUCTIONS for d in DECAYS]
# tHq_hzz has no expected events, so it must not get a parameter
ZERO = ("tHq", "hzz")
RATES = {s: 0 if s == ZERO else 1 + 0.5 * i for i, s in enumerate(SIGNALS)}
BACKGROUND = 100


def ratio_scaling(denominator):
    def scaling(production, decay):
        names = ["r_F_" + denominator]
        if decay != denominator:
            names.append(f"r_{decay}_{denominator}")
        if production in VECTOR:
            names.append("r_VF")
        return names

    return scaling


def ratio_pois(denominator):
    return [f"r_{d}_{denominator}" for d in DECAYS if d != denominator]


def xsbr_scaling(production, decay):
    return [f"r_{'VH' if production in ASSOCIATED else production}_{decay}"]


XSBR_POIS = sorted({xsbr_scaling(*s)[0] for s in SIGNALS if s != ZERO})

# (name, model, physics options, parameters of interest, scaling)
CASES = [
    ("ratio", "ratioBRSMHiggs", [], ratio_pois("hww"), ratio_scaling("hww")),
    ("ratio_hzz", "ratioBRSMHiggs", ["denominator=hzz"], ratio_pois("hzz"), ratio_scaling("hzz")),
    ("ratio_mass", "ratioBRSMHiggs", ["higgsMassRange=120,130"], ratio_pois("hww") + ["MH"], ratio_scaling("hww")),
    ("xsbr", "floatingXSBRHiggs", [], XSBR_POIS, xsbr_scaling),
    ("xsbr_mass", "floatingXSBRHiggs", ["higgsMassRange=120,130"], XSBR_POIS + ["MH"], xsbr_scaling),
]


def write_card(name):
    n = len(SIGNALS)
    rows = [
        ["bin"] + ["ch1"] * (n + 1),
        ["process"] + [f"{p}_{d}" for p, d in SIGNALS] + ["bkg"],
        ["process"] + [str(i - n + 1) for i in range(n + 1)],
        ["rate"] + [str(RATES[s]) for s in SIGNALS] + [str(BACKGROUND)],
    ]
    with open(name, "w") as f:
        f.write("imax 1\njmax *\nkmax *\n---\nbin ch1\nobservation 100\n---\n")
        f.write("\n".join(" ".join(row) for row in rows) + "\n")


def check_yields(w, scaling, values):
    errors = []
    for production, decay in SIGNALS:
        expected = RATES[production, decay]
        if expected:
            expected *= math.prod(values[name] for name in scaling(production, decay))
        found = w.arg(f"n_exp_binch1_proc_{production}_{decay}").getVal()
        if not math.isclose(found, expected, rel_tol=1e-9):
            errors.append(f"yield of {production}_{decay} is {found}, expected {expected}")
    found = w.arg("n_exp_binch1_proc_bkg").getVal()
    if found != BACKGROUND:
        errors.append(f"yield of bkg is {found}, expected {BACKGROUND}")
    return errors


def text2workspace(out, model, options):
    cmd = ["text2workspace.py", "higgs_br_models.txt", "-o", out, "-m", "125", "-P", "HiggsAnalysis.CombinedLimit.PhysicsModel:" + model]
    for option in options:
        cmd += ["--PO", option]
    return subprocess.run(cmd, capture_output=True, text=True)


def check(name, model, options, pois, scaling):
    out = f"higgs_br_models_{name}.root"
    res = text2workspace(out, model, options)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    found = sorted(p.GetName() for p in w.set("POI"))
    if found != sorted(pois):
        errors.append(f"wrong parameters of interest: {found}")
    missing = [p.GetName() for p in w.set("POI") if not p.getAttribute("group_POI")]
    if missing:
        errors.append(f"not in the group POI: {missing}")
    if w.var("MH").isConstant() != ("MH" not in pois):
        errors.append("MH must float only when it is a parameter of interest")
    parameters = [v for v in w.allVars() if v.GetName().startswith("r_")]
    values = {v.GetName(): 1 for v in parameters}
    errors += check_yields(w, scaling, values)
    for i, v in enumerate(parameters):
        values[v.GetName()] = 1.1 + 0.07 * i
        v.setVal(values[v.GetName()])
    errors += check_yields(w, scaling, values)
    f.Close()
    return errors


def main():
    write_card("higgs_br_models.txt")
    failures = []
    for name, *case in CASES:
        errors = check(name, *case)
        print(f"{name:12s}: {'WRONG' if errors else 'OK'}")
        for error in errors:
            print("  " + error)
        if errors:
            failures.append(name)
    # There is no htt signal in the datacard, so no ratio to it can be measured
    res = text2workspace("higgs_br_models_error.root", "ratioBRSMHiggs", ["denominator=htt"])
    if res.returncode == 0 or "must have signals with the decay htt" not in res.stderr:
        print("denominator=htt must give an error, got:\n" + res.stderr)
        failures.append("error")
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
