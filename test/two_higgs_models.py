#!/usr/bin/env python3
"""Check the yields of the physics models in TwoHiggsModels.py.

It writes a counting datacard to the current directory and runs
text2workspace.py on it for each case. The yield of each process must then be
the nominal one times the scaling from the documentation, for several values of
the parameters."""

import math
import os
import subprocess
import sys

import ROOT

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data/lhc-hxswg")
CHANNELS = ["hww", "hzz", "hgg", "hzg", "hbb", "htt"]
PRODUCTIONS = ["ggH", "ttH", "qqH", "WH", "ZH", "VH"]
# The processes with the postfix _SM belong to the SM-like Higgs boson
PROCESSES = PRODUCTIONS + [p + "_SM" for p in PRODUCTIONS]
RATES = {(c, p): 1 + 0.5 * i for i, (c, p) in enumerate((c, p) for c in CHANNELS for p in PROCESSES)}
BACKGROUND = 100


def same_for_all(new, sm):
    """Scaling that only depends on which of the two Higgs bosons it is"""
    return lambda channel, process, v: (sm if process.endswith("_SM") else new)(v)


def read_table(name, mass):
    """Return the row of a table in data/lhc-hxswg for one of its masses, without the mass"""
    with open(os.path.join(DATA, name)) as f:
        for line in f.readlines()[1:]:
            row = [float(x) for x in line.split()]
            if row and row[0] == mass:
                return row[1:]
    raise RuntimeError(f"no mass {mass} in {name}")


def loop_scaling(name, mass, cv, cf):
    """Partial width of hgg or hzg relative to the SM, when all fermions scale with cf"""
    tt, bb, ww, tb, tw, bw, ll, tl, bl, lw = read_table("couplings/" + name, mass)[1:11]
    fermions = tt + bb + tb + ll + tl + bl
    mixed = tw + bw + lw
    return (cf**2 * fermions + cv**2 * ww + cv * cf * mixed) / (fermions + ww + mixed)


def cvcf_scaling(channel, process, v):
    cv, cf, mass = v["CV"], v["CF"], v["MH"]
    hbb, htt, hmm, hcc, hss, htoptop, hgluglu, hgg, hzg, hww, hzz = read_table("sm/br/BR4.txt", mass)[:11]
    width = {
        "hgg": loop_scaling("Gamma_Hgammagamma.txt", mass, cv, cf),
        "hzg": loop_scaling("Gamma_HZgamma.txt", mass, cv, cf),
        "hww": cv**2,
        "hzz": cv**2,
        "hbb": cf**2,
        "htt": cf**2,
    }
    total = cf**2 * (hbb + htt + hmm + hcc + hss + htoptop + hgluglu) + cv**2 * (hww + hzz) + width["hgg"] * hgg + width["hzg"] * hzg
    production = cf**2 if process[:3] in ("ggH", "ttH") else cv**2
    return production * width[channel] / total


MIXING_POINTS = [{"r": 1, "BR_BSM": 0}, {"r": 0.3, "BR_BSM": 0.2}, {"r": 0.5, "BR_BSM": 0.6}]
EXCLUSION_POINTS = [{"r": 1, "x": 1, "BR_BSM": 0}, {"r": 2.5, "x": 0.3, "BR_BSM": 0.2}]
CVCF_POINTS = [{"CV": cv, "CF": cf, "MH": mh} for cv, cf in [(1, 1), (0.8, 0.6), (0.7, -0.9), (1.5, 0.5)] for mh in (123, 125, 129)]

# (name, model, mass, physics options, parameters of interest, scaling, points)
CASES = [
    (
        "unconstrained",
        "twoHiggsUnconstrained",
        "300",
        ["muSMAsPOI"],
        ["r", "r_SM"],
        same_for_all(lambda v: v["r"], lambda v: v["r_SM"]),
        [{"r": 1, "r_SM": 1}, {"r": 0.3, "r_SM": 1.2}],
    ),
    ("mixing", "singletMixing", "300", [], ["r"], same_for_all(lambda v: v["r"], lambda v: 1 - v["r"]), [{"r": 1}, {"r": 0.3}]),
    (
        "mixing_bsm",
        "singletMixing",
        "300",
        ["BSMDecays"],
        ["r", "BR_BSM"],
        same_for_all(lambda v: v["r"] * (1 - v["BR_BSM"]), lambda v: 1 - v["r"]),
        MIXING_POINTS,
    ),
    (
        "mixing_visible",
        "singletMixing",
        "300",
        ["BSMDecays", "UseVisibleMu"],
        ["r", "BR_BSM"],
        same_for_all(lambda v: v["r"], lambda v: max(0, 1 - v["r"] / (1 - v["BR_BSM"]))),
        MIXING_POINTS,
    ),
    (
        "exclusion",
        "singletMixingForExclusion",
        "300",
        [],
        ["r", "x"],
        same_for_all(lambda v: v["r"] * (1 - v["x"]), lambda v: v["r"] * v["x"]),
        [{"r": 1, "x": 1}, {"r": 2.5, "x": 0.3}],
    ),
    (
        "exclusion_bsm",
        "singletMixingForExclusion",
        "300",
        ["BSMDecays"],
        ["r", "x", "BR_BSM"],
        same_for_all(lambda v: v["r"] * (1 - v["x"]) * (1 - v["BR_BSM"]), lambda v: v["r"] * v["x"]),
        EXCLUSION_POINTS,
    ),
    ("cvcf", "twoHiggsCvCf", "125", [], ["CV", "CF"], cvcf_scaling, CVCF_POINTS),
    ("cvcf_mass", "twoHiggsCvCf", "125", ["higgsMassRange=123,129", "mHAsPOI"], ["CV", "CF", "MH"], cvcf_scaling, CVCF_POINTS),
]


def write_card(name):
    columns = [(c, p, i - len(PROCESSES) + 1, RATES[c, p]) for c in CHANNELS for i, p in enumerate(PROCESSES)]
    columns += [(c, "bkg", 1, BACKGROUND) for c in CHANNELS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write("bin " + " ".join(CHANNELS) + "\nobservation" + " 100" * len(CHANNELS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check_yields(w, scaling, values):
    for name, value in values.items():
        w.var(name).setVal(value)
    errors = []
    for (channel, process), rate in RATES.items():
        expected = rate * scaling(channel, process, values)
        found = w.arg(f"n_exp_bin{channel}_proc_{process}").getVal()
        if not math.isclose(found, expected, rel_tol=1e-6, abs_tol=1e-9):
            errors.append(f"yield of {process} in {channel} is {found}, expected {expected} for {values}")
    for channel in CHANNELS:
        found = w.arg(f"n_exp_bin{channel}_proc_bkg").getVal()
        if found != BACKGROUND:
            errors.append(f"yield of bkg in {channel} is {found}, expected {BACKGROUND}")
    return errors


def text2workspace(out, model, mass, options):
    cmd = ["text2workspace.py", "two_higgs_models.txt", "-o", out, "-m", mass, "-P", "HiggsAnalysis.CombinedLimit.TwoHiggsModels:" + model]
    for option in options:
        cmd += ["--PO", option]
    return subprocess.run(cmd, capture_output=True, text=True)


def check(name, model, mass, options, pois, scaling, points):
    out = f"two_higgs_models_{name}.root"
    res = text2workspace(out, model, mass, options)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    found = sorted(p.GetName() for p in w.set("POI"))
    if found != sorted(pois):
        errors.append(f"wrong parameters of interest: {found}")
    for values in points:
        errors += check_yields(w, scaling, values)
    f.Close()
    return errors


def main():
    write_card("two_higgs_models.txt")
    failures = []
    for name, *case in CASES:
        errors = check(name, *case)
        print(f"{name:14s}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
        if errors:
            failures.append(name)
    # The tables do not cover these masses
    for mass, options in [("300", []), ("125", ["higgsMassRange=120,130"])]:
        res = text2workspace("two_higgs_models_error.root", "twoHiggsCvCf", mass, options)
        if res.returncode == 0 or "only works for MH between 123 and 129" not in res.stderr:
            print(f"twoHiggsCvCf must give an error for mass {mass} and options {options}, got:\n" + res.stderr)
            failures.append("error")
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
