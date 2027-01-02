#!/usr/bin/env python3
"""Check that the physics models that read files from the data directory also work
without CMSSW, when only COMBINE_SRC is set.

It writes counting datacards to the current directory and runs text2workspace.py
on them. After reading the workspace from the file, each signal yield must be the
scaling calculated here from the same data files."""

import json
import math
import os
import subprocess
import sys

import ROOT

SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
HXSWG = os.path.join(SOURCE, "data/lhc-hxswg")
SMEFT = os.path.join(SOURCE, "data/eft/STXStoSMEFT/CMS-prelim-SMEFT-topU3l_22_05_05_AccCorr_0p01")
MASS = 125
HIGGS = [(f"{d}_{e}", p) for d in ["hww", "hzz", "hgg", "hzg"] for e in ["7TeV", "8TeV"] for p in ["ggH", "ttH", "qqH", "WH", "ZH", "VH"]]
STXS = [("stxs", p) for p in ["GG2H_PTH_200_300_hgg", "QQ2HQQ_1J_hzz", "QQ2HLNU_PTV_0_75_hbb", "QQ2HLL_PTV_GT250_htt", "TTH_PTH_0_60_hww"]]


def read_table(name, column):
    """Return the value at the Higgs boson mass from a table in data/lhc-hxswg"""
    with open(os.path.join(HXSWG, name)) as f:
        for line in f.readlines()[1:]:
            row = [float(x) for x in line.split()]
            if row and row[0] == MASS:
                return row[column]
    raise RuntimeError(f"no mass {MASS} in {name}")


def fermiophobic(channel, process, v):
    """Only production and decay with vector bosons, with the branching ratios of the fermiophobic model"""
    decay = channel.split("_")[0]
    if process in ["ggH", "ttH"]:
        return 0
    fp_column, sm_column = {"hgg": (2, 8), "hzg": (3, 9), "hww": (4, 10), "hzz": (5, 11)}[decay]
    return v["r"] * read_table("fp/BR.txt", fp_column) / read_table("sm/br/BR4.txt", sm_column)


def w_and_z(channel, process, v):
    """Separate scalings of the W and Z couplings squared, one is the other one times the POI"""
    decay, energy = channel.split("_")
    if decay not in ["hww", "hzz"]:
        return 0
    cw, cz = (v["Cw"], v["Cw"] * v["Czw"]) if "Czw" in v else (v["Cz"] * v["Cwz"], v["Cz"])
    bw, bz = read_table("sm/br/BR4.txt", 10), read_table("sm/br/BR4.txt", 11)
    br = (cw if decay == "hww" else cz) / (cw * bw + cz * bz + 1 - bw - bz)
    ratio = read_table(f"couplings/R_VBF_{energy}.txt", 1)
    wh, zh = (read_table(f"sm/xs/{energy}/{energy}-{p}.txt", 1) for p in ["WH", "ZH"])
    xs = {"WH": cw, "ZH": cz, "qqH": (cw + cz * ratio) / (1 + ratio), "VH": (cw * wh + cz * zh) / (wh + zh)}
    return xs.get(process, 1) * br


def smeft(channel, process, v):
    """Production times partial width over total width, when only one Wilson coefficient is not zero"""
    stxs_bin, decay = process.rsplit("_", 1)
    decay = {"hgg": "gamgam", "hzz": "ZZ", "hbb": "bb", "htt": "tautau", "hww": "WW"}[decay]
    with open(os.path.join(SMEFT, "prod.json")) as f:
        production = json.load(f)[stxs_bin]
    with open(os.path.join(SMEFT, "decay.json")) as f:
        decays = json.load(f)
    ((name, c),) = v.items()

    def scaling(terms):
        return 1 + terms.get(f"A_{name}", 0) * c + terms.get(f"B_{name}_2", 0) * c**2

    return scaling(production) * scaling(decays[decay]) / scaling(decays["tot"])


CZW = [{"Czw": 1, "Cw": 1}, {"Czw": 0.7, "Cw": 1}, {"Czw": 1.5, "Cw": 2}]
CWZ = [{"Cwz": 1, "Cz": 1}, {"Cwz": 0.7, "Cz": 1}, {"Cwz": 1.5, "Cz": 2}]

# (model, physics options, signal processes, scaling, parameter values)
CASES = [
    ("HiggsFermiophobic:fp", ["higgsMassRange=115,135"], HIGGS, fermiophobic, [{"r": 1}, {"r": 0.3}]),
    ("HiggsCouplings:cZW", [], HIGGS, w_and_z, CZW),
    ("HiggsCouplings:cWZ", [], HIGGS, w_and_z, CWZ),
    ("HiggsCouplings_ICHEP12:cZW", [], HIGGS, w_and_z, CZW),
    ("HiggsCouplings_ICHEP12:cWZ", [], HIGGS, w_and_z, CWZ),
    ("STXStoSMEFTModel:STXStoSMEFT", ["linquad_only=1"], STXS, smeft, [{"chbox": 0}, {"chbox": 1.5}, {"chgtil": 0.2}, {"chdd": -1}]),
]


def write_card(name, signals):
    channels = list(dict.fromkeys(channel for channel, _ in signals))
    ids = {}
    columns = [(channel, process, -ids.setdefault(process, len(ids)), 1) for channel, process in signals]
    columns += [(channel, "bkg", 1, 1) for channel in channels]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write("bin " + " ".join(channels) + "\nobservation" + " 1" * len(channels) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check(model, options, signals, scaling, points):
    name = "models_without_cmssw_" + model.replace(":", "_")
    write_card(name + ".txt", signals)
    cmd = ["text2workspace.py", name + ".txt", "-o", name + ".root", "-m", str(MASS), "-P", "HiggsAnalysis.CombinedLimit." + model]
    for option in options:
        cmd += ["--PO", option]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(name + ".root")
    w = f.Get("w")
    errors = []
    for values in points:
        nominal = {parameter: w.var(parameter).getVal() for parameter in values}
        for parameter, value in values.items():
            w.var(parameter).setVal(value)
        for channel, process in signals:
            expected = scaling(channel, process, values)
            yield_ = w.arg(f"n_exp_bin{channel}_proc_{process}")
            # Processes that are scaled to zero are left out of the workspace
            found = yield_.getVal() if yield_ else 0
            if not math.isclose(found, expected, rel_tol=1e-6):
                errors.append(f"yield of {process} in {channel} is {found}, expected {expected} for {values}")
        # Back to the nominal values for the next point
        for parameter, value in nominal.items():
            w.var(parameter).setVal(value)
    f.Close()
    return errors


def main():
    os.environ.pop("CMSSW_BASE", None)
    os.environ["COMBINE_SRC"] = SOURCE
    failures = []
    for model, *case in CASES:
        errors = check(model, *case)
        print(f"{model}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
        if errors:
            failures.append(model)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
