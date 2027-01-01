#!/usr/bin/env python3
"""Check which parameter of the floatingXSHiggs model scales each signal
process, for different choices of the production modes (#224).

It writes a counting datacard to the current directory, runs text2workspace.py
on it for each case and looks at how the expected yields change when one
parameter at a time is changed."""

import subprocess
import sys

import ROOT

PROCESSES = ["ggH", "bbH", "qqH", "VH", "WH", "WPlusH", "WMinusH", "ZH", "ggZH", "ttH", "tHq", "tHW"]

# Parameters shared by all cases that have the modes ggH, qqH and ttH
COMMON = {"ggH": "r_ggH", "bbH": "r_ggH", "qqH": "r_qqH", "ttH": "r_ttH", "tHq": "r_ttH", "tHW": "r_ttH"}
VH = {p: "r_VH" for p in ["VH", "WH", "WPlusH", "WMinusH", "ZH", "ggZH"]}
WH = {p: "r_WH" for p in ["WH", "WPlusH", "WMinusH"]}
ZH = {p: "r_ZH" for p in ["ZH", "ggZH"]}

# (name, physics options, parameters of interest, {process: parameter that scales it})
# Processes that are not listed must not be scaled by any parameter.
CASES = [
    ("default", [], "ggH,qqH,VH,ttH", {**COMMON, **VH}),
    ("vh", ["modes=ggH,qqH,VH,ttH"], "ggH,qqH,VH,ttH", {**COMMON, **VH}),
    ("wh_zh", ["modes=ggH,qqH,WH,ZH,ttH"], "ggH,qqH,WH,ZH,ttH", {**COMMON, **WH, **ZH}),
    ("wh", ["modes=WH"], "WH", WH),
    ("zh", ["modes=ZH"], "ZH", ZH),
    ("vh_wh", ["modes=VH,WH"], "VH,WH", {**VH, **WH}),
    ("vh_zh", ["modes=VH,ZH"], "VH,ZH", {**VH, **ZH}),
    ("ttH_as_ggH", ["ttH=ggH"], "ggH,qqH,VH", {**COMMON, **VH, "ttH": "r_ggH", "tHq": "r_ggH", "tHW": "r_ggH"}),
]


def write_card(name):
    n = len(PROCESSES)
    rows = [
        ["bin"] + ["ch1"] * (n + 1),
        ["process"] + [p + "_hbb" for p in PROCESSES] + ["bkg"],
        ["process"] + [str(i - n + 1) for i in range(n + 1)],
        ["rate"] + ["1"] * n + ["100"],
    ]
    with open(name, "w") as f:
        f.write("imax 1\njmax *\nkmax *\n---\nbin ch1\nobservation 100\n---\n")
        f.write("\n".join(" ".join(row) for row in rows) + "\n")


def scaling_parameters(w, process):
    """Names of the signal strengths that the yield of the process is proportional to"""
    n_exp = w.arg(f"n_exp_binch1_proc_{process}_hbb")
    names = []
    for var in w.allVars():
        if not var.GetName().startswith("r_"):
            continue
        var.setVal(2)
        if abs(n_exp.getVal() - 2) < 1e-9:
            names.append(var.GetName())
        var.setVal(1)
    return names


def check(name, options, modes, expected):
    out = f"floating_xs_higgs_{name}.root"
    cmd = ["text2workspace.py", "floating_xs_higgs.txt", "-o", out, "-m", "125", "-P", "HiggsAnalysis.CombinedLimit.PhysicsModel:floatingXSHiggs"]
    for option in options:
        cmd += ["--PO", option]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    pois = sorted(p.GetName() for p in w.set("POI"))
    if pois != sorted("r_" + m for m in modes.split(",")):
        errors.append(f"wrong parameters of interest: {pois}")
    for process in PROCESSES:
        nominal = w.arg(f"n_exp_binch1_proc_{process}_hbb").getVal()
        if abs(nominal - 1) > 1e-9:
            errors.append(f"{process} has a yield of {nominal}, expected 1")
        found = scaling_parameters(w, process)
        wanted = [expected[process]] if process in expected else []
        if found != wanted:
            errors.append(f"{process} is scaled by {found}, expected {wanted}")
    f.Close()
    return errors


def main():
    write_card("floating_xs_higgs.txt")
    failures = []
    for name, options, modes, expected in CASES:
        errors = check(name, options, modes, expected)
        print(f"{name:12s}: {'WRONG' if errors else 'OK'}")
        for error in errors:
            print("  " + error)
        if errors:
            failures.append(name)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
