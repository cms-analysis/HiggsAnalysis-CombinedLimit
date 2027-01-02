#!/usr/bin/env python3
"""Check the yields of some kappa models after reading the workspace from the file.

It writes a counting datacard to the current directory and runs
text2workspace.py on it for each model. The yield of each process must then be
the nominal one times the scaling calculated here from the tables in
data/lhc-hxswg, for several values of the parameters."""

import math
import os
import subprocess
import sys

import ROOT

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../data/lhc-hxswg")
CHANNELS = ["hww", "hzz", "hgg", "hzg", "hbb", "htt"]
PROCESSES = ["ggH", "qqH", "WH", "ZH", "ttH", "ggZH", "tHq", "tHW"]
RATES = {(c, p): 1 + 0.5 * i for i, (c, p) in enumerate((c, p) for c in CHANNELS for p in PROCESSES)}
MASS = 125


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


def production_scalings(k):
    W, Z, t, b = k["W"], k["Z"], k["t"], k["b"]
    ggh = read_table("couplings/ggH_13TeV.txt")
    ggzh = read_table("couplings/ggZH_13TeV.txt")
    return {
        # the charm quark in the ggH loop scales like the top quark in all of these models
        "ggH": scale(zip(ggh, [t, b, t, t, b, t], [t, b, b, t, t, t])),
        "qqH": scale([(1, W, W), (read_table("couplings/R_VBF_13TeV.txt")[0], Z, Z)]),
        "WH": W**2,
        "ZH": Z**2,
        "ttH": t**2,
        "ggZH": scale(zip(ggzh, [t, b, Z, t, t, b], [t, b, Z, b, Z, Z])),
        "tHq": scale([(2.633, t, t), (3.578, W, W), (-5.211, t, W)]),
        "tHW": scale([(2.909, t, t), (2.310, W, W), (-4.220, t, W)]),
    }


def decay_scalings(k):
    """Branching ratios relative to the SM"""
    W, Z, t, b, c, tau, mu = (k[x] for x in ("W", "Z", "t", "b", "c", "tau", "mu"))
    loop = ([t, b, W, t, t, b, tau, t, b, tau], [t, b, W, b, W, W, tau, tau, tau, W])
    gluon = read_table("couplings/Gamma_Hgluongluon.txt")
    widths = {
        "hbb": b**2,
        "htt": tau**2,
        "hmm": mu**2,
        "hcc": c**2,
        "hss": b**2,
        "hgluglu": gluon[1] * t**2 + gluon[2] * b**2 + gluon[3] * t * b,
        "hgg": scale(zip(read_table("couplings/Gamma_Hgammagamma.txt")[1:], *loop)),
        "hzg": scale(zip(read_table("couplings/Gamma_HZgamma.txt")[1:], *loop)),
        "hww": W**2,
        "hzz": Z**2,
    }
    columns = ["hbb", "htt", "hmm", "hcc", "hss", "htoptop", "hgluglu", "hgg", "hzg", "hww", "hzz"]
    br = dict(zip(columns, read_table("sm/br/BR4.txt")))
    total = sum(br[d] * widths[d] for d in widths) / sum(br[d] for d in widths)
    return {d: widths[d] / total for d in widths}


def k1(v):
    return dict(W=v["kappa_W"], Z=v["kappa_Z"], t=v["kappa_t"], b=v["kappa_b"], c=v["kappa_t"], tau=v["kappa_tau"], mu=v["kappa_mu"])


def k4(v):
    return dict(W=v["kappa_V"], Z=v["kappa_V"], t=v["kappa_t"], b=v["kappa_b"], c=v["kappa_c"], tau=v["kappa_tau"], mu=v["kappa_tau"])


def kvkf(v):
    return dict(W=v["kappa_V"], Z=v["kappa_V"], t=v["kappa_F"], b=v["kappa_F"], c=v["kappa_F"], tau=v["kappa_F"], mu=v["kappa_F"])


KVKF_POINTS = [{"kappa_V": v, "kappa_F": f} for v, f in [(1, 1), (1, 0.7), (0.8, 1), (1.1, -0.9)]]

# (model, function returning the coupling modifiers, values of the parameters)
CASES = [
    (
        "LHCHCGModels:K1",
        k1,
        [
            dict(kappa_W=1, kappa_Z=1, kappa_t=1, kappa_b=1, kappa_tau=1, kappa_mu=1),
            dict(kappa_W=0.9, kappa_Z=1.1, kappa_t=0.8, kappa_b=1.2, kappa_tau=0.7, kappa_mu=1.3),
        ],
    ),
    ("LHCHCGModels:K3", kvkf, KVKF_POINTS),
    (
        "SingleTopModels:K4",
        k4,
        [
            dict(kappa_V=1, kappa_t=1, kappa_b=1, kappa_c=1, kappa_tau=1),
            dict(kappa_V=0.9, kappa_t=-0.8, kappa_b=1.2, kappa_c=1.1, kappa_tau=0.7),
        ],
    ),
    ("TrilinearCouplingModels:trilinearHiggskVkF", kvkf, KVKF_POINTS),
]


def write_card(name):
    columns = [(c + "_13TeV", p, i - len(PROCESSES) + 1, RATES[c, p]) for c in CHANNELS for i, p in enumerate(PROCESSES)]
    columns += [(c + "_13TeV", "bkg", 1, 100) for c in CHANNELS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write(" ".join(["bin"] + [c + "_13TeV" for c in CHANNELS]) + "\nobservation" + " 100" * len(CHANNELS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check(model, couplings, points):
    out = f"kappa_models_{model.split(':')[1]}.root"
    cmd = ["text2workspace.py", "kappa_models.txt", "-o", out, "-m", str(MASS), "-P", "HiggsAnalysis.CombinedLimit." + model]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    for values in points:
        for name, value in values.items():
            w.var(name).setVal(value)
        production = production_scalings(couplings(values))
        decay = decay_scalings(couplings(values))
        for (c, p), rate in RATES.items():
            expected = rate * production[p] * decay[c]
            found = w.arg(f"n_exp_bin{c}_13TeV_proc_{p}").getVal()
            if not math.isclose(found, expected, rel_tol=1e-6):
                errors.append(f"yield of {p} in {c} is {found}, expected {expected} for {values}")
    f.Close()
    return errors


def main():
    write_card("kappa_models.txt")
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
