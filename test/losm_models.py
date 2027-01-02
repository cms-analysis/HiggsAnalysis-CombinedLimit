#!/usr/bin/env python3
"""Check the RooScaleLOSM classes and the physics models that use them.

Each class is imported into a workspace, which clones it without a new name,
and read back from a file. Then text2workspace.py runs on a counting datacard
for each model. The values are compared with the leading-order amplitudes
calculated here, for several values of the couplings."""

import cmath
import math
import os
import subprocess
import sys

import ROOT

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MASS = 125
CHANNELS = ["hgg", "hww", "hzz", "hbb", "htt"]
PROCESSES = ["ggH", "ttH", "qqH", "WH", "ZH"]
RATES = {(c, p): 1 + 0.5 * i for i, (c, p) in enumerate((c, p) for c in CHANNELS for p in PROCESSES)}

# Models in HiggsCouplingsLOSM.py and their parameters
MODELS = {
    "cVcF": ("CV", "CF"),
    "cVcFxG": ("CV", "CF", "XG"),
    "cFxG": ("CF", "XG"),
}
# Values of CV, CF and XG. The first ones are where the models start, which is the SM
POINTS = [(1, 1, 0), (1, 0.7, 0), (0.8, 1.2, 0), (0.9, -1, 0), (1, 1, 2), (1.1, -0.6, -1.5)]


def read_table(name):
    """Return the row for the mass MASS"""
    with open(os.path.join(REPO, "data/lhc-hxswg", name)) as f:
        for line in f.readlines()[1:]:
            row = [float(x) for x in line.split()]
            if row and row[0] == MASS:
                return row
    raise RuntimeError(f"no mass {MASS} in {name}")


MB = read_table("running_constants.txt")[2]


def amplitude(spin, m):
    """Amplitude of a loop with a particle of mass m. asin is complex above the threshold."""
    tau = (MASS / (2 * m)) ** 2
    f = cmath.asin(math.sqrt(tau)) ** 2
    if spin == 1:
        return -(2 * tau**2 + 3 * tau + 3 * (2 * tau - 1) * f) / tau**2
    return 2 * (tau + (tau - 1) * f) / tau**2


def scale_photons(ct, cW, cb, x=0):
    """Width of H to two photons relative to the SM: 3 colors times the charge squared for the quarks"""
    top, bottom, W = 4 / 3 * amplitude(0.5, 172.5), 1 / 3 * amplitude(0.5, MB), amplitude(1, 80.398)
    return abs(ct * top + cb * bottom + cW * W + x) ** 2 / abs(top + bottom + W) ** 2


def scale_gluons(ct, cb, x=0):
    """Width of H to two gluons relative to the SM"""
    top, bottom = amplitude(0.5, 172.5), amplitude(0.5, MB)
    return abs(ct * top + cb * bottom + x) ** 2 / abs(top + bottom) ** 2


def check_classes():
    """Return the problems for each class"""
    classes = {
        "RooScaleHGamGamLOSM": (["ct", "cW", "mb", "cb"], lambda v: scale_photons(v["ct"], v["cW"], v["cb"])),
        "RooScaleHGluGluLOSM": (["ct", "mb", "cb"], lambda v: scale_gluons(v["ct"], v["cb"])),
        "RooScaleHGamGamLOSMPlusX": (["ct", "cW", "mb", "cb", "x"], lambda v: scale_photons(v["ct"], v["cW"], v["cb"], v["x"])),
        "RooScaleHGluGluLOSMPlusX": (["ct", "mb", "cb", "x"], lambda v: scale_gluons(v["ct"], v["cb"], v["x"])),
    }
    start = {"mH": MASS, "ct": 1, "cW": 1, "mb": MB, "cb": 1, "x": 0}
    results = {}
    for name, (arguments, formula) in classes.items():
        errors = results[name] = []
        variables = {v: ROOT.RooRealVar(v, v, value, -200, 200) for v, value in start.items()}
        original = getattr(ROOT, name)("scale", "title", variables["mH"], *[variables[a] for a in arguments])
        if original.clone("other").GetName() != "other":
            errors.append("clone() does not use the new name")
        w = ROOT.RooWorkspace("w")
        try:
            getattr(w, "import")(original)
        except Exception as e:
            errors.append(f"import into the workspace failed: {e}")
            continue
        w.writeToFile(f"losm_models_{name}.root")
        f = ROOT.TFile.Open(f"losm_models_{name}.root")
        w = f.Get("w")
        for values in [{}, {"ct": 0.7}, {"ct": -1, "cb": 1.3}, {"cb": 0, "cW": 0.8}, {"ct": 0.9, "x": 1.5}]:
            values = {k: v for k, v in {**start, **values}.items() if k in ["mH", *arguments]}
            for k, v in values.items():
                w.var(k).setVal(v)
            found, expected = w.function("scale").getVal(), formula(values)
            if not math.isclose(found, expected, rel_tol=1e-9):
                errors.append(f"value is {found}, expected {expected} for {values}")
        f.Close()
    return results


def write_card(name):
    columns = [(c, p, i - len(PROCESSES) + 1, RATES[c, p]) for c in CHANNELS for i, p in enumerate(PROCESSES)]
    columns += [(c, "bkg", 1, 100) for c in CHANNELS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write(" ".join(["bin", *CHANNELS]) + "\nobservation" + " 100" * len(CHANNELS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def scalings(CV, CF, XG):
    """Scaling of each production and decay, relative to the SM"""
    br = dict(zip(["hbb", "htt", "hmm", "hcc", "hss", "htoptop", "hgluglu", "hgg", "hzg", "hww", "hzz"], read_table("sm/br/BR4.txt")[1:]))
    widths = {d: CV**2 if d in ["hww", "hzz", "hzg"] else CF**2 for d in br}
    widths["hgg"] = scale_photons(CF, CV, CF, XG)
    total = sum(br[d] * widths[d] for d in br)
    return {(c, p): (CF if p in ["ggH", "ttH"] else CV) ** 2 * widths[c] / total for c in CHANNELS for p in PROCESSES}


def check_model(model, parameters, env):
    """Return the problems with the yields of a model"""
    out = f"losm_models_{model}.root"
    cmd = ["text2workspace.py", "losm_models.txt", "-o", out, "-m", str(MASS), "-P", "HiggsAnalysis.CombinedLimit.HiggsCouplingsLOSM:" + model]
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []
    for i, point in enumerate(POINTS):
        values = dict(zip(["CV", "CF", "XG"], point))
        values = {k: v if k in parameters else float(k == "CV") for k, v in values.items()}
        for name in parameters:
            if i == 0 and w.var(name).getVal() != values[name]:
                errors.append(f"{name} starts at {w.var(name).getVal()}, expected {values[name]}")
            w.var(name).setVal(values[name])
        for (c, p), scale in scalings(**values).items():
            found, expected = w.arg(f"n_exp_bin{c}_proc_{p}").getVal(), RATES[c, p] * scale
            if not math.isclose(found, expected, rel_tol=1e-6):
                errors.append(f"yield of {p} in {c} is {found}, expected {expected} for {values}")
    f.Close()
    return errors


def main():
    results = check_classes()

    # These models look for the data files in CMSSW_BASE, so give them one that leads to this repository
    os.makedirs("losm_models_cmssw/src/HiggsAnalysis", exist_ok=True)
    link = "losm_models_cmssw/src/HiggsAnalysis/CombinedLimit"
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(REPO, link)
    env = {**os.environ, "CMSSW_BASE": os.path.abspath("losm_models_cmssw")}
    write_card("losm_models.txt")
    for model, parameters in MODELS.items():
        results[model] = check_model(model, parameters, env)

    for name, errors in results.items():
        print(f"{name}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
    failures = [name for name, errors in results.items() if errors]
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
