#!/usr/bin/env python3
"""Check the analytic integral of RooDoubleCBFast against numerical integration.

The shapes include tail exponents close to 1 (#1253) and large tail exponents,
for which (n/alpha)^n used to overflow and the integral was NaN. The ranges
include ones that lie entirely in one tail.
"""

import math

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)

RTOL = 1e-6

# label: mean, sigma, alpha1, n1, alpha2, n2
SHAPES = {
    "large n2": (124.754, 1.749, 1.000, 24.832, 1.907, 266.483),
    "large n1": (124.754, 1.749, 1.907, 266.483, 1.000, 24.832),
    "n2 near 1": (124.6, 3.162, 1.14, 4.331, 2.686, 1.001),
    "n1 near 1": (124.6, 3.162, 2.686, 1.001, 1.14, 4.331),
    "typical": (124.7, 2.376, 1.0, 10.59, 2.105, 20.0),
}
# the left_tail and right_tail ranges lie entirely in one tail for all the shapes above
RANGES = {"full": (100.0, 180.0), "left_tail": (100.0, 115.0), "right_tail": (135.0, 180.0)}

# The tail-only integrals are small: the default absolute precision of numerical integration (1e-7) is not enough
numint = ROOT.RooNumIntConfig(ROOT.RooAbsReal.defaultIntegratorConfig())
numint.setEpsAbs(1e-15)
numint.setEpsRel(1e-10)

x = ROOT.RooRealVar("x", "", 100.0, 180.0)
for name, (low, high) in RANGES.items():
    x.setRange(name, low, high)

failures = []
for label, values in SHAPES.items():
    pars = [ROOT.RooRealVar(name, "", value) for name, value in zip(("mean", "sigma", "alpha1", "n1", "alpha2", "n2"), values)]
    pdf = ROOT.RooDoubleCBFast("dcb", "", x, *pars)
    pdf.setIntegratorConfig(numint)
    for name in RANGES:
        pdf.forceNumInt(False)
        analytic = pdf.createIntegral(ROOT.RooArgSet(x), ROOT.RooFit.Range(name)).getVal()
        pdf.forceNumInt(True)
        numeric = pdf.createIntegral(ROOT.RooArgSet(x), ROOT.RooFit.Range(name)).getVal()
        ok = math.isfinite(analytic) and numeric > 0 and abs(analytic / numeric - 1) < RTOL
        print(f"{label:10s} {name:10s} analytic {analytic:.10g}  numeric {numeric:.10g}  {'OK' if ok else 'FAIL'}")
        if not ok:
            failures.append(f"{label}, {name}")

if failures:
    raise SystemExit("Analytic and numeric integrals differ for: " + "; ".join(failures))
print("All checks passed.")
