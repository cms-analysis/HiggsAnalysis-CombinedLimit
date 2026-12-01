#!/usr/bin/env python3
"""Test the integral of a RooParametricShapeBinPdf over its observable, for the
example of the documentation (an exponential in three irregular bins):
  - RooRealIntegral uses the analytic integral of the class, not a numeric
    integration of the step function (x also reaches the pdf through the
    wrapped pdf, which by itself makes RooRealIntegral integrate numerically)
  - the integral is the sum of the bin integrals, also when the range of x
    extends beyond the bins, and the bin-weighted sum over a partial range
  - the normalised pdf summed over the bins is 1
  - the same holds for a copy of the pdf (import into a workspace)
"""

import math
from array import array

import ROOT

EDGES = [0.0, 10.0, 35.0, 100.0]


def bin_integrals(slope):
    return [(math.exp(slope * hi) - math.exp(slope * lo)) / slope for lo, hi in zip(EDGES[:-1], EDGES[1:])]


def expected_integral(slope, lo, hi):
    """Integral of the step function over [lo, hi]."""
    total = 0.0
    for (blo, bhi), integral in zip(zip(EDGES[:-1], EDGES[1:]), bin_integrals(slope)):
        overlap = min(bhi, hi) - max(blo, lo)
        if overlap > 0:
            total += integral * overlap / (bhi - blo)
    return total


def check(pdf, x, slope, label):
    obs = ROOT.RooArgSet(x)
    integral = pdf.createIntegral(obs)
    analytic = [v.GetName() for v in integral.anaIntVars()]
    assert analytic == [x.GetName()], f"{label}: integral over x is not analytic (analytic over {analytic})"
    full = expected_integral(slope, x.getMin(), x.getMax())
    assert math.isclose(integral.getVal(), full, rel_tol=1e-9), f"{label}: integral {integral.getVal()} != sum of bins {full}"

    x.setRange("partial", 20.0, 50.0)
    partial = pdf.createIntegral(obs, ROOT.RooFit.Range("partial")).getVal()
    want = expected_integral(slope, 20.0, 50.0)
    assert math.isclose(partial, want, rel_tol=1e-9), f"{label}: partial-range integral {partial} != {want}"

    norm = 0.0
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        x.setVal(0.5 * (lo + hi))
        norm += pdf.getVal(obs) * (hi - lo)
    assert math.isclose(norm, 1.0, rel_tol=1e-9), f"{label}: normalised pdf sums to {norm} over the bins"


binning = ROOT.TH1D("binning", "", len(EDGES) - 1, array("d", EDGES))
for x_max in (100.0, 150.0):  # x range equal to the bins, and extending beyond them
    x = ROOT.RooRealVar("x", "x", 0.0, x_max)
    slope = ROOT.RooRealVar("slope", "slope", -0.05, -1.0, 0.0)
    expo = ROOT.RooExponential("expo", "expo", x, slope)
    pars = ROOT.RooArgList(slope)
    pdf = ROOT.RooParametricShapeBinPdf("pdf", "pdf", expo, x, pars, binning)

    check(pdf, x, slope.getVal(), f"x in [0, {x_max:g}]")
    slope.setVal(-0.02)
    check(pdf, x, slope.getVal(), f"x in [0, {x_max:g}], new slope")

    ws = ROOT.RooWorkspace("ws")
    getattr(ws, "import")(pdf)  # Import() only exists from ROOT 6.26
    check(ws.pdf("pdf"), ws.var("x"), ws.var("slope").getVal(), f"x in [0, {x_max:g}], copy")

print("All checks passed.")
