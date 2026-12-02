#!/usr/bin/env python3
"""Test the integral of a RooParametricShapeBinPdf over its observable, for the
example of the documentation (an exponential in three irregular bins):
  - RooRealIntegral uses the analytic integral of the class, not a numeric
    integration of the step function (x also reaches the pdf through the
    wrapped pdf, which by itself makes RooRealIntegral integrate numerically)
  - the integral is the sum of the bin integrals, also when the range of x
    extends beyond the bins, and the bin-weighted sum over a partial range
  - the normalised pdf summed over the bins is 1, and the pdf is zero outside them
  - the same holds for a copy of the pdf (import into a workspace)
  - a bin with a negative integral counts as zero, in evaluate() and in the integral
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

    if x.getMax() > EDGES[-1]:
        x.setVal(0.5 * (EDGES[-1] + x.getMax()))
        assert pdf.getVal(obs) == 0.0, f"{label}: pdf is {pdf.getVal(obs)} outside the bins"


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

# x taken from another workspace, without the per-bin ranges of the pdf (as when
# combining workspaces): the ranges are created when first needed
ws = ROOT.RooWorkspace("ws_combined")
getattr(ws, "import")(ROOT.RooRealVar("x", "x", 0.0, 100.0))
x = ROOT.RooRealVar("x", "x", 0.0, 100.0)
slope = ROOT.RooRealVar("slope", "slope", -0.05, -1.0, 0.0)
expo = ROOT.RooExponential("expo", "expo", x, slope)
pdf = ROOT.RooParametricShapeBinPdf("pdf", "pdf", expo, x, ROOT.RooArgList(slope), binning)
getattr(ws, "import")(pdf, ROOT.RooFit.RecycleConflictNodes())
assert not ws.var("x").hasRange("pdf_x_range_bin0"), "workspace x should not have the bin ranges yet"
check(ws.pdf("pdf"), ws.var("x"), ws.var("slope").getVal(), "x from another workspace")

# A wrapped function with a negative bin integral: x - 8 integrates to -30 over [0, 10]
x = ROOT.RooRealVar("x", "x", 0.0, 100.0)
c0 = ROOT.RooRealVar("c0", "c0", -8.0)
c1 = ROOT.RooRealVar("c1", "c1", 1.0)
line = ROOT.RooPolyVar("line", "line", x, ROOT.RooArgList(c0, c1))
pdf = ROOT.RooParametricShapeBinPdf("pdf_line", "pdf_line", line, x, ROOT.RooArgList(c0, c1), binning)
obs = ROOT.RooArgSet(x)
x.setVal(5.0)
assert pdf.getVal() == 0.0, f"negative bin: evaluate() gives {pdf.getVal()}"
clipped = sum(max((hi * hi - lo * lo) / 2 - 8 * (hi - lo), 0.0) for lo, hi in zip(EDGES[:-1], EDGES[1:]))
integral = pdf.createIntegral(obs).getVal()
assert math.isclose(integral, clipped, rel_tol=1e-9), f"negative bin: integral {integral} != clipped sum of bins {clipped}"
norm = 0.0
for lo, hi in zip(EDGES[:-1], EDGES[1:]):
    x.setVal(0.5 * (lo + hi))
    norm += pdf.getVal(obs) * (hi - lo)
assert math.isclose(norm, 1.0, rel_tol=1e-9), f"negative bin: normalised pdf sums to {norm} over the bins"

print("All checks passed.")
