#!/usr/bin/env python3
"""Tests for AsymPowMonotonic, the asymmetric log-normal behind the lnNm nuisance type.

Checks that AsymPowMonotonic
  - is 1 at theta = 0, kappaLow at theta = -1 and kappaHigh at theta = +1,
  - equals AsymPow for |theta| >= 0.5, and everywhere for a symmetric kappa,
  - agrees with an independent implementation of the interpolation,
  - is continuous with continuous first and second derivatives at theta = -0.5, 0 and +0.5,
  - is monotonic whenever kappaLow and kappaHigh lie on opposite sides of 1, including cases in which
    AsymPow is not, and has a single stationary point when they lie on the same side,
  - returns its constructor arguments from the accessors used by its codegen implementation,
  - can be built by the RooWorkspace factory from numeric kappas, as text2workspace does,
and that text2workspace turns exactly the asymmetric lnNm entries of data/ci/datacard_lnNm.txt into it.
"""

import math
import subprocess

import ROOT

ROOT.gROOT.SetBatch(True)

HALF_WIDTH = 0.5


def reference_log(theta, kappa_low, kappa_high):
    """Independent implementation of log(AsymPowMonotonic)."""
    slope_low, slope_high = -math.log(kappa_low), math.log(kappa_high)
    # the side with the smaller |slope| stays exact, the other one is bridged by a quintic
    if abs(slope_low) >= abs(slope_high):
        near, far, sign = slope_high, slope_low, -1.0
    else:
        near, far, sign = slope_low, slope_high, +1.0
    if theta * sign <= 0:
        return near * theta
    if abs(theta) >= HALF_WIDTH:
        return far * theta
    v = abs(theta) / HALF_WIDTH
    # value, slope and curvature of far * theta at |theta| = HALF_WIDTH, and of near * theta at 0
    return near * theta + sign * (far - near) * HALF_WIDTH * v**3 * (6.0 - 8.0 * v + 3.0 * v**2)


theta = ROOT.RooRealVar("theta", "theta", 0.0, -7.0, 7.0)


def make(kappa_low, kappa_high, name):
    k_low = ROOT.RooConstVar(name + "_kLow", "", kappa_low)
    k_high = ROOT.RooConstVar(name + "_kHigh", "", kappa_high)
    obj = ROOT.AsymPowMonotonic(name, "", k_low, k_high, theta)
    ref = ROOT.AsymPow(name + "_asympow", "", k_low, k_high, theta)
    return obj, ref, (k_low, k_high)  # keep the constants alive


def value(obj, t):
    theta.setVal(t)
    return obj.getVal()


failures = []


def check(condition, message):
    if not condition:
        failures.append(message)
        print("FAIL: " + message)


def slopes(obj, grid):
    logs = [math.log(value(obj, t)) for t in grid]
    return [(b - a) / (t1 - t0) for a, b, t0, t1 in zip(logs, logs[1:], grid, grid[1:])]


grid = [-3.0 + 6.0 * i / 6000 for i in range(6001)]

cases = {
    # |log(kappaLow) / log(kappaHigh)| beyond the ~6.76 at which AsymPow turns non-monotonic
    "low side much steeper": (0.7032, 1.0297, True),
    "high side much steeper": (1.0 / 1.0297, 1.0 / 0.7032, True),
    "anti-correlated, low side steeper": (1.42, 0.97, True),
    "anti-correlated, high side steeper": (1.03, 0.70, True),
    "one-sided, no effect for theta > 0": (0.9, 1.0, True),
    "one-sided, no effect for theta < 0": (1.0, 1.2, True),
    # milder asymmetry, where AsymPow is monotonic too
    "moderate asymmetry": (0.7768, 1.0578, False),
    "near-symmetric": (0.9, 1.0 / 0.9 + 1e-3, False),
}

for i, (label, (k_low, k_high, asympow_folds)) in enumerate(cases.items()):
    obj, ref, keep = make(k_low, k_high, f"case{i}")

    check(abs(value(obj, 0.0) - 1.0) < 1e-12, f"{label}: f(0) = {value(obj, 0.0)} != 1")
    check(abs(value(obj, -1.0) - k_low) < 1e-12, f"{label}: f(-1) = {value(obj, -1.0)} != kappaLow = {k_low}")
    check(abs(value(obj, +1.0) - k_high) < 1e-12, f"{label}: f(+1) = {value(obj, +1.0)} != kappaHigh = {k_high}")

    for t in (-3.0, -1.7, -0.5, 0.5, 1.7, 3.0):
        check(abs(value(obj, t) / value(ref, t) - 1.0) < 1e-12, f"{label}: differs from AsymPow at theta = {t}")

    for t in grid[::10]:
        check(abs(math.log(value(obj, t)) - reference_log(t, k_low, k_high)) < 1e-12, f"{label}: differs from the reference at theta = {t}")

    # one-sided finite differences of log(f) on either side of each join
    h = 1e-5
    for t0 in (-HALF_WIDTH, 0.0, HALF_WIDTH):
        lo = [math.log(value(obj, t0 - k * h)) for k in (0, 1, 2)]
        hi = [math.log(value(obj, t0 + k * h)) for k in (0, 1, 2)]
        d1_lo, d1_hi = (3 * lo[0] - 4 * lo[1] + lo[2]) / (2 * h), (-3 * hi[0] + 4 * hi[1] - hi[2]) / (2 * h)
        d2_lo, d2_hi = (lo[0] - 2 * lo[1] + lo[2]) / h**2, (hi[0] - 2 * hi[1] + hi[2]) / h**2
        check(abs(d1_lo - d1_hi) < 1e-6, f"{label}: first derivative jumps by {d1_hi - d1_lo:.3g} at theta = {t0}")
        check(abs(d2_lo - d2_hi) < 1e-3, f"{label}: second derivative jumps by {d2_hi - d2_lo:.3g} at theta = {t0}")

    direction = 1.0 if k_high >= 1.0 and k_low <= 1.0 else -1.0
    new_min = min(direction * s for s in slopes(obj, grid))
    old_min = min(direction * s for s in slopes(ref, grid))
    check(new_min >= 0.0, f"{label}: AsymPowMonotonic is not monotonic, min slope {new_min:.4g}")
    # make sure the hard cases really are hard, otherwise the check above would be vacuous
    check((old_min < 0.0) == asympow_folds, f"{label}: test case does not probe the intended regime (AsymPow min slope {old_min:.4g})")
    print(f"{label:<40} min d log(f)/d theta along the effect: AsymPow {old_min:+.4f}   AsymPowMonotonic {new_min:+.4f}")

# a symmetric kappa is a plain log-normal
for kappa in (1.05, 1.3, 0.8):
    obj, ref, keep = make(1.0 / kappa, kappa, f"sym{int(1000 * kappa)}")
    check(all(abs(value(obj, t) / value(ref, t) - 1.0) < 1e-12 for t in grid[::50]), f"symmetric kappa {kappa}: differs from AsymPow")

# both kappas on the same side of 1: the response necessarily turns around, but only once
obj, ref, keep = make(0.90, 0.95, "same_side")
signs = [s > 0 for s in slopes(obj, grid) if abs(s) > 1e-12]
turns = sum(a != b for a, b in zip(signs, signs[1:]))
check(turns == 1, f"kappas on the same side of 1: {turns} stationary points instead of 1")

# the accessors, used by the codegen implementation, return the constructor arguments
obj, ref, keep = make(0.7032, 1.0297, "accessors")
check(obj.kappaLow().GetName() == keep[0].GetName(), f"kappaLow() returns {obj.kappaLow().GetName()}")
check(obj.kappaHigh().GetName() == keep[1].GetName(), f"kappaHigh() returns {obj.kappaHigh().GetName()}")
check(obj.theta().GetName() == theta.GetName(), f"theta() returns {obj.theta().GetName()}")

# the factory route used by text2workspace, with numeric kappas
w = ROOT.RooWorkspace("w")
w.factory("theta_ws[0,-7,7]")
w.factory("AsymPowMonotonic::fac(0.7032, 1.0297, theta_ws)")
fac = w.function("fac")
check(fac is not None and fac.ClassName() == "AsymPowMonotonic", "the factory could not build an AsymPowMonotonic")
if fac:
    w.var("theta_ws").setVal(-1.0)
    check(abs(fac.getVal() - 0.7032) < 1e-12, "factory-built object has the wrong kappaLow")

# end to end: text2workspace on the CI datacard
subprocess.run(["text2workspace.py", "datacard_lnNm.txt", "-o", "datacard_lnNm.root"], check=True)
f = ROOT.TFile.Open("datacard_lnNm.root")
ws = f.Get("w")
built = sorted(o.GetName() for o in ws.allFunctions() if o.ClassName() == "AsymPowMonotonic")
expected = sorted(
    [
        "n_exp_shift_binch1_proc_sig_xs_sig",  # asymmetric lnNm
        "n_exp_shift_binch1_proc_bkg1_eff_bkg1",  # one-sided lnNm
        "n_exp_shift_binch1_proc_bkg2_norm_bkg2",  # lnN turned into lnNm by nuisance edit changepdf
    ]
)
# norm_bkg1 is a symmetric lnNm, which is identical to lnN and stays packed in ProcessNormalization
check(built == expected, f"text2workspace built AsymPowMonotonic objects {built}, expected {expected}")
for name in ("xs_sig", "eff_bkg1", "norm_bkg1", "norm_bkg2"):
    check(bool(ws.pdf(name + "_Pdf")), f"no gaussian constraint for {name}")

xs_sig = ws.var("xs_sig")
sig = ws.function("n_exp_binch1_proc_sig")
for t in (-1.0, -0.3, 0.0, 0.2, 0.35, 1.0):
    xs_sig.setVal(t)
    expect = 12.0 * math.exp(reference_log(t, 0.7032, 1.0297))
    check(abs(sig.getVal() / expect - 1.0) < 1e-12, f"signal yield at xs_sig = {t}: {sig.getVal()} instead of {expect}")

if failures:
    raise SystemExit(f"{len(failures)} check(s) failed")
print("All checks passed.")
