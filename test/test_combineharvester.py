#!/usr/bin/env python3
"""Check that the CombineHarvester python interface can parse, modify and write a datacard."""

import os
import sys
import tempfile

import HiggsAnalysis.CombinedLimit.CombineHarvester.ch as ch

card = sys.argv[1]

cb = ch.CombineHarvester()
cb.SetVerbosity(0)
cb.ParseDatacard(card, "")

assert set(cb.bin_set()) == {"htt_tt_9_13TeV"}
assert set(cb.cp().signals().process_set()) == {"ggH", "bbH"}
assert set(cb.cp().backgrounds().process_set()) == {"ZL", "TTT", "VVT", "ZTT", "jetFakes"}
assert abs(cb.GetObservedRate() - 3416.0) < 1e-6
bkg_rate = cb.cp().backgrounds().GetRate()
# The sum of the rate line, as in combine, not of the shape integrals (3608.6656)
assert abs(bkg_rate - 3608.6693) < 1e-3, bkg_rate

# Add a systematic with the python-only AddSyst implementation
cb.cp().signals().AddSyst(cb, "test_syst", "lnN", ch.SystMap()(1.05))
assert "test_syst" in cb.syst_name_set()


def nuisance_names(card_file):
    types = {"lnN", "lnU", "shape", "shapeN", "shapeN2", "shapeU", "param", "gmN"}
    names = []
    with open(card_file) as f:
        for words in (line.split() for line in f):
            if len(words) > 1 and words[1] in types and words[0] not in names:
                names.append(words[0])
    return names


# Round trip through the datacard writer
with tempfile.TemporaryDirectory() as tmp:
    out_card = os.path.join(tmp, "card.txt")
    cb.WriteDatacard(out_card, os.path.join(tmp, "shapes.root"))
    cb2 = ch.CombineHarvester()
    cb2.SetVerbosity(0)
    cb2.ParseDatacard(out_card, "")
    assert abs(cb2.cp().backgrounds().GetRate() - bkg_rate) < 1e-6 * bkg_rate
    assert set(cb2.syst_name_set()) == set(cb.syst_name_set())
    # The nuisance lines keep the order of the input datacard, followed by the
    # ones added in CombineHarvester
    assert nuisance_names(out_card) == nuisance_names(card) + ["test_syst"], nuisance_names(out_card)

# extArg lines are written for the objects the written model depends on, in
# the order of the input datacard
EXT_ARG_CARD = """imax 2 jmax 1 kmax 0
---
bin a b
observation 10 10
---
bin a a b b
process sig bkg sig bkg
process 0 1 0 1
rate 1 5 1 5
---
y extArg 2 [0,4]
x extArg 1 [0,2]
unused extArg 3 [0,5]
nb rateParam b bkg @0*@1 x,y
na rateParam a bkg 2*@0 y
"""


def ext_args(card_file):
    with open(card_file) as f:
        return [w[0] for w in (line.split() for line in f) if len(w) > 1 and w[1] == "extArg"]


with tempfile.TemporaryDirectory() as tmp:
    in_card = os.path.join(tmp, "ext_arg.txt")
    with open(in_card, "w") as f:
        f.write(EXT_ARG_CARD)
    cb3 = ch.CombineHarvester()
    cb3.SetVerbosity(0)
    cb3.ParseDatacard(in_card, "")
    cb3.WriteDatacard(os.path.join(tmp, "all.txt"), os.path.join(tmp, "all.root"))
    assert ext_args(os.path.join(tmp, "all.txt")) == ["y", "x"], ext_args(os.path.join(tmp, "all.txt"))
    cb3.cp().bin(["a"]).WriteDatacard(os.path.join(tmp, "a.txt"), os.path.join(tmp, "a.root"))
    assert ext_args(os.path.join(tmp, "a.txt")) == ["y"], ext_args(os.path.join(tmp, "a.txt"))

# The nuisance lines are written in the order of the input datacard, also
# when it isn't alphabetical and has param lines between the others
ORDER_CARD = """imax 1 jmax 1 kmax *
---
bin a
observation 10
---
bin a a
process sig bkg
process 0 1
rate 1 5
---
zeta lnN 1.1 -
alpha lnN - 1.2
mu_bkg param 0 1
beta lnN 1.05 1.05
"""

with tempfile.TemporaryDirectory() as tmp:
    in_card = os.path.join(tmp, "order.txt")
    with open(in_card, "w") as f:
        f.write(ORDER_CARD)
    cb4 = ch.CombineHarvester()
    cb4.SetVerbosity(0)
    cb4.ParseDatacard(in_card, "")
    out_card = os.path.join(tmp, "out.txt")
    cb4.WriteDatacard(out_card, os.path.join(tmp, "out.root"))
    assert nuisance_names(out_card) == ["zeta", "alpha", "mu_bkg", "beta"], nuisance_names(out_card)

print("All checks passed")
