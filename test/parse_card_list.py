#!/usr/bin/env python3
"""parseCard must read the same card from a list of lines as from a file."""

import io
from optparse import OptionParser

from HiggsAnalysis.CombinedLimit.DatacardParser import addDatacardParserOptions, parseCard

CARD = """imax 1
jmax 1
kmax 2
bin a
observation 10
bin a a
process sig bkg
process 0 1
rate 1 10
lumi lnN 1.1 1.2
bkg_norm lnN - 1.3
"""

parser = OptionParser()
addDatacardParserOptions(parser)
options, _ = parser.parse_args([])

expected = vars(parseCard(io.StringIO(CARD), options))
assert [syst[0] for syst in expected["systs"]] == ["lumi", "bkg_norm"], expected["systs"]
for lines in CARD.splitlines(), CARD.splitlines(keepends=True):
    assert vars(parseCard(lines, options)) == expected, lines

# The line number in an error message counts from the start of the card
try:
    parseCard(CARD.replace("bkg_norm lnN", "bkg_norm wrong").splitlines(), options)
except RuntimeError as error:
    assert str(error) == "Error reading line 11: Unsupported pdf wrong", error
else:
    raise AssertionError("the card with a wrong pdf was accepted")
