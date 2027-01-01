#!/usr/bin/env python3
"""Check the values that "nuisance edit add ... addq" and "nuisance edit merge"
give when they add two uncertainties in quadrature.

The two values of an asymmetric uncertainty are added separately, and each of
them can be above, below or exactly 1."""

import io
import sys
from optparse import OptionParser

from HiggsAnalysis.CombinedLimit.DatacardParser import addDatacardParserOptions, parseCard

CARD = """imax 1
jmax 1
kmax *
---
bin         ch1
observation 10
---
bin         ch1  ch1
process     sig  bkg
process     0    1
rate        1    10
---
first  {pdf} 1.05 {first}
second {pdf} 1.05 {second}
---
{edit}
"""

EDITS = {
    "addq": "nuisance edit add bkg ch1 first {pdf} {second} addq",
    "merge": "nuisance edit merge bkg ch1 first second",
}

# the two values, and the expected sum or None if they go in different directions
UP = 1.228423  # 1.1 and 1.2: exp(sqrt(log(1.1)^2 + log(1.2)^2))
DOWN = 0.810118  # 0.9 and 1/1.2: exp(-sqrt(log(0.9)^2 + log(1.2)^2))
CASES = [
    # one of the values has no effect on one side
    ("1.0/1.1", "1.2", [1 / 1.2, UP]),
    ("0.9/1.0", "1.2", [DOWN, 1.2]),
    ("1.2", "0.9/1.0", [DOWN, 1.2]),
    ("1.1/1.0", "1.0/1.2", [1.1, 1.2]),
    ("1.1/1.0", "1.2", None),
    ("1.0/1.1", "0.9/1.0", [0.9, 1.1]),
    ("0.9/1.0", "1.0/1.1", [0.9, 1.1]),
    ("1.0/1.0", "0.9/1.1", [0.9, 1.1]),
    ("0.9/1.1", "1.0/1.0", [0.9, 1.1]),
    ("1.0/1.0", "1.1/0.9", [1.1, 0.9]),
    ("1.0/1.0", "1.2", [1 / 1.2, 1.2]),
    ("1.0/1.0", "0.8", [1 / 0.8, 0.8]),
    ("1.0/1.0", "1.0/1.0", [1.0, 1.0]),
    # both values have an effect on both sides
    ("1.1", "1.2", UP),
    ("0.9/1.1", "1.2", [DOWN, UP]),
    ("1.1", "0.9", None),
    ("0.9/1.1", "1.1/0.9", None),
]


def get_values(card):
    """Return the values that each nuisance of the card has for bkg."""
    parser = OptionParser()
    addDatacardParserOptions(parser)
    options, _ = parser.parse_args([])
    datacard = parseCard(io.StringIO(card), options)
    return {syst[0]: syst[4]["ch1"]["bkg"] for syst in datacard.systs}


def is_close(found, expected):
    if isinstance(expected, list):
        return isinstance(found, list) and len(found) == len(expected) and all(is_close(x, y) for x, y in zip(found, expected))
    return isinstance(found, float) and abs(found - expected) < 1e-5


def main():
    failures = []
    for pdf in ["lnN", "lnU"]:
        for edit_name, edit in EDITS.items():
            for first, second, expected in CASES:
                card = CARD.format(pdf=pdf, first=first, second=second, edit=edit.format(pdf=pdf, second=second))
                try:
                    values = get_values(card)
                    found = values["first"]
                    ok = expected is not None and is_close(found, expected)
                    if edit_name == "merge":
                        ok = ok and values["second"] == 0
                except RuntimeError as e:
                    found = str(e)
                    ok = expected is None and "go in different directions" in found
                name = f"{pdf} {edit_name} {first} and {second}"
                print(f"{name:30s}: {'OK' if ok else 'WRONG'}, expected {expected or 'an error'}, found {found}")
                if not ok:
                    failures.append(name)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
