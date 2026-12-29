#!/usr/bin/env python3
"""Check that combineCards.py only combines cards that agree on the mean and
sigma of a shared param nuisance, and stops with a clear error otherwise.

It writes the datacards to the working directory and runs combineCards.py on them."""

import subprocess
import sys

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
alpha param {prior}
"""

# (name, prior in the first card, prior in the second card, do they agree?)
CASES = [
    ("same", "0 1", "0 1", True),
    ("same_other_format", "0 1", "0.0 1.0", True),
    ("same_asymmetric", "0 -1/+2", "0 -1.0/+2.0", True),
    ("same_with_range", "0 1 [0,7]", "0 1 [0,7]", True),
    ("sigma", "0 1", "0 5", False),
    ("sigma_swapped", "0 5", "0 1", False),
    ("mean", "0 1", "3 1", False),
    ("asymmetric_down", "0 -1/+2", "0 -3/+2", False),
    ("asymmetric_up", "0 -1/+2", "0 -1/+3", False),
    ("symmetric_asymmetric", "0 1", "0 -1/+2", False),
    ("asymmetric_symmetric", "0 -1/+2", "0 1", False),
]


def main():
    failures = []
    for name, first, second, agree in CASES:
        cards = []
        for i, prior in enumerate([first, second]):
            cards.append(f"combine_cards_param_{name}_{i}.txt")
            with open(cards[-1], "w") as f:
                f.write(CARD.format(prior=prior))
        res = subprocess.run(["combineCards.py"] + cards, capture_output=True, text=True)
        if agree:
            params = [line.split() for line in res.stdout.splitlines() if line.startswith("alpha")]
            ok = res.returncode == 0 and params == [["alpha", "param"] + first.split()]
        else:
            ok = res.returncode != 0 and f"Parameter uncertainty alpha mismatch between cards, {first} != {second}" in res.stderr
        print(f"{name:22s} expected {'success' if agree else 'failure'}: {'OK' if ok else 'WRONG'}")
        if not ok:
            failures.append(name)
            sys.stdout.write(res.stdout + res.stderr)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
