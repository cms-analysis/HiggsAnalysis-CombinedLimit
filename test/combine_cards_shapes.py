#!/usr/bin/env python3
"""Check that combineCards.py keeps the shapes that text2workspace.py uses for
each process when the shapes lines of a card have overlapping wildcards.

It writes the input histograms and datacards to the working directory, and
compares the yields in the workspaces of the original and the combined cards."""

import subprocess
import sys

import ROOT

# Each shapes line reads the histograms of its own directory in combine_cards_shapes.root
CARD_A = """imax 3
jmax 1
kmax 1
---
shapes *    star  combine_cards_shapes.root channel/$PROCESS      channel/$PROCESS_$SYSTEMATIC
shapes sig  named combine_cards_shapes.root named/$CHANNEL_$PROCESS named/$CHANNEL_$PROCESS_$SYSTEMATIC
shapes bkg  *     combine_cards_shapes.root process/$PROCESS      process/$PROCESS_$SYSTEMATIC
shapes *    *     combine_cards_shapes.root any/$PROCESS          any/$PROCESS_$SYSTEMATIC
---
bin         star named none
observation -1   -1    -1
---
bin         star star named named none none
process     sig  bkg  sig   bkg   sig  bkg
process     0    1    0     1     0    1
rate        -1   -1   -1    -1    -1   -1
---
alpha shape 1    1    1     1     1    1
"""

CARD_B = """imax 1
jmax 1
kmax 1
---
shapes *        only combine_cards_shapes.root channel/$PROCESS channel/$PROCESS_$SYSTEMATIC
shapes data_obs *    combine_cards_shapes.root process/$PROCESS
---
bin         only
observation -1
---
bin         only only
process     sig  bkg
process     0    1
rate        -1   -1
---
alpha shape 1    1
"""

# directory, prefix of the histogram names, yields of sig, bkg and data_obs, and relative size of the systematic
HISTOGRAMS = [
    ("channel", "", (5, 100, 105), 0.1),
    ("named", "named_", (6, 60, 66), 0.2),
    ("process", "", (7, 50, 57), 0.3),
    ("any", "", (8, 80, 88), 0.4),
]

# name, arguments of combineCards.py, and for each channel of the combined card the original card and channel
CASES = [
    ("one", ["combine_cards_shapes_a.txt"], {"ch1_star": ("a", "star"), "ch1_named": ("a", "named"), "ch1_none": ("a", "none")}),
    (
        "two_renamed",
        ["left=combine_cards_shapes_a.txt", "right=combine_cards_shapes_b.txt"],
        {"left_star": ("a", "star"), "left_named": ("a", "named"), "left_none": ("a", "none"), "right": ("b", "only")},
    ),
    (
        "exclude",
        ["--xc=named", "combine_cards_shapes_a.txt", "combine_cards_shapes_b.txt"],
        {"ch1_star": ("a", "star"), "ch1_none": ("a", "none"), "ch2": ("b", "only")},
    ),
    ("include", ["--ic=star", "combine_cards_shapes_a.txt"], {"ch1_star": ("a", "star")}),
]


def make_histograms():
    f = ROOT.TFile("combine_cards_shapes.root", "RECREATE")
    for directory, prefix, yields, size in HISTOGRAMS:
        f.mkdir(directory).cd()
        for process, total in zip(["sig", "bkg", "data_obs"], yields):
            for suffix, scale in [("", 1), ("_alphaUp", 1 + size), ("_alphaDown", 1 - size)]:
                h = ROOT.TH1F(prefix + process + suffix, "", 2, 0, 2)
                h.SetBinContent(1, 0.4 * total * scale)
                h.SetBinContent(2, 0.6 * total * scale)
                h.Write()
    f.Close()


def get_yields(name):
    """Run text2workspace.py on shapes_<name>.txt and return, for each channel,
    the data yield and the expected yields for alpha = 0 and 1."""
    subprocess.run(["text2workspace.py", f"combine_cards_shapes_{name}.txt", "-o", f"combine_cards_shapes_{name}.root"], check=True, stdout=subprocess.DEVNULL)
    f = ROOT.TFile(f"combine_cards_shapes_{name}.root")
    w = f.Get("w")
    channels = [str(channel) for channel, _ in w.cat("CMS_channel")]
    yields = {}
    for channel in channels:
        yields[channel] = [w.data("data_obs").sumEntries(f"CMS_channel==CMS_channel::{channel}")]
        for alpha in [0, 1]:
            w.var("alpha").setVal(alpha)
            for process in ["sig", "bkg"]:
                yields[channel].append(w.function(f"n_exp_final_bin{channel}_proc_{process}").getVal())
    f.Close()
    return yields


def main():
    make_histograms()
    original = {}
    for name, card in [("a", CARD_A), ("b", CARD_B)]:
        with open(f"combine_cards_shapes_{name}.txt", "w") as f:
            f.write(card)
        original[name] = get_yields(name)
        print(name, original[name])

    failures = []
    for name, args, channels in CASES:
        with open(f"combine_cards_shapes_{name}.txt", "w") as f:
            subprocess.run(["combineCards.py"] + args, check=True, stdout=f)
        combined = get_yields(name)
        ok = combined.keys() == channels.keys()
        for channel, (card, original_channel) in channels.items():
            expected = original[card][original_channel]
            found = combined.get(channel, [])
            if len(found) != len(expected) or any(abs(x - y) > 1e-4 for x, y in zip(found, expected)):
                ok = False
                print(f"{name}, {channel}: expected {expected}, found {found}")
        print(f"{name:12s}: {'OK' if ok else 'WRONG'}")
        if not ok:
            failures.append(name)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
