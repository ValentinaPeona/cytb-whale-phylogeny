#!/usr/bin/env python3
"""Sliding-window chimera / contamination screen on the codon alignment (called by step 2).

What: for every taxon and every 120-nt window (step 30 nt), find the closest other sequence.
A window is flagged when that closest sequence belongs to a *different* group of the taxon table
and is nearly identical (p-distance < 0.03).
Why: a chimeric record (part of the gene from another species) still translates
perfectly, so translation QC cannot catch it, but it can create a false clade. Even closely
related species in different groups here differ by far more than 3 % in CYTB.

Usage: python scripts/chimera_check.py <codon_alignment.fasta>   (exit 1 if anything is flagged)
"""
import csv
import sys
from pathlib import Path

from Bio import AlignIO

WINDOW, STEP, P_MAX = 120, 30, 0.03
TAXA_CSV = Path("data/taxa_used.csv")
REPORT = Path("results/chimera_screen.tsv")


def pdist(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return sum(x != y for x, y in pairs) / len(pairs) if pairs else 1.0


def main(aln_path):
    group = {r["species"].replace(" ", "_"): r["group"] for r in csv.DictReader(TAXA_CSV.open())}
    seqs = {r.id: str(r.seq).upper() for r in AlignIO.read(aln_path, "fasta")}
    length = len(next(iter(seqs.values())))
    flagged = []
    for taxon, s in seqs.items():
        for start in range(0, length - WINDOW + 1, STEP):
            win = {o: pdist(s[start:start + WINDOW], seqs[o][start:start + WINDOW])
                   for o in seqs if o != taxon}
            nearest = min(win, key=win.get)
            if group[nearest] != group[taxon] and win[nearest] < P_MAX:
                flagged.append((taxon, start + 1, start + WINDOW, nearest, round(win[nearest], 3)))
    with REPORT.open("w") as fh:
        fh.write("taxon\twindow_start\twindow_end\tnearest_other_group\tp_distance\n")
        fh.writelines("\t".join(map(str, f)) + "\n" for f in flagged)
    taxa_flagged = sorted({f[0] for f in flagged})
    print(f"[chimera] {len(flagged)} flagged windows; taxa: {taxa_flagged or 'none'} -> {REPORT}")
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
