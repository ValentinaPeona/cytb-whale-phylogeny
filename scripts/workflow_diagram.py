#!/usr/bin/env python3
"""Draw workflow.png / workflow.pdf: an overview of the pipeline (not part of run_all.sh).

Run from the repository root:  python scripts/workflow_diagram.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# Okabe-Ito colour-blind-safe palette, one colour per kind of step.
C = {"data": "#E69F00", "align": "#56B4E9", "tree": "#009E73", "out": "#CC79A7"}
STEPS = [
    ("01_fetch_extract_cytb.py",
     "Download 30 pinned RefSeq mitogenomes (NCBI Entrez)\n"
     "apply documented swaps (data/taxon_replacements.tsv)\n"
     "extract CYTB CDS; translate with code 2; QC: no internal\n"
     "stops, length, organism (synonym-aware)", "data",
     "data/cytb_cds.fasta, cytb_aa.fasta\ndata/taxa_used.csv\nresults/cytb_qc.tsv"),
    ("02_align_trim.sh  (+ chimera_check.py)",
     "MAFFT L-INS-i on proteins\n"
     "trimAl -backtrans → codon alignment; -automated1 trimming\n"
     "sliding-window chimera screen (stops pipeline if flagged)", "align",
     "results/cytb_codon_trimmed.fasta\nresults/chimera_screen.tsv"),
    ("03_iqtree.sh",
     "IQ-TREE 3: partitions = codon positions 1 / 2 / 3\n"
     "ModelFinder MFP+MERGE; 1000 UFBoot + 1000 SH-aLRT\n"
     "seed 12345, 1 thread (bit-reproducible)", "tree",
     "results/iqtree/cytb.treefile\nresults/iqtree/cytb.iqtree"),
    ("04_plot_tree.py",
     "Root on horse + rhino + dog + cat; tips coloured by\n"
     "group (species in italics); SH-aLRT / UFBoot at nodes\n"
     "+ simplified tree: UFBoot < 70 collapsed", "out",
     "figures/cytb_tree.png / .pdf\nfigures/cytb_tree_simplified\n.png / .pdf"),
    ("05_clade_table.py",
     "Monophyly + support of Cetacea, Hippopotamidae,\n"
     "Whippomorpha, Ruminantia, Suina, Tylopoda", "out",
     "results/clade_support.tsv"),
]


def main():
    n = len(STEPS)
    fig, ax = plt.subplots(figsize=(10, 9.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, n * 1.8 + 1.0)
    ax.axis("off")
    ax.text(5, n * 1.8 + 0.75, "cytb-whale-phylogeny — pipeline (bash run_all.sh)",
            ha="center", fontsize=14, weight="bold")
    ax.text(0.2, n * 1.8 + 0.25, "input: data/demo_taxa_live.csv (30 mammals, pinned accessions)"
            "   ·   environment.yml   ·   results/software_versions.txt", fontsize=9, style="italic")
    for i, (name, desc, kind, out) in enumerate(STEPS):
        y = (n - 1 - i) * 1.8 + 0.2
        ax.add_patch(FancyBboxPatch((0.2, y), 6.0, 1.45, boxstyle="round,pad=0.05",
                                    fc=C[kind], alpha=0.30, ec=C[kind], lw=2))
        ax.text(0.4, y + 1.22, f"{i + 1}. {name}", fontsize=10, weight="bold",
                family="monospace", va="center")
        ax.text(0.4, y + 0.55, desc, fontsize=8.3, va="center")
        ax.add_patch(FancyBboxPatch((6.7, y + 0.2), 3.1, 1.05, boxstyle="round,pad=0.05",
                                    fc="white", ec=C[kind], lw=1.5))
        ax.text(8.25, y + 0.72, out, fontsize=7.8, ha="center", va="center", family="monospace")
        ax.annotate("", xy=(6.68, y + 0.72), xytext=(6.25, y + 0.72),
                    arrowprops=dict(arrowstyle="->", color="0.3"))
        if i < n - 1:
            ax.annotate("", xy=(3.2, y - 0.3), xytext=(3.2, y - 0.03),
                        arrowprops=dict(arrowstyle="-|>", color="0.3", lw=1.5))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"workflow.{ext}", dpi=200)
    print("[workflow] wrote workflow.png and workflow.pdf")


if __name__ == "__main__":
    main()
