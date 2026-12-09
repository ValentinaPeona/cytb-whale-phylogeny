#!/usr/bin/env python3
"""Step 4: draw the rooted CYTB maximum-likelihood tree.

What: roots the IQ-TREE tree on horse + rhino + dog + cat, draws a phylogram with tips
coloured by group (species names in italics) and SH-aLRT/UFBoot support at internal nodes.
Why: a rooted, labelled tree is what we need to read off whether whales group with hippos.
Writes figures/cytb_tree.png and figures/cytb_tree.pdf.

Optional simplified version: --collapse-ufboot 70 collapses every branch with UFBoot < 70
into a polytomy (except the root split, which is the rooting assumption itself) and writes
figures/cytb_tree_simplified.png/.pdf. Why: poorly supported resolutions are not evidence,
so a polytomy shows more honestly what the gene does and does not resolve.

Run from the repository root:
  python scripts/04_plot_tree.py                        # full tree
  python scripts/04_plot_tree.py --collapse-ufboot 70   # simplified tree
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Make the sibling helper module importable however the script is launched.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tree_utils import OUTGROUP, SH_MIN, UFB_MIN, load_rooted_tree, read_taxa

OUT = Path("figures")
# Okabe-Ito colour-blind-safe palette; outgroups in neutral greys.
GROUP_COLOURS = {
    "Cetacea": "#0072B2",
    "Hippopotamidae": "#D55E00",
    "Ruminantia": "#009E73",
    "Suina": "#CC79A7",
    "Tylopoda": "#E69F00",
    "Perissodactyla": "#555555",
    "Carnivora": "#999999",
}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})


def layout(tree):
    """x = root-to-node distance, y = tip order (ladderized); internal y = mean of children."""
    x, y = {}, {}
    for i, tip in enumerate(tree.get_terminals()):
        y[tip] = i
    def walk(clade, depth):
        x[clade] = depth
        for c in clade.clades:
            walk(c, depth + (c.branch_length or 0.0))
        if clade.clades:
            y[clade] = sum(y[c] for c in clade.clades) / len(clade.clades)
    walk(tree.root, 0.0)
    return x, y


def collapse_weak(tree, ufb_min):
    """Collapse internal branches with UFBoot < ufb_min into polytomies.
    Biopython's collapse() re-attaches the children to the parent and adds the collapsed
    branch length to theirs, so root-to-tip distances are preserved. The root's two
    children (the ingroup/outgroup split) are never collapsed."""
    weak = [c for c in tree.get_nonterminals()
            if c is not tree.root and c not in tree.root.clades
            and c.support[1] is not None and c.support[1] < ufb_min]
    for c in weak:
        tree.collapse(c)
    return len(weak)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--collapse-ufboot", type=float, default=None,
                    help="collapse branches with UFBoot below this value (e.g. 70)")
    args = ap.parse_args()
    taxa = {r["tip"]: r for r in read_taxa()}
    tree, _, _ = load_rooted_tree()
    stem, note = "cytb_tree", ""
    if args.collapse_ufboot is not None:
        n_coll = collapse_weak(tree, args.collapse_ufboot)
        stem = "cytb_tree_simplified"
        note = (f"Simplified: {n_coll} branches with UFBoot < {args.collapse_ufboot:g} "
                "collapsed into polytomies (root split kept)")
        print(f"[plot] collapsed {n_coll} branches with UFBoot < {args.collapse_ufboot:g}")
    x, y = layout(tree)
    xmax = max(x.values())
    n_tips = len(tree.get_terminals())

    fig, ax = plt.subplots(figsize=(7.2, 8.4))
    # Fixed margins (instead of tight_layout) so text widths measured below stay valid.
    fig.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.05)
    ax.set_ylim(n_tips + 0.6, -1.0)
    ax.set_xlim(-xmax * 0.02, xmax * 1.62)
    ax.axis("off")
    # Branches: horizontal segment to each node, vertical connector at each parent.
    for clade in tree.find_clades():
        for c in clade.clades:
            ax.plot([x[clade], x[c]], [y[c], y[c]], color="0.15", lw=0.9, solid_capstyle="butt")
        if clade.clades:
            ys = [y[c] for c in clade.clades]
            ax.plot([x[clade]] * 2, [min(ys), max(ys)], color="0.15", lw=0.9)

    # Tip labels: italic species name coloured by group, then the common name in grey.
    # The common name is placed after the *measured* width of the species name.
    renderer = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    for tip in tree.get_terminals():
        row = taxa[tip.name]
        col = GROUP_COLOURS[row["group"]]
        ax.plot(x[tip], y[tip], "o", ms=3.2, color=col, zorder=3)
        sp = ax.text(x[tip] + xmax * 0.012, y[tip], row["species"], style="italic",
                     color=col, va="center", fontsize=7.5)
        bb = sp.get_window_extent(renderer)
        x_end = inv.transform((bb.x1, bb.y0))[0]
        ax.text(x_end + xmax * 0.025, y[tip], f"({row['common_name']})", color="0.35",
                va="center", fontsize=6)

    # Support "SH-aLRT/UFBoot" for each internal node. Preferred spot: just left of the node,
    # above its own branch. Other labels and other branches are obstacles; if the spot is
    # blocked, try below the branch, then right of the node (above, below).
    to_px = ax.transData.transform
    def seg_box(x0, x1, yy):
        (a, b), (c, d) = to_px((x0, yy)), to_px((x1, yy))
        return matplotlib.transforms.Bbox([[min(a, c), b - 1], [max(a, c), d + 1]])
    branch_boxes = {c: seg_box(x[p_], x[c], y[c])
                    for p_ in tree.find_clades() for c in p_.clades}
    placed = []
    dx = xmax * 0.006
    for clade in sorted(tree.get_nonterminals(), key=lambda c: x[c]):   # root-ward first
        sh, ufb = getattr(clade, "support", (None, None))
        if clade is tree.root or sh is None:
            continue
        # The root's two children share one branch (the root split); label only the ingroup side.
        if clade in tree.root.clades and any(t.name == OUTGROUP[0] for t in clade.get_terminals()):
            continue
        strong = sh >= SH_MIN and ufb >= UFB_MIN
        style = dict(fontsize=5.5, color="0.1" if strong else "0.45",
                     fontweight="bold" if strong else "normal",
                     # white backing keeps labels readable where they cross a branch
                     bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
        obstacles = placed + [b for c, b in branch_boxes.items() if c is not clade]
        candidates = [(x[clade] - dx, -0.12, "right", "bottom"), (x[clade] - dx, 0.12, "right", "top"),
                      (x[clade] + dx, -0.12, "left", "bottom"), (x[clade] + dx, 0.12, "left", "top")]
        chosen = None
        for xx, dy, ha, va in candidates:
            t = ax.text(xx, y[clade] + dy, f"{sh:g}/{ufb:g}", ha=ha, va=va, **style)
            bb = t.get_window_extent(renderer)
            if not any(bb.overlaps(o) for o in obstacles):
                chosen = t
                break
            t.remove()
        if chosen is None:  # everything blocked: fall back to the preferred spot
            xx, dy, ha, va = candidates[0]
            chosen = ax.text(xx, y[clade] + dy, f"{sh:g}/{ufb:g}", ha=ha, va=va, **style)
        placed.append(chosen.get_window_extent(renderer))

    # Scale bar in expected substitutions per site (average over partitions).
    sb = 1.0
    y0 = n_tips + 0.1
    ax.plot([0, sb], [y0, y0], color="0.15", lw=1.2)
    ax.text(sb / 2, y0 + 0.2, f"{sb:g} substitution/site", ha="center", va="top", fontsize=6.5)

    handles = [Line2D([], [], marker="o", ls="", color=c, label=g) for g, c in GROUP_COLOURS.items()]
    ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=6.5,
              title="Group", title_fontsize=7, alignment="left")
    title = "Mitochondrial CYTB maximum-likelihood tree, rooted on Perissodactyla + Carnivora"
    if note:
        title += f"\n{note.strip()}"
    ax.set_title(title, fontsize=8, loc="left")
    ax.text(0.0, -0.015, "Node labels: SH-aLRT / UFBoot (%); bold = SH-aLRT ≥ 80 and UFBoot ≥ 95. "
            f"n = {n_tips} taxa, 1137 nt, 3 codon-position partitions (IQ-TREE 3).",
            transform=ax.transAxes, fontsize=6, color="0.3", va="top")
    OUT.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    print(f"[plot] wrote {OUT}/{stem}.png and .pdf")


if __name__ == "__main__":
    main()
