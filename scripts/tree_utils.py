"""Shared helpers for steps 4 and 5 (tree figure, clade table).

Why a helper: IQ-TREE writes branch support ("SH-aLRT/UFBoot") as *internal node labels*.
Support really belongs to a branch, i.e. a split of the taxa into two sets. When a tree is
re-rooted, parent/child relations along the old-root -> new-root path are reversed and node
labels end up on the wrong branches. We therefore read support from the unrooted tree keyed by
split, root the tree, and look the support up again by split.
"""
import csv
from pathlib import Path

from Bio import Phylo

TAXA_CSV = Path("data/taxa_used.csv")   # written by step 1 (input + documented replacements)
TREEFILE = Path("results/iqtree/cytb.treefile")
# Rooting taxa (Laurasiatherian outgroups: Perissodactyla + Carnivora).
OUTGROUP = ["Equus_caballus", "Ceratotherium_simum", "Canis_lupus", "Felis_catus"]
# Commonly used support thresholds recommended by the IQ-TREE authors.
SH_MIN, UFB_MIN = 80.0, 95.0


def read_taxa():
    """Rows of the taxon table, with a tip label matching the alignment names."""
    rows = list(csv.DictReader(TAXA_CSV.open()))
    for r in rows:
        r["tip"] = r["species"].replace(" ", "_")
    return rows


def _split_key(taxa, all_taxa):
    """Canonical form of a split: the side NOT containing the alphabetically first taxon."""
    taxa = frozenset(taxa)
    ref = min(all_taxa)
    return frozenset(all_taxa - taxa) if ref in taxa else taxa


def parse_support(label):
    """'97.3/100' -> (97.3, 100.0); returns (None, None) if absent."""
    if not label or "/" not in str(label):
        return None, None
    sh, ufb = str(label).split("/")[:2]
    return float(sh), float(ufb)


def load_rooted_tree():
    """Return (rooted tree, {split_key: (SH, UFB)}, set of all tip names)."""
    tree = Phylo.read(TREEFILE, "newick")
    all_taxa = frozenset(t.name for t in tree.get_terminals())
    support = {}
    for clade in tree.get_nonterminals():
        if clade is tree.root:
            continue
        key = _split_key({t.name for t in clade.get_terminals()}, all_taxa)
        support[key] = parse_support(clade.name if clade.name else clade.confidence)
        clade.name, clade.confidence = None, None   # remove labels; reattached after rooting

    missing = set(OUTGROUP) - all_taxa
    if missing:
        raise SystemExit(f"Outgroup taxa missing from tree: {missing}")
    # Root on the outgroup's common ancestor. This is only a valid rooting if the outgroup
    # forms one side of a split of the unrooted tree; check that explicitly.
    og_key = _split_key(OUTGROUP, all_taxa)
    if og_key not in support:
        raise SystemExit("Outgroup is not monophyletic in the unrooted tree; cannot root on it.")
    tree.root_with_outgroup([{"name": n} for n in OUTGROUP])
    _make_root_bifurcating(tree)
    tree.ladderize(reverse=True)

    for clade in tree.get_nonterminals():
        key = _split_key({t.name for t in clade.get_terminals()}, all_taxa)
        clade.support = support.get(key, (None, None))
    for t in tree.get_terminals():
        t.support = (None, None)
    return tree, support, all_taxa


def _make_root_bifurcating(tree):
    """If rooting left a basal polytomy (ingroup + separate outgroup lineages), join the
    outgroup lineages into one clade and place the root at the midpoint of the
    ingroup-outgroup branch. Rooting gives no information on where along that branch
    the root lies, so the midpoint is a drawing convention."""
    og = set(OUTGROUP)
    kids = tree.root.clades
    if len(kids) <= 2:
        return
    out_kids = [c for c in kids if {t.name for t in c.get_terminals()} <= og]
    in_kids = [c for c in kids if c not in out_kids]
    if len(in_kids) != 1:
        raise SystemExit("Unexpected root structure after rooting on the outgroup.")
    ingroup = in_kids[0]
    half = (ingroup.branch_length or 0.0) / 2
    ingroup.branch_length = half
    outgroup = Phylo.BaseTree.Clade(branch_length=half, clades=out_kids)
    tree.root.clades = [ingroup, outgroup]


def split_support(taxa_set, support, all_taxa):
    """Support of the branch separating taxa_set from the rest, or None if not a split."""
    key = _split_key(taxa_set, all_taxa)
    return support.get(key)
