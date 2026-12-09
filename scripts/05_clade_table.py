#!/usr/bin/env python3
"""Step 5: is each expected clade recovered, and with what support?

What: for six clades expected from the literature, test whether their members form a clade in
the rooted ML tree, report SH-aLRT/UFBoot support, the sister group, and (if not recovered)
which taxa break it up. Writes results/clade_support.tsv.
Why: this turns the tree into an explicit answer to the question "does CYTB recover hippos
as the closest living relatives of whales?" (= is Whippomorpha recovered?).

Run from the repository root:  python scripts/05_clade_table.py
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling helper module
from tree_utils import SH_MIN, UFB_MIN, load_rooted_tree, read_taxa, split_support

OUT = Path("results/clade_support.tsv")

# Expected clades, defined by the 'group' column of the taxon table.
EXPECTED = {
    "Cetacea": ["Cetacea"],
    "Hippopotamidae": ["Hippopotamidae"],
    "Whippomorpha (whales + hippos)": ["Cetacea", "Hippopotamidae"],
    "Ruminantia": ["Ruminantia"],
    "Suina (pigs + peccaries)": ["Suina"],
    "Tylopoda (camelids)": ["Tylopoda"],
}


def short(names):
    return ", ".join(sorted(n.replace("_", " ") for n in names))


def main():
    taxa = read_taxa()
    tree, support, all_taxa = load_rooted_tree()
    rows = []
    for clade_name, groups in EXPECTED.items():
        members = {r["tip"] for r in taxa if r["group"] in groups}
        # In a tree rooted on the outgroup, an ingroup set is a clade iff it is a split.
        sup = split_support(members, support, all_taxa)
        mrca = tree.common_ancestor([{"name": m} for m in members])
        in_mrca = {t.name for t in mrca.get_terminals()}
        recovered = sup is not None and in_mrca == members
        if recovered:
            sh, ufb = sup
            # sister group = the other descendants of the clade's parent node
            parent = tree.get_path(mrca)[-2] if len(tree.get_path(mrca)) > 1 else tree.root
            sister = {t.name for c in parent.clades if c is not mrca for t in c.get_terminals()}
            groups_of_sister = sorted({r["group"] for r in taxa if r["tip"] in sister})
            strength = "strong" if (sh >= SH_MIN and ufb >= UFB_MIN) else "below thresholds"
            rows.append({"clade": clade_name, "n_taxa": len(members), "recovered": "yes",
                         "SH_aLRT": f"{sh:g}", "UFBoot": f"{ufb:g}", "support": strength,
                         "sister_group": " + ".join(groups_of_sister),
                         "intruding_taxa": ""})
        else:
            intruders = in_mrca - members
            rows.append({"clade": clade_name, "n_taxa": len(members), "recovered": "no",
                         "SH_aLRT": "", "UFBoot": "", "support": "",
                         "sister_group": "", "intruding_taxa": short(intruders)})

    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"[clades] strong = SH-aLRT >= {SH_MIN:g} and UFBoot >= {UFB_MIN:g}")
    for r in rows:
        print("  " + " | ".join(str(v) for v in r.values()))
    print(f"[clades] wrote {OUT}")


if __name__ == "__main__":
    main()
