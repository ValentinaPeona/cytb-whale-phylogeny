#!/usr/bin/env python3
"""Step 1: download the pinned RefSeq mitogenomes and extract the CYTB coding sequence.

What: reads data/demo_taxa_live.csv (applying any swaps listed in data/taxon_replacements.tsv),
fetches each accession as GenBank from NCBI,
pulls out the cytochrome b CDS, translates it with the vertebrate mitochondrial
genetic code (NCBI table 2) and writes nucleotide + protein FASTA files plus a QC table.

Why: pinned accession.version numbers make the download reproducible; translating
with the correct code is the check that we extracted an intact, in-frame gene.

Run from the repository root:  python scripts/01_fetch_extract_cytb.py
"""
import csv
import os
import sys
import time
import warnings
from pathlib import Path

from Bio import Entrez, SeqIO
from Bio.Seq import Seq

# NCBI asks for a contact e-mail; we deliberately do not hard-code one in a public repo.
# Users may export NCBI_EMAIL to identify themselves (optional).
Entrez.email = os.environ.get("NCBI_EMAIL", None)
warnings.filterwarnings("ignore", category=UserWarning, module="Bio.Entrez")

TAXA_CSV = Path("data/demo_taxa_live.csv")          # original input, kept unchanged
REPLACEMENTS = Path("data/taxon_replacements.tsv")   # documented accession swaps (QC failures)
TAXA_USED = Path("data/taxa_used.csv")               # table actually used downstream
RAW_GB = Path("data/raw/mitogenomes.gb")
CDS_FASTA = Path("data/cytb_cds.fasta")
AA_FASTA = Path("data/cytb_aa.fasta")
QC_TSV = Path("results/cytb_qc.tsv")

MITO_TABLE = 2                      # NCBI translation table 2 = vertebrate mitochondrial code
CYTB_NAMES = {"cytb", "cob", "cyt b", "cytochrome b"}
EXPECTED_LEN = (1100, 1160)         # mammalian CYTB is ~1140 bp incl. stop; flag anything outside
# Taxonomic synonyms that NCBI may use in the record's /organism field.
# (NCBI name -> name used in our CSV; each pair refers to the same species.)
SYNONYMS = {
    "Hexaprotodon liberiensis": "Choeropsis liberiensis",   # pygmy hippo, genus revised
    "Physeter macrocephalus": "Physeter catodon",           # sperm whale, competing names
    "Dicotyles tajacu": "Pecari tajacu",                     # collared peccary, genus revised
}


def tip_label(species: str) -> str:
    """Tip names without spaces so all downstream tools keep them intact."""
    return species.replace(" ", "_")


def fetch_genbank(accessions, out_path):
    """Download all records once; reuse the local file if it already has every accession."""
    if out_path.exists():
        have = {r.id for r in SeqIO.parse(out_path, "genbank")}
        if set(accessions) <= have:
            print(f"[fetch] reusing {out_path} ({len(have)} records)")
            return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"[fetch] downloading {len(accessions)} records from NCBI nuccore")
    handle = Entrez.efetch(db="nuccore", id=",".join(accessions), rettype="gbwithparts", retmode="text")
    text = handle.read()
    handle.close()
    out_path.write_text(text)
    time.sleep(0.4)  # stay well under NCBI's 3 requests/s limit


def is_cytb(feature) -> bool:
    q = feature.qualifiers
    names = [n.lower() for key in ("gene", "product") for n in q.get(key, [])]
    return any(n in CYTB_NAMES or n.startswith("cytochrome b") for n in names)


def load_taxa():
    """Read the input table and apply documented replacements; write data/taxa_used.csv."""
    taxa = list(csv.DictReader(TAXA_CSV.open()))
    if REPLACEMENTS.exists():
        for rep in csv.DictReader(REPLACEMENTS.open(), delimiter="\t"):
            for t in taxa:
                if t["accession"] == rep["old_accession"]:
                    print(f"[taxa] replacing {t['species']} {t['accession']} -> "
                          f"{rep['new_species']} {rep['new_accession']} (see {REPLACEMENTS})")
                    t.update(species=rep["new_species"], common_name=rep["new_common_name"],
                             accession=rep["new_accession"])
    with TAXA_USED.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(taxa[0]), lineterminator="\n")
        w.writeheader(); w.writerows(taxa)
    return taxa


def main():
    taxa = load_taxa()
    accs = [t["accession"] for t in taxa]
    fetch_genbank(accs, RAW_GB)
    records = {r.id: r for r in SeqIO.parse(RAW_GB, "genbank")}

    QC_TSV.parent.mkdir(parents=True, exist_ok=True)
    qc_rows, cds_out, aa_out, failures = [], [], [], []
    for t in taxa:
        acc, species = t["accession"], t["species"]
        rec = records.get(acc)
        if rec is None:
            failures.append(f"{acc}: not downloaded"); continue
        organism = rec.annotations.get("organism", "")
        organism_ok = SYNONYMS.get(organism, organism) == species
        feats = [f for f in rec.features if f.type == "CDS" and is_cytb(f)]
        if len(feats) != 1:
            failures.append(f"{acc}: {len(feats)} CYTB CDS features"); continue
        f = feats[0]
        nt = f.extract(rec.seq).upper()      # handles strand and joins correctly
        raw_len = len(nt)
        # Many mt genes end in an incomplete stop ('T' or 'TA') completed by polyadenylation
        # of the mRNA. Remove the trailing partial codon, then a complete terminal stop,
        # so the CDS length is an exact multiple of 3 for back-translation.
        nt = nt[: len(nt) - len(nt) % 3]
        aa = nt.translate(table=MITO_TABLE)
        if str(aa).endswith("*"):
            nt, aa = nt[:-3], aa[:-1]
        internal_stops = str(aa).count("*")
        # Under table 2 ATA/ATT are also valid start codons; mitochondrial CDS start with Met.
        start_codon = str(nt[:3])
        len_ok = EXPECTED_LEN[0] <= raw_len <= EXPECTED_LEN[1]
        ok = organism_ok and internal_stops == 0 and len_ok
        qc_rows.append({
            "species": species, "accession": acc, "ncbi_organism": organism,
            "location": str(f.location), "cds_len_raw": raw_len, "cds_len_used": len(nt),
            "aa_len": len(aa), "start_codon": start_codon, "internal_stops": internal_stops,
            "organism_match": organism_ok, "length_ok": len_ok, "pass": ok,
        })
        if not ok:
            failures.append(f"{acc} {species}: organism_ok={organism_ok} stops={internal_stops} len={raw_len}")
        label = tip_label(species)
        cds_out.append(f">{label}\n{nt}\n")
        # First codon is translated as M: alternative mt start codons (ATA, ATT) encode Met at initiation.
        aa_out.append(f">{label}\nM{str(aa)[1:]}\n")

    with QC_TSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(qc_rows)
    CDS_FASTA.write_text("".join(cds_out))
    AA_FASTA.write_text("".join(aa_out))
    n_pass = sum(r["pass"] for r in qc_rows)
    print(f"[qc] {n_pass}/{len(taxa)} taxa passed; CDS lengths used: "
          f"{min(r['cds_len_used'] for r in qc_rows)}-{max(r['cds_len_used'] for r in qc_rows)} bp")
    if failures:
        print("[qc] FAILURES:\n  " + "\n  ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
