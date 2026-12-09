#!/usr/bin/env bash
# Step 2: codon-aware alignment of CYTB.
#
# What: align the translated proteins with MAFFT L-INS-i, then use trimAl to thread the
#       original nucleotide CDS back onto the protein alignment (-backtrans) and to remove
#       poorly aligned columns (-automated1).
# Why:  aligning amino acids keeps every codon intact (gaps come in multiples of 3), and
#       trimming on the protein alignment with -backtrans removes whole codons only, so the
#       codon-position partitions in step 3 stay in frame.
#
# Run from the repository root:  bash scripts/02_align_trim.sh
set -euo pipefail

THREADS="${THREADS:-4}"
AA_IN="data/cytb_aa.fasta"
CDS_IN="data/cytb_cds.fasta"
OUT="results"
mkdir -p "$OUT"

# L-INS-i (--localpair --maxiterate 1000): most accurate MAFFT mode, fast for 30 x 379 aa.
# MAFFT is deterministic for a given input, so no seed is needed.
mafft --localpair --maxiterate 1000 --thread "$THREADS" --quiet "$AA_IN" > "$OUT/cytb_aa_aln.fasta"

# trimAl checks CDS with the *standard* genetic code, where TGA is a stop. In vertebrate
# mitochondria (NCBI table 2) TGA codes for Trp, so we pass -ignorestopcodon. This is safe
# because step 1 already verified with table 2 that no CDS contains an internal stop.

# Untrimmed codon alignment (kept for reference / sensitivity checks).
trimal -in "$OUT/cytb_aa_aln.fasta" -backtrans "$CDS_IN" -ignorestopcodon -out "$OUT/cytb_codon_aln.fasta"

# Trimmed codon alignment: -automated1 picks a gap/similarity threshold from the alignment
# itself (heuristic tuned for ML tree inference); -colnumbering logs which columns survive.
trimal -in "$OUT/cytb_aa_aln.fasta" -backtrans "$CDS_IN" -ignorestopcodon -automated1 \
       -out "$OUT/cytb_codon_trimmed.fasta"
# Log kept protein columns in a separate call: trimAl v1.5.rev1 segfaults when
# -colnumbering is combined with -backtrans. Same input + -automated1 => same columns.
trimal -in "$OUT/cytb_aa_aln.fasta" -automated1 -colnumbering > "$OUT/cytb_trim_kept_columns.txt"

# trimAl can exit 0 after an error, so check its outputs explicitly.
for f in "$OUT/cytb_codon_aln.fasta" "$OUT/cytb_codon_trimmed.fasta"; do
  [[ -s "$f" ]] || { echo "ERROR: $f is empty - trimAl failed" >&2; exit 1; }
done

# Report alignment lengths (nt) so the README/log can quote them.
python - <<'EOF'
from Bio import AlignIO
for f in ["results/cytb_aa_aln.fasta", "results/cytb_codon_aln.fasta", "results/cytb_codon_trimmed.fasta"]:
    a = AlignIO.read(f, "fasta")
    print(f"[align] {f}: {len(a)} sequences x {a.get_alignment_length()} columns")
EOF

# Chimera / contamination screen: stops the pipeline (exit 1) if any window of a sequence is
# nearly identical to a taxon from another group (see scripts/chimera_check.py).
python scripts/chimera_check.py "$OUT/cytb_codon_trimmed.fasta"
