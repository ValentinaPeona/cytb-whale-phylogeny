#!/usr/bin/env bash
# Step 3: maximum-likelihood tree with IQ-TREE 3, partitioned by codon position.
#
# What: three partitions (1st, 2nd, 3rd codon positions); ModelFinder chooses a substitution
#       model per partition and merges partitions that fit equally well (MFP+MERGE);
#       branch support from 1000 ultrafast bootstraps (UFBoot) and 1000 SH-aLRT replicates.
# Why:  codon positions evolve at very different rates (3rd positions are near-saturated in
#       CYTB), so one model for the whole gene would be misspecified.
#
# Run from the repository root:  bash scripts/03_iqtree.sh
set -euo pipefail

SEED=12345      # fixed seed -> reproducible tree search and bootstraps
# One thread: IQ-TREE runs are only bit-for-bit reproducible with a fixed seed AND -T 1
# (multithreaded runs give slightly different likelihoods/supports between reruns).
THREADS=1
ALN="results/cytb_codon_trimmed.fasta"
OUTDIR="results/iqtree"
PART="$OUTDIR/cytb_codon_partitions.nex"
mkdir -p "$OUTDIR"

# Codon-position charsets; '\3' = every third site. Valid because the alignment is in frame
# (codon-aware alignment and trimming in step 2).
NSITES=$(python -c "from Bio import AlignIO; print(AlignIO.read('$ALN','fasta').get_alignment_length())")
cat > "$PART" <<EOF
#nexus
begin sets;
  charset pos1 = 1-${NSITES}\3;
  charset pos2 = 2-${NSITES}\3;
  charset pos3 = 3-${NSITES}\3;
end;
EOF

# -p: edge-linked partition model (shared topology and branch lengths, scaled per partition).
# -m MFP+MERGE: ModelFinder Plus with partition merging.
# -B 1000 / -alrt 1000: UFBoot and SH-aLRT support. --redo: overwrite earlier runs.
iqtree3 -s "$ALN" -p "$PART" -m MFP+MERGE \
        -B 1000 -alrt 1000 --seed "$SEED" -T "$THREADS" \
        --prefix "$OUTDIR/cytb" --redo --quiet

# IQ-TREE writes the computer's host name into the log; redact it before sharing the repo.
python - <<'PYEOF'
import re
from pathlib import Path
log = Path("results/iqtree/cytb.log")
log.write_text(re.sub(r"(?m)^Host:\s+\S+", "Host:    [redacted]", log.read_text()))
PYEOF

echo "[iqtree] best-fit partition scheme:"
cat "$OUTDIR/cytb.best_scheme.nex"
grep -E "^Log-likelihood of the tree|^Total CPU time|^Total wall-clock" "$OUTDIR/cytb.iqtree" || true
