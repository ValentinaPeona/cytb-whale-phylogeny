#!/usr/bin/env bash
# Run the whole CYTB phylogeny pipeline from the repository root:
#   conda env create -f environment.yml && conda activate phylo && bash run_all.sh
# Every step reads and writes relative paths only; seeds are fixed in the scripts.
set -euo pipefail
cd "$(dirname "$0")"          # always run from the repository root
export PYTHONDONTWRITEBYTECODE=1
mkdir -p results figures

# Record exact software versions next to the results (provenance).
{
  echo "date: $(date -u +%Y-%m-%dT%H:%MZ)"
  echo "python: $(python --version 2>&1)"
  python -c "import Bio, matplotlib; print('biopython:', Bio.__version__); print('matplotlib:', matplotlib.__version__)"
  echo "mafft: $(mafft --version 2>&1 | head -1)"
  echo "trimal: $(trimal --version 2>&1 | grep trimAl)"   # trimAl prints a blank first line
  echo "iqtree: $(iqtree3 --version 2>&1 | grep -m1 'IQ-TREE')"
} > results/software_versions.txt

python scripts/01_fetch_extract_cytb.py   # NCBI download, CYTB extraction, translation QC
bash   scripts/02_align_trim.sh           # MAFFT L-INS-i, trimAl back-translation + trimming, chimera screen
bash   scripts/03_iqtree.sh               # IQ-TREE 3, codon-position partitions, MFP+MERGE, UFBoot + SH-aLRT
python scripts/04_plot_tree.py            # rooted tree figure (PNG + PDF)
python scripts/04_plot_tree.py --collapse-ufboot 70   # simplified: UFBoot < 70 collapsed
python scripts/05_clade_table.py          # expected-clade recovery table
echo "[run_all] done - see figures/cytb_tree.png and results/clade_support.tsv"
