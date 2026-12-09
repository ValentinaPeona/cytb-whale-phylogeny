# cytb-whale-phylogeny

A reproducible single-gene phylogeny of whales and other even-toed ungulates (Cetartiodactyla)
from mitochondrial **cytochrome b (CYTB)**, from NCBI download to an IQ-TREE 3 tree.

**Question:** does CYTB recover hippos as the closest living relatives of whales (Whippomorpha)?

## Result

**Yes, with moderate support.** Whales (Cetacea) and hippos (Hippopotamidae) form a clade.
The support is SH-aLRT 88.3 / UFBoot 81: it passes the SH-aLRT threshold (≥ 80) but not the
UFBoot threshold (≥ 95). All six expected clades are recovered
([`results/clade_support.tsv`](results/clade_support.tsv)):

| Clade | Taxa | Recovered | SH-aLRT | UFBoot | Strong support¹ | Sister group in this tree |
|---|---|---|---|---|---|---|
| Cetacea | 10 | yes | 99.9 | 100 | yes | Hippopotamidae |
| Hippopotamidae | 2 | yes | 100 | 100 | yes | Cetacea |
| **Whippomorpha** (whales + hippos) | 12 | **yes** | **88.3** | **81** | no | Ruminantia + Suina |
| Ruminantia | 8 | yes | 99.9 | 97 | yes | Suina |
| Suina (pigs + peccaries) | 3 | yes | 86.4 | 92 | no | Ruminantia |
| Tylopoda (camelids) | 3 | yes | 100 | 100 | yes | all other artiodactyls |

¹ SH-aLRT ≥ 80 **and** UFBoot ≥ 95, the thresholds recommended by the IQ-TREE authors.

![CYTB maximum-likelihood tree](figures/cytb_tree.png)

A **simplified version** collapses the 10 branches with UFBoot < 70 into polytomies. The
root split is kept because it is the rooting assumption. It shows what CYTB resolves with
at least modest support: the weak placements of the sperm whale and of *Tragulus*, and the
Suina + Ruminantia grouping, disappear. Artiodactyla becomes a four-way polytomy of
Tylopoda, Whippomorpha, Ruminantia and Suina, while Whippomorpha (88.3/81) is retained.

![Simplified CYTB tree, UFBoot < 70 collapsed](figures/cytb_tree_simplified.png)

### Caveats: what a single mitochondrial gene does *not* get right
The following nodes conflict with the established cetartiodactyl phylogeny from
genome-scale data. All of them are weakly supported, which is typical for 1.1 kb of mtDNA:
- **Odontoceti (toothed whales) is not monophyletic.** The sperm whale branches off first,
  before all other cetaceans; the node joining baleen whales with the other toothed whales has
  68.9/64.
- **The mouse-deer (*Tragulus*) falls inside Pecora**, as sister to cattle (73.6/53). It should
  be sister to all other ruminants.
- **Suina groups with Ruminantia** (81.5/50), so Cetruminantia (whales + hippos + ruminants) is
  not recovered.
- **Branch lengths are inflated** (total tree length 54 substitutions/site). Third codon
  positions are close to saturation: 368 of 379 sites are variable, the estimated rate is
  2.9× the average, and there is extreme transition bias with very little G. Treat branch
  lengths as relative only; the topology is the result.

## Data
- `data/demo_taxa_live.csv`: the input list of 30 mammals, each pinned to one RefSeq
  mitogenome accession (26 cetartiodactyls; horse, white rhinoceros, wolf and cat as outgroup).
- **One accession was replaced** ([`data/taxon_replacements.tsv`](data/taxon_replacements.tsv)).
  In the alpaca record NC_002504.1 the CYTB is chimeric: nucleotides 645–1137 are nearly
  identical to *Hippopotamus amphibius* (p-distance 0.006), while the 5′ part is camelid-like.
  This created an artefactual hippo + camelid clade. The alpaca was therefore replaced by its
  wild ancestor, the vicuña (*Vicugna vicugna*, NC_013558.1).
  `scripts/chimera_check.py` now screens for this automatically and stops the pipeline.
- Three NCBI organism names are synonyms of the names used here and are accepted by the QC:
  *Hexaprotodon liberiensis* = *Choeropsis liberiensis*, *Physeter macrocephalus* =
  *Physeter catodon*, *Dicotyles tajacu* = *Pecari tajacu*.
- `data/taxa_used.csv` is the table actually used (input + replacement), written by step 1.

## How to run
```bash
conda env create -f environment.yml    # or: mamba / micromamba
conda activate phylo
bash run_all.sh                        # ~1-2 min; downloads ~1.2 MB from NCBI
```
Optionally set the `NCBI_EMAIL` environment variable to your own address first; NCBI asks
for a contact address, but the scripts work without one.

### Software versions
Versions used for the results in this repository (`run_all.sh` records them for every run in
[`results/software_versions.txt`](results/software_versions.txt); conda pins in
[`environment.yml`](environment.yml)):

| Software | Version |
|---|---|
| Python | 3.11.18 |
| Biopython | 1.88 |
| Matplotlib | 3.11.2 |
| MAFFT | 7.526 |
| trimAl | 1.5.rev1 (conda: 1.5.1) |
| IQ-TREE | 3.1.4 (`iqtree3`) |

## Methods (one sentence of rationale each)
1. **`scripts/01_fetch_extract_cytb.py`**: download GenBank records and extract the
   annotated CYTB CDS. Translate with the **vertebrate mitochondrial code (NCBI table 2)**,
   because in mtDNA TGA codes for Trp and AGA/AGG are stops. Remove the terminal (often
   incomplete) stop codon. All 30 genes are 1140 bp, start with ATG and have no internal stops.
2. **`scripts/02_align_trim.sh`**: **MAFFT L-INS-i on the proteins**, its most accurate
   mode, cheap at this size. Aligning amino acids keeps codons intact. **trimAl `-backtrans`**
   threads the DNA onto the protein alignment; trimAl's own stop check uses the standard code,
   hence `-ignorestopcodon`, which is safe after step 1. **`-automated1`** trimming removes whole
   codons only; here it removed nothing, because the 379-aa alignment has no gaps. A
   sliding-window chimera screen (120 nt windows) follows.
3. **`scripts/03_iqtree.sh`**: **IQ-TREE 3 with one partition per codon position**, because
   1st, 2nd and 3rd positions evolve at very different rates. **ModelFinder MFP+MERGE**
   chooses the best model per partition and merges partitions that fit equally well. All three
   were kept: pos1 TPM2u+F+I+G4, pos2 TN+F+I+G4, pos3 TPM3u+F+I+R3, edge-linked
   proportional branch lengths. Support comes from **1000 ultrafast bootstraps (UFBoot)** and
   **1000 SH-aLRT** replicates, two fast and complementary branch tests. The run uses
   **seed 12345 and one thread**, because IQ-TREE is only bit-for-bit reproducible
   single-threaded. Log-likelihood −12713.38.
4. **`scripts/04_plot_tree.py`**: root on **horse + rhino + dog + cat**. These Laurasiatherian
   relatives of Cetartiodactyla are a standard outgroup, and the script checks that they form
   one side of a split. Support values are mapped by bipartition so they stay on the
   correct branches after rerooting (`scripts/tree_utils.py`). With `--collapse-ufboot 70`
   it also draws the simplified tree: branches below 70 % UFBoot are poorly supported
   and are shown as polytomies.
5. **`scripts/05_clade_table.py`**: test monophyly and support of the six expected clades.

`scripts/workflow_diagram.py` draws the overview below (not part of `run_all.sh`).

![Workflow](workflow.png)

## Repository layout
```
run_all.sh              runs steps 01-05
environment.yml         exact versions of the conda environment
scripts/                01-05 pipeline steps + tree_utils.py, chimera_check.py, workflow_diagram.py
data/                   taxon tables, extracted CYTB (data/raw/ GenBank download is git-ignored)
results/                QC, alignments, chimera screen, IQ-TREE output, clade table
figures/                cytb_tree.png / .pdf, cytb_tree_simplified.png / .pdf
```

## Software (please cite)
- MAFFT v7.526: Katoh & Standley (2013) *Mol. Biol. Evol.* 30:772–780.
- trimAl v1.5: Capella-Gutiérrez, Silla-Martínez & Gabaldón (2009) *Bioinformatics* 25:1972–1973.
- IQ-TREE 3.1.4: Wong et al. (2025) IQ-TREE 3, *EcoEvoRxiv*; Nguyen et al. (2015) *Mol. Biol. Evol.* 32:268–274.
- ModelFinder: Kalyaanamoorthy et al. (2017) *Nat. Methods* 14:587–589.
- Partition models / merging: Chernomor, von Haeseler & Minh (2016) *Syst. Biol.* 65:997–1008.
- UFBoot2: Hoang et al. (2018) *Mol. Biol. Evol.* 35:518–522. SH-aLRT: Guindon et al. (2010) *Syst. Biol.* 59:307–321.
- Biopython 1.88: Cock et al. (2009) *Bioinformatics* 25:1422–1423. Matplotlib 3.11: Hunter (2007) *Comput. Sci. Eng.* 9:90–95.

## License
MIT; see [LICENSE](LICENSE). How to cite this repository: [CITATION.cff](CITATION.cff).
