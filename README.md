# Evolutionary-Structural Analysis of Viral Capsid Proteins

An end-to-end bioinformatics pipeline that integrates structural analysis, phylogenetics,
and unsupervised machine learning to investigate convergent evolution in viral capsid proteins.

---

## Biological Question

Do viral capsid proteins from **different evolutionary lineages** independently converge
on the same structural solutions? And can we detect this convergence purely from
physicochemical and secondary structure features — without knowing the evolutionary history?

---

## Dataset

- **25 structures** across **10 viral families** and **4 genome types** (+ssRNA, −ssRNA, dsDNA, ssDNA, dsRNA)
- Structures downloaded from [RCSB PDB](https://www.rcsb.org/) as asymmetric units (single chains)
- Chain length filter: ≤ 700 residues (well below 1M atoms)
- Final dataset after quality filtering: **22 proteins**

| Genome Type | Families |
|---|---|
| +ssRNA | Virgaviridae, Leviviridae, Nodaviridae, Tombusviridae, Bromoviridae, Coronaviridae, Picornaviridae, Retroviridae |
| dsDNA | Siphoviridae, Podoviridae, Adenoviridae, Papillomaviridae, Polyomaviridae |
| dsRNA | Reoviridae |
| ssDNA | Parvoviridae |
| −ssRNA | Orthomyxoviridae |

---

## Pipeline

```
Phase 1 — Data Collection
  ↓  RCSB PDB API → .cif files → metadata.csv + sequences.fasta

Phase 2 — Structural Analysis
  ↓  mkdssp → secondary structure fractions
  ↓  BioPython ProteinAnalysis → physicochemical features
  ↓  Output: features.csv (9 features per protein)

Phase 3 — Phylogeny
  ↓  MAFFT (--auto) → multiple sequence alignment
  ↓  BioPython Neighbor-Joining → phylogenetic tree
  ↓  Output: alignment.fasta + tree.nwk

Phase 4 — ML Clustering
  ↓  StandardScaler → PCA (2D) → K-Means + Hierarchical clustering
  ↓  Cross-tabulation: ML clusters vs. viral families
  ↓  Output: features_clustered.csv + figures
```

---

## Features Extracted (9 per protein)

| Feature | Source | Description |
|---|---|---|
| `helix_fraction` | DSSP | Fraction of α-helical residues |
| `strand_fraction` | DSSP | Fraction of β-strand residues |
| `coil_fraction` | DSSP | Fraction of coil/loop residues |
| `mean_asa` | DSSP | Mean relative accessible surface area |
| `molecular_weight` | ProteinAnalysis | Molecular weight (Da) |
| `isoelectric_point` | ProteinAnalysis | Isoelectric point (pI) |
| `instability_index` | ProteinAnalysis | Protein stability predictor |
| `gravy` | ProteinAnalysis | Hydrophobicity (Kyte-Doolittle GRAVY) |
| `aromaticity` | ProteinAnalysis | Fraction of aromatic residues |

---

## Key Results

### K-Means clustering (k=7) identified 5 convergent evolution candidates:

**Cluster 0** — β-strand dominant, moderate hydrophobicity
- `2MS2` Bacteriophage MS2 (Leviviridae, +ssRNA)
- `2BUK` Reovirus sigma3 (Reoviridae, dsRNA)
- *Two structurally similar proteins from unrelated RNA viruses*

**Cluster 2** — Low helix, moderate β-strand, hydrophobic
- `1IHM` Bacteriophage P22 (Podoviridae), `1X9T` HPV-16 L1 (Papillomaviridae),
  `1SVA` SV40 VP1 (Polyomaviridae), `1HRV` Human Rhinovirus VP2 (Picornaviridae),
  `1C8E` Minute virus of mice VP2 (Parvoviridae)
- *5 families — dsDNA, ssDNA, and +ssRNA viruses converging on the same fold*

**Cluster 4** — α-helix dominant (helix > 0.33), low β-strand
- `3H47` HIV-1 CA N-domain (Retroviridae), `1QGT` Nodamura Virus (Nodaviridae),
  `4Z0G` Influenza A M1 (Orthomyxoviridae), `3LJR` Parvovirus B19 VP2 (Parvoviridae)
- *Strongest convergence signal: 4 unrelated families, all α-helix rich*

**Cluster 5** — Mixed α/β, strongly hydrophilic
- `1E6J` HIV-1 CA C-domain (Retroviridae)
- `6WZO` SARS-CoV-2 N NTD (Coronaviridae)

**Cluster 6** — β-sheet dominant, near-neutral hydrophobicity
- `2BBV` Black Beetle Virus, `1STM` Satellite TMV, `1CWP` CCMV coat protein,
  `3J7L` BMV coat protein, `1AYO` Adenovirus fiber knob, `1KKE` Reovirus sigma1 head
- *Largest cluster: 5 families sharing a β-rich architecture*

### Evolutionary control (Cluster 1):
- `2TMV` + `1VTM` — both TMV strains cluster together as expected, validating the pipeline

---

## Repository Structure

```
viral-capsid-evolution/
├── notebooks/
│   ├── 01_data_collection.ipynb
│   ├── 02_structural_analysis.ipynb
│   ├── 03_phylogeny.ipynb
│   └── 04_ml_clustering.ipynb
├── data/
│   ├── metadata.csv
│   ├── sequences.fasta
│   ├── alignment.fasta
│   ├── features.csv
│   ├── features_clustered.csv
│   └── tree.nwk
├── structures/
│   └── *.cif
├── figures/
│   ├── dataset_overview.png
│   ├── secondary_structure_by_family.png
│   ├── heatmap_features.png
│   ├── pairplot_features.png
│   ├── phylo_tree.png
│   ├── phylo_vs_structure.png
│   ├── distance_matrix.png
│   ├── elbow_plot.png
│   ├── pca_clusters.png
│   ├── dendrogram.png
│   ├── cluster_vs_phylo.png
│   └── cluster_profiles.png
├── requirements.txt
└── README.md
```

---

## Installation

```bash
git clone https://github.com/timuryunisov662-ops/viral-capsid-evolution
cd viral-capsid-evolution
pip install -r requirements.txt
```

**External tools required:**
- [mkdssp](https://github.com/PDB-REDO/dssp) — secondary structure assignment
- [MAFFT](https://mafft.cbrc.jp/alignment/software/) — multiple sequence alignment

---

## Usage

Run notebooks in order:

```bash
jupyter lab
```

1. `01_data_collection.ipynb` — download structures and extract sequences
2. `02_structural_analysis.ipynb` — compute structural and physicochemical features
3. `03_phylogeny.ipynb` — multiple sequence alignment and phylogenetic tree
4. `04_ml_clustering.ipynb` — PCA, K-Means, hierarchical clustering

---

## Technologies

`Python` `BioPython` `scikit-learn` `MAFFT` `mkdssp` `pandas` `matplotlib` `seaborn` `scipy`

---

## Author

**Timur Yunisov**  
Biotechnology Engineering student, University "Prof. Dr. Asen Zlatarov", Burgas, Bulgaria  
[LinkedIn](https://linkedin.com/in/biotechnology-engineer) · [GitHub](https://github.com/timuryunisov662-ops)
