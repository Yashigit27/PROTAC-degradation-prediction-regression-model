# PROTAC DC50 regression

Supervised regression of **log10 DC50 (nM)** from PROTAC-DB 4.0. A PROTAC is treated as a ternary object (warhead, linker, anchor) plus the POI and E3 proteins and the assay context (cell line, treatment hours).

This repository is the computational pipeline. Held-out scores are not published here.

## Graphical abstract

![End-to-end pipeline](assets/graphical_abstract.png)

*Curation, compound-grouped split, covariate encoding, Optuna search, held-out test. Six regressors share the same protocol.*

## Concept

A PROTAC (proteolysis-targeting chimera) is heterobifunctional: a warhead binds the protein of interest (POI), an anchor binds an E3 ligase, and a linker joins the two. DC50 is the concentration at half-maximal target degradation. It is assay-dependent (cell line and time), so the model is not structure-only.

The design choice is **block-wise representation**:

1. Cleave the intact SMILES into warhead / linker / anchor.
2. Encode each ligand block and the full molecule with chemistry models.
3. Encode POI and E3 sequences with a protein language model.
4. Parse assay text into cell line and hours, then concatenate as covariates.

Warhead and anchor always use the **same** ligand encoder so an ablation (E3FP vs MolFormer) changes one factor only.

![PROTAC anatomy and cleavage](assets/protac_anatomy.png)

## Data and labels

Source: [PROTAC-DB 4.0](http://cadd.zju.edu.cn/protacdb/).

1. Keep rows with both `DC50 (nM)` and `Assay (DC50/Dmax)`.
2. Drop empty values, inequalities (`<`, `>`), and ranges. Parse a point estimate in nM. Target is `dc50_log10`.
3. Assign a stable `protac_id`. Attach PROTAC-DB `Compound ID` for grouping.
4. Decompose SMILES (linker-centric): embed the longest matching linker core, require two exit bonds, assign arms by Morgan Tanimoto against warhead and E3-ligand libraries. Short linkers (>= 4 heavy atoms) are allowed.

Modeling rows also require a parsed **cell line** and **treatment hours**. Slash DC50 values aligned to multiple cell lines are expanded so one row is one (compound, cell, hours, DC50) tuple.

## Feature blocks

One family per part. The paper combination is ESM-2 (POI and E3), E3FP (warhead and anchor), ETKDG linker geometry, MolCLR on the intact PROTAC.

| Block | Encoder | Role |
|---|---|---|
| POI | ESM-2 | target protein sequence |
| E3 | ESM-2 | ligase sequence |
| Warhead | E3FP (3D) or MolFormer | POI ligand |
| Anchor | same as warhead | E3 ligand |
| Linker | 10x ETKDG geometry (or flex / E3FP) | spacer |
| Intact PROTAC | MolCLR (or GNN) | global ligand |

Eighteen merge tables exist in principle (3 ligand x 3 linker x 2 full-molecule). Downstream ML uses the E3FP and MolFormer tables with linker geometry and MolCLR.

![Feature blocks](assets/feature_blocks.png)

After merge, any row with a missing feature in that combination is dropped.

## Split, encoding, models

**Split.** 70 / 15 / 15 by `Compound ID` (`group_id`). All assays of one compound stay in one fold. This tests new molecules, not new assays of seen molecules.

**Encoding (paper models).** Cell lines with train count >= 5 are one-hot. Rare and unseen lines map to `cell__other`. `Treatment_Hours` is numeric. IDs (`protac_id`, `Compound ID`, `group_id`) are never features.

**Search.** Optuna, 1000 trials, 5-fold GroupKFold on the training compounds, seed 42.

**Regressors.** Elastic net, PLS, random forest, XGBoost, LightGBM, HistGradientBoosting. Same search budget and split for all.

**Ablation.** Notebook `14c` swaps warhead/anchor E3FP for MolFormer and **locks** the `14b` Compound IDs, so the encoder is the only change.

## Notebooks (run in order)

| Step | Notebook | What it does |
|---|---|---|
| 1 | `01_filter_dc50_cellline.ipynb` | Keep DC50 + assay text |
| 2 | `02_clean_dc50.ipynb` | Numeric `dc50_nm` |
| 3 | `03_add_protac_id.ipynb` | Row ID |
| 4 | `04_decompose_fragments.ipynb` | Warhead / linker / anchor |
| 5 | `05_warhead_anchor_descriptors.ipynb` | E3FP, ChemBERTa, MolFormer |
| 6 | `06_poi_e3_descriptors.ipynb` | ESM-2 |
| 7 | `07_linker_descriptors.ipynb` | Geometry / flex / E3FP |
| 8-9 | `08_protac_gnn.ipynb`, `09_protac_molclr.ipynb` | Intact-molecule embeddings |
| 10-11 | `10_merge_combinations.ipynb`, `11_clean_merged.ipynb` | Combo tables, drop incomplete rows |
| 12 | `12_preprocess_expand_assay.ipynb` | Cell + hours, `dc50_log10` (E3FP) |
| 12b | `12b_preprocess_expand_assay.ipynb` | Same for MolFormer |
| 13 | `13_ml_train_models.ipynb` | Lean matrix + compound split (E3FP) |
| 13b | `13b_ml_lean_split.ipynb` | Same for MolFormer |
| 14 | `14_rf_optuna_tuning.ipynb` | Optuna before the paper encoding |
| 14b | `14b_encode_eda_models.ipynb` | Paper protocol, E3FP ligands |
| 14c | `14c_encode_eda_models.ipynb` | MolFormer ligands, locked 14b split |

Helpers live in `src/` (`protac_decompose`, `dc50_utils`, `protein_utils`, `linker_geom`, `ids`). Paths are in `config.py`.

## Layout

```
PROTAC_V2/
  config.py
  src/
  notebooks/
  models/          MolCLR and GNN weights
  data/            tables, splits, metrics CSVs
  assets/          figures used in this README
```

GitHub rejects files over 100 MB. Full `data/merged/` and `data/merged_clean/` dumps stay local except the two E3FP / MolFormer CSVs intended for this work. Manuscript files in `docs/` are local only.

## Data use

PROTAC-DB tables are from the original authors. Recheck their license before redistribution. Sequence embeddings and pretrained MolCLR / GNN weights are generated or loaded by Steps 6, 8, and 9.
