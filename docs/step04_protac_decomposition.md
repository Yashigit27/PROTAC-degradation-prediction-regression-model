# Step 4 — PROTAC Decomposition (in-depth)

This document explains **Step 4** of the PROTAC_V2 pipeline: splitting each full PROTAC SMILES into **warhead**, **linker**, and **E3 anchor** fragments. It lists every preceding step in order, every function called (with file paths), and how downstream steps consume the output.

**Notebook:** `notebooks/04_decompose_fragments.ipynb`  
**Core engine:** `src/protac_decompose.py`  
**Config:** `config.py`  
**All helpers live in `src/`.**

---

## Table of contents

1. [Full pipeline order (Steps 1–4)](#1-full-pipeline-order-steps-14)
2. [Step 4 at a glance](#2-step-4-at-a-glance)
3. [Inputs and outputs](#3-inputs-and-outputs)
4. [Notebook execution flow (line by line)](#4-notebook-execution-flow-line-by-line)
5. [Chemistry algorithm (A → Z)](#5-chemistry-algorithm-a--z)
6. [Function reference by module](#6-function-reference-by-module)
7. [Output columns](#7-output-columns)
8. [QC flags and `ml_ready`](#8-qc-flags-and-ml_ready)
9. [Downstream steps (5–7)](#9-downstream-steps-57)
10. [Constants and thresholds](#10-constants-and-thresholds)
11. [Troubleshooting](#11-troubleshooting)
12. [Python syntax & logic walkthrough (`protac_decompose.py`)](#12-python-syntax--logic-walkthrough-protac_decomposepy)

---

## 1. Full pipeline order (Steps 1–4)

Each step reads the previous CSV and writes the next. Step 4 is where the full PROTAC molecule is chemically split.

| Step | Notebook | Primary code | Input | Output |
|------|----------|--------------|-------|--------|
| **1** | `01_filter_dc50_cellline.ipynb` | inline pandas | `data/protac_db_4.0/protac.xlsx` | `data/01_filtered.csv` |
| **2** | `02_clean_dc50.ipynb` | **`src/dc50_utils.py`** | `data/01_filtered.csv` | `data/02_dc50_cleaned.csv` |
| **3** | `03_add_protac_id.ipynb` | inline pandas | `data/02_dc50_cleaned.csv` | `data/03_with_protac_id.csv` |
| **4** | `04_decompose_fragments.ipynb` | **`src/protac_decompose.py`** + **`src/ids.py`** | `data/03_with_protac_id.csv` + library Excel files | `data/04_decomposed.csv` |

### Step 1 — Filter rows

- **Goal:** Keep assay rows with both `DC50 (nM)` and `Assay (DC50/Dmax)` present.
- **Source:** `config.PROTAC_FILE` → `protac.xlsx`
- **Output:** `config.S01` → `data/01_filtered.csv`
- **src:** none (notebook only)

### Step 2 — Clean DC50

- **Goal:** Parse numeric DC50; drop empty values and simple inequalities (`<100`, `>1000`); keep multi-value strings like `2/8`.
- **Functions used:**
  - `src.dc50_utils.should_drop_dc50(val)` — returns `True` if row should be dropped
  - `src.dc50_utils.parse_dc50_nm(val)` — returns mean of numeric parts (e.g. `2/8` → `5.0`)
- **Output:** `config.S02` → adds column `dc50_nm`

### Step 3 — Add protac_id

- **Goal:** Assign serial integer ID `protac_id` (1 … N) for each remaining row.
- **Output:** `config.S03` → same columns as S02 + `protac_id` as first column

### Step 4 — Decompose (this document)

- **Goal:** For each PROTAC SMILES, find a linker template inside the molecule, cleave two bonds, label warhead vs E3 anchor, normalize fragment SMILES.
- **Output:** `config.S04` → `data/04_decomposed.csv` (~2,662 rows; ~2,217 `ok`)

---

## 2. Step 4 at a glance

A PROTAC is a **bifunctional molecule**: POI warhead — linker — E3 ligand anchor.

```
   [Warhead] —— linker —— [E3 anchor]
        ↑                    ↑
   matches Target      matches E3 ligase
   in warhead library  in E3 library
```

**Strategy:** linker-centric decomposition.

1. Index linker / warhead / E3 libraries from PROTAC-DB 4.0.
2. For each PROTAC, embed linker templates (longest first).
3. Find exactly **two** bonds where the linker connects to the rest of the molecule.
4. Cleave those bonds → 3 fragments (warhead | linker | anchor).
5. Score library matches on the two peripheral arms (Morgan fingerprint Tanimoto).
6. Normalize SMILES (`*_clean`, `*_capped`) and add QC flags.

```mermaid
flowchart TD
    S03["03_with_protac_id.csv"] --> NB["04_decompose_fragments.ipynb"]
    LX["linker.xlsx"] --> PL["prepare_linkers()"]
    WX["warhead.xlsx"] --> BG_W["build_groups()"]
    EX["e3_ligand.xlsx"] --> BG_E["build_groups(add_e3_aliases=True)"]
    PL --> DP["decompose_protac() per row"]
    BG_W --> DP
    BG_E --> DP
    S03 --> DP
    DP --> RTD["result_to_dict()"]
    RTD --> QC["add_qc_flags()"]
    QC --> NF["normalize_fragments()"]
    NF --> ID["make_protac_row_id()"]
    ID --> S04["04_decomposed.csv"]
```

---

## 3. Inputs and outputs

### Inputs (from `config.py`)

| Symbol | Path | Used for |
|--------|------|----------|
| `S03` | `data/03_with_protac_id.csv` | One row per assay; columns include `Smiles`, `Target`, `E3 ligase`, `protac_id`, `dc50_nm` |
| `LINKER_FILE` | `data/protac_db_4.0/linker.xlsx` | Linker core SMILES templates |
| `WARHEAD_FILE` | `data/protac_db_4.0/warhead.xlsx` | POI ligand library (indexed by `Target`) |
| `E3_FILE` | `data/protac_db_4.0/e3_ligand.xlsx` | E3 ligand library (indexed by `E3 ligase` / aliases) |

### Outputs

| File | Description |
|------|-------------|
| `data/04_decomposed.csv` | All rows from S03 + decomposition columns (ok + failed) |
| `data/04_decomposed_ok.csv` | Created in **Step 5a** — subset where `decomposition_status == "ok"` and capped fragments exist |

### Current run statistics (reference)

| Metric | Count |
|--------|------:|
| Input rows (S03 → S04) | 2,662 |
| `decomposition_status == ok` | 2,217 |
| `decomposition_status == failed` | 445 |
| `ml_ready == True` | 2,167 |

---

## 4. Notebook execution flow (line by line)

File: `notebooks/04_decompose_fragments.ipynb`

### 4.1 Setup paths and imports

```python
ROOT = Path.cwd()
if not (ROOT / "config.py").exists():
    ROOT = ROOT.parent
sys.path[:0] = [str(ROOT)]
from config import *
```

- Adds `PROTAC_V2/` to `sys.path` so both `config` and `src.*` import correctly.
- Run from `PROTAC_V2/` or `PROTAC_V2/notebooks/`.

### 4.2 Import decomposition + helpers

```python
from src.protac_decompose import (
    prepare_linkers, build_groups, decompose_protac,
    result_to_dict, add_qc_flags, normalize_fragments,
)
from src.ids import make_protac_row_id
```

| Import | Module | Role in notebook |
|--------|--------|------------------|
| `prepare_linkers` | `protac_decompose.py` | Build sorted linker template list |
| `build_groups` | `protac_decompose.py` | Index warhead/E3 libraries by target name |
| `decompose_protac` | `protac_decompose.py` | Main per-molecule engine |
| `result_to_dict` | `protac_decompose.py` | `DecompositionResult` → CSV columns |
| `add_qc_flags` | `protac_decompose.py` | Low-confidence / ambiguous flags |
| `normalize_fragments` | `protac_decompose.py` | `*_clean` and `*_capped` SMILES |
| `make_protac_row_id` | `ids.py` | Stable merge key for feature tables |

### 4.3 Load data and build libraries (once per run)

```python
df = pd.read_csv(S03)
linkers = prepare_linkers(pd.read_excel(LINKER_FILE))
wh = build_groups(pd.read_excel(WARHEAD_FILE))
e3 = build_groups(pd.read_excel(E3_FILE), add_e3_aliases=True)
```

**Order matters:**

1. `prepare_linkers` — linker templates sorted by heavy-atom count **descending** (longest linker tried first).
2. `build_groups(warhead)` — dict `{target_lower: [library bundles]}`.
3. `build_groups(e3, add_e3_aliases=True)` — same for E3, plus CRBN/VHL name aliases.

### 4.4 Per-row decomposition loop

For each row in `df`:

| # | Action | Function / API |
|---|--------|----------------|
| 1 | Read `Smiles` | `r.get("Smiles")` |
| 2 | Skip empty / invalid | append `{"decomposition_status": "invalid_smiles"}` |
| 3 | Parse SMILES | `Chem.MolFromSmiles(smi.strip())` |
| 4 | Decompose | `decompose_protac(mol, Target, E3 ligase, linkers, wh, e3, mode="fp")` |
| 5 | Serialize result | `result_to_dict(res)` → append to `rows` |

**Row inputs used by `decompose_protac`:**

- `mol` — RDKit molecule from full PROTAC SMILES
- `target_label` — `Target` column (POI name for warhead pool)
- `e3_label` — `E3 ligase` column (E3 pool)
- `mode="fp"` — Morgan fingerprint Tanimoto assignment (default; alternative is `"sub"` substructure mode)

### 4.5 Post-processing and save

```python
out = add_qc_flags(pd.concat([df, pd.DataFrame(rows)], axis=1))
out = normalize_fragments(out)
out["protac_row_id"] = make_protac_row_id(out)
out.to_csv(S04, index=False)
```

**Order:**

1. Horizontally merge original assay columns + decomposition columns.
2. Add QC boolean columns and `ml_ready`.
3. Add 6 normalized SMILES columns (`*_clean`, `*_capped` for each fragment).
4. Build `protac_row_id` from `Compound ID|Target|E3 ligase|Cell_Line|Treatment_Hours` (whichever exist).
5. Write `data/04_decomposed.csv`.

---

## 5. Chemistry algorithm (A → Z)

Source: module docstring and `decompose_protac()` in `protac_decompose.py`.

### Phase A — Library indexing (before the row loop)

```
prepare_linkers(linker_df)
  └─ _parse() each Smiles
  └─ skip if heavy atoms < LINKER_MIN_HEAVY (6)
  └─ sort by nHeavy descending

build_groups(warhead_df)
  └─ _bundle() each row → {mol, fp, key=Target.lower(), ...}
  └─ dedupe by compound_id

build_groups(e3_df, add_e3_aliases=True)
  └─ same as warhead, key = E3 ligase
  └─ alias: thalidomide/pomalidomide/lenalidomide → "crbn"
  └─ alias: VH032/VH101/VH298 → "vhl"
```

### Phase B — Per PROTAC molecule (`decompose_protac`)

For each linker template `lk` in `linker_rows` (longest first):

```
1. mol.GetSubstructMatches(lk["mol"])     → up to 64 embeddings
2. For each match atom set mt:
   a. cleave_into_three(mol, mt)
      └─ linker_exit_bonds() → must find exactly 2 exit bonds
      └─ Chem.FragmentOnBonds(..., addDummies=True)
      └─ must yield exactly 3 fragments
   b. pick_linker_idx() → fragment with max overlap with template
   c. Reject if template atoms split across fragments
   d. Reject if min(warhead_heavy, anchor_heavy) < 12
   e. classify_arms() → warhead vs anchor via library FP match
   f. Score: (min_arm_size, tanimoto_sum, margin, match_size)
3. Return FIRST linker template with any valid result (longest wins)
4. If none succeed → status "failed"
```

### Phase C — Fragment normalization (after all rows)

```
normalize_fragments(df)
  for warhead_smiles, linker_smiles_fragment, anchor_smiles:
    *_clean  ← clean_dummies()   # [27*] → [*]
    *_capped ← cap_with_h()      # [*] → H or delete for double bonds
```

### Visual: one successful cleavage

```
Full PROTAC:  [====WARHEAD====]-(linker)-[====E3 ANCHOR====]
                              ↑         ↑
                         bond A     bond B   ← exactly 2 linker exit bonds

FragmentOnBonds → 3 pieces:
  frag_warhead  |  frag_linker  |  frag_anchor
  (with [*])    |  (with 2 [*]) |  (with [*])

classify_arms compares frag_warhead & frag_anchor to libraries
```

---

## 6. Function reference by module

### 6.1 `src/protac_decompose.py`

Functions are grouped in the order they appear in the file and when they run.

#### Section 0 — Fingerprint and parsing helpers

| Function | Called by | Purpose |
|----------|-----------|---------|
| `morgan_fp(mol)` | `best_fp_match`, `_bundle` | Morgan bit vector (radius=2, 2048 bits) |
| `tanimoto(a, b)` | `best_fp_match`, `_classify_fp` | Tanimoto similarity between fingerprints |
| `best_fp_match(mol, pool)` | `_classify_fp` | Best library hit for one fragment |
| `_parse(smi)` | `prepare_linkers`, `_bundle` | Safe `MolFromSmiles`; returns `None` on failure |
| `_primary_key(name)` | `retrieve_pool` | Last alphanumeric token of label (fallback lookup) |

#### Section A — Library indexing

| Function | Called by | Purpose |
|----------|-----------|---------|
| `_bundle(row)` | `build_groups` | One library row → `{mol, fp, key, compound_id, Smiles, Name}` |
| `build_groups(df, add_e3_aliases=False)` | **notebook** | Target/E3 → list of library bundles |
| `retrieve_pool(groups, label)` | `decompose_protac` | Lookup warhead or E3 candidates for one PROTAC row |
| `prepare_linkers(linker_df, min_heavy=6)` | **notebook** | Linker templates sorted longest-first |

#### Section B — Cleavage primitives

| Function | Called by | Purpose |
|----------|-----------|---------|
| `linker_exit_bonds(mol, linker_atoms)` | `cleave_into_three` | Find 2 bonds connecting linker subgraph to rest |
| `cleave_into_three(mol, linker_atoms)` | `decompose_protac` | RDKit bond fragmentation → 3 sanitizable fragments |
| `pick_linker_idx(frag_sets, linker_set)` | `decompose_protac` | Identify which of 3 fragments is the linker |

#### Section C — Arm labelling

| Function | Called by | Purpose |
|----------|-----------|---------|
| `_safe_has_sub(frag, query)` | `classify_arms` (sub mode) | Substructure match without RDKit crash |
| `_classify_fp(...)` | `classify_arms` | Dual-orientation FP scoring; returns warhead, anchor, hits, margin |
| `classify_arms(frag_a, frag_b, pools, mode="fp")` | `decompose_protac` | Public API: `"fp"` or `"sub"` assignment |

#### Section D — Result type

| Class | Purpose |
|-------|---------|
| `DecompositionResult` | Dataclass holding status, 3 SMILES, library IDs, scores, notes |

#### Section E — Main engine

| Function | Called by | Purpose |
|----------|-----------|---------|
| `decompose_protac(mol, target, e3, linkers, wh, e3, mode="fp", ...)` | **notebook** | Full linker-centric decomposition for one molecule |

#### Section F — Fragment normalization

| Function | Called by | Purpose |
|----------|-----------|---------|
| `clean_dummies(smi)` | `normalize_fragments` | Collapse isotope-labelled dummies `[27*]` → `[*]` |
| `_cap_h(mol)` | `cap_with_h` | Replace dummy with H |
| `_cap_del(mol)` | `cap_with_h` | Delete dummy (double/triple bond exits) |
| `cap_with_h(smi)` | `normalize_fragments` | Standalone capped molecule SMILES |

#### Section G — Batch helpers (notebook post-process)

| Function | Called by | Purpose |
|----------|-----------|---------|
| `result_to_dict(res)` | **notebook** | Map `DecompositionResult` → flat dict for pandas |
| `add_qc_flags(df)` | **notebook** | Add confidence / ambiguity / `ml_ready` columns |
| `normalize_fragments(df)` | **notebook** | Add `*_clean` and `*_capped` for 3 fragment columns |

#### Re-export

Import functions directly from `src.protac_decompose`.

---

### 6.2 `src/ids.py`

Used only at the **end** of Step 4 for merge keys.

| Function | Purpose |
|----------|---------|
| `make_protac_row_id(df)` | Builds `protac_row_id = "Compound ID\|Target\|E3 ligase\|Cell_Line\|Treatment_Hours"` from columns present |
| `ROW_ID_PARTS` | Column order for the key |

---

### 6.3 Other `src/` modules (not used in Step 4)

| Module | Used in |
|--------|---------|
| `src/dc50_utils.py` | Step 2 |
| `src/protein_utils.py` | Step 6 |
| `src/linker_geom.py` | Step 7 |

Step 4 is entirely **`src/protac_decompose.py`** + **`src/ids.py`**.

---

## 7. Output columns

Columns added by Step 4 (on top of all original S03 assay columns):

### Status and notes

| Column | Meaning |
|--------|---------|
| `decomposition_status` | `"ok"`, `"failed"`, or `"invalid_smiles"` |
| `decomposition_notes` | Assignment tag (e.g. `dual_fp_warhead_and_e3`) or failure reason |

### Raw fragment SMILES (with `[*]` attachment dummies)

| Column | Fragment |
|--------|----------|
| `warhead_smiles` | POI-binding arm |
| `linker_smiles_fragment` | Linker piece (both attachment points) |
| `anchor_smiles` | E3-recruiting arm |

### Library provenance

| Column | Meaning |
|--------|---------|
| `linker_library_Compound_ID` | Matched linker template ID |
| `linker_library_Smiles_R` | R-group SMILES from linker library (if any) |
| `warhead_library_Compound_ID` | Best warhead library hit |
| `warhead_library_Smiles` | Warhead library SMILES |
| `warhead_match_morgan_tanimoto` | FP similarity warhead arm ↔ library |
| `e3_library_Compound_ID` | Best E3 library hit |
| `e3_library_Smiles` | E3 library SMILES |
| `e3_match_morgan_tanimoto` | FP similarity anchor arm ↔ library |
| `peripheral_assignment_margin` | \|score_orientation_A − score_orientation_B\| |
| `cleaved_bond_indices` | RDKit bond indices cleaved (pipe-separated) |

### Normalized SMILES (used downstream)

| Column | Meaning |
|--------|---------|
| `warhead_smiles_clean` | Isotope dummies stripped; `[*]` kept |
| `warhead_smiles_capped` | `[*]` capped with H → standalone molecule |
| `linker_smiles_fragment_clean` | Same for linker |
| `linker_smiles_fragment_capped` | Same for linker |
| `anchor_smiles_clean` | Same for anchor |
| `anchor_smiles_capped` | Same for anchor |

### Merge key

| Column | Meaning |
|--------|---------|
| `protac_row_id` | Primary key for joining descriptor files across steps |

---

## 8. QC flags and `ml_ready`

Added by `add_qc_flags()`:

| Column | True when |
|--------|-----------|
| `low_warhead_fp_confidence` | `warhead_match_morgan_tanimoto < 0.15` |
| `low_e3_fp_confidence` | `e3_match_morgan_tanimoto < 0.15` |
| `peripheral_assignment_ambiguous` | `peripheral_assignment_margin < 0.05` |
| `ml_ready` | `ok` AND all three QC flags are False |

**Interpretation:** A row can be `decomposition_status == ok` but not `ml_ready` if library matching is weak or warhead/anchor assignment is ambiguous. Downstream ML typically filters on `ml_ready` or uses `04_decomposed_ok.csv` from Step 5a.

---

## 9. Downstream steps (5–7)

Step 4 output feeds fragment-level descriptor computation.

| Step | Notebook | Reads from S04 | Key columns | Code modules |
|------|----------|----------------|-------------|--------------|
| **5a** | `05_warhead_anchor_descriptors.ipynb` | `S04` → writes `04_decomposed_ok.csv` | `warhead_smiles_capped`, `anchor_smiles_capped` | notebook (E3FP / ChemBERTa / MolFormer) |
| **5b** | (warhead/anchor — same notebook) | ok subset | capped SMILES | E3FP + ChemBERTa pipelines |
| **6** | `06_poi_e3_descriptors.ipynb` | `S04` (`decomposition_status == ok`) | `Uniprot`, `E3 ligase` | **`src/protein_utils.py`** (`fetch_sequence`, `embed_esm2`) |
| **7** | `07_linker_descriptors.ipynb` | `S04` (ok rows) | `linker_smiles_fragment_clean` | **`src/linker_geom.py`** (`linker_geometry`, `linker_flexibility`) |

### Dependency chain after Step 4

```
04_decomposed.csv
    ├─► 05: warhead/anchor E3FP + ChemBERTa  (needs *_capped)
    ├─► 06: POI + E3 ESM2 embeddings         (needs Target, E3 ligase, Uniprot)
    └─► 07: linker geometry + flex + E3FP    (needs linker_smiles_fragment_clean)
```

---

## 10. Constants and thresholds

Defined at top of `protac_decompose.py`:

| Constant | Value | Role |
|----------|------:|------|
| `RADIUS` | 2 | Morgan FP radius |
| `N_BITS` | 2048 | Morgan FP length |
| `LINKER_MIN_HEAVY` | 6 | Minimum linker template size |
| `PERIPHERAL_MIN_HEAVY` | 12 | Minimum heavy atoms on smaller arm |
| `FP_MATCH_MIN` | 0.15 | QC: low library confidence |
| `ASSIGN_MARGIN_MIN` | 0.05 | QC: ambiguous assignment |
| `MAX_LINKER_MATCHES` | 64 | Cap substructure match explosion |

### Decomposition modes

| `mode` | Behavior |
|--------|----------|
| `"fp"` (default) | Morgan Tanimoto on both arms vs both libraries |
| `"sub"` | Substructure hit counts; ties fall back to FP |

---

## 11. Troubleshooting

| Symptom | Likely cause | Where to look |
|---------|--------------|---------------|
| `invalid_smiles` | Empty or unparsable `Smiles` | Input row in S03 |
| `failed` + "No compatible linker embedding…" | No linker template embeds with exactly 2 exits | Linker library coverage; PROTAC structure unusual |
| `ok` but not `ml_ready` | Low FP score or ambiguous warhead/E3 swap | QC columns; inspect `decomposition_notes` |
| Import error `src.protac_decompose` | Wrong cwd or missing `sys.path` | Run notebook setup cell; cwd must be `PROTAC_V2/` or `notebooks/` |
| Step 7 linker errors | Bad `[*]` SMILES or conformer embed fail | `linker_smiles_fragment_clean`; see `lg_geom_status` / `lf_status` in Step 7 output |

---

## 12. Python syntax & logic walkthrough (`protac_decompose.py`)

This section explains **how the code is written**, not just what it does. Read it alongside `src/protac_decompose.py`.

### 12.0 Python patterns used everywhere

Before diving into each function, these syntax patterns repeat throughout the file:

| Pattern | Example in file | Meaning |
|---------|-----------------|--------|
| Type hints | `def build_groups(df, add_e3_aliases: bool = False) -> dict[str, list[dict]]:` | Function takes a bool (default `False`), returns a dict whose keys are strings and values are lists of dicts |
| `from __future__ import annotations` | line 32 | Lets you write `dict \| None` without quoting; types are evaluated lazily |
| `@dataclass` | `DecompositionResult` | Auto-generates `__init__` for a structured result object |
| `field(default_factory=list)` | `cleaved_bond_indices` | Empty list created per instance (avoids shared mutable default bug) |
| `dict.setdefault(key, [])` | `groups.setdefault(b["key"], []).append(b)` | If key missing, create empty list, then append — classic **group-by** pattern |
| `for _, row in df.iterrows():` | library loops | `_` ignores row index; `row` is a pandas Series (dict-like) |
| `row.get("Smiles")` | `_bundle`, `_parse` | Safe column access; returns `None` if column missing |
| List comprehension | `[x for lst in list(groups.values()) for x in lst]` | Flatten all bundles from all groups into one list |
| Tuple unpacking | `wm, am, lm, wh_hit, ... = best` | Assign many return values at once |
| Lexicographic compare | `key = (min_side, wh_s + e3_s, margin, len(mt))` then `key > best_key` | Python compares tuples element-by-element left to right |
| `Literal["fp", "sub"]` | `mode` parameter | Type checker knows only these two strings are valid |
| `Sequence[dict]` | `linker_rows` | Any ordered list/tuple of dicts (not necessarily a `list`) |
| RDKit mol objects | `Chem.MolFromSmiles`, `mol.GetSubstructMatches` | Chemistry handled by RDKit C++ backend; Python holds wrapper objects |

**Data shape after indexing:**

```python
# build_groups output (warhead example):
wh = {
    "brd4": [bundle1, bundle2, ...],   # each bundle is a dict
    "btk":  [bundle3, ...],
}

# prepare_linkers output:
linkers = [
    {"compound_id": 42, "Smiles": "...", "mol": <RDKitMol>, "nHeavy": 28, ...},
    {"compound_id": 17, "Smiles": "...", "mol": <RDKitMol>, "nHeavy": 22, ...},
    # sorted longest (nHeavy) first
]
```

Each **bundle** (from `_bundle`) looks like:

```python
{
    "compound_id": 123,
    "Smiles": "CC(=O)Nc1ccccc1",
    "mol": <RDKit Mol object>,
    "fp": <2048-bit Morgan fingerprint>,
    "key": "brd4",           # lowercased Target or E3 ligase
    "Name": "JQ1 derivative",
}
```

---

### 12.1 `_parse(smi)` — safe SMILES → molecule

```python
def _parse(smi):
    if smi is None or str(smi).strip() == "" or str(smi).lower() == "nan":
        return None
    return Chem.MolFromSmiles(str(smi).strip())
```

| Line | Logic |
|------|-------|
| Guard clause | Reject `None`, blank strings, and pandas NaN rendered as `"nan"` |
| `str(smi).strip()` | Excel/CSV may have trailing spaces |
| `Chem.MolFromSmiles(...)` | RDKit parser; returns `None` if SMILES is chemically invalid |
| Return `None` | Caller skips bad rows instead of crashing |

**Why a helper:** Every library row and linker row goes through the same validation once.

---

### 12.2 `_bundle(row)` — one Excel row → searchable dict

```python
def _bundle(row) -> dict | None:
    mol = _parse(row.get("Smiles"))
    if mol is None:
        return None
    tgt = row.get("Target")
    name = row.get("Name")
    return {
        "compound_id": row.get("Compound ID"),
        "Smiles": str(row.get("Smiles")).strip(),
        "mol": mol,
        "fp": morgan_fp(mol),
        "key": "" if tgt is None or str(tgt).strip() == "" else str(tgt).strip().lower(),
        "Name": "" if name is None or str(name).lower() == "nan" else str(name),
    }
```

| Field | Source column | Purpose |
|-------|---------------|---------|
| `compound_id` | `Compound ID` | Deduplication key |
| `mol` | parsed `Smiles` | Substructure matching later |
| `fp` | precomputed Morgan FP | Fast Tanimoto without re-fingerprinting every comparison |
| `key` | `Target` (warhead) or `E3 ligase` (E3 file) | **Dictionary key** for grouping |
| `Name` | `Name` | Used only for E3 alias rules (`lenalidomide` → `crbn`) |

**Note:** For E3 library Excel, the grouping column is still read as `Target` in the Excel schema (PROTAC-DB convention) — that becomes `key`.

Returns `None` if SMILES fails → row silently skipped.

---

### 12.3 `build_groups(df, add_e3_aliases=False)` — full logic

This is the function that turns a warhead or E3 **library DataFrame** into a **lookup dictionary**.

#### Source code (annotated)

```python
def build_groups(df, add_e3_aliases: bool = False) -> dict[str, list[dict]]:
    groups: dict[str, list[dict]] = {}          # (1) empty accumulator

    for _, row in df.iterrows():                # (2) loop every library row
        b = _bundle(row)                        # (3) parse row → bundle or None
        if b is None or not b["key"]:           # (4) skip bad SMILES or empty Target
            continue
        groups.setdefault(b["key"], []).append(b)  # (5) bucket by key

    if add_e3_aliases:                          # (6) E3-only extra indexing
        for b in [x for lst in list(groups.values()) for x in lst]:
            nm = b["Name"].lower()
            if any(t in nm for t in ("thalid", "pomalid", "lenalid")) or nm.startswith("td-"):
                groups.setdefault("crbn", []).append(b)
            if "vh032" in nm or nm.startswith(("vh101", "vh298")):
                groups.setdefault("vhl", []).append(b)

    for k, lst in list(groups.items()):       # (7) dedupe within each bucket
        seen, dedup = set(), []
        for b in lst:
            if b["compound_id"] in seen:
                continue
            seen.add(b["compound_id"])
            dedup.append(b)
        groups[k] = dedup

    return groups                               # (8) final dict
```

#### Step-by-step explanation

**(1) Initialize empty dict**

```python
groups: dict[str, list[dict]] = {}
```

- Keys = protein target names (`"brd4"`, `"btk"`, `"crbn"`, …) all **lowercase**
- Values = list of bundle dicts sharing that target

**(2–3) Iterate rows**

```python
for _, row in df.iterrows():
    b = _bundle(row)
```

- `df` comes from `pd.read_excel(WARHEAD_FILE)` or `E3_FILE`
- Each `row` has columns like `Compound ID`, `Smiles`, `Target`, `Name`

**(4) Filter invalid entries**

```python
if b is None or not b["key"]:
    continue
```

- `not b["key"]` is True for empty string `""` — row has no target label to index under

**(5) Group-by with `setdefault` — core pattern**

```python
groups.setdefault(b["key"], []).append(b)
```

Equivalent longer form:

```python
if b["key"] not in groups:
    groups[b["key"]] = []
groups[b["key"]].append(b)
```

**Example:** After processing 3 warhead rows for BRD4:

```python
groups["brd4"] == [bundle_JQ1, bundle_BI2536, bundle_xyz]
```

**(6) E3 aliases — only when `add_e3_aliases=True`**

Called as:

```python
e3 = build_groups(pd.read_excel(E3_FILE), add_e3_aliases=True)
```

Flatten all bundles:

```python
[x for lst in list(groups.values()) for x in lst]
```

This is a **nested list comprehension** — every bundle appears once per original key, then may be **copied into additional keys**:

| Condition on `Name` (lowercased) | Also indexed under |
|----------------------------------|-------------------|
| contains `thalid`, `pomalid`, or `lenalid`, OR starts with `td-` | `"crbn"` |
| contains `vh032`, OR starts with `vh101` or `vh298` | `"vhl"` |

**Why:** PROTAC rows say `E3 ligase = "CRBN"` but library compound might be named `"Lenalidomide"` indexed originally under a different `Target` field. Aliases let `retrieve_pool(groups, "CRBN")` still find lenalidomide-like ligands.

**Important:** This **appends the same bundle object** to multiple keys — not a deep copy. Dedup step handles duplicate `compound_id` within each key's list.

**(7) Deduplicate by `compound_id`**

```python
for k, lst in list(groups.items()):
```

`list(groups.items())` snapshots keys — safe if dict changes during iteration (it doesn't here, but defensive).

```python
seen, dedup = set(), []
for b in lst:
    if b["compound_id"] in seen:
        continue
    seen.add(b["compound_id"])
    dedup.append(b)
groups[k] = dedup
```

After alias copying, `"crbn"` might list the same compound twice — keep first occurrence only.

**(8) Return**

Warhead call:

```python
wh = build_groups(pd.read_excel(WARHEAD_FILE))
# wh["brd4"] → all warheads for BRD4 target
```

E3 call:

```python
e3 = build_groups(pd.read_excel(E3_FILE), add_e3_aliases=True)
# e3["crbn"] → CRBN ligands + thalidomide/lenalidomide aliases
```

#### Concrete mini example

**Input DataFrame (E3 library, simplified):**

| Compound ID | Smiles | Target | Name |
|-------------|--------|--------|------|
| 1 | `O=C1NC(=O)c2ccc(...)` | cereblon | Lenalidomide |
| 2 | `O=C1NC(=O)c2ccc(...)TD` | cereblon | Pomalidomide |

After pass (5):

```python
groups["cereblon"] = [bundle_1, bundle_2]
```

After pass (6) with aliases:

```python
groups["crbn"] = [bundle_1, bundle_2]   # both match "lenalid"/"pomalid" in Name
```

After pass (7): unchanged if IDs unique.

When a PROTAC has `E3 ligase = "CRBN"`, later `retrieve_pool(e3, "CRBN")` lowercases to `"crbn"` and finds both ligands.

---

### 12.4 `retrieve_pool(groups, label)` — lookup for one PROTAC row

```python
def retrieve_pool(groups: dict[str, list[dict]], label: str) -> list[dict]:
    if label is None or str(label).strip() == "" or str(label).lower() == "nan":
        return []
    key = str(label).strip().lower()
    cand = list(groups.get(key, []))
    pk = _primary_key(label)
    if pk and pk != key:
        cand.extend(groups.get(pk, []))
    seen, out = set(), []
    for b in cand:
        if b["compound_id"] in seen:
            continue
        seen.add(b["compound_id"])
        out.append(b)
    return out
```

| Step | Syntax | Purpose |
|------|--------|---------|
| Early exit | empty/`nan` label → `[]` | PROTAC missing Target or E3 |
| Primary lookup | `groups.get(key, [])` | Exact lowercased match |
| Fallback | `_primary_key(label)` | `"BRD4 (BET)"` → `"bet"` won't help; `"Protein BRD4"` → last token |
| Merge + dedupe | extend then filter by `compound_id` | Fallback may duplicate entries |

**Called inside `decompose_protac`:**

```python
warhead_pool = retrieve_pool(warhead_groups, target_label)  # from PROTAC "Target"
e3_pool = retrieve_pool(e3_groups, e3_label)                # from PROTAC "E3 ligase"
```

These pools are the **candidate library molecules** used to score the two cleaved arms.

---

### 12.5 `prepare_linkers(linker_df)` — sorted template list

```python
rows = []
for _, row in linker_df.iterrows():
    mol = _parse(row.get("Smiles"))
    if mol is None or mol.GetNumHeavyAtoms() < min_heavy:
        continue
    rows.append({...})
rows.sort(key=lambda r: -r["nHeavy"])
return rows
```

| Syntax | Meaning |
|--------|---------|
| `mol.GetNumHeavyAtoms()` | RDKit: count non-hydrogen atoms |
| `min_heavy=6` | Skip tiny linkers (default `LINKER_MIN_HEAVY`) |
| `sort(key=lambda r: -r["nHeavy"])` | Descending sort; `-` negates for reverse order |
| Returns `list[dict]` not `dict` | Linkers aren't grouped by name — tried sequentially by size |

Unlike `build_groups`, linkers use a **flat list** because decomposition tries each template in order until one works.

---

### 12.6 `linker_exit_bonds(mol, linker_atoms)` — graph logic

```python
lset = set(linker_atoms)   # atom indices from substructure match
bonds: list[int] = []
for idx in lset:
    nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()]
    inside = [n for n in nbrs if n in lset]
    outside = sorted(n for n in nbrs if n not in lset)
    if len(inside) == 1 and outside:
        bond = mol.GetBondBetweenAtoms(idx, outside[0])
        ...
```

**Graph interpretation:** Treat matched linker atoms as a subgraph. An **exit atom** is a linker atom with:

- exactly **1** neighbor still inside the linker
- at least **1** neighbor outside the linker

That is a **leaf/end** of the linker chain touching the rest of the PROTAC.

```
  WARHEAD ——o—[linker chain]—o—— ANCHOR
              ↑ exit bond    ↑ exit bond
```

| `len(bonds)` | Result |
|--------------|--------|
| 2 | Valid bifunctional linker → return sorted bond indices |
| 0, 1, 3+ | `None` → cleavage rejected |

---

### 12.7 `cleave_into_three(mol, linker_atoms)` — RDKit fragmentation

```python
cut = Chem.FragmentOnBonds(mol, bonds, addDummies=True)
sets = [frozenset(fs) for fs in Chem.GetMolFrags(cut, asMols=False, sanitizeFrags=False)]
frags = []
for fm in Chem.GetMolFrags(cut, asMols=True, sanitizeFrags=False):
    try:
        Chem.SanitizeMol(fm)
    except Exception:
        return None
    frags.append(fm)
return (frags, sets, bonds) if len(frags) == 3 else None
```

| API | Role |
|-----|------|
| `FragmentOnBonds(mol, bonds, addDummies=True)` | Split molecule at bond indices; insert `[*]` dummy atoms at cuts |
| `GetMolFrags(..., asMols=False)` | Returns atom-index sets per fragment |
| `frozenset(fs)` | Immutable set — used for overlap math |
| `GetMolFrags(..., asMols=True)` | Returns separate RDKit mol objects per fragment |
| `SanitizeMol(fm)` | Validate valence/aromaticity; fail → whole cleavage rejected |

Returns tuple `(frags, sets, bonds)` or `None`.

---

### 12.8 `pick_linker_idx(frag_sets, linker_set)` — one-liner logic

```python
return max(range(len(frag_sets)), key=lambda i: len(linker_set & set(frag_sets[i])))
```

| Piece | Meaning |
|-------|---------|
| `linker_set & set(frag_sets[i])` | Set intersection — atoms shared between template and fragment *i* |
| `len(...)` | How many template atoms landed in this fragment |
| `max(..., key=...)` | Index of fragment with **largest overlap** = linker piece |

The other two indices (not `lidx`) become warhead and anchor candidates.

---

### 12.9 `_classify_fp(...)` — assign warhead vs anchor

```python
a_wh, hit_wh_a = best_fp_match(frag_a, warhead_pool)
a_e3, hit_e3_a = best_fp_match(frag_a, e3_pool)
b_wh, hit_wh_b = best_fp_match(frag_b, warhead_pool)
b_e3, hit_e3_b = best_fp_match(frag_b, e3_pool)
s1, s2 = a_wh + b_e3, a_e3 + b_wh
margin = abs(s1 - s2)
```

**Two orientations:**

| Orientation | frag_a role | frag_b role | Total score |
|-------------|-------------|-------------|-------------|
| s1 | warhead | E3 anchor | `a_wh + b_e3` |
| s2 | E3 anchor | warhead | `a_e3 + b_wh` |

Pick orientation with higher sum. `margin` measures confidence — small margin means swap is ambiguous.

```python
if s1 >= s2:
    return frag_a, frag_b, hit_wh_a, hit_e3_b, a_wh, b_e3, margin, tag
return frag_b, frag_a, hit_wh_b, hit_e3_a, b_wh, a_e3, margin, tag
```

Returns 8 values (tuple unpacking in caller):

1. warhead mol
2. anchor mol
3. warhead library hit dict (or None)
4. E3 library hit dict (or None)
5. warhead Tanimoto score
6. E3 Tanimoto score
7. assignment margin
8. tag string for `decomposition_notes`

---

### 12.10 `decompose_protac(...)` — main loop syntax

```python
for lk in linker_rows:                                    # outer: each linker template
    matches = mol.GetSubstructMatches(lk["mol"], uniquify=True, maxMatches=64)
    if not matches:
        continue

    best_key, best = None, None                           # reset per template
    for mt in matches:                                    # inner: each embedding
        lset = set(mt)
        cut = cleave_into_three(mol, mt)
        if cut is None:
            continue
        frags, sets, bonds = cut

        lidx = pick_linker_idx(sets, lset)
        if len(lset & set(sets[lidx])) != len(lset):
            continue                                      # template split — reject

        fa, fb = (frags[i] for i in range(3) if i != lidx)  # generator → two arms
        min_side = min(fa.GetNumHeavyAtoms(), fb.GetNumHeavyAtoms())
        if min_side < peripheral_min_heavy:
            continue

        wm, am, wh_hit, e3_hit, wh_s, e3_s, margin, tag = classify_arms(...)

        key = (min_side, wh_s + e3_s, margin, len(mt))
        if best_key is None or key > best_key:
            best_key = key
            best = (wm, am, frags[lidx], wh_hit, e3_hit, wh_s, e3_s, margin, tag, bonds)

    if best is None:
        continue                                            # try next linker template

    return DecompositionResult(status="ok", ...)          # FIRST success wins
```

**Key syntax points:**

| Line | Explanation |
|------|-------------|
| `GetSubstructMatches(lk["mol"], ...)` | Finds where linker template sits inside full PROTAC; returns tuple of atom-index tuples |
| `(frags[i] for i in range(3) if i != lidx)` | Generator expression — the two fragments that aren't the linker |
| `key = (min_side, wh_s + e3_s, margin, len(mt))` | Tuple scoring — Python compares left-to-right |
| `if best_key is None or key > best_key` | First valid match sets `best`; later only replaces if strictly better |
| `return` inside outer loop | **First linker template** with any valid cleavage wins (list already sorted longest-first) |
| Final `return DecompositionResult(status="failed", ...)` | Only reached if every template failed |

---

### 12.11 Fragment normalization syntax

#### `clean_dummies(smi)`

```python
_ISOTOPE_DUMMY = re.compile(r"\[\d+\*\]")   # matches [27*], [1*], etc.

mol = Chem.MolFromSmiles(_ISOTOPE_DUMMY.sub("[*]", smi))
```

- `re.sub("[*]", smi)` replaces isotope-labelled dummies with generic `[*]`
- Re-parse through RDKit to canonicalize

#### `cap_with_h(smi)`

```python
for strategy in (_cap_h, _cap_del):
    try:
        return Chem.MolToSmiles(strategy(mol))
    except Exception:
        continue
```

- Tries hydrogen cap first (`atomic num 0 → 1`)
- Falls back to deleting dummy atom
- Tuple `(_cap_h, _cap_del)` iterates function references — no parentheses = not called yet

---

### 12.12 Batch helpers — pandas syntax

#### `add_qc_flags(df)`

```python
ok = df["decomposition_status"] == "ok"
df["low_warhead_fp_confidence"] = ok & df["warhead_match_morgan_tanimoto"].fillna(0).lt(FP_MATCH_MIN)
```

| Piece | Meaning |
|-------|---------|
| `ok` | Boolean Series — True only for successful decompositions |
| `ok & condition` | Element-wise AND — QC flags only apply to `ok` rows |
| `.fillna(0)` | Missing Tanimoto → 0 (treated as low confidence) |
| `.lt(FP_MATCH_MIN)` | Less than 0.15 |
| `~df["low_..."]` | Bitwise NOT on boolean Series |

#### `normalize_fragments(df)`

```python
for col in FRAGMENT_COLS:
    df[f"{col}_clean"] = df[col].apply(clean_dummies)
    df[f"{col}_capped"] = df[col].apply(cap_with_h)
```

- `FRAGMENT_COLS` = `["warhead_smiles", "linker_smiles_fragment", "anchor_smiles"]`
- f-string column names: `warhead_smiles_clean`, etc.
- `.apply(func)` — calls `clean_dummies` / `cap_with_h` on every cell in the column

#### `result_to_dict(res)`

```python
if res.status != "ok":
    return {"decomposition_status": res.status, "decomposition_notes": res.notes}
```

Failed/invalid rows only get 2 columns — keeps CSV sparse for failures.

```python
"cleaved_bond_indices": "|".join(str(x) for x in res.cleaved_bond_indices),
```

Joins bond indices into one string for CSV storage (e.g. `"14|27"`).

---

### 12.13 End-to-end variable flow (one PROTAC row)

```
Excel libraries
    │
    ├─ build_groups(warhead_df)  ──► wh: dict[str, list[bundle]]
    ├─ build_groups(e3_df, True) ──► e3: dict[str, list[bundle]]
    └─ prepare_linkers(linker_df) ──► linkers: list[dict]

CSV row: Smiles, Target="BRD4", E3 ligase="CRBN"
    │
    ├─ Chem.MolFromSmiles(Smiles) ──► mol
    │
    └─ decompose_protac(mol, "BRD4", "CRBN", linkers, wh, e3)
           │
           ├─ retrieve_pool(wh, "BRD4")     ──► warhead_pool (list of bundles)
           ├─ retrieve_pool(e3, "CRBN")     ──► e3_pool
           │
           └─ for lk in linkers (longest first):
                  GetSubstructMatches ──► matches
                  cleave_into_three     ──► 3 frags
                  classify_arms         ──► warhead mol, anchor mol, scores
                  DecompositionResult   ──► result_to_dict ──► one CSV row dict
```

---

## Quick reference — call order for one PROTAC row

```
Chem.MolFromSmiles(full_protac_smiles)
  └─ decompose_protac(mol, Target, E3 ligase, linkers, wh, e3, mode="fp")
       ├─ retrieve_pool(warhead_groups, Target)
       ├─ retrieve_pool(e3_groups, E3 ligase)
       └─ for each linker template (longest first):
            ├─ GetSubstructMatches(linker_mol)
            └─ for each match:
                 ├─ cleave_into_three()
                 │    └─ linker_exit_bonds()
                 ├─ pick_linker_idx()
                 ├─ classify_arms() → _classify_fp()
                 │    └─ best_fp_match() → morgan_fp(), tanimoto()
                 └─ score & keep best
  └─ result_to_dict(DecompositionResult)

# After all rows:
add_qc_flags(merged_df)
normalize_fragments(df)  → clean_dummies(), cap_with_h()
make_protac_row_id(df)
df.to_csv(S04)
```

---

*Generated for PROTAC_V2 pipeline. Core algorithm: `src/protac_decompose.py`.*
