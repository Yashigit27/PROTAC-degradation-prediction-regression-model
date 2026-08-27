"""PROTAC decomposition — split a full PROTAC SMILES into warhead, linker, anchor.

Pipeline (chemoinformatics, A → Z):

  A. Index libraries: linker cores (longest first), warhead pool by Target,
     E3 pool by E3 ligase (with CRBN/VHL name aliases).
  B. For each PROTAC row:
       1. Embed each linker core inside the full PROTAC (longest first).
       2. Identify exactly TWO bonds joining the linker subgraph to the rest
          (bifunctional connector requirement).
       3. Cleave those bonds with RDKit FragmentOnBonds -> 3 fragments.
       4. The linker fragment must contain ALL atoms of the matched template
          (rejects cuts that split the linker core).
       5. Reject cleavages where the smaller peripheral arm is < 12 heavy
          atoms (no sliver arms posing as warhead/anchor).
       6. Label peripherals as warhead vs E3 anchor by best library match
          (Morgan Tanimoto in "fp" mode, substructure containment + FP
          fallback in "sub" mode).
       7. Score the embedding by (min_arm_size, Tanimoto_sum, assignment
          margin, linker match size); keep the best per linker template.
       8. Return on the FIRST linker template that yields any valid result
          (longest valid linker wins).
  C. Post-decomposition fragment normalisation:
       * *_clean  — isotope-stripped, [*] attachment marker kept.
       * *_capped — [*] replaced with H (or deleted for double/triple
                    bond exits), giving a sanitisable standalone molecule.

Every step has an explicit chemical justification and a fail-safe; ambiguous
assignments are flagged via QC columns rather than silently forced.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Literal, Sequence

import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdMolDescriptors

# ---------- Constants (chemistry-validated thresholds) ----------
RADIUS = 2                       # Morgan FP radius (capture 4-bond environments)
N_BITS = 2048                    # Morgan FP length
LINKER_MIN_HEAVY = 4             # keep short connectors (many PROTACs use 4–5 atom linkers)
PERIPHERAL_MIN_HEAVY = 12        # min heavy atoms on the smaller arm
FP_MATCH_MIN = 0.15              # QC: low-confidence library Tanimoto
ASSIGN_MARGIN_MIN = 0.05         # QC: ambiguous warhead/anchor assignment
MAX_LINKER_MATCHES = 64          # cap symmetric-repeat explosion

FRAGMENT_COLS = ["warhead_smiles", "linker_smiles_fragment", "anchor_smiles"]
_ISOTOPE_DUMMY = re.compile(r"\[\d+\*\]")


# ====================================================================
# 0. Fingerprint and parsing helpers
# ====================================================================
def morgan_fp(mol):
    return rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, RADIUS, nBits=N_BITS)


def tanimoto(a, b) -> float:
    try:
        return float(DataStructs.TanimotoSimilarity(a, b))
    except Exception:
        return 0.0


def best_fp_match(mol, pool) -> tuple[float, dict | None]:
    if not pool:
        return 0.0, None
    fp = morgan_fp(mol)
    best_s, best_b = -1.0, None
    for b in pool:
        s = tanimoto(fp, b["fp"])
        if s > best_s:
            best_s, best_b = s, b
    return float(best_s), best_b


def _parse(smi):
    if smi is None or str(smi).strip() == "" or str(smi).lower() == "nan":
        return None
    return Chem.MolFromSmiles(str(smi).strip())


def _primary_key(name) -> str:
    if name is None or str(name).strip() == "" or str(name).lower() == "nan":
        return ""
    toks = re.findall(r"[A-Za-z0-9\-+]+", str(name))
    return toks[-1].lower() if toks else str(name).strip().lower()


# ====================================================================
# A. Library indexing
# ====================================================================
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


def build_groups(df, add_e3_aliases: bool = False) -> dict[str, list[dict]]:
    """Index library rows by lowercased Target; optionally add CRBN/VHL aliases.

    Chemistry: PROTAC rows specify Target/E3 ligase as text; libraries do too.
    Lower-casing + alias mapping bridges naming drift (e.g. lenalidomide ->
    indexed under 'crbn', VH032 -> indexed under 'vhl').
    """
    groups: dict[str, list[dict]] = {}
    for _, row in df.iterrows():
        b = _bundle(row)
        if b is None or not b["key"]:
            continue
        groups.setdefault(b["key"], []).append(b)

    if add_e3_aliases:
        for b in [x for lst in list(groups.values()) for x in lst]:
            nm = b["Name"].lower()
            if any(t in nm for t in ("thalid", "pomalid", "lenalid")) or nm.startswith("td-"):
                groups.setdefault("crbn", []).append(b)
            if "vh032" in nm or nm.startswith(("vh101", "vh298")):
                groups.setdefault("vhl", []).append(b)

    for k, lst in list(groups.items()):
        seen, dedup = set(), []
        for b in lst:
            if b["compound_id"] in seen:
                continue
            seen.add(b["compound_id"])
            dedup.append(b)
        groups[k] = dedup
    return groups


def retrieve_pool(groups: dict[str, list[dict]], label: str) -> list[dict]:
    """Get candidate library entries for one PROTAC row (Target or E3 ligase)."""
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


def _linker_mol_from_smiles_r(smi_r):
    """Convert PROTAC-DB Smiles_R ([R1]...[R2]) into an RDKit core for embedding.

    Chemistry: library ``Smiles`` often includes methyl caps at the attachment
    points. Matching those caps inside a real PROTAC mis-places the exit bonds
    (cleave fails / wrong arms). ``Smiles_R`` marks the true bifunctional
    exits; stripping ``[R*]`` yields the linker atoms that actually sit between
    warhead and E3 ligand.
    """
    if smi_r is None or str(smi_r).strip() == "" or str(smi_r).lower() == "nan":
        return None
    s = re.sub(r"\[R\d*\]", "[*]", str(smi_r).strip())
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    rw = Chem.RWMol(mol)
    dummies = sorted(
        (a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0),
        reverse=True,
    )
    if len(dummies) < 2:
        return None
    for idx in dummies:
        rw.RemoveAtom(idx)
    try:
        out = rw.GetMol()
        Chem.SanitizeMol(out)
    except Exception:
        return None
    return out if out.GetNumHeavyAtoms() >= 1 else None


def prepare_linkers(linker_df, min_heavy: int = LINKER_MIN_HEAVY) -> list[dict]:
    """Build searchable linker templates, sorted by heavy-atom count descending.

    Prefer ``Smiles_R`` cores (attachment-stripped) over capped ``Smiles``.
    Longer / more specific linkers are tried first so the accepted split uses
    the longest chemically valid connector.
    """
    rows = []
    for _, row in linker_df.iterrows():
        smi_r = row.get("Smiles_R")
        smi_r_str = "" if smi_r is None or str(smi_r).lower() == "nan" else str(smi_r).strip()
        mol = _linker_mol_from_smiles_r(smi_r_str)
        source = "Smiles_R"
        if mol is None:
            mol = _parse(row.get("Smiles"))
            source = "Smiles"
        if mol is None or mol.GetNumHeavyAtoms() < min_heavy:
            continue
        rows.append({
            "compound_id": row.get("Compound ID"),
            "Smiles": str(row.get("Smiles")).strip() if row.get("Smiles") is not None else "",
            "Smiles_R": smi_r_str,
            "mol": mol,
            "nHeavy": mol.GetNumHeavyAtoms(),
            "template_source": source,
        })
    rows.sort(key=lambda r: -r["nHeavy"])
    # Deduplicate identical cores (keep first = longest / first library id)
    seen, dedup = set(), []
    for r in rows:
        key = Chem.MolToSmiles(r["mol"])
        if key in seen:
            continue
        seen.add(key)
        dedup.append(r)
    return dedup


# ====================================================================
# B. Cleavage primitives (core chemistry)
# ====================================================================
def linker_exit_bonds(mol, linker_atoms) -> list[int] | None:
    """Bonds joining the embedded linker subgraph to the rest (require exactly 2).

    Chemistry: a true PROTAC linker is a bifunctional through-chain with two
    attachment points. 0/1/3+ exits indicate the substructure match is an
    internal patch, side chain, or partial overlap and is rejected.
    """
    lset = set(linker_atoms)
    bonds: list[int] = []
    for idx in lset:
        nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()]
        inside = [n for n in nbrs if n in lset]
        outside = sorted(n for n in nbrs if n not in lset)
        if len(inside) == 1 and outside:
            bond = mol.GetBondBetweenAtoms(idx, outside[0])
            if bond is not None and bond.GetIdx() not in bonds:
                bonds.append(bond.GetIdx())
    return sorted(bonds) if len(bonds) == 2 else None


def cleave_into_three(mol, linker_atoms) -> tuple[list, list[frozenset[int]], list[int]] | None:
    """Cleave the 2 linker-exit bonds via RDKit FragmentOnBonds (adds [*] dummies).

    Chemistry: bond fragmentation preserves valence at cut sites and labels
    each exit with a dummy atom — unlike atom deletion which silently breaks
    aromaticity. Must yield exactly 3 fragments.
    """
    bonds = linker_exit_bonds(mol, linker_atoms)
    if bonds is None:
        return None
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


def pick_linker_idx(frag_sets: list[frozenset[int]], linker_set: set[int]) -> int:
    """Of 3 fragments, the linker piece is the one overlapping the matched template."""
    return max(range(len(frag_sets)), key=lambda i: len(linker_set & set(frag_sets[i])))


# ====================================================================
# C. Peripheral arm labelling (warhead vs E3 anchor)
# ====================================================================
def _safe_has_sub(frag, query) -> bool:
    try:
        return frag.HasSubstructMatch(query)
    except Exception:
        return False


def _classify_fp(frag_a, frag_b, warhead_pool, e3_pool, tag_prefix: str = ""):
    """Dual Morgan Tanimoto: score both orientations, pick the higher one.

    Why FP (not exact SMILES): cleaved arms keep linker-attachment chemistry
    and may differ in tautomers / oxidation state from the free library
    ligand; graded similarity captures this with a quantitative margin.
    """
    a_wh, hit_wh_a = best_fp_match(frag_a, warhead_pool)
    a_e3, hit_e3_a = best_fp_match(frag_a, e3_pool)
    b_wh, hit_wh_b = best_fp_match(frag_b, warhead_pool)
    b_e3, hit_e3_b = best_fp_match(frag_b, e3_pool)
    s1, s2 = a_wh + b_e3, a_e3 + b_wh
    margin = abs(s1 - s2)

    if warhead_pool and e3_pool:
        tag = tag_prefix + "dual_fp_warhead_and_e3"
        if s1 >= s2:
            return frag_a, frag_b, hit_wh_a, hit_e3_b, a_wh, b_e3, margin, tag
        return frag_b, frag_a, hit_wh_b, hit_e3_a, b_wh, a_e3, margin, tag
    if e3_pool:
        tag = tag_prefix + "e3_fp_only"
        if a_e3 >= b_e3:
            return frag_b, frag_a, None, hit_e3_a, 0.0, a_e3, margin, tag
        return frag_a, frag_b, None, hit_e3_b, 0.0, b_e3, margin, tag
    if warhead_pool:
        tag = tag_prefix + "warhead_fp_only"
        if a_wh >= b_wh:
            return frag_a, frag_b, hit_wh_a, None, a_wh, 0.0, margin, tag
        return frag_b, frag_a, hit_wh_b, None, b_wh, 0.0, margin, tag
    # No pools: heavier arm -> warhead (weak fallback, no library evidence)
    if frag_a.GetNumHeavyAtoms() >= frag_b.GetNumHeavyAtoms():
        return frag_b, frag_a, None, None, 0.0, 0.0, 0.0, tag_prefix + "heavy_atom_fallback"
    return frag_a, frag_b, None, None, 0.0, 0.0, 0.0, tag_prefix + "heavy_atom_fallback"


def classify_arms(frag_a, frag_b, warhead_pool, e3_pool, mode: Literal["fp", "sub"] = "fp"):
    """Label arms as warhead/anchor.

    fp  : Morgan Tanimoto on both arms vs both libraries (general PROTAC-DB).
    sub : Substructure containment counts (when free ligand is fully embedded
          in the cleaved arm). Ties fall back to FP.
    """
    if mode != "sub":
        return _classify_fp(frag_a, frag_b, warhead_pool, e3_pool)

    def hits(frag, pool):
        return [b for b in pool if _safe_has_sub(frag, b["mol"])]

    a_wh, a_e3 = hits(frag_a, warhead_pool), hits(frag_a, e3_pool)
    b_wh, b_e3 = hits(frag_b, warhead_pool), hits(frag_b, e3_pool)
    s1, s2 = len(a_wh) + len(b_e3), len(a_e3) + len(b_wh)
    if s1 == s2:
        return _classify_fp(frag_a, frag_b, warhead_pool, e3_pool, tag_prefix="substructure_tie_fp_fallback:")

    margin = float(abs(s1 - s2))
    if s1 > s2:
        wh_hit = max(a_wh, key=lambda b: b["mol"].GetNumHeavyAtoms(), default=None)
        e3_hit = max(b_e3, key=lambda b: b["mol"].GetNumHeavyAtoms(), default=None)
        return (frag_a, frag_b, wh_hit, e3_hit,
                1.0 if wh_hit else 0.0, 1.0 if e3_hit else 0.0, margin,
                "substructure_warhead_and_e3")
    wh_hit = max(b_wh, key=lambda b: b["mol"].GetNumHeavyAtoms(), default=None)
    e3_hit = max(a_e3, key=lambda b: b["mol"].GetNumHeavyAtoms(), default=None)
    return (frag_b, frag_a, wh_hit, e3_hit,
            1.0 if wh_hit else 0.0, 1.0 if e3_hit else 0.0, margin,
            "substructure_warhead_and_e3")


# ====================================================================
# D. Result type
# ====================================================================
@dataclass
class DecompositionResult:
    status: str
    warhead_smiles: str | None = None
    linker_smiles: str | None = None
    anchor_smiles: str | None = None
    linker_compound_id: Any = None
    linker_smiles_R: str | None = None
    warhead_compound_id: Any = None
    warhead_library_smiles: str | None = None
    warhead_match_tanimoto: float | None = None
    e3_compound_id: Any = None
    e3_library_smiles: str | None = None
    e3_match_tanimoto: float | None = None
    assignment_margin: float | None = None
    cleaved_bond_indices: list[int] = field(default_factory=list)
    notes: str = ""


# ====================================================================
# E. Main engine
# ====================================================================
def decompose_protac(
    mol,
    target_label: str,
    e3_label: str,
    linker_rows: Sequence[dict],
    warhead_groups: dict,
    e3_groups: dict,
    mode: Literal["fp", "sub"] = "fp",
    peripheral_min_heavy: int = PERIPHERAL_MIN_HEAVY,
    max_linker_matches: int = MAX_LINKER_MATCHES,
) -> DecompositionResult:
    """Linker-centric trimer split. Returns first linker template that succeeds."""
    warhead_pool = retrieve_pool(warhead_groups, target_label)
    e3_pool = retrieve_pool(e3_groups, e3_label)

    for lk in linker_rows:
        matches = mol.GetSubstructMatches(lk["mol"], uniquify=True, maxMatches=max_linker_matches)
        if not matches:
            continue

        best_key, best = None, None
        for mt in matches:
            lset = set(mt)
            cut = cleave_into_three(mol, mt)
            if cut is None:
                continue
            frags, sets, bonds = cut

            lidx = pick_linker_idx(sets, lset)
            if len(lset & set(sets[lidx])) != len(lset):
                continue  # cut split through the linker template

            fa, fb = (frags[i] for i in range(3) if i != lidx)
            min_side = min(fa.GetNumHeavyAtoms(), fb.GetNumHeavyAtoms())
            if min_side < peripheral_min_heavy:
                continue  # sliver arm — reject

            wm, am, wh_hit, e3_hit, wh_s, e3_s, margin, tag = classify_arms(
                fa, fb, warhead_pool, e3_pool, mode=mode
            )

            # Lexicographic scoring: balanced arms, then library similarity,
            # then assignment confidence, then linker match size.
            key = (min_side, wh_s + e3_s, margin, len(mt))
            if best_key is None or key > best_key:
                best_key = key
                best = (wm, am, frags[lidx], wh_hit, e3_hit, wh_s, e3_s, margin, tag, bonds)

        if best is None:
            continue

        wm, am, lm, wh_hit, e3_hit, wh_s, e3_s, margin, tag, bonds = best
        return DecompositionResult(
            status="ok",
            warhead_smiles=Chem.MolToSmiles(wm, canonical=True),
            linker_smiles=Chem.MolToSmiles(lm, canonical=True),
            anchor_smiles=Chem.MolToSmiles(am, canonical=True),
            linker_compound_id=lk["compound_id"],
            linker_smiles_R=lk["Smiles_R"],
            warhead_compound_id=None if wh_hit is None else wh_hit["compound_id"],
            warhead_library_smiles=None if wh_hit is None else wh_hit["Smiles"],
            warhead_match_tanimoto=wh_s if wh_hit else None,
            e3_compound_id=None if e3_hit is None else e3_hit["compound_id"],
            e3_library_smiles=None if e3_hit is None else e3_hit["Smiles"],
            e3_match_tanimoto=e3_s if e3_hit else None,
            assignment_margin=margin,
            cleaved_bond_indices=list(bonds),
            notes=tag,
        )

    return DecompositionResult(
        status="failed",
        notes="No compatible linker embedding with two scaffold exits.",
    )


# ====================================================================
# F. Fragment normalisation (post-decomposition)
# ====================================================================
def clean_dummies(smi):
    """Strip isotope labels from [n*] dummies; keep [*] as attachment marker.

    RDKit FragmentOnBonds pairs each cut bond with isotope-labelled dummies
    (e.g. [27*]/[28*]). The isotope numbers carry no chemical meaning and
    break standard fingerprint hashing; this collapses them to a generic [*].
    """
    if not isinstance(smi, str) or smi == "":
        return smi
    mol = Chem.MolFromSmiles(_ISOTOPE_DUMMY.sub("[*]", smi))
    return None if mol is None else Chem.MolToSmiles(mol)


def _cap_h(mol):
    """Replace dummy atoms with explicit H, then strip explicit H."""
    rw = Chem.RWMol(mol)
    for a in rw.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetAtomicNum(1)
            a.SetIsotope(0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.RemoveHs(out)


def _cap_del(mol):
    """Delete dummy atoms; implicit H fills the freed valence."""
    rw = Chem.RWMol(mol)
    for idx in sorted([a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0], reverse=True):
        rw.RemoveAtom(idx)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def cap_with_h(smi):
    """Turn an attachment-point fragment into a standalone sanitisable molecule.

    Single-bond exits cap cleanly with hydrogen. Double/triple-bond exits
    (e.g. [6*]=C...) can't take an H cap, so the dummy is deleted instead.
    """
    if not isinstance(smi, str) or smi == "":
        return smi
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    for strategy in (_cap_h, _cap_del):
        try:
            return Chem.MolToSmiles(strategy(mol))
        except Exception:
            continue
    return None


# ====================================================================
# G. Batch helpers (used by the runner)
# ====================================================================
def result_to_dict(res: DecompositionResult) -> dict:
    if res.status != "ok":
        return {"decomposition_status": res.status, "decomposition_notes": res.notes}
    return {
        "decomposition_status": res.status,
        "decomposition_notes": res.notes,
        "warhead_smiles": res.warhead_smiles,
        "linker_smiles_fragment": res.linker_smiles,
        "anchor_smiles": res.anchor_smiles,
        "linker_library_Compound_ID": res.linker_compound_id,
        "linker_library_Smiles_R": res.linker_smiles_R,
        "warhead_library_Compound_ID": res.warhead_compound_id,
        "warhead_library_Smiles": res.warhead_library_smiles,
        "warhead_match_morgan_tanimoto": res.warhead_match_tanimoto,
        "e3_library_Compound_ID": res.e3_compound_id,
        "e3_library_Smiles": res.e3_library_smiles,
        "e3_match_morgan_tanimoto": res.e3_match_tanimoto,
        "peripheral_assignment_margin": res.assignment_margin,
        "cleaved_bond_indices": "|".join(str(x) for x in res.cleaved_bond_indices),
    }


def add_qc_flags(df: pd.DataFrame) -> pd.DataFrame:
    """Mark rows with low library confidence or ambiguous warhead/anchor swap."""
    ok = df["decomposition_status"] == "ok"
    df["low_warhead_fp_confidence"] = ok & df["warhead_match_morgan_tanimoto"].fillna(0).lt(FP_MATCH_MIN)
    df["low_e3_fp_confidence"] = ok & df["e3_match_morgan_tanimoto"].fillna(0).lt(FP_MATCH_MIN)
    df["peripheral_assignment_ambiguous"] = ok & df["peripheral_assignment_margin"].fillna(0).lt(ASSIGN_MARGIN_MIN)
    df["ml_ready"] = (
        ok
        & ~df["low_warhead_fp_confidence"]
        & ~df["low_e3_fp_confidence"]
        & ~df["peripheral_assignment_ambiguous"]
    )
    return df


def normalize_fragments(df: pd.DataFrame) -> pd.DataFrame:
    """Add *_clean and *_capped columns for each fragment SMILES column."""
    for col in FRAGMENT_COLS:
        if col not in df.columns:
            continue
        df[f"{col}_clean"] = df[col].apply(clean_dummies)
        df[f"{col}_capped"] = df[col].apply(cap_with_h)
    return df
