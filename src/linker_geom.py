"""Linker attachment geometry + flexibility descriptors (RDKit only)."""
from __future__ import annotations

import math
from itertools import combinations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

N_CONFS = 10
SEED = 42


def _dummy_indices(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]


def _dist(a, b):
    return float(np.linalg.norm(np.array(a) - np.array(b)))


def _angle(v1, v2):
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 < 1e-6 or n2 < 1e-6:
        return float("nan")
    c = np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)
    return float(math.degrees(math.acos(c)))


def _shape_descriptors(conf, heavy_idx):
    pts = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
    ctr = pts.mean(axis=0)
    pts_c = pts - ctr
    cov = pts_c.T @ pts_c / max(len(heavy_idx), 1)
    w, _ = np.linalg.eigh(cov)
    w = np.sort(w)[::-1]
    I1, I2, I3 = w + 1e-8
    rg = float(np.sqrt(np.trace(cov)))
    asp = float((I3 - (I1 + I2) / 2) / I1)
    ecc = float(1 - I3 / I1)
    npr1 = float(I2 / I1)
    npr2 = float(I3 / I1)
    return rg, asp, ecc, npr1, npr2


def _one_conformer(mol, conf_id, dummies, heavy):
    conf = mol.GetConformer(conf_id)
    ap = [np.array(conf.GetAtomPosition(i)) for i in dummies]
    if len(ap) != 2:
        return None

    e2e = _dist(ap[0], ap[1])
    path = Chem.GetShortestPath(mol, dummies[0], dummies[1])
    contour = sum(
        _dist(conf.GetAtomPosition(path[i]), conf.GetAtomPosition(path[i + 1]))
        for i in range(len(path) - 1)
    )
    ext = e2e / max(contour, 1e-6)
    exit_vec = ap[1] - ap[0]
    exit_ang = _angle(exit_vec, np.array([1.0, 0.0, 0.0]))
    rg, asp, ecc, npr1, npr2 = _shape_descriptors(conf, heavy)

    return {
        "end_to_end_dist": e2e,
        "contour_length": contour,
        "extension_ratio": ext,
        "exit_vec_angle": exit_ang,
        "radius_of_gyration": rg,
        "asphericity": asp,
        "eccentricity": ecc,
        "npr1": npr1,
        "npr2": npr2,
    }


def _embed(mol, n=N_CONFS):
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 0
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params)
    for cid in ids:
        try:
            AllChem.UFFOptimizeMolecule(mol, confId=cid, maxIters=200)
        except Exception:
            pass
    return mol, list(ids)


def linker_geometry(smiles: str) -> dict | None:
    """Attachment geometry: mean/std over conformers."""
    if not smiles or str(smiles).lower() in {"nan", "none", ""}:
        return {"lg_geom_status": "empty"}

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return {"lg_geom_status": "parse_fail"}

    dummies = _dummy_indices(mol)
    if len(dummies) != 2:
        return {"lg_geom_status": "bad_attachments"}

    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    mol, cids = _embed(mol)
    if not cids:
        return {"lg_geom_status": "no_conf"}

    rows = []
    for cid in cids:
        row = _one_conformer(mol, cid, dummies, heavy)
        if row:
            rows.append(row)
    if not rows:
        return {"lg_geom_status": "fail"}

    out = {
        "lg_n_rotatable_bonds": float(Descriptors.NumRotatableBonds(mol)),
        "lg_n_heavy_atoms": float(mol.GetNumHeavyAtoms()),
        "lg_n_rings": float(rdMolDescriptors.CalcNumRings(mol)),
        "lg_n_conformers": float(len(rows)),
        "lg_geom_status": "ok",
    }
    for key in rows[0]:
        vals = [r[key] for r in rows]
        out[f"lg_{key}_mean"] = float(np.mean(vals))
        out[f"lg_{key}_std"] = float(np.std(vals))
    return out


def linker_flexibility(smiles: str) -> dict | None:
    """Flexibility / entropy across conformers."""
    if not smiles or str(smiles).lower() in {"nan", "none", ""}:
        return {"lf_status": "empty"}

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return {"lf_status": "parse_fail"}

    dummies = _dummy_indices(mol)
    if len(dummies) != 2:
        return {"lf_status": "bad_attachments"}

    n_rot = Descriptors.NumRotatableBonds(mol)
    n_heavy = mol.GetNumHeavyAtoms()
    mol, cids = _embed(mol)
    if not cids:
        return {"lf_status": "no_conf"}

    e2e = []
    coords = []
    for cid in cids:
        conf = mol.GetConformer(cid)
        ap = [np.array(conf.GetAtomPosition(i)) for i in dummies]
        e2e.append(_dist(ap[0], ap[1]))
        heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
        coords.append(np.array([list(conf.GetAtomPosition(i)) for i in heavy]))

    rmsds = []
    for a, b in combinations(range(len(coords)), 2):
        diff = coords[a] - coords[b]
        rmsds.append(float(np.sqrt((diff * diff).sum() / diff.size)))

    spread = float(np.std(e2e) / (np.mean(e2e) + 1e-6)) if e2e else 0.0

    return {
        "lf_end_to_end_range": float(max(e2e) - min(e2e)) if e2e else float("nan"),
        "lf_end_to_end_std": float(np.std(e2e)) if e2e else float("nan"),
        "lf_rmsd_mean": float(np.mean(rmsds)) if rmsds else 0.0,
        "lf_rmsd_max": float(max(rmsds)) if rmsds else 0.0,
        "lf_flexibility_index": spread,
        "lf_n_rotatable_bonds": float(n_rot),
        "lf_rotatable_ratio": float(n_rot / max(n_heavy, 1)),
        "lf_n_conformers": float(len(cids)),
        "lf_status": "ok",
    }
