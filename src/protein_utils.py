"""Fetch UniProt sequences + ESM2 embeddings."""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import requests
import torch

E3_UNIPROT = {
    "VHL": "P40337",
    "CRBN": "Q96SW2",
    "DCAF15": "Q66GS9",
    "XIAP": "P98170",
    "cIAP1": "Q13490",
    "KEAP1": "Q14145",
    "MDM2": "Q00987",
    "DCAF1": "Q15398",
    "AHR": "P35869",
    "FBXO22": "Q8NEZ5",
    "RNF4": "P78317",
    "DCAF16": "Q9NUG5",
    "UBR2": "Q8IWV8",
    "FEM1B": "Q9Y3Z3",
    "RNF114": "Q9Y508",
    "DCAF11": "Q8N6N0",
    "BRD4": "O60885",
    "KLHL20": "Q9Y2M5",
    "KLHDC2": "Q8IX12",
}

ESM_MODEL = "esm2_t33_650M_UR50D"  # 1280-d


def fetch_sequence(uniprot_id: str, cache_dir: Path, retries: int = 3) -> str | None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"{uniprot_id}.txt"
    if path.exists():
        return path.read_text().strip() or None
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    for _ in range(retries):
        try:
            r = requests.get(url, timeout=30)
            if r.ok:
                seq = "".join(line for line in r.text.splitlines() if not line.startswith(">"))
                path.write_text(seq)
                time.sleep(0.2)
                return seq or None
        except Exception:
            time.sleep(1)
    return None


def _device():
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def embed_esm2(seqs: dict[str, str], max_len: int = 1022) -> dict[str, np.ndarray]:
    """ESM2-650M mean-pooled embeddings. Uses GPU when available (batch size 1)."""
    from contextlib import nullcontext

    import esm

    device = _device()
    print(f"  ESM2 device: {device}", flush=True)

    model, alphabet = esm.pretrained.load_model_and_alphabet(ESM_MODEL)
    model.eval().to(device)
    batch_converter = alphabet.get_batch_converter()
    out = {}
    items = sorted(((uid, s[:max_len]) for uid, s in seqs.items() if s), key=lambda x: len(x[1]))
    bs = 1 if device.type == "cuda" else 4
    amp = torch.autocast("cuda", dtype=torch.float16) if device.type == "cuda" else nullcontext()

    with torch.no_grad():
        for i in range(0, len(items), bs):
            chunk = items[i : i + bs]
            _, _, tokens = batch_converter(chunk)
            tokens = tokens.to(device)
            with amp:
                rep = model(tokens, repr_layers=[33])["representations"][33]
            for j, (uid, seq) in enumerate(chunk):
                vec = rep[j, 1 : len(seq) + 1].mean(0).float().cpu().numpy()
                out[uid] = vec.astype(np.float32)
            if device.type == "cuda":
                torch.cuda.empty_cache()
    return out
