"""DC50 cleaning helpers for Step 2."""
from __future__ import annotations

import re

import pandas as pd

EMPTY = {"", "nan", "na", "none", "n.d.", "nd", "nd.", "not determined"}
NUM_RE = re.compile(r"^([0-9]*\.?[0-9]+(?:[eE][+-]?[0-9]+)?)")
# ASCII + fullwidth inequality marks seen in PROTAC-DB exports
INEQ_RE = re.compile(r"[<>≤≥＜＞]")


def normalize_dc50(val) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return ""
    return str(val).strip()


def is_range_string(s: str) -> bool:
    """Dash or tilde range like 50-500 or 10~100."""
    if re.search(r"\d\s*[~≈]\s*\d", s):
        return True
    if re.search(r"\d\s*-\s*\d", s):
        return True
    return False


def should_drop_dc50(val) -> bool:
    s = normalize_dc50(val)
    if not s or s.lower() in EMPTY:
        return True
    if INEQ_RE.search(s):
        return True
    if is_range_string(s):
        return True
    return False


def parse_one_number(part: str):
    p = part.strip()
    if not p or p.lower() in EMPTY:
        return None
    m = NUM_RE.match(p)
    if not m:
        return None
    return float(m.group(1))


def parse_dc50_nm(val):
    """Point estimate in nM, or NaN."""
    s = normalize_dc50(val)
    if should_drop_dc50(s):
        return float("nan")
    parts = s.split("/") if "/" in s else [s]
    nums = []
    for p in parts:
        n = parse_one_number(p)
        if n is not None:
            nums.append(n)
    if not nums:
        return float("nan")
    return sum(nums) / len(nums)
