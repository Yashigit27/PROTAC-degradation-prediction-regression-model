"""Primary-key builder for PROTAC_V2 feature tables."""

from __future__ import annotations

import pandas as pd

PROTAC_ROW_ID_COL = "protac_row_id"

ROW_ID_PARTS = [
    "Compound ID",
    "Target",
    "E3 ligase",
    "Cell_Line",
    "Treatment_Hours",
]


def make_protac_row_id(df: pd.DataFrame) -> pd.Series:
    """Build a per-assay-row identifier joining the columns that are present."""
    cols = [c for c in ROW_ID_PARTS if c in df.columns]
    if not cols:
        raise KeyError(
            "Cannot build protac_row_id: none of " + ", ".join(ROW_ID_PARTS) + " in dataframe"
        )
    out = df[cols[0]].astype(str)
    for c in cols[1:]:
        out = out + "|" + df[c].astype(str)
    return out
