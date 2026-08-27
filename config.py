"""Paths and column names for the PROTAC_V2 pipeline."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent

DATA = ROOT / "data"
DATA_RAW = DATA / "protac_db_4.0"
DESC = DATA / "descriptors"
MERGE = DATA / "merged"
MERGE_CLEAN = DATA / "merged_clean"
ML = DATA / "ml"
ML_PREP = ML / "preprocessed"
ML_SPLIT = ML / "splits"
ML_MODELS = ML / "models"
MODELS = ROOT / "models"

DEFAULT_CLEAN = MERGE_CLEAN / (
    "clean_poi_esm2__e3_esm2__ligand_e3fp__linker_geom__protac_molclr.csv"
)

PROTAC_FILE = DATA_RAW / "protac.xlsx"
LINKER_FILE = DATA_RAW / "linker.xlsx"
WARHEAD_FILE = DATA_RAW / "warhead.xlsx"
E3_FILE = DATA_RAW / "e3_ligand.xlsx"

MOLCLR_WEIGHTS = MODELS / "molclr" / "pretrained_gin" / "checkpoints" / "model.pth"
GNN_WEIGHTS = MODELS / "protac_gnn" / "encoder.pt"

ID_COL = "protac_id"
DC50_COL = "DC50 (nM)"
ASSAY_COL = "Assay (DC50/Dmax)"

S01 = DATA / "01_filtered.csv"
S02 = DATA / "02_dc50_cleaned.csv"
S03 = DATA / "03_with_protac_id.csv"
S04 = DATA / "04_decomposed.csv"

META_COLS = {ID_COL, DC50_COL, ASSAY_COL, "dc50_nm"}
