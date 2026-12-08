"""Global settings shared across the BNM project scripts."""

from __future__ import annotations

import json
import os
import random
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


GROUP_ID = "03"
AUTHORS = [
    {"name": "Simone Massinelli", "student_id": None},   # TODO: student ID
    {"name": "Andrea Saccol", "student_id": "2268256"},
    {"name": "Elisa Terzini", "student_id": "1982602"},               
]
DELIVERY_DATE = "2026-12-21"
SUBMISSION_DEADLINE = "2027-01-18 23:59"
SUBMISSION_NAME = f"BNM_proj_group_{GROUP_ID}"
SUBMISSION_SUBJECT = f"BNM 2026 project group {GROUP_ID}"


PROJECT_SPECIFIER = "BNM_26_27"
RANDOM_SEED = 44


def set_global_seed(seed: int = RANDOM_SEED) -> None:
    """Set random seeds for reproducible runs."""
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
CLEAN_DATA_DIR = DATA_DIR / "clean"
RESULTS_DIR = ROOT_DIR / "results"
IMAGE_DIR = RESULTS_DIR / "figures"
REPORT_FILE = ROOT_DIR / "docs" / "BNM_project_ay_26_27.md"

DISEASES_CSV = DATA_DIR / "malattie_geni.csv"

BIOGRID_DIR = RAW_DATA_DIR / "biogrid"
BIOGRID_RELEASE = "5.0.264"
BIOGRID_ZIP = BIOGRID_DIR / "BIOGRID-ORGANISM-LATEST.tab3.zip"
BIOGRID_HUMAN_FILE = BIOGRID_DIR / f"BIOGRID-ORGANISM-Homo_sapiens-{BIOGRID_RELEASE}.tab3.txt"

REACTOME_DIR = RAW_DATA_DIR / "reactome"
REACTOME_FI_VERSION = "09092026"
REACTOME_FI_ZIP = REACTOME_DIR / f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt.zip"
REACTOME_FI_FILE = REACTOME_DIR / f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt"

GEDIPNET_FILE = RAW_DATA_DIR / "gedipnet" / "filtered_diseases.tsv"
HGNC_FILE = RAW_DATA_DIR / "hgnc" / "hgnc_complete_set.txt"

PUTATIVE_GENES_FILE = RESULTS_DIR / "3.1" / "3.1_top100_candidates.csv"


def prefixed_path(base: Path, name: str) -> Path:
    """Return base/<PROJECT_SPECIFIER>_<name>."""
    return base / f"{PROJECT_SPECIFIER}_{name}"


BIOGRID_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, "biogrid_lcc_edges.tsv")
REACTOME_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, "reactome_lcc_edges.tsv")
GDA_FILE = prefixed_path(CLEAN_DATA_DIR, "gda.tsv")

# Result tables, one folder per task: results/<task>/<task>_table_<name>.csv
def task_table(task: str, name: str) -> Path:
    """Return results/<task>/<task>_table_<name>.csv."""
    return RESULTS_DIR / task / f"{task}_table_{name}.csv"


def task_figure(task: str, name: str) -> Path:
    """Return results/<task>/<task>_figure_<name>.pdf."""
    return RESULTS_DIR / task / f"{task}_figure_{name}.pdf"


INTERACTOME_STAGES_FILE = task_table("1.1", "interactome_stages")
LCC_OVERVIEW_FILE = task_table("1.3", "lcc_overview")
POWER_LAW_FILE = task_table("1.3", "power_law")
DISEASE_METRICS_FILE = task_table("1.3", "disease_metrics")
TABLE1_FILE = task_table("1.3", "1_gda_summary")
TABLE2_FILE = task_table("1.3", "2_top20_genes")
LCC_PCT_COMPARISON_FILE = task_table("1.3", "lcc_pct_comparison")
CV_METRICS_FILE = task_table("2.2", "cv_metrics")


def ensure_dirs(*dirs: Path) -> None:
    """Create directories if they do not exist."""
    for d in dirs:
        Path(d).mkdir(parents=True, exist_ok=True)


HUMAN_TAX_ID = 9606
BIOGRID_EXP_SYSTEM_TYPE = "physical"

CV_FOLDS = 5
DIFFUSION_TIMES = [1.0, 10.0]
TOP_K_CANDIDATES = 100
TOP_K_DRUGS_GENES = 20
TOP_K_CLINICAL_DRUGS = 3
ENRICHMENT_PADJ_THRESH = 0.05


COLOR_PALETTE = {
    "primary": "#1f77b4",
    "secondary": "#ff7f0e",
    "tertiary": "#2ca02c",
    "neutral": "#7f7f7f",
}

INTERACTOME_COLORS = {
    "BioGRID": "#1f77b4",
    "Reactome": "#ff7f0e",
}

ALGORITHM_COLORS = {
    "DIAMOND": "#2ca02c",
    "Diffusion_t1.0": "#9467bd",
    "Diffusion_t10.0": "#8c564b",
}

ENRICHMENT_OVERLAP_COLORS = {
    "Known GDAs only": "#1f77b4",
    "Putative genes only": "#ff7f0e",
    "Shared": "#2ca02c",
}


def apply_plot_style(base_size: int = 11) -> None:
    """Apply clean publication-friendly Matplotlib defaults."""
    plt.rcParams.update({
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": base_size,
        "axes.titlesize": base_size + 2,
        "axes.titleweight": "bold",
        "axes.labelsize": base_size,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.bbox": "tight",
    })


def save_artifact(
    obj: Any,
    name: str,
    kind: str | None = None,
    fmt: str | None = None,
    width: float = 7.0,
    height: float = 5.0,
    index: bool = False,
    close_fig: bool = True,
) -> Path:
    """Save a figure to results/figures/ (.pdf), a table to results/ (.csv) or other data to data/."""
    stem = str(Path(name).with_suffix(""))

    if kind is None:
        if isinstance(obj, (mpl.figure.Figure, mpl.axes.Axes)):
            kind = "image"
        elif isinstance(obj, pd.DataFrame):
            kind = "results"
        else:
            kind = "data"

    def out(base: Path, default_fmt: str) -> tuple[Path, str]:
        target_fmt = (fmt or default_fmt).lstrip(".").lower()
        ensure_dirs(base)
        return prefixed_path(base, f"{stem}.{target_fmt}"), target_fmt

    if kind == "image":
        if isinstance(obj, mpl.axes.Axes):
            fig = obj.get_figure()
        elif isinstance(obj, mpl.figure.Figure):
            fig = obj
        else:
            raise TypeError(f"Expected Figure or Axes for image artifact, got {type(obj).__name__}")
        out_path, target_fmt = out(IMAGE_DIR, "pdf")
        fig.set_size_inches(width, height)
        fig.savefig(out_path, format=target_fmt)
        if close_fig:
            plt.close(fig)
        return out_path

    if kind in {"results", "table", "csv"}:
        out_path, _ = out(RESULTS_DIR, "csv")
        pd.DataFrame(obj).to_csv(out_path, index=index)
        return out_path

    if kind == "data":
        if isinstance(obj, pd.DataFrame):
            out_path, _ = out(DATA_DIR, "csv")
            obj.to_csv(out_path, index=index)
        elif isinstance(obj, np.ndarray):
            out_path, _ = out(DATA_DIR, "npy")
            np.save(out_path, obj)
        else:
            out_path, _ = out(DATA_DIR, "json")
            with open(out_path, "w", encoding="utf-8") as fh:
                json.dump(obj, fh, indent=2)
        return out_path

    raise ValueError(f"Unknown artifact kind: {kind}")


set_global_seed(RANDOM_SEED)
apply_plot_style()