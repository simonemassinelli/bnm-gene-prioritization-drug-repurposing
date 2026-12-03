# config.py - Global settings shared across BNM project scripts

from __future__ import annotations

import os
import random
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ---- Project -----------------------------------------------------------------

PROJECT_SPECIFIER = "BNM_26_27"
GROUP_ID = "00"  # Set two-digit group number
RANDOM_SEED = 1019


def set_global_seed(seed: int = RANDOM_SEED) -> None:
    """Set random seeds for reproducible runs."""
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


# ---- Folders and file paths --------------------------------------------------

ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "data"          # Intermediate/processed data (exclude raw/ from Git/archive)
RAW_DATA_DIR = DATA_DIR / "raw"       # Raw downloaded databases (do not commit or archive)
RESULTS_DIR = ROOT_DIR / "results"    # Summary CSV tables and metrics
IMAGE_DIR = ROOT_DIR / "images"       # Vector PDF figures


def ensure_dirs(*dirs: Path) -> None:
    """Create directories if they do not exist."""
    for d in dirs:
        Path(d).mkdir(parents=True, exist_ok=True)


def data_path(name: str, raw: bool = False) -> Path:
    """Build path prefixed with project specifier in data/ or data/raw/."""
    base = RAW_DATA_DIR if raw else DATA_DIR
    return base / f"{PROJECT_SPECIFIER}_{name}"


def results_path(name: str) -> Path:
    """Build path prefixed with project specifier in results/."""
    return RESULTS_DIR / f"{PROJECT_SPECIFIER}_{name}"


def image_path(name: str) -> Path:
    """Build path prefixed with project specifier in images/."""
    return IMAGE_DIR / f"{PROJECT_SPECIFIER}_{name}"


# ---- Analysis parameters -----------------------------------------------------

# Step 1: Interactome and GDA filtering
HUMAN_TAX_ID = 9606
BIOGRID_EXP_SYSTEM_TYPE = "physical"

# Step 2 & 3: Gene prioritization and validation
CV_FOLDS = 5
DIFFUSION_TIMES = [1.0, 10.0]
TOP_K_CANDIDATES = 100
TOP_K_DRUGS_GENES = 20
TOP_K_CLINICAL_DRUGS = 3

# Step 4: Enrichment threshold
ENRICHMENT_PADJ_THRESH = 0.05


# ---- Color palettes ----------------------------------------------------------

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


# ---- Plotting style and unified save utility ---------------------------------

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


def _strip_ext(name: str) -> str:
    """Remove trailing extension if provided."""
    return str(Path(name).with_suffix(""))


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
    """Save a figure to images/ (.pdf) or data/results to data/results/ (.csv)."""
    stem = _strip_ext(name)

    # Infer kind if not explicitly passed
    if kind is None:
        if isinstance(obj, (mpl.figure.Figure, mpl.axes.Axes)):
            kind = "image"
        elif isinstance(obj, pd.DataFrame):
            kind = "results"
        else:
            kind = "data"

    if kind == "image":
        target_fmt = (fmt or "pdf").lstrip(".").lower()
        ensure_dirs(IMAGE_DIR)
        out_path = image_path(f"{stem}.{target_fmt}")

        if isinstance(obj, mpl.axes.Axes):
            fig = obj.get_figure()
        elif isinstance(obj, mpl.figure.Figure):
            fig = obj
        else:
            raise TypeError(f"Expected Figure or Axes for image artifact, got {type(obj).__name__}")

        fig.set_size_inches(width, height)
        fig.savefig(out_path, format=target_fmt)
        if close_fig:
            plt.close(fig)
        return out_path

    if kind in {"results", "table", "csv"}:
        target_fmt = (fmt or "csv").lstrip(".").lower()
        ensure_dirs(RESULTS_DIR)
        out_path = results_path(f"{stem}.{target_fmt}")
        if not isinstance(obj, pd.DataFrame):
            obj = pd.DataFrame(obj)
        obj.to_csv(out_path, index=index)
        return out_path

    if kind == "data":
        ensure_dirs(DATA_DIR)
        if isinstance(obj, pd.DataFrame):
            target_fmt = (fmt or "csv").lstrip(".").lower()
            out_path = data_path(f"{stem}.{target_fmt}")
            obj.to_csv(out_path, index=index)
            return out_path
        if isinstance(obj, np.ndarray):
            target_fmt = (fmt or "npy").lstrip(".").lower()
            out_path = data_path(f"{stem}.{target_fmt}")
            np.save(out_path, obj)
            return out_path
        import json
        target_fmt = (fmt or "json").lstrip(".").lower()
        out_path = data_path(f"{stem}.{target_fmt}")
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=2)
        return out_path

    raise ValueError(f"Unknown artifact kind: {kind}")


# Initialize defaults on import
set_global_seed(RANDOM_SEED)
apply_plot_style()