"""Global settings shared across the BNM project scripts."""

from __future__ import annotations

import os
import random
import warnings
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from cycler import cycler
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


GROUP_ID = "03"
AUTHORS = [
    {"name": "Simone Massinelli", "student_id": "2260166"},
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
    """Set random seeds for reproducible runs, and check the hash seed of this process."""
    random.seed(seed)
    np.random.seed(seed)
    # The order of Python sets depends on PYTHONHASHSEED, read only when Python starts:
    # setting it here would be too late. DIAMOnD and PROCONSUL break p-value ties in
    # set order, so a random hash seed changes their rankings from run to run.
    if os.environ.get("PYTHONHASHSEED") != str(seed):
        warnings.warn(
            f"PYTHONHASHSEED is {os.environ.get('PYTHONHASHSEED')!r}, not {seed!r}: DIAMOnD rankings may differ "
            f"between runs. Use the 'bnm' kernel, or start with PYTHONHASHSEED={seed}.",
            stacklevel=2,
        )


ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
CLEAN_DATA_DIR = DATA_DIR / "clean"
RESULTS_DIR = ROOT_DIR / "results"
REPORT_FILE = ROOT_DIR / "docs" / "BNM_project_ay_26_27.md"

DISEASES_CSV = DATA_DIR / "malattie_geni.csv"

BIOGRID_DIR = RAW_DATA_DIR / "biogrid"
BIOGRID_RELEASE = "5.0.264"
BIOGRID_HUMAN_FILE = BIOGRID_DIR / f"BIOGRID-ORGANISM-Homo_sapiens-{BIOGRID_RELEASE}.tab3.txt"

REACTOME_DIR = RAW_DATA_DIR / "reactome"
REACTOME_FI_VERSION = "09092026"
REACTOME_FI_FILE = REACTOME_DIR / f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt"
REACTOME_GMT_ZIP = REACTOME_DIR / "ReactomePathways.gmt.zip"   # Pathway gene sets, hyperedges for OPT2

GEDIPNET_FILE = RAW_DATA_DIR / "gedipnet" / "filtered_diseases.tsv"
HGNC_FILE = RAW_DATA_DIR / "hgnc" / "hgnc_complete_set.txt"

PUTATIVE_GENES_FILE = RESULTS_DIR / "3.1" / "3.1_top100_candidates.csv"


def prefixed_path(base: Path, name: str) -> Path:
    """Return base/<PROJECT_SPECIFIER>_<name>."""
    return base / f"{PROJECT_SPECIFIER}_{name}"


BIOGRID_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, "biogrid_lcc_edges.tsv")
REACTOME_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, "reactome_lcc_edges.tsv")
GDA_FILE = prefixed_path(CLEAN_DATA_DIR, "gda.tsv")
LCC_FILES = {"BioGRID": BIOGRID_LCC_FILE, "Reactome": REACTOME_LCC_FILE}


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
TABLE2_DISEASE = "Thyroid carcinoma"
TABLE2_INTERACTOME = "Reactome"
LCC_PCT_COMPARISON_FILE = task_table("1.3", "lcc_pct_comparison")
CONNECTIVITY_SEEDS_FILE = task_table("1.3", "connectivity_seeds")
CONNECTIVITY_SUMMARY_FILE = task_table("1.3", "connectivity_summary")
LCC_EIGENVALUES_FILE = task_table("1.3", "lcc_eigenvalues")
LCC_DEGREE_COUNTS_FILE = task_table("1.3", "lcc_degree_counts")
CV_METRICS_FILE = task_table("2.2", "cv_metrics")
CV_METRICS_FILE_EXTENDED = task_table("2.2", "cv_metrics_extended")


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

# OPT2 hypergraph: pathways with 5-300 genes in the genome become hyperedges
HYPEREDGE_MIN_GENOME = 5
HYPEREDGE_MAX_GENOME = 300

#ENRICH ANALYSIS
ORGANISM = "h sapiens"


# One colour scheme for every figure (analysis notebooks, report and slides): steps of the Sapienza
# template colours (red 6F0A19, teal 006778), checked for colour-blind separation.
REPORT_SLIDE_DIR = RESULTS_DIR / "report_slide"
REPORT_COLORS = {
    "teal": "#00809A",       # BioGRID, known disease genes, DIAMOnD
    "teal_dark": "#004B5A",  # dark end of the sequential (heat map) scale
    "red": "#A8243A",        # Reactome, putative disease genes, heat diffusion
    "red_light": "#D9798A",  # second red step (e.g. diffusion t = 10)
    "grey": "#8A8A8A",       # reference series only
    "ink": "#1A1A1A",        # text
    "axis": "#595959",       # axes and ticks
    "grid": "#E9EDEE",       # grid lines
}
# Aliases used by the analysis notebooks: same colours, so every plot of the project matches
COLOR_PALETTE = {
    "primary": REPORT_COLORS["teal"],
    "secondary": REPORT_COLORS["red"],
    "tertiary": REPORT_COLORS["teal_dark"],
    "neutral": REPORT_COLORS["grey"],
}
INTERACTOME_COLORS = {"BioGRID": REPORT_COLORS["teal"], "Reactome": REPORT_COLORS["red"]}
GROUP_COLORS = {"known": REPORT_COLORS["teal"], "putative": REPORT_COLORS["red"]}
# Sequential colour map (white to teal) for heat maps
SEQUENTIAL_CMAP = LinearSegmentedColormap.from_list(
    "sapienza_teal", ["#FFFFFF", REPORT_COLORS["teal"], REPORT_COLORS["teal_dark"]])


def apply_plot_style(base_size: int = 11) -> None:
    """Matplotlib defaults shared by all notebooks: Arial (as the brief asks), Sapienza colours, light grid."""
    c = REPORT_COLORS
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "TeX Gyre Heros", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.fallback": "stixsans",
        "font.size": base_size,
        "axes.titlesize": base_size + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": base_size,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": cycler(color=[c["teal"], c["red"], c["teal_dark"], c["red_light"], c["grey"]]),
        "axes.edgecolor": c["axis"], "xtick.color": c["axis"], "ytick.color": c["axis"],
        "axes.labelcolor": c["ink"], "text.color": c["ink"],
        "axes.grid": True, "grid.color": c["grid"], "grid.linewidth": 0.6, "axes.axisbelow": True,
        "image.cmap": "sapienza_teal",
        "legend.frameon": False,
        "figure.dpi": 150,
        "savefig.bbox": "tight",
    })


set_global_seed(RANDOM_SEED)
if "sapienza_teal" not in mpl.colormaps:
    mpl.colormaps.register(SEQUENTIAL_CMAP)
apply_plot_style()