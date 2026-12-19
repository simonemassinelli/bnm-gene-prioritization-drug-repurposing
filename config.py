"""Shared configuration and helpers for the BNM project."""

from __future__ import annotations

import os
import random
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np

try:
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from cycler import cycler
    from matplotlib.colors import LinearSegmentedColormap

    _HAS_MPL = True
except ImportError:
    mpl = None
    plt = None
    cycler = None
    LinearSegmentedColormap = None
    _HAS_MPL = False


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
SUBMISSION_RECIPIENTS = ("manuela.petti@uniroma1.it", "paolo.tieri@uniroma1.it")
SUBMISSION_REPORT_PDF = f"{SUBMISSION_NAME}.pdf"
SUBMISSION_ARCHIVE_ZIP = f"{SUBMISSION_NAME}.zip"
SUBMISSION_MAX_EMAIL_MB = 10


PROJECT_SPECIFIER = "BNM_26_27"
RANDOM_SEED = 44

# Captured at import before set_global_seed() updates os.environ for subprocesses.
_INITIAL_HASHSEED = os.environ.get("PYTHONHASHSEED")
_IS_INTERACTIVE = hasattr(sys, "ps1") or ("ipykernel" in sys.modules)


def set_global_seed(seed: int = RANDOM_SEED, warn: bool = True) -> None:
    """Seed random/NumPy, propagate PYTHONHASHSEED to subprocesses, and warn if unset at startup."""
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
    # Python reads PYTHONHASHSEED only at interpreter startup; DIAMOnD and PROCONSUL
    # break p-value ties in set order, so mismatched seeds change rankings.
    if warn and _INITIAL_HASHSEED != str(seed):
        warnings.warn(
            f"PYTHONHASHSEED was {_INITIAL_HASHSEED!r}, not {seed!r}: rankings with set-order "
            f"tie-breaking may vary. Use the 'bnm' kernel or start with PYTHONHASHSEED={seed}.",
            stacklevel=2,
        )


def require_hash_seed(seed: int = RANDOM_SEED) -> None:
    """Enforce that the current Python process started with PYTHONHASHSEED=seed."""
    if _INITIAL_HASHSEED != str(seed):
        raise RuntimeError(
            f"PYTHONHASHSEED must be {seed!r} at startup (got {_INITIAL_HASHSEED!r}). "
            f"Use the 'bnm' Jupyter kernel or launch Python with PYTHONHASHSEED={seed}."
        )
    set_global_seed(seed, warn=False)


def ensure_hash_seed(seed: int = RANDOM_SEED) -> None:
    """Re-run a standalone CLI script with PYTHONHASHSEED=seed if it started without it."""
    if _INITIAL_HASHSEED == str(seed):
        set_global_seed(seed, warn=False)
        return

    script_path = Path(sys.argv[0]) if sys.argv and sys.argv[0] else None
    can_reexec = (
        not _IS_INTERACTIVE
        and os.environ.get("_BNM_HASHSEED_REEXEC") != "1"
        and script_path is not None
        and script_path.suffix == ".py"
        and script_path.is_file()
    )
    if can_reexec:
        env = {**os.environ, "PYTHONHASHSEED": str(seed), "_BNM_HASHSEED_REEXEC": "1"}
        proc = subprocess.run([sys.executable, *sys.argv], env=env)
        raise SystemExit(proc.returncode)

    set_global_seed(seed, warn=True)


# Canonical display names and lowercase slugs for filenames, folders, and tags.
INTERACTOMES = ("BioGRID", "Reactome")
INTERACTOME_SLUGS = {"BioGRID": "biogrid", "Reactome": "reactome"}
_INTERACTOME_ALIASES = {
    "biogrid": "BioGRID",
    "reactome": "Reactome",
    "reactome fi": "Reactome",
    "reactome_fi": "Reactome",
}


def normalize_interactome(name: str) -> str:
    """Return canonical interactome display label ('BioGRID' or 'Reactome')."""
    key = " ".join(str(name).strip().lower().split())
    if key in _INTERACTOME_ALIASES:
        return _INTERACTOME_ALIASES[key]
    raise ValueError(f"Unknown interactome name: {name!r}")


def interactome_slug(name: str) -> str:
    """Return lowercase interactome slug ('biogrid' or 'reactome') for paths and tags."""
    return INTERACTOME_SLUGS[normalize_interactome(name)]


ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
CLEAN_DATA_DIR = DATA_DIR / "clean"
RESULTS_DIR = ROOT_DIR / "results"
REPORT_FILE = ROOT_DIR / "docs" / "BNM_project_ay_26_27.md"
BRIEF_FILE = REPORT_FILE

# Downloaded data under data/raw/ must be excluded from the submission archive.
SUBMISSION_EXCLUDED_PATHS = (RAW_DATA_DIR,)

DISEASES_CSV = DATA_DIR / "malattie_geni.csv"

BIOGRID_DIR = RAW_DATA_DIR / INTERACTOME_SLUGS["BioGRID"]
BIOGRID_RELEASE = "5.0.264"
BIOGRID_ZIP_FILE = BIOGRID_DIR / "BIOGRID-ORGANISM-LATEST.tab3.zip"
BIOGRID_HUMAN_FILE = BIOGRID_DIR / f"BIOGRID-ORGANISM-Homo_sapiens-{BIOGRID_RELEASE}.tab3.txt"
BIOGRID_ZIP_URL = (
    f"https://downloads.thebiogrid.org/Download/BioGRID/Release-Archive/"
    f"BIOGRID-{BIOGRID_RELEASE}/BIOGRID-ORGANISM-{BIOGRID_RELEASE}.tab3.zip"
)

REACTOME_DIR = RAW_DATA_DIR / INTERACTOME_SLUGS["Reactome"]
REACTOME_FI_VERSION = "09092026"
REACTOME_FI_ZIP = REACTOME_DIR / f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt.zip"
REACTOME_FI_FILE = REACTOME_DIR / f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt"
REACTOME_FI_URL = (
    f"https://reactome.org/download/tools/ReactomeFIViz/"
    f"FIsInGene_{REACTOME_FI_VERSION}_with_annotations.txt.zip"
)
REACTOME_FI_URLS = (REACTOME_FI_URL,)
REACTOME_GMT_ZIP = REACTOME_DIR / "ReactomePathways.gmt.zip"
REACTOME_GMT_URL = "https://reactome.org/download/current/ReactomePathways.gmt.zip"

GEDIPNET_FILE = RAW_DATA_DIR / "gedipnet" / "filtered_diseases.tsv"
GEDIPNET_URL = "https://gedipnet.bicnirrh.res.in/disease.php"

HGNC_FILE = RAW_DATA_DIR / "hgnc" / "hgnc_complete_set.txt"
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

DGIDB_GQL_URL = "https://dgidb.org/api/graphql"
CLINICALTRIALS_API_URL = "https://clinicaltrials.gov/api/v2/studies"
CLINICALTRIALS_STUDY_URL = "https://clinicaltrials.gov/study"

DOWNLOAD_SCRIPT_FILE = ROOT_DIR / "1_0_download.py"
DIAMOND_MODULE_FILE = ROOT_DIR / "external" / "DIAMOnD.py"
PROCONSUL_MODULE_FILE = ROOT_DIR / "external" / "proconsul.py"

PUTATIVE_GENES_FILE = RESULTS_DIR / "3.1" / "3.1_top100_candidates.csv"
TOP100_CONNECTIVITY_FILE = RESULTS_DIR / "3.1" / "3.1_top100_connectivity.csv"
HUB_BIAS_SUMMARY_FILE = RESULTS_DIR / "3.1" / "3.1_hub_bias_summary.csv"


def prefixed_path(base: Path, name: str) -> Path:
    """Return base/<PROJECT_SPECIFIER>_<name>."""
    return base / f"{PROJECT_SPECIFIER}_{name}"


BIOGRID_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, f"{INTERACTOME_SLUGS['BioGRID']}_lcc_edges.tsv")
REACTOME_LCC_FILE = prefixed_path(CLEAN_DATA_DIR, f"{INTERACTOME_SLUGS['Reactome']}_lcc_edges.tsv")
GDA_FILE = prefixed_path(CLEAN_DATA_DIR, "gda.tsv")
LCC_FILES = {"BioGRID": BIOGRID_LCC_FILE, "Reactome": REACTOME_LCC_FILE}


def task_table(task: str, name: str) -> Path:
    """Return results/<task>/<task>_table_<name>.csv."""
    return RESULTS_DIR / task / f"{task}_table_{name}.csv"


def task_figure(task: str, name: str) -> Path:
    """Return results/<task>/<task>_figure_<name>.pdf."""
    return RESULTS_DIR / task / f"{task}_figure_{name}.pdf"


INTERACTOME_STAGES_FILE = task_table("1.1", "interactome_stages")
GDA_COUNTS_FILE = task_table("1.2", "gda_counts")
HGNC_CHANGES_FILE = task_table("1.2", "hgnc_changes")
LCC_OVERVIEW_FILE = task_table("1.3", "lcc_overview")
POWER_LAW_FILE = task_table("1.3", "power_law")
DISEASE_METRICS_FILE = task_table("1.3", "disease_metrics")
TABLE1_FILE = task_table("1.3", "1_gda_summary")
# TABLE2_FILE holds the report's selected pair; TABLE2_HIGHEST_LCC_FILE holds the brief's highest-LCC pair.
TABLE2_FILE = task_table("1.3", "2_top20_genes")
TABLE2_HIGHEST_LCC_FILE = task_table("1.3", "2_top20_genes_highest_lcc")
TABLE2_DISEASE = "Thyroid carcinoma"
TABLE2_INTERACTOME = "Reactome"
LCC_PCT_COMPARISON_FILE = task_table("1.3", "lcc_pct_comparison")
CONNECTIVITY_SEEDS_FILE = task_table("1.3", "connectivity_seeds")
CONNECTIVITY_SUMMARY_FILE = task_table("1.3", "connectivity_summary")
LCC_EIGENVALUES_FILE = task_table("1.3", "lcc_eigenvalues")
LCC_DEGREE_COUNTS_FILE = task_table("1.3", "lcc_degree_counts")
DEGREE_DIST_FIGURE = task_figure("1.3", "degree_distribution")
EIGENVALUES_FIGURE = task_figure("1.3", "lcc_eigenvalues")
TABLE2_SCATTER_FIGURE = task_figure("1.3", "table2_degree_vs_betweenness")
CONNECTIVITY_SEEDS_FIGURE = task_figure("1.3", "connectivity_seeds")

CV_METRICS_FILE = task_table("2.2", "cv_metrics")
CV_METRICS_FILE_EXTENDED = task_table("2.2", "cv_metrics_extended")
CV_SUMMARY_FILE = task_table("2.2", "cv_summary_by_algo_net")
CV_DIFFUSION_SHORT_FILE = task_table("2.2", "diffusion_t02_t03")
CV_CHECKPOINT_DIR = RESULTS_DIR / "2.2" / "checkpoints"
CV_HEATMAP_FILE = task_figure("2.2", "f1_heatmap")
CV_BOXPLOT_FILE = task_figure("2.2", "f1_boxplot")

ENRICHR_DIR = RESULTS_DIR / "3.2"
ENRICHR_ALL_TERMS_FILE = ENRICHR_DIR / "3.2_enrichr_all_terms.csv"
ENRICHR_OVERLAP_FILE = ENRICHR_DIR / "3.2_enrichr_overlap_summary.csv"
ENRICHR_BREAKDOWN_FILE = ENRICHR_DIR / "3.2_pathway_shared_vs_exclusive_counts.csv"
ENRICHR_EXCLUSIVE_FILE = ENRICHR_DIR / "3.2_putative_exclusive_selected_terms.csv"

DRUG_TOP20_GENES_FILE = RESULTS_DIR / "4.1" / "4.1_top20_candidates.csv"
DRUG_INTERACTIONS_FILE = RESULTS_DIR / "4.1" / "4.1_approved_interactions.csv"
DRUG_RANKING_FILE = RESULTS_DIR / "4.1" / "4.1_approved_drugs_ranking.csv"
DRUG_WEIGHTED_RANKING_FILE = RESULTS_DIR / "4.1" / "4.1_approved_drugs_weighted_ranking.csv"
DRUG_SELECTED_TOP3_FILE = RESULTS_DIR / "4.2" / "4.2_selected_top3_candidates.csv"
CLINICAL_TRIALS_SUMMARY_FILE = RESULTS_DIR / "4.2" / "4.2_clinical_trials_summary.csv"
CLINICAL_TRIALS_STUDIES_FILE = RESULTS_DIR / "4.2" / "4.2_clinical_trials_studies.csv"
COMPLETED_TRIALS_RESULTS_FILE = RESULTS_DIR / "4.2" / "4.2_completed_trials_results_check.csv"
HG_GENE_CENTRALITY_42_FILE = RESULTS_DIR / "4.2" / "4.2_hypergraph_gene_centrality.csv"
HG_DRUG_RANKING_42_FILE = RESULTS_DIR / "4.2" / "4.2_hypergraph_drug_ranking.csv"


def ensure_dirs(*dirs: Path) -> None:
    """Create directories if they do not exist."""
    for d in dirs:
        Path(d).mkdir(parents=True, exist_ok=True)


HUMAN_TAX_ID = 9606
BIOGRID_EXP_SYSTEM_TYPE = "physical"

POWER_LAW_P_PRECISION = 0.05
POWER_LAW_REJECT_THRESH = 0.1
STAT_ALPHA = 0.05
N_EIGENVALUES = 100
CONNECTIVITY_RANDOM_SOURCES = 1000

CV_FOLDS = 5
DIAMOND_ALPHA = 1
CV_MIN_MAPPED_SEEDS = 2
CV_CUTOFF_FRACTION = 0.2
DIFFUSION_TIMES = [1.0, 10.0]
DIFFUSION_TIMES2 = [0.2, 0.3]
TOP_K_CANDIDATES = 100
TOP_K_DRUGS_GENES = 20
TOP_K_CLINICAL_DRUGS = 3
ENRICHMENT_PADJ_THRESH = 0.05
ENRICHR_TOP_EXCLUSIVE = 5

DGIDB_BATCH_SIZE = 25
CLINICALTRIALS_PAGE_SIZE = 100
API_TIMEOUT_S = 30
API_PAUSE_S = 0.1
API_CACHE_DIR = RESULTS_DIR / "4.2" / "api_cache"
USE_API_CACHE = os.environ.get("BNM_USE_API_CACHE", "0") == "1"

TABLE1_COLS = {
    "disease": "Disease name (1)",
    "n_gdas": "Number of GDAs (2)",
    "BioGRID_present": "BioGRID: GDAs present in the interactome (3)",
    "BioGRID_lcc_size": "BioGRID: LCC size of the disease module (4)",
    "BioGRID_lcc_pct": "BioGRID: % of GDAs in the disease LCC (5)",
    "Reactome_present": "Reactome: GDAs present in the interactome (6)",
    "Reactome_lcc_size": "Reactome: LCC size of the disease module (7)",
    "Reactome_lcc_pct": "Reactome: % of GDAs in the disease LCC (8)",
}

# OPT2 hypergraph pathway size bounds (in the genome).
HYPEREDGE_MIN_GENOME = 5
HYPEREDGE_MAX_GENOME = 300

ORGANISM = "h. sapiens"


# Shared Sapienza-derived palette for notebooks, report, and slides.
REPORT_SLIDE_DIR = RESULTS_DIR / "report_slide"
REPORT_COLORS = {
    "teal": "#00809A",       # BioGRID, known disease genes, DIAMOnD
    "teal_dark": "#004B5A",  # dark end of sequential heatmap scale
    "red": "#A8243A",        # Reactome, putative disease genes, heat diffusion
    "red_light": "#D9798A",  # secondary red (e.g. diffusion t = 10)
    "grey": "#8A8A8A",       # reference series
    "ink": "#1A1A1A",        # text
    "axis": "#595959",       # axes and ticks
    "grid": "#E9EDEE",       # grid lines
}
COLOR_PALETTE = {
    "primary": REPORT_COLORS["teal"],
    "secondary": REPORT_COLORS["red"],
    "tertiary": REPORT_COLORS["teal_dark"],
    "neutral": REPORT_COLORS["grey"],
}
INTERACTOME_COLORS = {"BioGRID": REPORT_COLORS["teal"], "Reactome": REPORT_COLORS["red"]}
GROUP_COLORS = {"known": REPORT_COLORS["teal"], "putative": REPORT_COLORS["red"]}
SEQUENTIAL_CMAP = (
    LinearSegmentedColormap.from_list(
        "sapienza_teal", ["#FFFFFF", REPORT_COLORS["teal"], REPORT_COLORS["teal_dark"]]
    )
    if _HAS_MPL
    else None
)


def apply_plot_style(base_size: int = 11) -> None:
    """Apply shared Matplotlib defaults (Arial, project colours, light grid)."""
    if not _HAS_MPL:
        raise ImportError("matplotlib is required to call apply_plot_style().")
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


set_global_seed(RANDOM_SEED, warn=_IS_INTERACTIVE)
if _HAS_MPL:
    if "sapienza_teal" not in mpl.colormaps:
        mpl.colormaps.register(SEQUENTIAL_CMAP)
    apply_plot_style()