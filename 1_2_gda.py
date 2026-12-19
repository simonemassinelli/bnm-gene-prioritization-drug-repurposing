"""Step 1.2: collect GDAs for the 20 diseases from GeDiPNet and check symbols against HGNC."""

from __future__ import annotations

from collections import defaultdict

import pandas as pd

import config as cfg
from bnm_utils import load_module


def load_diseases() -> pd.DataFrame:
    """Return the 20 project diseases with their expected gene count."""
    return pd.read_csv(cfg.DISEASES_CSV).rename(columns={"Malattia": "disease", "Numero Geni": "expected_genes"})


def load_gedipnet_genes(diseases: pd.Series) -> pd.DataFrame:
    """Return one row per (disease, GeDiPNet symbol) for the given diseases."""
    gd = pd.read_csv(cfg.GEDIPNET_FILE, sep="\t", comment="#", dtype=str)
    gd = gd[gd["Disease_Name"].isin(diseases)]
    missing = set(diseases) - set(gd["Disease_Name"])
    if missing:
        raise ValueError(f"Diseases not found in GeDiPNet: {sorted(missing)}")
    long = gd.assign(symbol=gd["Associated_Genes"].str.split(";")).explode("symbol")
    long["symbol"] = long["symbol"].str.strip()
    long = long[long["symbol"].notna() & (long["symbol"] != "")]
    return long.rename(columns={"Disease_Name": "disease"})[["disease", "symbol"]].drop_duplicates()


def load_hgnc_lookup() -> tuple[set[str], dict[str, set[str]], dict[str, set[str]], dict[str, set[str]]]:
    """Return approved symbols and upper-case lookups for approved, previous, and alias symbols."""
    hg = pd.read_csv(cfg.HGNC_FILE, sep="\t", usecols=["symbol", "prev_symbol", "alias_symbol"], dtype=str)
    approved = set(hg["symbol"])
    by_upper: dict[str, set[str]] = defaultdict(set)
    previous: dict[str, set[str]] = defaultdict(set)
    alias: dict[str, set[str]] = defaultdict(set)
    for sym, prev, ali in hg.itertuples(index=False):
        by_upper[sym.upper()].add(sym)
        for table, field in ((previous, prev), (alias, ali)):
            if isinstance(field, str):
                for old in field.strip('"').split("|"):
                    table[old.strip().upper()].add(sym)
    return approved, by_upper, previous, alias


def resolve(symbol: str, approved, by_upper, previous, alias) -> tuple[str, str | None]:
    """Return (status, approved symbol or None) for one GeDiPNet symbol."""
    if symbol in approved:
        return "approved", symbol
    key = symbol.upper()
    for status, table in (("case_fixed", by_upper), ("previous", previous), ("alias", alias)):
        targets = table.get(key)
        if targets:
            return (status, next(iter(targets))) if len(targets) == 1 else ("ambiguous", None)
    return "not_found", None


def main() -> None:
    cfg.ensure_hash_seed()
    if not cfg.HGNC_FILE.exists() or not cfg.GEDIPNET_FILE.exists():
        dl = load_module(cfg.DOWNLOAD_SCRIPT_FILE, "step1_download")
        if not cfg.HGNC_FILE.exists():
            dl.ensure_hgnc()
        if not cfg.GEDIPNET_FILE.exists():
            dl.check_gedipnet()

    diseases = load_diseases()
    gda = load_gedipnet_genes(diseases["disease"])
    lookup = load_hgnc_lookup()

    resolved = gda["symbol"].map(lambda s: resolve(s, *lookup))
    gda["status"] = [r[0] for r in resolved]
    gda["gene"] = [r[1] for r in resolved]

    changes = gda[gda["status"] != "approved"].sort_values(["disease", "status", "symbol"])
    final = gda.dropna(subset=["gene"])[["disease", "gene"]].drop_duplicates().sort_values(["disease", "gene"])

    status_counts = gda.pivot_table(index="disease", columns="status", values="symbol", aggfunc="count", fill_value=0)
    counts = (
        diseases.set_index("disease")
        .join(gda.groupby("disease").size().rename("gedipnet_genes"))
        .join(status_counts)
        .join(final.groupby("disease").size().rename("final_genes"))
        .fillna(0)
        .astype(int)
    )
    counts["gedipnet_minus_expected"] = counts["gedipnet_genes"] - counts["expected_genes"]
    counts = counts.reset_index()

    cfg.ensure_dirs(cfg.GDA_FILE.parent, cfg.GDA_COUNTS_FILE.parent)
    final.to_csv(cfg.GDA_FILE, sep="\t", index=False)
    counts.to_csv(cfg.GDA_COUNTS_FILE, index=False)
    changes.to_csv(cfg.HGNC_CHANGES_FILE, index=False)

    print(counts.to_string(index=False))
    print(f"\nGDAs: {len(final)} rows, {final['gene'].nunique()} unique genes -> {cfg.GDA_FILE.relative_to(cfg.ROOT_DIR)}")
    print(f"Counts table -> {cfg.GDA_COUNTS_FILE.relative_to(cfg.ROOT_DIR)}")
    print(f"HGNC changes ({len(changes)} rows) -> {cfg.HGNC_CHANGES_FILE.relative_to(cfg.ROOT_DIR)}")
    print(changes.to_string(index=False))


if __name__ == "__main__":
    main()
