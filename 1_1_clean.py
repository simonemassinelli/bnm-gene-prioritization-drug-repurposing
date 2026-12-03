"""Step 1.1: clean the BioGRID (human physical) and Reactome FI interactomes and keep their LCCs."""

from __future__ import annotations

from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

import config as cfg

BIOGRID_COLS = {
    "Official Symbol Interactor A": "A",
    "Official Symbol Interactor B": "B",
}


def load_biogrid() -> tuple[pd.DataFrame, int]:
    """Return human-human physical edges from BioGRID, and the raw row count."""
    org_a, org_b, exp_type = "Organism ID Interactor A", "Organism ID Interactor B", "Experimental System Type"
    bg = pd.read_csv(
        cfg.BIOGRID_HUMAN_FILE,
        sep="\t",
        usecols=[*BIOGRID_COLS, org_a, org_b, exp_type],
        dtype=str,
    )
    raw_rows = len(bg)
    human = str(cfg.HUMAN_TAX_ID)
    bg = bg[(bg[org_a] == human) & (bg[org_b] == human) & (bg[exp_type] == cfg.BIOGRID_EXP_SYSTEM_TYPE)]
    return bg[list(BIOGRID_COLS)].rename(columns=BIOGRID_COLS), raw_rows


def load_reactome() -> tuple[pd.DataFrame, int]:
    """Return Gene1-Gene2 edges from the Reactome FI file, and the raw row count."""
    fi = pd.read_csv(cfg.REACTOME_FI_FILE, sep="\t", usecols=["Gene1", "Gene2"], dtype=str)
    return fi.rename(columns={"Gene1": "A", "Gene2": "B"}), len(fi)


def clean_edges(edges: pd.DataFrame) -> pd.DataFrame:
    """Drop missing symbols and self-loops, then keep one row per undirected pair."""
    e = edges.dropna()
    e = e[(e["A"] != "-") & (e["B"] != "-")]
    e = e[e["A"] != e["B"]]
    pairs = np.sort(e[["A", "B"]].to_numpy(), axis=1)
    return pd.DataFrame(pairs, columns=["A", "B"]).drop_duplicates(ignore_index=True)


def largest_component(edges: pd.DataFrame) -> nx.Graph:
    """Build an undirected graph and return its largest connected component."""
    g = nx.from_pandas_edgelist(edges, "A", "B")
    lcc_nodes = max(nx.connected_components(g), key=len)
    return g.subgraph(lcc_nodes).copy()


def n_nodes(edges: pd.DataFrame) -> int:
    return pd.unique(edges[["A", "B"]].to_numpy().ravel()).size


def build(name: str, edges: pd.DataFrame, raw_rows: int, out: Path) -> dict:
    """Clean one interactome, save its LCC edge list to `out` and return the stage counts."""
    clean = clean_edges(edges)
    lcc = largest_component(clean)

    lcc_edges = pd.DataFrame(sorted(tuple(sorted(e)) for e in lcc.edges()), columns=["A", "B"])
    cfg.ensure_dirs(out.parent)
    lcc_edges.to_csv(out, sep="\t", index=False)

    stats = {
        "interactome": name,
        "raw_rows": raw_rows,
        "filtered_rows": len(edges),
        "filtered_nodes": n_nodes(edges),
        "clean_nodes": n_nodes(clean),
        "clean_edges": len(clean),
        "lcc_nodes": lcc.number_of_nodes(),
        "lcc_edges": lcc.number_of_edges(),
    }
    stats["lcc_node_fraction"] = round(stats["lcc_nodes"] / stats["clean_nodes"], 4)
    print(f"{name}: LCC {stats['lcc_nodes']} nodes, {stats['lcc_edges']} edges -> {out.relative_to(cfg.ROOT_DIR)}")
    return stats


def main() -> None:
    rows = [
        build("biogrid", *load_biogrid(), cfg.BIOGRID_LCC_FILE),
        build("reactome", *load_reactome(), cfg.REACTOME_LCC_FILE),
    ]
    out = cfg.INTERACTOME_STAGES_FILE
    cfg.ensure_dirs(out.parent)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"Stage counts -> {out.relative_to(cfg.ROOT_DIR)}")


if __name__ == "__main__":
    main()
