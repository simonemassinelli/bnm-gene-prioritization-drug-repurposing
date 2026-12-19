"""Shared loaders for interactome LCCs, disease seeds, and external modules."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

import numpy as np
import pandas as pd

import config as cfg
from config import normalize_interactome

try:
    import igraph as ig
except ImportError:
    ig = None

try:
    import networkx as nx
except ImportError:
    nx = None


def get_lcc_path(interactome: str) -> Path:
    """Return the cleaned LCC edge list path for BioGRID or Reactome."""
    return cfg.LCC_FILES[normalize_interactome(interactome)]


def load_module(path: Path, name: str) -> ModuleType:
    """Import a Python module from a file path."""
    if not path.exists():
        raise FileNotFoundError(f"Could not locate {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load module spec from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_interactome_igraph(path: Path):
    """Load an LCC edge list (TSV with columns A, B) as an undirected igraph Graph."""
    if ig is None:
        raise ImportError("python-igraph is required to load interactomes as igraph.")
    edges = pd.read_csv(path, sep="\t", usecols=["A", "B"], dtype=str).dropna()
    edges = edges[edges["A"] != edges["B"]]
    pairs = np.sort(edges[["A", "B"]].to_numpy(), axis=1)
    edges = pd.DataFrame(pairs, columns=["A", "B"]).drop_duplicates()
    return ig.Graph.TupleList(edges.itertuples(index=False, name=None), directed=False)


def igraph_to_networkx(graph):
    """Convert an igraph Graph to a NetworkX Graph keyed by vertex names.

    Used only at the boundary with third-party NetworkX-only code
    (external/DIAMOnD.py and external/proconsul.py).
    """
    if nx is None:
        raise ImportError("networkx is required for external NetworkX-only modules.")
    names = list(graph.vs["name"])
    g_nx = nx.Graph()
    g_nx.add_nodes_from(names)
    g_nx.add_edges_from((names[u], names[v]) for u, v in graph.get_edgelist())
    return g_nx


def load_interactome_lcc(path: Path):
    """Load an LCC edge list directly as a NetworkX Graph (for legacy callers)."""
    if nx is None:
        raise ImportError("networkx is required to call load_interactome_lcc().")
    edges = pd.read_csv(path, sep="\t", usecols=["A", "B"], dtype=str).dropna()
    edges = edges[edges["A"] != edges["B"]].drop_duplicates()
    graph = nx.Graph()
    graph.add_edges_from(edges[["A", "B"]].itertuples(index=False, name=None))
    return graph


def load_disease_seeds(graph_or_nodes, gda_path: Path = cfg.GDA_FILE) -> dict[str, list[str]]:
    """Return sorted known GDAs present in the graph (or node set) for each disease."""
    node_set = set(graph_or_nodes.vs["name"]) if hasattr(graph_or_nodes, "vs") else set(graph_or_nodes)
    gda = pd.read_csv(gda_path, sep="\t", usecols=["disease", "gene"], dtype=str).dropna()
    gda = gda[gda["gene"].isin(node_set)].drop_duplicates()
    return {
        disease: sorted(grp["gene"].unique().tolist())
        for disease, grp in gda.groupby("disease", sort=True)
    }
