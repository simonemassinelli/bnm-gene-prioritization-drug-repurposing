"""Helpers shared by the step 2, step 3 and OPT1 notebooks."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

import networkx as nx
import pandas as pd

import config as cfg


def load_module(path: Path, name: str) -> ModuleType:
    """Import a Python file by path, e.g. external/DIAMOnD.py."""
    if not path.exists():
        raise FileNotFoundError(f"Could not locate {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load module spec from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_interactome_lcc(path: Path) -> nx.Graph:
    """Load an LCC edge list (TSV with columns A, B) into an undirected NetworkX graph."""
    edges = pd.read_csv(path, sep="\t", usecols=["A", "B"], dtype=str).dropna()
    edges = edges[edges["A"] != edges["B"]].drop_duplicates()
    graph = nx.Graph()
    graph.add_edges_from(edges[["A", "B"]].itertuples(index=False, name=None))
    return graph


def load_disease_seeds(graph_nodes: set[str], gda_path: Path = cfg.GDA_FILE) -> dict[str, list[str]]:
    """Return {disease: sorted known GDAs present in the interactome LCC}, i.e. each disease's S0."""
    gda = pd.read_csv(gda_path, sep="\t", usecols=["disease", "gene"], dtype=str).dropna()
    gda = gda[gda["gene"].isin(graph_nodes)].drop_duplicates()
    return {
        disease: sorted(grp["gene"].unique().tolist())
        for disease, grp in gda.groupby("disease", sort=True)
    }
