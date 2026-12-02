"""COMBAT helpers shared by combat_v5.py, combat_practice.py and single_group.py: data folder, cell types,
contrasts, and the paired per-gene platform offset (bulk vs single-cell pseudo-bulk of the same specimens)."""
import os, sys, json, glob, time
import numpy as np, pandas as pd, scipy.sparse as sp

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data", "combat")
TYPES = ["B", "CD14 Mono", "CD16 Mono", "CD4 T", "CD8 T", "DC", "NK"]
CONTRASTS = {"sepsis": (["Sepsis"], ["HV"], 20),
             "severe": (["COVID_SEV", "COVID_CRIT"], ["HV", "COVID_HCW_MILD", "COVID_MILD"], 40)}


def _cpm(M):
    return np.log2(M / M.sum(1, keepdims=True) * 1e6 + 1)


def _offsets(bulk, sc_table, specs, genes):
    """Per-gene log2 offset bulk vs single-cell pseudobulk over the paired specimens specs."""
    o = sc_table.obs
    X = sp.csr_matrix(sc_table.counts)
    gi = {g: i for i, g in enumerate(sc_table.genes)}
    cols = [gi[g] for g in genes]
    ps = np.vstack([np.asarray(X[np.flatnonzero((o["specimen"] == s).values)].sum(0)).ravel()[cols] for s in specs])
    B = bulk.loc[genes, specs].values.T.astype(float)
    off = np.median(_cpm(B) - _cpm(ps), 0)
    return pd.Series(off, index=genes)
