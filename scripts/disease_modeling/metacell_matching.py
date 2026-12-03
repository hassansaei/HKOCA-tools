"""HNOCA-style weighted kNN (jaccard_square) via sklearn NearestNeighbors."""
from __future__ import annotations

from typing import Literal, Optional

import numpy as np
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors


def _nn2adj(nn, n1: int | None = None, n2: int | None = None) -> sp.csr_matrix:
    dists, idx = nn
    if n1 is None:
        n1 = idx.shape[0]
    if n2 is None:
        n2 = int(np.max(idx)) + 1
    i = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
    j = idx.ravel()
    x = np.ones(i.shape[0], dtype=np.float32)
    return sp.csr_matrix((x, (i, j)), shape=(n1, n2))


def build_nn(ref: np.ndarray, query: np.ndarray | None = None, k: int = 100) -> sp.csr_matrix:
    if query is None:
        query = ref
    k = int(min(k, ref.shape[0]))
    model = NearestNeighbors(n_neighbors=k, metric="euclidean", n_jobs=-1)
    model.fit(ref)
    return _nn2adj(model.kneighbors(query), n1=query.shape[0], n2=ref.shape[0])


def get_wknn(
    ref: np.ndarray,
    query: np.ndarray,
    ref2: np.ndarray | None = None,
    k: int = 50,
    query2ref: bool = True,
    ref2query: bool = False,
    weighting_scheme: Literal["n", "top_n", "jaccard", "jaccard_square"] = "jaccard_square",
    top_n: Optional[int] = None,
) -> sp.csr_matrix:
    adj_q2r = build_nn(ref=ref, query=query, k=k)

    adj_r2q = None
    if ref2query:
        adj_r2q = build_nn(ref=query, query=ref, k=k)

    if query2ref and not ref2query:
        adj_knn = adj_q2r.T
    elif ref2query and not query2ref:
        adj_knn = adj_r2q
    else:
        adj_knn = ((adj_r2q + adj_q2r.T) > 0).astype(np.int8)

    if ref2 is None:
        ref2 = ref
    adj_ref = build_nn(ref=ref2, k=k)
    num_shared_nn = (adj_q2r @ adj_ref.T).multiply(adj_knn.T)

    wknn = num_shared_nn.tocsr(copy=True)
    if weighting_scheme == "top_n":
        if top_n is None:
            top_n = k // 4 if k > 4 else 1
        wknn = (wknn > top_n).astype(np.float32)
    elif weighting_scheme == "jaccard":
        wknn.data = wknn.data / (k + k - wknn.data)
    elif weighting_scheme == "jaccard_square":
        wknn.data = (wknn.data / (k + k - wknn.data)) ** 2
    return wknn.tocsr()


def row_normalize(wknn: sp.spmatrix) -> sp.csr_matrix:
    wknn = wknn.tocsr()
    row_sum = np.asarray(wknn.sum(axis=1)).ravel()
    row_sum = np.where(row_sum > 0, row_sum, 1.0)
    return sp.diags(1.0 / row_sum) @ wknn
