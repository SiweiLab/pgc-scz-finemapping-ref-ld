"""LD arithmetic and extract-file writer shared by build_ld_aou.py (BlockMatrix collect) and
corr_bed_aou.py (PLINK .bed export). No Hail import, so the .bed path runs in finemap_env."""
import os

import numpy as np
import pandas as pd


def corr(G, chunk_bytes=2e9, Q=None):
    """hl.row_correlation in numpy: per variant, mean-impute missing (-1) with the mean over
    called samples, center, scale to unit L2 norm; R = X X^T in float64, returned as float32.
    Summed over sample chunks, so peak memory is ~k x chunk x 8 bytes, not k x n (EUR's
    chr3 locus is 10k x 267k). Same arithmetic as the earlier one-shot version up to summation order.

    Q (n x m, orthonormal columns spanning the centred covariates, e.g. PCs; see pc_basis): the
    correlation of the genotypes after regressing out the covariates. With X the centred, mean-imputed
    genotypes, the residuals are X - (X Q) Q^T, so their cross-product is X X^T - (X Q)(X Q)^T and their
    sums of squares ss - rowsum((X Q)^2): the same pass over the samples, plus a k x m accumulator."""
    k, n = G.shape
    step = max(256, int(chunk_bytes / 8 / max(k, 1)))
    s = np.zeros(k)
    c = np.zeros(k)
    for j in range(0, n, step):
        g = G[:, j:j + step]
        ok = g >= 0
        s += np.where(ok, g, 0).sum(1, dtype=np.float64)
        c += ok.sum(1)
    mean = s / c
    P = np.zeros((k, k))
    ss = np.zeros(k)
    XQ = None if Q is None else np.zeros((k, Q.shape[1]))
    for j in range(0, n, step):
        g = G[:, j:j + step]
        X = np.where(g >= 0, g, 0).astype(np.float64)
        X -= mean[:, None]
        X[g < 0] = 0.0          # imputed to the mean -> 0 after centering
        ss += (X * X).sum(1)
        P += X @ X.T
        if XQ is not None:
            XQ += X @ np.asarray(Q[j:j + step], dtype=np.float64)
    if XQ is not None:
        P -= XQ @ XQ.T
        ss = ss - (XQ * XQ).sum(1)
    d = 1.0 / np.sqrt(ss)
    P *= d[:, None]          # in place: (P * d_i) * d_j as before, bit-identical, without two more k x k float64 temporaries
    P *= d[None, :]
    return P.astype(np.float32)


def pc_basis(pcs):
    """n x m covariate matrix (rows in .fam order) -> n x m orthonormal basis of its centred columns."""
    C = np.asarray(pcs, dtype=np.float64)
    C = C - C.mean(0)
    Q, r = np.linalg.qr(C)
    keep = np.abs(np.diag(r)) > 1e-8 * np.abs(np.diag(r)).max()     # drop exactly collinear columns
    return np.ascontiguousarray(Q[:, keep])


def peak_bytes(k, n, chunk_bytes=2e9):
    """Upper estimate of one locus's peak memory in the .bed path (corr_bed_aou.work): the .bed rows and the decoded int8
    matrix (1.25 k n), P in float64 plus its float32 copy (12 k^2), and the float64 chunk with its temporaries."""
    return 1.25 * k * n + 12.0 * k * k + 3 * chunk_bytes


def write_locus(out, ac, L, rows, R):
    """{out}/extract/{L}/: {L}_{ac}_snps.tsv, {L}.z and {L}_{ac}_R.npz (written last: marks the locus done)."""
    d = os.path.join(out, "extract", L)
    os.makedirs(d, exist_ok=True)
    z = pd.DataFrame({"rsid": rows["vkey"].values, "chromosome": rows["contig"].str.replace("chr", "", regex=False).values,
                      "position": rows["position"].values, "allele1": rows["alt"].values, "allele2": rows["ref"].values,
                      f"{ac}_af": rows["af"].values, "call_rate": rows["call_rate"].values})
    z.to_csv(os.path.join(d, f"{L}_{ac}_snps.tsv"), sep=" ", index=False)
    z.to_csv(os.path.join(d, f"{L}.z"), sep=" ", index=False)
    np.savez_compressed(os.path.join(d, f"{L}_{ac}_R.npz"), R=R)
