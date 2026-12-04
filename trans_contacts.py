#!/usr/bin/env python3
r"""
trans_contacts.py —inter-chromosomal (trans) Hi-C contact enrichment.

For each condition (.cool file) it:
  1. sums trans contacts for every chromosome pair (A, B);
  2. compares them with a size-proportional null model
         E(A,B) = N_trans * L_A * L_B / sum_{i<j} L_i * L_j
     reports log2FC = log2[(O + 1) / (E + 1)], a chi-square test (df = 1)
     and Benjamini-Hochberg FDR within each condition;
  3. computes row-normalized enrichment, which removes residual size bias:
         frac(A->B)     = contacts(A,B) / sum_B contacts(A,B)
         frac_sym(A,B)  = [frac(A->B) + frac(B->A)] / 2
         log2FC_rownorm = log2[frac_sym(A,B) / mean of all off-diagonal frac_sym]
  4. draws a chromosome x chromosome heatmap of each enrichment.

Usage:
    python trans_contacts.py --cool WT=WT.cool CAS9=CAS9.cool DAC4=DAC4.cool \
                             --outdir trans_results

    # optional: keep only some chromosomes (regular expression)
    python trans_contacts.py --cool WT=WT.cool --chrom-regex '^LmxM379c_chr\.\d+$'

    # .mcool files: give the resolution with ::
    python trans_contacts.py --cool WT=WT.mcool::resolutions/5000

Requires: numpy, pandas, scipy, h5py, matplotlib
"""
import argparse
import os
import re

import h5py
import numpy as np
import pandas as pd
from scipy.stats import chi2

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------
def read_trans_matrix(path, chrom_regex=None):
    """Return (chromosome names, lengths, symmetric chr x chr trans-contact matrix)."""
    path, _, group = path.partition("::")
    with h5py.File(path, "r") as f:
        g = f[group] if group else f
        names = np.array([n.decode() if isinstance(n, bytes) else str(n)
                          for n in g["chroms/name"][:]])
        lengths = g["chroms/length"][:].astype(np.int64)
        bin_chrom = g["bins/chrom"][:].astype(np.int64)       # index into chroms
        b1 = g["pixels/bin1_id"][:]
        b2 = g["pixels/bin2_id"][:]
        counts = g["pixels/count"][:].astype(np.float64)        # KR-corrected values as stored

    c1, c2 = bin_chrom[b1], bin_chrom[b2]
    trans = c1 != c2
    n = len(names)
    m = np.zeros((n, n))
    np.add.at(m, (c1[trans], c2[trans]), counts[trans])
    m = m + m.T                                             # .cool stores the upper triangle once

    keep = np.ones(n, bool) if chrom_regex is None else \
        np.array([re.search(chrom_regex, x) is not None for x in names])
    return names[keep], lengths[keep], m[np.ix_(keep, keep)]


# --------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------
def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.clip(adj, 0, 1)
    return out


def size_enrichment(names, lengths, m, condition):
    """Observed vs size-expected contacts for every chromosome pair A < B."""
    iA, iB = np.triu_indices(len(names), k=1)
    obs = m[iA, iB]
    size_prod = lengths[iA].astype(float) * lengths[iB]
    n_trans = obs.sum()
    exp = n_trans * size_prod / size_prod.sum()             # expected values sum to N_trans
    chisq = (obs - exp) ** 2 / exp
    p = chi2.sf(chisq, df=1)
    return pd.DataFrame({
        "condition": condition,
        "chrA": names[iA], "chrB": names[iB],
        "lenA_bp": lengths[iA], "lenB_bp": lengths[iB],
        "observed": obs, "expected": exp,
        "log2FC": np.log2((obs + 1) / (exp + 1)),
        "chi2": chisq, "pval": p, "padj_BH": bh_fdr(p),
    })


def row_normalized(names, m, condition):
    """Row-normalized, symmetrized contact preference relative to the genome mean."""
    m = m.copy()
    np.fill_diagonal(m, 0)
    row = m.sum(axis=1, keepdims=True)
    frac = np.divide(m, row, out=np.zeros_like(m), where=row > 0)
    frac_sym = (frac + frac.T) / 2
    off = ~np.eye(len(names), dtype=bool)
    fbar = frac_sym[off].mean()
    with np.errstate(divide="ignore"):
        lfc = np.log2(frac_sym / fbar)
    iA, iB = np.triu_indices(len(names), k=1)
    table = pd.DataFrame({
        "condition": condition,
        "chrA": names[iA], "chrB": names[iB],
        "frac_sym": frac_sym[iA, iB],
        "log2FC_rownorm": lfc[iA, iB],
    })
    lfc[~off] = np.nan
    return table, lfc


# --------------------------------------------------------------------------
# Plot
# --------------------------------------------------------------------------
def short(name):
    m = re.search(r"(\d+)$", name)
    return m.group(1) if m else name


def heatmap(mat, names, title, path):
    v = np.nanmax(np.abs(mat[np.isfinite(mat)])) if np.isfinite(mat).any() else 1
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-v, vmax=v)
    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))
    ax.set_xticklabels([short(n) for n in names], fontsize=6, rotation=90)
    ax.set_yticklabels([short(n) for n in names], fontsize=6)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Chromosome")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.8, label="log2 fold change")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def to_square(df, names, col):
    idx = {n: i for i, n in enumerate(names)}
    mat = np.full((len(names), len(names)), np.nan)
    for a, b, v in zip(df["chrA"], df["chrB"], df[col]):
        mat[idx[a], idx[b]] = mat[idx[b], idx[a]] = v
    return mat


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cool", nargs="+", required=True, metavar="NAME=FILE",
                    help="one or more condition=file.cool pairs")
    ap.add_argument("--outdir", default="trans_results")
    ap.add_argument("--chrom-regex", default=None,
                    help="keep only chromosomes matching this regular expression")
    a = ap.parse_args()

    os.makedirs(os.path.join(a.outdir, "plots"), exist_ok=True)
    enrich_all, rownorm_all, summary = [], [], []

    for item in a.cool:
        cond, _, path = item.partition("=")
        if not path:
            ap.error(f"'{item}' must look like NAME=file.cool")
        print(f"[{cond}] reading {path}")
        names, lengths, m = read_trans_matrix(path, a.chrom_regex)

        enr = size_enrichment(names, lengths, m, cond)
        rn, rn_mat = row_normalized(names, m, cond)
        enrich_all.append(enr)
        rownorm_all.append(rn)

        n_sig = int((enr["padj_BH"] < 0.05).sum())
        summary.append({"condition": cond, "chromosomes": len(names),
                        "chromosome_pairs": len(enr),
                        "total_trans_contacts": enr["observed"].sum(),
                        "pairs_FDR<0.05": n_sig,
                        "enriched_FDR<0.05": int(((enr["padj_BH"] < 0.05) & (enr["log2FC"] > 0)).sum()),
                        "depleted_FDR<0.05": int(((enr["padj_BH"] < 0.05) & (enr["log2FC"] < 0)).sum())})
        print(f"[{cond}] {len(names)} chromosomes, {len(enr)} pairs, "
              f"{enr['observed'].sum():,.0f} trans contacts, {n_sig} pairs FDR < 0.05")

        heatmap(to_square(enr, names, "log2FC"), names,
                f"{cond}: observed vs size-expected", os.path.join(a.outdir, "plots", f"{cond}_size_log2FC.png"))
        heatmap(rn_mat, names, f"{cond}: row-normalized enrichment",
                os.path.join(a.outdir, "plots", f"{cond}_rownorm_log2FC.png"))

    pd.concat(enrich_all).to_csv(os.path.join(a.outdir, "trans_enrichment.tsv"), sep="\t", index=False)
    pd.concat(rownorm_all).to_csv(os.path.join(a.outdir, "trans_rownorm_enrichment.tsv"), sep="\t", index=False)
    pd.DataFrame(summary).to_csv(os.path.join(a.outdir, "summary.tsv"), sep="\t", index=False)
    print(f"Done. Results in {a.outdir}/")


if __name__ == "__main__":
    main()
