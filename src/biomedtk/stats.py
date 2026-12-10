"""Statistics that mirror the GraphPad Prism analyses applied to the exported tables.

The output of these functions is written to results/tables/prism_expected_results.csv
so that the numbers Prism reports can be cross-checked line by line.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.multitest import multipletests


def describe(groups: dict) -> pd.DataFrame:
    rows = []
    for g, v in groups.items():
        v = np.asarray(v, float)
        v = v[~np.isnan(v)]
        sw = stats.shapiro(v) if 3 <= len(v) <= 5000 else None
        rows.append({
            "group": g, "n": len(v), "mean": v.mean(), "sd": v.std(ddof=1),
            "sem": stats.sem(v), "median": np.median(v),
            "q1": np.percentile(v, 25), "q3": np.percentile(v, 75),
            "shapiro_W": sw.statistic if sw else np.nan,
            "shapiro_p": sw.pvalue if sw else np.nan,
        })
    return pd.DataFrame(rows)


def one_way_anova_tukey(groups: dict):
    vals = [np.asarray(v, float) for v in groups.values()]
    f = stats.f_oneway(*vals)
    lev = stats.levene(*vals, center="mean")  # Prism's Brown-Forsythe uses median; both reported
    bf = stats.levene(*vals, center="median")
    data = np.concatenate(vals)
    labels = np.concatenate([[g] * len(v) for g, v in groups.items()])
    tk = pairwise_tukeyhsd(data, labels)
    tukey = pd.DataFrame(tk.summary().data[1:], columns=tk.summary().data[0])
    summary = {"F": f.statistic, "p": f.pvalue,
               "df_between": len(vals) - 1, "df_within": len(data) - len(vals),
               "brown_forsythe_p": bf.pvalue, "bartlett_p": stats.bartlett(*vals).pvalue,
               "levene_mean_p": lev.pvalue}
    return summary, tukey


def kruskal_dunn(groups: dict):
    """Kruskal-Wallis + Dunn's multiple comparisons (Prism default: Dunn, adjusted P)."""
    names = list(groups)
    vals = [np.asarray(groups[g], float) for g in names]
    kw = stats.kruskal(*vals)
    data = np.concatenate(vals)
    ranks = stats.rankdata(data)
    n_tot = len(data)
    _, tie_counts = np.unique(data, return_counts=True)
    tie_corr = np.sum(tie_counts ** 3 - tie_counts) / (12 * (n_tot - 1))
    idx = np.cumsum([0] + [len(v) for v in vals])
    mean_rank = {g: ranks[idx[i]:idx[i + 1]].mean() for i, g in enumerate(names)}
    nn = {g: len(v) for g, v in zip(names, vals)}
    rows = []
    pairs = list(itertools.combinations(names, 2))
    for a, b in pairs:
        se = np.sqrt((n_tot * (n_tot + 1) / 12 - tie_corr) * (1 / nn[a] + 1 / nn[b]))
        z = (mean_rank[a] - mean_rank[b]) / se
        p = 2 * stats.norm.sf(abs(z))
        rows.append({"group1": a, "group2": b, "mean_rank_diff": mean_rank[a] - mean_rank[b],
                     "z": z, "p_unadj": p, "p_adj_dunn": min(1.0, p * len(pairs))})
    return {"H": kw.statistic, "p": kw.pvalue}, pd.DataFrame(rows)


def welch_t(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    t = stats.ttest_ind(a, b, equal_var=False)
    return {"t": t.statistic, "p": t.pvalue, "df": t.df, "mean_diff": a.mean() - b.mean()}


def multiple_t_holm_sidak(table: pd.DataFrame, group_col: str, value_cols: list, g1: str, g2: str):
    """Prism 'Multiple unpaired t tests' (Welch) with Holm-Sidak correction."""
    rows = []
    for c in value_cols:
        a = table.loc[table[group_col] == g1, c]
        b = table.loc[table[group_col] == g2, c]
        r = welch_t(a, b)
        r["variable"] = c
        rows.append(r)
    df = pd.DataFrame(rows)
    df["p_holm_sidak"] = multipletests(df["p"], method="holm-sidak")[1]
    return df


def correlation(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    pr, sr = stats.pearsonr(x, y), stats.spearmanr(x, y)
    lr = stats.linregress(x, y)
    return {"pearson_r": pr.statistic, "pearson_p": pr.pvalue, "spearman_r": sr.statistic,
            "spearman_p": sr.pvalue, "slope": lr.slope, "intercept": lr.intercept,
            "r_squared": lr.rvalue ** 2, "n": len(x)}
