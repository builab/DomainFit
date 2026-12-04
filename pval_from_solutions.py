#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Estimate p-values for ChimeraX fitmap solutions (numpy only).

Python replacement for pval_from_solutions.R (Bernd Klaus and Alessandro
Ori, modified by Jan Kosinski @ EMBL, eta0 added by Huy Bui). It needs only
numpy, so fit_in_chimerax.py imports it and runs it inside ChimeraX itself.

The null model fit follows fdrtool (Strimmer 2008, BMC Bioinformatics 9:303;
GPL-3) with statistic="normal", cutoff.method="pct0", pct0=0.95:
  1. Keep solutions with overlap > 0 and score > -1.
  2. Fisher z-transform the score (or rescale to [-1, 1] for "overlap") and
     centre it on its mean.
  3. Fit N(0, sd) by maximum likelihood to the central 95% of |z|
     (truncated likelihood, Brent minimisation as in R's optimize()).
  4. eta0 = fraction of scores within the cutoff / null mass within it.
  5. Two-sided p-values from the fitted null, one-tailed variants and
     Benjamini-Hochberg adjusted p-values.

The output <input>_pvalues.csv has the same columns, order and quoting as the
R version (R write.csv layout), sorted by score, descending.

Usage:
    pval_from_solutions.py [solutions.csv] [score] [pdf_prefix]

    solutions.csv  whitespace-delimited fit log from ChimeraX (fitmap logFits)
    score          column to evaluate (default: correlation_about_mean)
    pdf_prefix     optional; writes diagnostic plots to <pdf_prefix>_pvalue.pdf
                   (needs matplotlib)
"""

import math
import re
import sys

import numpy as np

EPS = np.finfo(float).eps
_erfc = np.frompyfunc(math.erfc, 1, 1)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def null_pval(x, sd):
    """Two-sided p-value under N(0, sd), floored at machine eps (as fdrtool)."""
    ax = np.abs(np.asarray(x, dtype=float))
    cdf = 0.5 * np.asarray(_erfc(-ax / (sd * math.sqrt(2.0))), dtype=float)
    return np.where(np.isinf(ax), 0.0, np.maximum(EPS, 2.0 - 2.0 * cdf))


def brent_min(f, a, b, tol=EPS ** 0.25):
    """Brent's minimiser on [a, b]; same algorithm and tolerance as R's optimize()."""
    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(EPS)
    v = w = x = a + c * (b - a)
    d = e = 0.0
    fv = fw = fx = f(x)
    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol / 3.0
        t2 = 2.0 * tol1
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            return x
        p = q = r = 0.0
        if abs(e) > tol1:  # parabolic fit
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            else:
                q = -q
            r, e = e, d
        if abs(p) >= abs(0.5 * q * r) or p <= q * (a - x) or p >= q * (b - x):
            e = (b - x) if x < xm else (a - x)  # golden section
            d = c * e
        else:
            d = p / q
            if (x + d) - a < t2 or b - (x + d) < t2:
                d = tol1 if x < xm else -tol1
        u = x + d if abs(d) >= tol1 else (x + tol1 if d > 0.0 else x - tol1)
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, fv, w, fw, x, fx = w, fw, x, fx, u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv, w, fw = w, fw, u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu


def fit_null(z, pct0=0.95):
    """
    Fit the normal null model to z as fdrtool(statistic="normal",
    cutoff.method="pct0") does. Returns (sd, eta0, cutoff).
    """
    z = np.asarray(z, dtype=float)
    x0 = float(np.quantile(np.abs(z), pct0))  # R quantile type 7
    zc = z[np.abs(z) <= x0]
    n_cens = len(zc)
    ss = float(np.sum(zc * zc))

    def nlogL(sd):  # truncated normal negative log-likelihood
        return (n_cens * math.log(1.0 - float(null_pval(x0, sd)))
                + n_cens * (0.5 * math.log(2.0 * math.pi) + math.log(sd))
                + ss / (2.0 * sd * sd))

    q25, q75 = np.quantile(zc, [0.25, 0.75])
    start = (q75 - q25) / (2.0 * 0.6744897501960817)  # IQR-based start value
    lo, up = max(start / 1000.0, 1e-9), start * 1000.0
    if not up > lo:
        raise ValueError("cannot fit null model: scores have no spread")
    sd = brent_min(nlogL, lo, up)
    eta0 = min(1.0, (n_cens / len(z)) / (1.0 - float(null_pval(x0, sd))))
    return sd, eta0, x0


def p_adjust_bh(p):
    """Benjamini-Hochberg adjustment (R p.adjust(method="BH"))."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(-p, kind="stable")
    adj = np.minimum(1.0, np.minimum.accumulate(n / np.arange(n, 0, -1) * p[o]))
    out = np.empty(n)
    out[o] = adj
    return out


# ---------------------------------------------------------------------------
# Reading / writing (R read.csv(sep="") and write.csv layouts)
# ---------------------------------------------------------------------------
def _unique_names(names):
    seen, out = {}, []
    for n in names:
        if n in seen:
            seen[n] += 1
            out.append(f"{n}.{seen[n]}")
        else:
            seen[n] = 0
            out.append(n)
    return out


def read_solutions(fn):
    """Return (column names, dict name -> column). Numeric columns are float
    arrays (NA -> nan); any other column is kept as a list of strings."""
    with open(fn) as fh:
        lines = [ln.split() for ln in fh if ln.strip()]
    names = _unique_names(lines[0])
    rows = lines[1:]
    cols = {}
    for j, name in enumerate(names):
        tokens = [r[j] if j < len(r) else "NA" for r in rows]
        try:
            cols[name] = np.array([np.nan if t == "NA" else float(t) for t in tokens])
        except ValueError:
            cols[name] = [None if t == "NA" else t for t in tokens]
    return names, cols


def _field(v):
    if v is None:
        return "NA"
    if isinstance(v, str):
        return '"' + v.replace('"', '""') + '"'
    v = float(v)
    if math.isnan(v):
        return "NA"
    if math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    return "%.15g" % v


def write_csv_like_r(path, rownames, names, cols):
    with open(path, "w", newline="") as fh:
        fh.write(",".join(_field(n) for n in [""] + names) + "\n")
        for i, rn in enumerate(rownames):
            fh.write(",".join([_field(rn)] + [_field(cols[n][i]) for n in names]) + "\n")


def output_name(fn):
    return re.sub(r"\.csv$", "", fn) + "_pvalues.csv"


# ---------------------------------------------------------------------------
# Main routine
# ---------------------------------------------------------------------------
def compute_pvalues(fn, score="correlation_about_mean", pdf_prefix=None, verbose=True):
    """
    Compute p-values for one ChimeraX fit log and write <fn>_pvalues.csv.

    Returns a dict with the output path, eta0, the null sd and the best hit
    (lowest BH adjusted p-value): best_row (R row name), best_score,
    best_corr_about_mean, best_pvalue, best_bh.
    """
    names, cols = read_solutions(fn)
    if score not in cols or isinstance(cols[score], list):
        raise KeyError(f"numeric column '{score}' not found in {fn}")
    n = len(cols[score])

    keep = np.ones(n, dtype=bool)
    if "overlap" in cols and not isinstance(cols["overlap"], list):
        keep &= cols["overlap"] > 0.0  # R: overlap > 0 * max_overlap
    keep &= cols[score] > -1.0
    idx = np.flatnonzero(keep)
    s = cols[score][idx]

    if score == "overlap":
        score_z = 2.0 * (s - s.min()) / (s.max() - s.min()) - 1.0
    else:
        with np.errstate(divide="ignore"):
            score_z = 0.5 * np.log((1.0 + s) / (1.0 - s))  # Fisher z (psych::fisherz)
    score_z_c = score_z - score_z.mean()

    sd, eta0, _ = fit_null(score_z_c)
    pvalues = null_pval(score_z_c, sd)
    bh = p_adjust_bh(pvalues)
    pos = score_z_c > 0

    new = {
        "score_z": score_z,
        "score_z_c": score_z_c,
        "pvalues": pvalues,
        "eta0": np.full(len(idx), eta0),
        "pvalues_one_tailed": np.where(pos, pvalues / 2.0, 1.0 - pvalues / 2.0),
        "BH_adjusted_pvalues": bh,
        "BH_adjusted_pvalues_one_tailed": np.where(pos, bh / 2.0, 1.0 - bh / 2.0),
    }

    # sort by score, descending (stable, like R order(decreasing=TRUE))
    order = np.argsort(-s, kind="stable")
    rows = idx[order]
    out_cols = {}
    for name in names:
        col = cols[name]
        out_cols[name] = [col[i] for i in rows] if isinstance(col, list) else col[rows]
    for name, arr in new.items():
        out_cols[name] = arr[order]
    out_names = names + list(new)
    rownames = [str(i + 1) for i in rows]

    outfn = output_name(fn)
    write_csv_like_r(outfn, rownames, out_names, out_cols)

    best = int(np.argmin(out_cols["BH_adjusted_pvalues"]))
    result = {
        "outfile": outfn,
        "eta0": eta0,
        "sd": sd,
        "best_row": rownames[best],
        "best_score": float(out_cols[score][best]),
        "best_corr_about_mean": float(out_cols["correlation_about_mean"][best])
        if "correlation_about_mean" in out_cols else float("nan"),
        "best_pvalue": float(out_cols["pvalues"][best]),
        "best_bh": float(out_cols["BH_adjusted_pvalues"][best]),
    }
    if verbose:
        print(f"{fn}: {len(idx)} solutions, sd = {sd:.4g}, eta0 = {eta0:.4f}, "
              f"best p = {result['best_pvalue']:.3g}, best BH p = {result['best_bh']:.3g}")
    if pdf_prefix:
        plot_pdf(f"{pdf_prefix}_pvalue.pdf", score, s, score_z, score_z_c, sd, eta0, pvalues, bh)
    return result


def plot_pdf(outfile, score, s, score_z, score_z_c, sd, eta0, pvalues, bh):
    """Diagnostic plots (same pages as the R script, minus fdrtool's fdr curves)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    def hist(ax, data, bins, title, density=False):
        ax.hist(data, bins=bins, density=density, color="lightgray", edgecolor="black")
        ax.set(title=title, xlabel=title.split()[-1], ylabel="Density" if density else "Frequency")

    az = np.abs(score_z_c)
    xx = np.linspace(0, az.max(), 500)
    half_normal = 2.0 * np.exp(-xx ** 2 / (2 * sd * sd)) / (sd * math.sqrt(2 * math.pi))
    idx = np.arange(1, len(pvalues) + 1)

    pages = [
        lambda ax: hist(ax, s, 100, f"Histogram of {score}"),
        lambda ax: hist(ax, score_z, 100, "Histogram of score_z", density=True),
        lambda ax: hist(ax, score_z_c, 30, "Histogram of score_z_c"),
        lambda ax: (hist(ax, az, 50, f"Null model fit (sd = {sd:.3f}, eta0 = {eta0:.4f}) abs(z)",
                         density=True),
                    ax.plot(xx, eta0 * half_normal, "r--", lw=2, label="eta0 * null density"),
                    ax.legend(frameon=False)),
        lambda ax: (ax.plot(idx, np.sort(pvalues), "o", mfc="none", mec="black"),
                    ax.set(title="Sorted p-values", xlabel="Index", ylabel="p-value")),
        lambda ax: (ax.plot(idx, np.sort(bh), "o", mfc="none", mec="black"),
                    ax.set(title="Sorted BH adjusted p-values", xlabel="Index",
                           ylabel="BH adjusted p-value")),
        lambda ax: (ax.boxplot(score_z_c), ax.set(title="score_z_c", ylabel="score_z_c")),
    ]
    with PdfPages(outfile) as pdf:
        for draw in pages:
            fig, ax = plt.subplots(figsize=(7, 7))
            draw(ax)
            pdf.savefig(fig)
            plt.close(fig)
    print(f"Wrote {outfile}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] in ("-h", "--help"):
        print(__doc__)
        sys.exit(0)
    compute_pvalues(args[0] if len(args) > 0 else "solutions.csv",
                    args[1] if len(args) > 1 else "correlation_about_mean",
                    args[2] if len(args) > 2 else None)
