#!/usr/bin/env python3
"""Pan-UKB platelet benchmark: distribution of s (susieR estimate_s_rss) per reference panel, split by whether the
panel's SuSiE fit converged, with discordant loci marked.

s and discordance come from a score set (score_bbj.py: s_regions_{panel}_manuscript.csv); convergence from each
panel's .fit.txt ("converged=FALSE"). The in-sample benchmark's s is drawn as a reference when its s files exist.

Usage:
  python3 plot_panukb_s_convergence.py SCORE_DIR FIT_ROOT OUT.png [--title T] [--bench-s DIR_OF_S_PARTS]
e.g. SCORE_DIR=results/panukb_plt/manuscript/bench_ms_incs FIT_ROOT=~/work/panukb_plt/fit
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"
PANELS = {"eur_gctb": ("GCTB-10k\n(UKB imputed)", "#009E73"), "eur_aou": ("All of Us EUR\n(WGS, 267k)", "#0072B2"),
          "eur_gnomad": ("gnomAD NFE\n(WGS, 7.7k)", "#E69F00"), "eur_wgsz": ("UKB WGS z +\nPan-UKB LD", "#CC79A7")}
# order on the x axis: benchmark, then GCTB (UKB imputed, closest to the benchmark), then the others
FLOOR = 1e-6   # s below this is effectively 0; drawn at the floor so the log axis keeps it

ap = argparse.ArgumentParser()
ap.add_argument("score_dir"); ap.add_argument("fit_root"); ap.add_argument("out")
ap.add_argument("--title", default="")
ap.add_argument("--bench-s", help="dir of per-locus s tsvs for the in-sample benchmark (drawn as a reference)")
a = ap.parse_args()


def converged(fit_dir, locus):
    f = os.path.join(fit_dir, f"{locus}.fit.txt")
    return not (os.path.exists(f) and "converged=FALSE" in open(f).read())


rows = []
for p in PANELS:
    f = os.path.join(a.score_dir, f"s_regions_{p}_manuscript.csv")
    if not os.path.exists(f):
        continue
    d = pd.read_csv(f, index_col=0)
    fd = os.path.join(os.path.expanduser(a.fit_root), p, "manuscript")
    d["converged"] = [converged(fd, L) for L in d.index]
    d["panel"] = p
    rows.append(d)
D = pd.concat(rows)
panels = [p for p in PANELS if p in set(D.panel)]

bench = None
if a.bench_s:
    parts = glob.glob(os.path.join(os.path.expanduser(a.bench_s), "*.tsv"))
    bench = pd.concat(pd.read_csv(x, sep="\t") for x in parts).drop_duplicates("locus").set_index("locus")
    bench = bench.loc[bench.index.intersection(D.index.unique()), "s"]

plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(figsize=(1.9 * len(panels) + (1.2 if bench is not None else 0) + 1.2, 4.2))
rng = np.random.default_rng(1)
xt, xl = [], []
x0 = 0.0
if bench is not None:
    v = np.maximum(bench.to_numpy(), FLOOR)
    ax.boxplot([v], positions=[x0], widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=1.5),
               boxprops=dict(color=MUTED), whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
    ax.scatter(x0 + rng.uniform(-0.18, 0.18, len(v)), v, s=6, color="#9a9a9a", lw=0, alpha=0.6, zorder=3)
    ax.annotate(f"n={len(v)}", (x0, 1.0), xycoords=("data", "axes fraction"), xytext=(0, -2),
                textcoords="offset points", ha="center", va="top", fontsize=7.5, color=MUTED)
    xt.append(x0); xl.append("Benchmark\n(in-sample\nPan-UKB LD)")
    x0 += 1.4
stats = []
for p in panels:
    name, col = PANELS[p]
    d = D[D.panel == p]
    groups = [(True, "conv."), (False, "unconv.")] if (~d.converged).any() else [(True, "all conv.")]
    if len(groups) == 1:          # nothing unconverged: one box, centred, and a narrower slot
        x0 -= 0.1
    for k, (conv, lab) in enumerate(groups):
        x = x0 + (k - 0.5) * 0.7 if len(groups) == 2 else x0
        g = d[d.converged == conv]
        if len(g):
            v = np.maximum(g.s.to_numpy(), FLOOR)
            ax.boxplot([v], positions=[x], widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=1.5),
                       boxprops=dict(color=col), whiskerprops=dict(color=col), capprops=dict(color=col))
            jit = x + rng.uniform(-0.18, 0.18, len(g))
            disc = g.discordant.to_numpy(bool)
            ax.scatter(jit[~disc], v[~disc], s=7, facecolor="white", edgecolor=col, lw=0.6, zorder=3)
            ax.scatter(jit[disc], v[disc], s=7, facecolor=col, edgecolor=col, lw=0.6, zorder=4)
        ax.annotate(f"{lab}\nn={len(g)}\n{int(g.discordant.sum())} disc.", (x, 1.0),
                    xycoords=("data", "axes fraction"), xytext=(0, -2), textcoords="offset points",
                    ha="center", va="top", fontsize=7.5, color=MUTED)
    cv, uc = d.s[d.converged], d.s[~d.converged]
    if len(cv) and len(uc):     # two-sided Mann-Whitney U, s of converged vs unconverged fits
        pv = mannwhitneyu(uc, cv, alternative="two-sided").pvalue
        top = max(d.s.max(), FLOOR) * 2.2
        xa, xb = x0 - 0.35, x0 + 0.35
        ax.plot([xa, xa, xb, xb], [top / 1.25, top, top, top / 1.25], color=INK, lw=0.8)
        ptxt = "***" if pv < 1e-3 else "**" if pv < 1e-2 else "*" if pv < 0.05 else "n.s."
        ax.annotate(ptxt, (x0, top), xytext=(0, 1), textcoords="offset points", ha="center", va="bottom",
                    fontsize=10 if ptxt != "n.s." else 7.5, color=INK)
        stats.append((p, len(cv), len(uc), pv))
    xt.append(x0); xl.append(name)
    x0 += 2.0 if len(groups) == 2 else 1.6

ax.set_yscale("log")
lo = max(FLOOR / 2, D.s[D.s > 0].min() / 2) if bench is None else FLOOR / 2
ax.set_ylim(lo, D.s.max() * 400)   # headroom for the P brackets and n labels
ax.set_xticks(xt); ax.set_xticklabels(xl, color=INK)
ax.set_ylabel("s (estimate_s_rss)", color=INK)
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.tick_params(colors=MUTED)
ax.scatter([], [], s=12, facecolor=MUTED, edgecolor=MUTED, label="discordant locus")
ax.scatter([], [], s=12, facecolor="white", edgecolor=MUTED, label="concordant locus")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7.5, frameon=False)
ax.annotate("*** Mann–Whitney U P < 0.001", (1.0, 0.75), xycoords="axes fraction",
            xytext=(4, 0), textcoords="offset points", ha="left", va="top", fontsize=7, color=MUTED)
ax.annotate(f"s < {FLOOR:g} drawn at {FLOOR:g}", (1.0, 0.0), xycoords="axes fraction", xytext=(4, 2),
            textcoords="offset points", ha="left", va="bottom", fontsize=7, color=MUTED)
if a.title:
    ax.set_title(a.title, color=INK, fontsize=10)
fig.savefig(a.out, dpi=200, bbox_inches="tight")
print("wrote", a.out)
for p in panels:
    d = D[D.panel == p]
    for conv in (True, False):
        g = d[d.converged == conv]
        if len(g):
            print(f"{p:11s} {'conv' if conv else 'unconv':6s} n={len(g):4d} median s={g.s.median():.4g} "
                  f"disc={int(g.discordant.sum())}")
for p, nc, nu, pv in stats:
    print(f"{p:11s} converged {nc} vs unconverged {nu}: Mann-Whitney P = {pv:.3g}")
if bench is not None:
    print(f"benchmark   n={len(bench)} median s={bench.median():.3g}")
