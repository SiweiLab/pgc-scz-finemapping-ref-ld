#!/usr/bin/env python3
"""Tables for results/slalom/REPORT.md, computed from slalom_loci.csv, slalom_outliers.csv, unsupported_calls.csv and the
scoring helpers in analyses/score_susiex_panels.py. Read-only. Run from anywhere: python3 report_tables.py > report_tables.md"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "analyses")); sys.path.insert(0, os.path.join(ROOT, "pipeline"))
os.environ.setdefault("LD_ROOT", os.path.expanduser("~/work/ld_matrices")); os.environ.setdefault("SS_ROOT", os.path.expanduser("~/work/PGC_SCZ_sumstats"))
import ld_io
import score_susiex_panels as S
from slalom import dentist_s, R2, NLOGP

t = pd.read_csv(os.path.join(HERE, "slalom_loci.csv")); o = pd.read_csv(os.path.join(HERE, "slalom_outliers.csv"), dtype={"variant": str})
u = pd.read_csv(os.path.join(ROOT, "results", "susiex_panels", "unsupported_calls.csv"), dtype={"rsid": str})
b, ncs, lead = S.benchmark(); L193 = sorted(ncs); conf = [x.strip() for x in open(os.path.join(ROOT, "inputs", "loci_confident122.txt")) if x.strip()]
sv = S.s_table(); PAN = list(t.panel.unique()); t["in193"] = t.locus.isin(L193)
flag = {p: set(t[(t.panel == p) & (t.n_outliers > 0)].locus) for p in PAN}
sflag = {p: set(sv.index[sv[p] > 0.01]) for p in sv.columns}
def md(df): return df.to_markdown(index=False) if hasattr(df, "to_markdown") else df.to_string(index=False)
try: import tabulate  # noqa
except ImportError:
    def md(df):
        c = list(df.columns); r = ["| " + " | ".join(map(str, c)) + " |", "|" + "---|" * len(c)]
        r += ["| " + " | ".join(map(str, x)) + " |" for x in df.itertuples(index=False)]; return "\n".join(r)
print(f"loci with a benchmark CS: {len(L193)}; confident loci: {len(conf)}; rows in slalom_loci.csv: {len(t)}\n")

# 1 per panel
rows = []
for p in PAN:
    x = t[t.panel == p]; x193 = x[x.in193]; r = dict(panel=p, suspicious_of_250=int((x.n_outliers > 0).sum()), suspicious_of_193=int((x193.n_outliers > 0).sum()),
        flagged_variants_250=int(x.n_outliers.sum()), flagged_variants_193=int(x193.n_outliers.sum()))
    if p.startswith("eas"): r.update(lead_absz_lt4_of_250=str(int((x.z_lead.abs() < 4).sum())), lead_absz_lt4_of_193=str(int((x193.z_lead.abs() < 4).sum())))
    rows.append(r)
print("## Per panel\n"); print(md(pd.DataFrame(rows).fillna("")), "\n")

# 2 per pair
ur = u.groupby("pair").locus.agg(set).to_dict(); rows = []
for tag, (_, eur, eas) in S.PAIRS.items():
    fs = (flag[eur] | flag[eas]) & set(L193); ss = (sflag[eur] | sflag[eas]) & set(L193); ul = ur.get(tag, set())
    rows.append(dict(pair=tag, loci_with_unsupported_call=len(ul), slalom_flagged=len(fs), slalom_flagged_with_unsupported=len(fs & ul),
        slalom_share_with_unsupported="%d/%d" % (len(fs & ul), len(fs)), s_gt_0p01_flagged=len(ss), s_flagged_with_unsupported=len(ss & ul),
        s_share_with_unsupported="%d/%d" % (len(ss & ul), len(ss))))
print("## Per LD pair (193 loci; flagged = in either ancestry)\n"); print(md(pd.DataFrame(rows)), "\n")

# 3 each unsupported call, per ancestry
m_cache = {}
def status(panel, L, rsid):
    anc = panel[:3]; m = m_cache.setdefault(L, ld_io.load_master(L)); hit = m.index[m.rsid == rsid]
    if len(hit) == 0: return "not in master"
    v = hit[0]
    if m.at[v, "palindromic"]: return "palindromic (excluded)"
    ss = ld_io.load_ss(anc, L); R, snps = ld_io.load_ld(panel, L)
    if v not in snps.index: return "not in LD panel"
    if v not in ss.index or not np.isfinite(ss.at[v, "z"]): return "not in %s sumstats" % anc
    ok = [x for x in m.index[~m["palindromic"]] if x in ss.index and x in snps.index and np.isfinite(ss.at[x, "z"])]
    z = ss.loc[ok, "z"].to_numpy(float); ld = int(np.abs(z).argmax()); pos = snps.index.get_indexer(ok); r = R[pos[ld], pos].astype(float)
    nl = dentist_s(z, r, ld); k = ok.index(v)
    if k == ld: return "is the lead"
    if r[k] ** 2 <= R2: return "r2 to lead %.2f <= 0.6" % r[k] ** 2
    if nl[k] > NLOGP: return "FLAGGED (r2 %.2f, -log10P %.1f)" % (r[k] ** 2, nl[k])
    return "mismatch too small (r2 %.2f, -log10P %.1f)" % (r[k] ** 2, nl[k])
rows = []
for x in u.itertuples():
    _, eur, eas = S.PAIRS[x.pair]
    rows.append(dict(pair=x.pair, locus=x.locus, variant=x.rsid, pip="%.3f" % x.pip, locus_flagged=bool({eur, eas} & {p for p in PAN if x.locus in flag[p]}),
                     EUR_panel=eur, EUR_status=status(eur, x.locus, x.rsid), EAS_panel=eas, EAS_status=status(eas, x.locus, x.rsid)))
cd = pd.DataFrame(rows); cd.to_csv(os.path.join(HERE, "unsupported_calls_slalom.csv"), index=False)
print("## Unsupported calls: locus flagged, and the variant's status in each ancestry's panel\n"); print(md(cd), "\n")

# 4 ncs>1
rows = []
for tag, (_, eur, eas) in S.PAIRS.items():
    fs = (flag[eur] | flag[eas]) & set(L193); multi = sorted(l for l in fs if ncs[l] > 1)
    rows.append(dict(pair=tag, flagged=len(fs), flagged_with_ncs_gt1=len(multi), of_loci_with_ncs_gt1=sum(v > 1 for v in ncs.values())))
print("## Flagged loci where the benchmark has more than one credible set\n"); print(md(pd.DataFrame(rows)), "\n")

# 5 main pair recovery
p, c = S.load("gctb", b, conf); rec = S.recovered(p, c, lead, conf); fg = (flag["eur_gctb"] | flag["eas_aou"])
f = pd.Series({l: l in fg for l in conf}); tab = [[int((rec & f).sum()), int((~rec & f).sum())], [int((rec & ~f).sum()), int((~rec & ~f).sum())]]
OR, pv = fisher_exact(tab)
print("## Main pair (gctb = eur_gctb + eas_aou), top-variant recovery at the %d confident loci\n" % len(conf))
print("| | recovered | not recovered | recovery rate |\n|---|---|---|---|")
print("| flagged | %d | %d | %s |" % (tab[0][0], tab[0][1], "%.2f" % (tab[0][0] / sum(tab[0])) if sum(tab[0]) else "n/a"))
print("| unflagged | %d | %d | %.2f |" % (tab[1][0], tab[1][1], tab[1][0] / sum(tab[1])))
print("\nFisher exact p = %.3g (odds ratio %.3g)\n" % (pv, OR))

# 6 near-collinear flags
o["near_collinear"] = o.r_to_lead.abs() > 0.999
h = o[o.near_collinear]; h.to_csv(os.path.join(HERE, "flagged_near_collinear.csv"), index=False)
print("## Flagged variants with |r_to_lead| > 0.999 (%d of %d; full list: flagged_near_collinear.csv)\n" % (len(h), len(o)))
rows = []
for p in PAN:
    x = o[o.panel == p]; g = x.groupby("locus").near_collinear.agg(["all", "size"])
    rows.append(dict(panel=p, flagged_variants=len(x), near_collinear=int(x.near_collinear.sum()), infinite_nlog10p=int(np.isinf(x.nlog10p).sum()),
                     suspicious_loci=len(g), loci_flagged_only_by_near_collinear=int(g["all"].sum())))
print(md(pd.DataFrame(rows)), "\n")
print("max |r_to_lead| among flagged variants: %.6f; flagged variants with |r|>0.99: %d; with r^2 in (0.6, 0.9]: %d\n" % (o.r_to_lead.abs().max(), (o.r_to_lead.abs() > 0.99).sum(), ((o.r_to_lead**2 > 0.6) & (o.r_to_lead**2 <= 0.9)).sum()))
print("Flagged near-collinear variants at unsupported-call loci (pair, locus, panel, variant, r, -log10P):")
ul = set(zip(u.pair, u.locus)); lp = {(tag, e) for tag, (_, a, c) in S.PAIRS.items() for e in (a, c)}
hh = [x for x in h.itertuples() if any((tg, x.locus) in ul and x.panel in (S.PAIRS[tg][1], S.PAIRS[tg][2]) for tg in S.PAIRS)]
print(md(pd.DataFrame([(x.locus, x.panel, x.variant, round(x.r_to_lead, 5), x.nlog10p) for x in hh], columns=["locus", "panel", "variant", "r_to_lead", "nlog10p"])) if hh else "none")
