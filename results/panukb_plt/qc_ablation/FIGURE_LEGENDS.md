# Figure legends (`figures/plot_panukb_qc_factors.py`)

**Figure 1. Effect of variant QC on concordance with in-sample fine-mapping (`panukb_qc_filters_825loci`).**
UK Biobank platelet count GWAS (Pan-UKB, European ancestry), fine-mapped with SuSiE-RSS using LD from three reference
panels. Each filter removes the same variants from the summary statistics and the LD, and the in-sample benchmark is
refitted with the same filters. Filters are scored on the 825 loci that have an in-sample credible set under every
configuration except the MAF and INFO filters. ‡MAF and INFO filters, and the no-QC fit they are compared with, are scored on
the 769 loci that keep a credible set under these filters too.
**a**, Left, change in AUPRC from no QC for each filter alone; bars, 95% CIs from a paired bootstrap over loci. GWAS vs panel
frequency: minor allele frequencies differ by more than 0.1. Imputed vs WGS frequency: UK Biobank imputed and
whole-genome sequencing allele frequencies differ by more than 0.1. Right, share of in-sample signals each filter removes:
of the 3,099 variants with PIP > 0.1 in a 95% credible set of the in-sample fit without QC (all 843 loci). The share is the
same for every panel except for GWAS vs panel frequency (gnomAD 0.8%, All of Us 0.3%, GCTB 0%), where the largest is shown.
**b**, AUPRC as filters are added from left to right, each step keeping the previous filters; shading, 95% CIs. UKB WGS checks:
present in WGS, and imputed and WGS frequencies within 0.1. *Requires WGS of the GWAS cohort.

Alternative version, `panukb_qc_filters_769loci`: every filter, and **b**, scored on the same 769 loci; the rest is unchanged.

Version with PolyFun's UK Biobank LD, `panukb_qc_filters_polyfun`: all panels on the 804 loci that also fit in one 3 Mb PolyFun
window (MAF and INFO rows: 748). PolyFun's files have no allele frequencies, so GWAS vs panel frequency is not available for it
and its line in **b** skips that step. Scores: `qc_ablation_polyfun.csv`, `qc_ablation_polyfun_all.csv` (MAF and INFO rows).

**Figure 2. Why reference panels fall short of in-sample LD (`panukb_panel_factors_allfilters`).**
Panel and benchmark both after all filters of the last step of Figure 1b (GWAS vs panel frequency, no indels, no A/T or C/G
variants, UKB WGS checks).
**a**, AUPRC of each panel over the 825 loci of Figure 1, and its loss, split in order into missing variants (1 - AUPRC of in-sample LD
limited to the variants the panel carries) and different LD (the rest, whatever its cause).
**b**, The same scores by locus group: within one GCTB block and at most 1 Mb long (no panel's LD is cut), crossing GCTB
blocks but at most 1 Mb (only GCTB's LD is cut), and longer than 1 Mb (gnomAD's LD is cut; GCTB's too where the locus crosses
blocks). All of Us LD is never cut and shows how hard each group is. Bars, 95% CIs from a bootstrap over loci.

Version with PolyFun's UK Biobank LD (about 337,000 British-ancestry participants), `panukb_panel_factors_polyfun_by_rule`: all
panels on the 804 loci that also fit in one 3 Mb PolyFun window. PolyFun's files have no allele frequencies, so it has every
filter except GWAS vs panel frequency. **b**, Left, loci within one GCTB block or crossing blocks; right, loci up to or over
gnomAD's 1 Mb limit. Filled circles, the panel with that cut; open circles, All of Us and PolyFun, whose LD is never cut, at the
same loci. `panukb_panel_factors_polyfun`: the same with the three locus groups above. `panukb_panel_factors_allfilters_by_rule`:
the by-rule panel without PolyFun, 825 loci.

Alternative version, `panukb_panel_factors_qcv1`: QC v1 on both sides, that is, the same filters without GWAS vs panel
frequency; same 825 loci.

**Supplementary figure. Removing long-range LD from in-sample LD (`panukb_ld_cuts`).**
In-sample LD set to zero between GCTB's LD blocks or beyond 1 Mb (as in gnomAD), at the loci each cut changes. Open circles,
in-sample LD with one change: long-range LD removed, or the variants the panel lacks removed. Filled circles, the panel itself.
Bars, 95% CIs. Same filters as Figure 2.
