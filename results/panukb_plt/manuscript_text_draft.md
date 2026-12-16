# Draft: Pan-UKB platelet single-ancestry example in the NatMethods manuscript

Status: draft for discussion, not yet in the docx. Numbers come from `report_tables.md` (QC v1 primary). Items to
verify are marked **[check]**.

Placement, keeping with "no big changes":
1. **Main text:** one new Results paragraph, after TRANK1 and before the closing paragraph, plus edits to two
   sentences in the closing paragraph and an optional abstract clause.
2. **Online Methods:** one new paragraph, "Single-ancestry benchmark".
3. **Supplement:**
   - Supplementary Note 6.
   - Supplementary Fig. 13: precision–recall before QC and after QC v1, with converged counts in the legend.
   - Supplementary Fig. 14: Pan-UKB vs UKB WGS Miami plot, with AF-discordant variants marked.
   - Supplementary Table 6: concordance per panel and the discordance measures.
   - Numbering assumes Supp Fig 12 and Supp Table 5 go to the SCZ public-panel comparison (pending text edits).

---

## Main text: new paragraph (Results)

To test whether biobank reference LD can also reproduce single-ancestry fine-mapping, we used UK Biobank platelet
count as a second benchmark. SuSiE-RSS was applied to the Pan-UK Biobank European-ancestry GWAS with its own in-sample
LD at 843 loci (Methods). The same association statistics were then fine-mapped with three reference panels:
- All of Us European WGS (267,101 participants);
- the GCTB UK Biobank panel (10,000 participants, imputed genotypes);
- gnomAD non-Finnish European genomes (7,718).

Without variant quality control, the two whole-genome-sequenced panels reproduced the benchmark poorly:
- All of Us recovered the top variant at 68% of single-signal loci and gnomAD at 45%.
- The GCTB panel recovered it at 82%.
- 19% of All of Us fits and 12% of gnomAD fits failed to converge, compared with none for GCTB (Supplementary Fig. 13a).

At the discordant loci, imputed allele frequencies in UK Biobank, shared by the benchmark and the GCTB panel, disagreed
with UK Biobank's own whole-genome sequencing. The disagreements were mostly at indels (Supplementary Fig. 14;
Supplementary Note 6). A benchmark built from imputed data can therefore carry imputation errors that a sequenced
panel does not share.

We then restricted every analysis, including the benchmark, to SNPs that are not strand-ambiguous, are present in the
UK Biobank WGS GWAS, and have an allele-frequency difference of at most 0.1 between the imputed and sequenced data.
After this restriction:
- All of Us concordance rose to that of the GCTB panel: AUPRC 0.76 vs 0.77; top-variant recovery 87% vs 83% of
  366 loci.
- Non-convergence fell to 2% (15 of 832 loci).
- gnomAD remained lower (AUPRC 0.51; recovery 72%) (Supplementary Fig. 13b; Supplementary Table 6).

Every fit that failed to converge was discordant with the benchmark, and allowing 500 iterations did not restore
concordance. Per-locus measures of consistency between association statistics and LD flagged discordant loci only
weakly:
- s: AUROC 0.57–0.65;
- kriging: 0.52–0.62;
- SLALOM: 0.53–0.56.

None did better than the lead variant's |z| alone (0.63–0.71) (Supplementary Table 6).

## Main text: edits to the closing paragraph

- After "Our evaluation focused on schizophrenia in European- and East Asian-ancestry samples with relatively large
  reference panels.", add:
  > "In a single-ancestry example, platelet count in UK Biobank, a 267,101-participant sequenced reference panel
  > matched the concordance of a UK Biobank-derived panel once variants were restricted to SNPs whose imputed and
  > sequenced allele frequencies agreed (Supplementary Fig. 13)."
- Recommendation sentence, replacing "…with s used to flag unreliable loci." with:
  > "…restricting analyses to SNPs whose allele frequencies agree between the GWAS and reference data and treating
  > non-converged fits as unreliable; s can flag individual loci but did not reliably predict discordance."

  **[check]** This replaces the "s flags unreliable loci" message. It conflicts with the current abstract ("show that
  an existing consistency metric flags unreliable loci") and with the TMTC1 sentence. It needs your and Siwei's
  decision.
- Optional abstract clause: "…and in a single-ancestry benchmark show that variant quality control, rather than
  consistency metrics, is needed for reference LD to match in-sample results."

## Online Methods: new paragraph

**Single-ancestry benchmark.**
- **GWAS and loci:**
  - We used the Pan-UK Biobank European-ancestry GWAS of platelet count (field 30080, rank-based inverse-normal
    transformed; n = 407,992), with autosomal variants that are not flagged low-confidence and lie outside the extended MHC.
  - Loci were defined with the PGC3 rule (index variants P < 5 × 10⁻⁸, r² < 0.1 within 3 Mb, clumped with 1000
    Genomes European LD; ±50 kb; overlapping clumps merged), giving 843 loci.
- **Benchmark:** SuSiE-RSS with Pan-UKB European in-sample LD (n = 420,531 **[check]**).
- **Fine-mapping settings:** L = 10, 95% credible sets, minimum purity 0.1, 100 iterations, refitted with
  check_prior = FALSE on failure. These are the settings the SCZ European-only SuSiE-RSS arm was actually run with
  (`run_params.py`: SINGLEANC_SUSIE_*_AS_RUN). **[check]** See open decision 3.
- **Reference panels:**
  - GCTB UK Biobank (10,000; imputed; LD is block-diagonal, with zero correlation across blocks);
  - All of Us European (267,101, computed as for the SCZ analysis);
  - gnomAD v2.1.1 non-Finnish European genomes (7,718; no LD beyond 1 Mb).
  - The GCTB panel is drawn from UK Biobank and so overlaps the GWAS participants. All of Us and gnomAD are
    independent.
- **Variant QC:**
  - Pan-UKB variants were matched to the UK Biobank WGS platelet GWAS (GCST90474501; REGENIE; n = 442,098;
    GRCh38, lifted to GRCh37) on position and alleles. Both GWAS come from largely overlapping UK Biobank
    European-ancestry participants. Frequency differences between them therefore reflect imputation or variant
    representation, not population.
  - The primary analysis kept SNPs that are not A/T or C/G, are present in the WGS GWAS, and have |ΔAF| ≤ 0.1:
    2,135,681 of 2,970,242 variants, at the original 843 loci. This matches the SCZ primary analysis, which also
    excludes strand-ambiguous variants.
  - A sensitivity analysis kept A/T and C/G SNPs with MAF < 0.4 and re-defined loci on the retained variants
    (833 loci).
- **Scoring:**
  - As for SCZ: positives are variants in benchmark 95% credible sets; recovery is defined at loci with a single
    benchmark credible set.
  - An unsupported call is a credible-set variant with PIP > 0.5 and benchmark PIP ≤ 0.1.
  - In Supplementary Fig. 13, a fit that did not converge makes no calls. All loci and positives are kept, and the
    number of converged loci is shown per panel.
- **Discordance analysis:** a locus is discordant for a panel if it has an unsupported call or does not recover a
  confident benchmark signal. Each per-locus measure was scored by its AUROC for discordance, with a bootstrap 95% CI.
  The measures were:
  - s, from susieR estimate_s_rss;
  - kriging outliers;
  - SLALOM outliers;
  - convergence;
  - number of credible sets;
  - maximum ΔAF among significant variants;
  - lead |z|.
- **WGS association statistics as a benchmark:** to test whether WGS association statistics could serve as a
  benchmark free of imputation error, we replaced the Pan-UKB z with the UK Biobank WGS z and kept the Pan-UKB LD.

## Supplementary Note 6: single-ancestry benchmark (outline)

1. **Why a second benchmark.**
   - The SCZ benchmark is multi-ancestry, and its in-sample LD is not public.
   - Pan-UKB releases both the GWAS and the in-sample LD, so a single-ancestry benchmark can be built from them.
2. **Imputation errors in the benchmark.**
   - Pan-UKB and UKB WGS share 2,695,968 variants, with r(z) = 0.93.
   - |ΔAF| > 0.1 at 14,036 variants: 10,488 indels and 3,548 SNPs.
   - Examples at discordant loci:
     - chr19 T-run deletion: MAF 0.05 imputed vs 0.39 WGS;
     - chr9 T-run deletion: 0.43 vs 0.03;
     - chr2 A/ATG: 0.02 vs 0.29.
   - At these loci, stalled All of Us fits placed effects on variant pairs that All of Us calls r ≈ 0.99 but Pan-UKB
     calls r = 0.09–0.49.
   - The SCZ benchmark and variant table were SNP-only, so this issue doesn't arise there.
3. **Effect of QC.**
   - Before vs after QC: the AUPRC, recovery, unsupported-call and convergence table (Supplementary Table 6).
   - QC v1 vs QC v2: keeping A/T and C/G SNPs didn't raise concordance (AoU 0.69, GCTB 0.76, gnomAD 0.43).
   - Loci significant in both GWAS: same ordering.
4. **Convergence.**
   - Every unconverged fit was discordant: All of Us 15 of 15, gnomAD 27 of 27. Among converged fits, 16% and 31%
     were discordant.
   - 500 iterations: 10 of the 15 All of Us loci converged, but all stayed discordant, with the same unsupported
     calls.
   - Non-convergence is therefore a symptom of LD mismatch, not its cause, and a usable flag.
5. **Discordance measures** (QC v1, AUROC for All of Us / GCTB / gnomAD):

   | measure | All of Us | GCTB | gnomAD |
   |---|---|---|---|
   | s | 0.59 | 0.57 | 0.65 |
   | kriging | 0.62 | 0.52 | 0.59 |
   | SLALOM | 0.55 | 0.53 | 0.56 |
   | lead \|z\| | 0.66 | 0.63 | 0.71 |
   | max ΔAF among significant variants | 0.69 | 0.59 | 0.69 |
   | disagreement between panels | 0.78 | 0.71 | 0.84 |

   - Disagreement between panels needs two reference panels, so it is a practical check that doesn't need the
     benchmark.
6. **WGS z as a benchmark.**
   - UKB WGS z with Pan-UKB LD: AUPRC 0.25, recovery 28% (101 of 366), 376 unsupported calls.
   - Before QC it is worse still: AUPRC 0.04, recovery 13% (45 of 354), 2,762 unsupported calls, and 364 of 836
     fits unconverged. So the gap isn't only the imputation errors that QC removes.
   - Association statistics from a different genotype source, software and covariates don't match the in-sample LD
     closely enough. A WGS benchmark would need WGS LD from the same participants.
   - The UK Biobank WGS study compared top hits using all WGS variants with top hits using the subset of WGS
     variants well imputed on the array (INFO > 0.3). It didn't compare imputed and sequenced association statistics
     directly (Li et al. 2025, Supplementary Methods).

## Figure legends (drafts)

**Supplementary Figure 13 | Single-ancestry concordance with in-sample fine-mapping (UK Biobank platelet count).**
- Precision–recall concordance of SuSiE-RSS with three reference panels against SuSiE-RSS with Pan-UK Biobank
  in-sample LD, as in Fig. 1b. Positives are variants in benchmark 95% credible sets.
- **a,** all Pan-UKB variants (836 loci).
- **b,** after variant QC (SNPs that are not strand-ambiguous, present in UK Biobank WGS, |ΔAF| ≤ 0.1; 832 loci),
  with the benchmark refitted on the same variants.
- Fits that did not converge within 100 iterations make no calls. The legend gives AUPRC and converged/total loci
  per panel.
- **c [optional],** UK Biobank WGS z with Pan-UKB LD, before and after QC.

**Supplementary Figure 14 | Pan-UK Biobank imputed vs UK Biobank WGS platelet GWAS.**
- Miami plot of −log₁₀ P.
- Variants with |ΔAF| > 0.1 between imputed and sequenced data are highlighted.

## Open decisions
1. **Which AUPRC to report:** the plotted one (unconverged fits make no calls; AoU 0.76, gnomAD 0.51) or all fits
   (AoU 0.73, gnomAD 0.47)? The draft uses the plotted numbers in the main text, with both in Supp Table 6.
2. **The s message:** this example weakens "s flags unreliable loci" in the abstract and recommendation. Soften
   them, or keep them limited to SCZ?
3. **SuSiE settings (an existing text issue, not new):** the Pan-UKB fits use 95% coverage and min |r| 0.1, the
   same as the SCZ European-only SuSiE-RSS arm as run (`pipeline/run_params.py`). But the SCZ Methods say the
   European-only runs used "the same settings as the merged-LD runs" (99%, purity 0.5). Fix that sentence for
   Supp Figs 10–11 and state the Pan-UKB settings explicitly.
4. **Citations to add:** Pan-UKB; the UK Biobank WGS paper (Nature 645, 692–701, 2025); gnomAD; SLALOM
   (Kanai 2022).
