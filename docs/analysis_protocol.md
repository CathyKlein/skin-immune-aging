# Analysis protocol - Sex and the Aging Dermis

Pre-specified 2026-10-10, before any deconvolution has been run.
Later changes are recorded as amendments at the bottom, not by editing above.

## Dataset
GTEx v11, Skin - Not Sun Exposed (Suprapubic), RNASEQ freeze.
651 samples, one per donor. 206 female, 445 male.
Age supplied in 10-year brackets, 20-29 through 70-79.

## Exposures and estimand
AGE_MID  bracket midpoint, modelled continuous. Bracketing is Berkson measurement
         error, so the slope is unbiased; only residual variance is inflated.
SEX      factor, Female / Male.
Estimand: the AGE_MID x SEX interaction.

## Outcome
CIBERSORTx with LM22 on the GTEx v11 gene_tpm matrix. Relative and absolute mode both run.
Pre-specified primary cell types (LM22 has no Langerhans cell column):
  Dendritic cells resting, Dendritic cells activated,
  Macrophages M0, M1, M2, Monocytes.
The other 16 LM22 types are exploratory, reported with Benjamini-Hochberg FDR.
Fractions are compositional: centred log-ratio transform before modelling.
Samples with CIBERSORTx permutation P >= 0.05 are excluded as failed deconvolutions.

## Technical covariates

Tier 1 - included (script 04; all associated with age and/or sex)
  factor(DTHHRDY)  Hardy scale. Modelled as a FACTOR, never as a number: median
                   ischemic time is non-monotone across it (0: 292 min, 1: 1135,
                   2: 946, 3: 787, 4: 871).
  SMTSISCH         Ischemic time. eta2 = 0.523 against Hardy, so Hardy explains 52%
                   of its variance. Both retained; neither coefficient is read as biology.
  SMRIN            RNA integrity number.

Tier 2 - not adjusted (centre, batch)
  GTEx did not assign donors to collection centres or isolation batches by age or sex,
  so these cannot confound the exposures by design. This, not a null significance test,
  is the justification.

Tier 4 - not in the primary model (library composition, script 05)
  SMEXNCRT, SMRRNART and SMDPMPRT associate with age and survive adjustment for
  SMTSISCH + SMRIN (p = 0.0034, 0.0027, 0.00056). They are nonetheless excluded from
  the primary model because they are computed from the same reads that produce the
  outcome matrix; adjusting an outcome for a summary of its own input is circular in a
  way that adjusting for RIN and ischemic time, both measured before sequencing, is not.
  They enter as sensitivity analysis S3.
  SMNTRNRT  excluded, redundant with SMEXNCRT (Spearman rho = -0.98).
  SMGNSDTC  excluded as a covariate: cellular heterogeneity causes both it and the
            outcome, so conditioning on it risks collider bias. Retained as a QC metric.
  PCA was considered and rejected: PC1 carries only 27% of variance and five components
  are needed for 82%, so there is no single interpretable library-quality axis.

## Quality control
QC_FAIL: more than 5 median absolute deviations from the cohort median, in the
unfavourable direction only, on any of
  high is bad:  SMDPMPRT, SM3PBMD, SMRRNART
  low is bad:   SMMAPRT, SMEXNCRT, SMGNSDTC
22 of 651 samples flagged. MAD rather than SD, because SD is inflated by the very
outliers it is used to detect. The threshold of 5 is deliberately lax and is fixed here,
before any outcome is available.
Flagged samples are KEPT in the primary analysis and dropped in sensitivity analysis S1.

## Models

Primary
  clr(fraction) ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
  n = 651 minus CIBERSORTx failures

Sensitivity, one change at a time
  S1  exclude QC_FAIL                      n = 629
  S2  restrict to DTHHRDY == 0             n = 341 (129 F, 212 M)
  S3  add SMEXNCRT + SMRRNART + SMDPMPRT   n = 651

The primary result is reported whatever it shows. Sensitivity results go in a
supplementary table. Where a sensitivity analysis disagrees with the primary, the
disagreement is reported as a limitation; the primary is not replaced by it.

## Secondary observation to report
Exonic rate falls and intronic rate rises with donor age, and roughly half of that
association survives adjustment for ischemic time and RIN. This is consistent with
published increases in intron retention in aging human tissue. Reported as an
observation, with the residual-degradation caveat stated.

## Amendments
(none)

### Observation on the QC rule (recorded 2026-10-10, rule unchanged)
Of the 22 flagged samples, 18 were flagged on low SMMAPRT, 5 on high SMDPMPRT
(3 overlapping with SMMAPRT), 2 on high SMRRNART and 1 on low SMEXNCRT.
None was flagged on SM3PBMD or SMGNSDTC.
SMMAPRT is tightly clustered (median 0.992, IQR 0.0034), so its MAD is very small and
samples with objectively good mapping rates near 0.97-0.98 exceed the 5-MAD threshold.
The flag therefore identifies relative outliers within an unusually uniform cohort,
not libraries that have failed in absolute terms. The threshold is left as pre-specified.

---

# Amendment 1 - 2026-10-10
Made before any deconvolution has been run. No cell-fraction result exists at this date;
the git history establishes that ordering.

## What changes
The deconvolution reference changes from the built-in LM22 signature matrix to a custom
signature matrix built from a human skin single-cell RNA-seq reference.

## Why
1. Tutor instruction to use a reference better suited to skin.
2. LM22 is derived from blood and contains no Langerhans cells or other skin-resident
   antigen-presenting populations - the cells this project is about.
3. LM22 contains only immune cell types, so its fractions are shares of the immune
   compartment. A skin reference containing structural cells gives shares of the whole
   tissue. The hypothesis under test concerns immune cell abundance per unit of skin
   (as in Langerhans cell density per area of epidermis), so the whole-tissue
   denominator is the correct one. The two denominators can move in opposite directions
   for identical underlying biology.

## Hypothesis, stated explicitly
Swindell et al. (PLoS ONE 2012;7(3):e33204) reported that in sun-protected human skin,
aging increases transcripts associated with T cells, B cells, macrophages, dendritic
cells, monocytes and neutrophils in FEMALES, while in males these patterns are absent
or reversed. Their cohort was 31 females aged 18-75 and 31 males aged 18-60, and their
inference came from signature-transcript inflammation profiles rather than from
deconvolved cell fractions.

Two limitations of that design motivate this work:
  (a) the sexes were not age-matched - the female range extends 15 years beyond the
      male range, so a female-specific age effect is confounded with greater age span;
  (b) n = 62 total.

GTEx v11 suprapubic skin covers ages 20-79 in both sexes (206 F, 445 M, n = 651),
removing (a) and substantially improving (b).

Hypothesis: the age-related increase in immune cell abundance in sun-protected skin is
female-specific. Operationally, the AGE_MID x SEX interaction coefficient is positive
for immune cell fractions, with a positive age slope in women and a null or negative
slope in men.

## New outcome definition
Cell-type fractions over the whole tissue, from CIBERSORTx run with a custom signature
matrix. Relative and absolute mode both run. Centred log-ratio transform before
modelling, as before. Samples with CIBERSORTx permutation P >= 0.05 excluded.

Primary cell types, chosen to mirror the Swindell claim:
  CD4 T cells, CD8 T cells, macrophages, dendritic cells (including Langerhans cells
  if the reference resolves them as a separate population).
Demoted to exploratory, because single-cell references recover them poorly or they are
scarce in normal skin:
  B cells, monocytes, neutrophils.
Structural cell types (fibroblasts, keratinocytes, endothelium, melanocytes) are
reported for completeness but are not primary.

## Reference selection rules, fixed before any reference is chosen
  - A SINGLE reference dataset, applied identically to all samples. References will not
    be sex-matched or age-matched to the GTEx samples: using different signatures for
    the groups being compared would build the sex difference into the instrument.
  - Human skin from a sun-protected site (buttock, thigh, abdomen, suprapubic).
  - Healthy donors of both sexes.
  - Multiple datasets will not be pooled into one signature matrix, since merging
    introduces batch effects into the reference itself. A second dataset may be used to
    check that results replicate.

## Models and sensitivity analyses
Unchanged from the original protocol, with the new outcome substituted:
  Primary  clr(fraction) ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
  S1  exclude QC_FAIL       S2  DTHHRDY == 0 only       S3  add library-composition covariates

## Added limitation
Deconvolution assumes cell-type expression profiles do not vary with donor age. If aged
fibroblasts or aged macrophages express differently from the reference cells, the
signature misfits systematically with age. This assumption is untestable with the data
at hand and will be stated in the results.

---

# Amendment 3 - 2026-10-20
Made before any deconvolution has been run.

## Annotation column
The reference uses inherited_celltype_lvl_N_extended, the only column family
complete for all 818,951 cells at every hierarchy level. The celltype_lvl_N
family covers only the 287,454 core cells or less, and using it would have
discarded the PSU-free datasets - the trunk and abdomen samples closest to
suprapubic anatomy.
The extended object flags 287,454 core cells, not the 293,827 stated in the
paper. The figure used is 287,454.

## Uncertainty threshold: 0.20
Projected cells (531,497) carry a label-transfer uncertainty; core cells
(287,454) do not and are retained unconditionally.
The threshold is 0.20, applied at the hierarchy level at which each analysis
group is defined: level 2 for structural groups, level 3 for merged immune
groups, level 4 for groups created by a level-4 split.
Filtering at level 4 throughout was rejected: it discards cells for ambiguity
the collapse map has already resolved by merging. A cell confidently
identified as a macrophage but ambiguous between polarisation states is kept.
0.20 is not an arbitrary choice. The atlas ships both filtered
(..._transferred_label) and unfiltered (..._transferred_label_unfiltered)
projected labels. Comparing them against the uncertainty score gives a perfect
separation at all five levels, zero cells off-diagonal, with the boundary at
0.200000. The threshold used here reproduces the atlas authors' own, recovered
from the distributed object.
The _transferred_label columns are not used directly: at level 3 they carry no
value for any core cell, which would silently remove all 287,454 of them.

## Collapse map - 19 groups
Immune, defined at the stated level:
  CD4+ T cell      lvl 4   CD4+ T cell + Reg. T cell
  CD8+ T cell      lvl 4   CD8+ T cell
  Other T cell     lvl 4   GD-T cell + Prolif. T cell
  cDC              lvl 4   cDC + Mature DC + Prolif. DC
  Langerhans cell  lvl 4   LC
  Macrophage       lvl 3   Inflammatory + Anti-inflammatory + TREM2+ Mph
  Mast cell        lvl 3
  NK cell          lvl 3   FGFBP2+ NK + XCL2+ NK
  Monocyte         lvl 3   cMono + ncMono
  B lineage        lvl 3   Naive B cell + Plasma cell
Structural, level 2 unchanged except:
  Neural           lvl 2   Neuron + Neural progenitor + Schwann cell
Excluded: level 1 "Other" in full (Schwann cell (Ex vivo) 13,597, cultured;
Chondrocyte 2,375, not skin; Erythrocyte 748, contamination); Adipocyte
(56 cells); Neutrophil (129 cells after filtering).

Merge reasons: the three macrophage entries, two NK entries and two monocyte
entries are states of one cell type, not distinct types. Regulatory T cells
are CD4+ by definition. Naive B cells do not survive filtering alone (202
cells) and are merged with plasma cells; the resulting B lineage group is
plasma-cell dominated (737 of 939) and is reported as such.
Langerhans cells are deliberately NOT merged into cDC. Reporting them
separately, alongside the combined dendritic cell group for comparison with
Swindell et al., is this project's methodological contribution.

## Donor support
subject_ID is populated for all 818,951 cells across 159 donors. After
filtering, every retained group draws on at least 71 donors; Langerhans cells
on 129. MuSiC's cross-subject variance weighting is therefore well supported
for every group, including the cell type of primary interest.

## Build parameters
Expression values: layers['counts'], raw counts, as MuSiC requires.
Subsampling: up to 1,500 cells per group, allocated as evenly as possible
across donors. Stratification prevents a single high-contributing donor from
dominating a group and undermining the cross-subject variance estimate.
Random seed: 42.
Sex-linked genes removed: XIST, TSIX, RPS4Y1, RPS4Y2, DDX3Y, UTY, USP9Y,
KDM5D, EIF1AY, NLGN4Y, ZFY, TXLNGY. The list is explicit because the atlas
var table carries no chromosome annotation; residual Y-linked genes outside
the list may remain, and this is stated as a limitation.
Genes with zero total counts across the sampled cells are dropped.
Output: MatrixMarket counts (genes x cells, gzipped) plus tab-delimited gene
and cell metadata tables.

## Pre-specified contingency
If monocytes and macrophages trade off against one another in the
deconvolution, they will be merged into a single mononuclear phagocyte group.
Monocytes are the weakest retained group (2,340 cells, 88 donors) and the two
populations are known to be difficult to separate in tissue. This contingency
is recorded now so that applying it later is a planned step rather than a
post-hoc adjustment.

## Assumption recorded
Core cell labels were assigned by the 34 source studies and then harmonised by
the atlas authors. Harmonisation may introduce error of its own. This is not
verifiable with the data at hand.

## Amendment 3 - addendum, 2026-10-21
TXLNGY is not present in the atlas gene set, so 11 of the 12 listed sex-linked
genes were removed at the build step. TXLNGY is present in GTEx but is
excluded from the analysis regardless, since the analysis gene set is the
intersection of the reference and GTEx.
Gene filter as implemented: keepg = (not sex-linked) and (total counts > 0).
48,481 atlas genes - 11 sex-linked - 8,170 zero-count = 40,300 reference genes.

### Observation on the QC rule - addendum, 2026-10-21
The rule was previously applied in a console session only, and the flags were
never saved. It is now implemented in R/06_qc_flags.R and regenerates
results/tables/qc_flags.csv from data/processed/suprapubic_metadata.csv.
Recount, 5 MAD, unfavourable direction only:
  SMDPMPRT   5 (high)      SM3PBMD    0
  SMRRNART   2 (high)      SMMAPRT   17 (low)
  SMEXNCRT   1 (low)       SMGNSDTC   0
25 flags across 22 unique samples. Three samples carry two flags each, all of
them SMDPMPRT together with SMMAPRT:
GTEX-UPJH-0226-SM-3GADV, GTEX-V1D1-2026-SM-3GAF4, GTEX-VJYA-1526-SM-3GIJV.
The 2026-10-10 note recorded 18 samples on low SMMAPRT; the figure is 17.
The total of 22 flagged samples, and sensitivity analysis S1 at n = 629, are
unchanged. The observation about SMMAPRT's small MAD stands.

---

# Amendment 4 - 2026-10-23
Made before any deconvolution has been run. The MuSiC inputs were assembled on
2026-10-22; no cell-fraction estimate exists at this date.

## Deconvolution method
The primary analysis uses music_prop: the flat, one-step estimator applied to all
19 analysis groups simultaneously. The tree-guided recursive variant
(music_prop.cluster) is not run.

## Why not the tree-guided variant
music_prop.cluster exists for cell types whose profiles are too similar to
separate in one step. In this reference that describes the myeloid groups,
monocytes and macrophages above all.
Neither primary outcome depends on that separation. The total immune fraction is
the sum of the ten immune groups, so a trade-off between monocytes and
macrophages is a transfer within the sum and cancels. Langerhans cells are not
in the ambiguous cluster: their label-transfer retention was 85-90 per cent at
every threshold tested, and their markers (CD207, CD1A) are not shared with the
mononuclear phagocytes.
The variant additionally requires group.markers, a marker gene list per coarse
cluster, which would be chosen after the data exist. The clusters.type argument
would be taken from the collapse map and is not at issue; the marker lists are.
The judgement recorded here is that hand-chosen marker lists are a larger cost
to the pre-specification than the within-myeloid imprecision they would remove,
given that neither primary outcome is sensitive to it.

## Estimator
Est.prop.weighted is the reported estimate, fixed here so that it is not chosen
later by comparison with Est.prop.allgene. Est.prop.allgene is retained in the
saved object and may be shown as a supplementary comparison, never as the
primary.

## Monocyte / macrophage contingency, now operational
Amendment 3 stated that monocytes and macrophages would be merged if they traded
off against one another. The criterion is fixed here:
  If the Spearman correlation between the estimated monocyte and macrophage
  fractions across the 651 samples is below -0.50, the two groups are summed
  into a single mononuclear phagocyte group for all analyses, primary and
  sensitivity alike.
-0.50 is a convention, not a derivation. Its justification is only that it is
fixed before the value is known. The observed correlation is reported whatever
the decision.
This diagnostic is examined before any age or sex association is inspected.

---

# Amendment 5 - 2026-10-24
Made before any association between cell content and age or sex has been
examined. Four deconvolution configurations have been run; none of their
outputs has been regressed on age, sex or any covariate. The git history
establishes that ordering.

## What changes
The primary measurement changes from MuSiC cell-type proportions to
rank-based signature scores computed per sample from marker gene sets.
Deconvolution is abandoned for the primary outcome.

## Why - the evidence
Pre-specified run, 19 groups: Neural 0.4418 of whole tissue; CD4+ T, CD8+ T,
Other T, cDC and Monocyte estimated at exactly zero in all 651 samples;
per-sample R-squared median 0.200, minimum -0.221.
Marker counts in the bulk, measured directly: Schwann/neural markers total
224 CPM (0.022 per cent of library), so the 44 per cent estimate has no
support in the data. Immune markers are present (macrophage 71 CPM, mast
cell 54 CPM, Langerhans 42 CPM, PTPRC 11 CPM), so an immune estimate near
zero is a model error, not tissue absence.
Adipocyte contamination was tested and excluded: 520 CPM, 0.05 per cent of
library, no sample above 1 per cent.

Cell size factors estimated by MuSiC from the reference: Neural 2,648,
second lowest of nineteen, against 11,715 for interfollicular epidermis.
Neurons and Schwann cells are large and RNA-rich; the factor is measuring
dissociation survival, not cell size. MuSiC assumption A3 requires the ratio
of average library size across cell types to be the same regardless of
subject AND study; the reference merges 34 studies, so A3 does not hold.

Immune fraction across configurations:
  19 groups, pre-specified     0.0190   0 of 651 at zero   R2 -0.221/0.200
  8 coarse groups              0.0009   256 of 651         R2 -0.078/0.203
  8 groups, uniform cell size  0.0007   275 of 651         R2 -0.102/0.210
  7 groups, Neural removed     0.0019   215 of 651         R2 +0.012/0.235
  7 groups, both               0.0010   218 of 651         R2 +0.009/0.237
Collapsing the ten immune groups into one reduces the same quantity
twenty-fold. An estimate that moves by a factor of twenty with relabelling
is unstable, not merely low.

## The decisive obstacle
The pre-specified model applies a centred log-ratio transform, which is
undefined at zero. With 215 to 275 samples estimated at exactly zero for the
immune compartment, the primary model cannot be fitted. This is structural,
not a judgement about plausibility.

## The new measurement
Per-sample rank-based signature score (singscore) for each cell type.
A rank-based score depends only on within-sample gene ordering, so cell size
factors play no part and the systematic difference between full-length bulk
sequencing and 3-prime single-cell sequencing largely cancels, that
difference being close to monotone in gene length.

Marker sets are derived from the reference by a fixed rule, specified here
before any score is computed:
  - candidate genes: the 31,745 genes of the analysis set
  - exclude the sex-linked genes listed in Amendment 3
  - for each of the 19 groups, rank genes by the ratio of mean expression in
    that group to mean expression across all other groups
  - require detection in at least 25 per cent of cells of that group
  - take the top 50 genes
  - a gene appearing in more than one group's top 50 is removed from all
The rule is fixed; the resulting gene lists are whatever the rule produces.

## Outcomes
Primary: total immune signature (union of the ten immune groups' marker sets,
with the overlap rule applied) and Langerhans cell signature.
Secondary: the remaining group signatures.

## Unchanged
Hypothesis; model specification (score ~ AGE_MID * SEX + factor(DTHHRDY) +
SMTSISCH + SMRIN); all 651 samples with sensitivity analyses S1 to S3;
Benjamini-Hochberg correction.

## Added sensitivity analysis
S4: adjust for the interfollicular epidermis signature score. A signature
score is relative to the whole transcriptome, so a rise in epidermal content
with age would depress every other score mechanically. S4 tests whether any
association survives that adjustment.

## What is given up
The work can no longer state what percentage of skin a cell type represents.
It can state whether a cell type's signature changes with age and whether
that change differs by sex, which is what the hypothesis asserts and what
comparison with Swindell et al. requires.

## Retained as a result
The deconvolution failure is reported, not discarded: whole-tissue
deconvolution against a multi-study single-cell atlas did not recover the
immune compartment, and the cell size factors derived from merged datasets
were implausible by an order of magnitude for the cell types most affected
by dissociation.

---

# Amendment 5 - 2026-10-24
Made before any association between cell content and age or sex has been
examined. Four deconvolution configurations have been run; none of their
outputs has been regressed on age, sex or any covariate. The git history
establishes that ordering.

## What changes
The primary measurement changes from MuSiC cell-type proportions to
rank-based signature scores computed per sample. Deconvolution is abandoned
for the primary outcome. The single-cell reference is retained, but only to
derive marker gene sets.

## Why - the evidence
Pre-specified run, 19 groups: Neural 0.4418 of whole tissue; CD4+ T, CD8+ T,
Other T, cDC and Monocyte estimated at exactly zero in all 651 samples;
per-sample R-squared median 0.200, minimum -0.221. A negative R-squared means
the model fits worse than the sample mean, indicating misspecification.

Marker counts measured directly in the bulk: Schwann/neural markers total
224 CPM, 0.022 per cent of library, so the 44 per cent neural estimate has no
support in the data. Immune markers are present (macrophage 71 CPM, mast cell
54 CPM, Langerhans 42 CPM, PTPRC 11 CPM), so an immune estimate near zero is
a model error, not tissue absence. Adipocyte contamination was tested and
excluded: 520 CPM, 0.05 per cent of library, no sample above 1 per cent.

Cell size factors estimated by MuSiC from the reference: Neural 2,648, second
lowest of nineteen, against 11,715 for interfollicular epidermis. Neurons and
Schwann cells are large and RNA-rich; the factor is measuring dissociation
survival, not cell size. MuSiC assumption A3 requires the ratio of average
library size across cell types to be constant regardless of subject AND
study; the reference merges 34 studies, so A3 does not hold here.

Immune fraction across configurations:
  19 groups, pre-specified     0.0190   0 of 651 at zero   R2 -0.221/0.200
  8 coarse groups              0.0009   256 of 651         R2 -0.078/0.203
  8 groups, uniform cell size  0.0007   275 of 651         R2 -0.102/0.210
  7 groups, Neural removed     0.0019   215 of 651         R2 +0.012/0.235
  7 groups, both               0.0010   218 of 651         R2 +0.009/0.237
Removing Neural raises the minimum R-squared from -0.221 to +0.012,
confirming that profile was acting as a sink. The immune compartment does not
respond to any configuration. Collapsing the ten immune groups into one
reduces the same quantity twenty-fold; an estimate that moves by a factor of
twenty with relabelling is unstable, not merely low.

## The decisive obstacle
The pre-specified model applies a centred log-ratio transform, undefined at
zero. With 215 to 275 samples estimated at exactly zero for the immune
compartment, the primary model cannot be fitted. This is structural, not a
judgement about plausibility.

## The new measurement
Per-sample rank-based signature score (singscore; Foroutan et al. 2018).
Genes are ranked within each sample and a score reflects where a marker set
sits in that ranking. Cell size factors play no part, and the systematic
difference between full-length bulk sequencing and 3-prime single-cell
sequencing largely cancels, that difference being close to monotone in gene
length. Scores are always defined, so there are no zeros to obstruct
modelling.

## Marker derivation - rule fixed before any score is computed
Candidate genes: the 31,745 genes of the analysis set, excluding the
sex-linked genes listed in Amendment 3.
A gene qualifies for a set if it is detected in at least 25 per cent of the
cells of that group. This threshold is the default used by Seurat for marker
detection and is adopted for that reason.
Qualifying genes are ranked by log fold change of mean expression in the
group against mean expression across all other groups.
The top 50 genes form the marker set. The analysis is repeated with the top
100 as a robustness check; the 50-gene result is the reported one.
Genes may appear in more than one marker set. No de-duplication is applied:
forcing sets apart would strip the most shared genes from transcriptionally
similar types and distort exactly the comparisons of interest. Pairwise
correlations between the resulting scores are reported.

The rule is fixed here; the gene lists are whatever the rule produces.

## Two levels of application
Total immune signature: the rule is applied once with two groups, immune
against structural, as defined by the compartment labels of Amendment 3.
This surfaces pan-leukocyte genes such as PTPRC, which a group-level rule
would reject because the comparison set would include the other immune types.
Cell-type signatures: the rule is applied with the 19 analysis groups, giving
one marker set per group, Langerhans cells included.

## Outcomes
Primary: total immune signature; Langerhans cell signature.
Secondary: the remaining 18 group signatures.

## Unchanged from earlier amendments
Hypothesis. Model specification:
  score ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
All 651 samples in the primary analysis, with sensitivity analyses
S1 (exclude the 22 QC-flagged samples, n = 629), S2 (DTHHRDY == 0) and
S3 (add SMEXNCRT + SMRRNART + SMDPMPRT).
Benjamini-Hochberg correction across the group signatures.

## Added sensitivity analysis
S4: adjust for the interfollicular epidermis signature score. A rank-based
score is relative to the whole transcriptome, so a rise in epidermal content
with age would depress every other score mechanically. S4 tests whether any
association survives that adjustment.

## Stated limitations of the new measurement
A score is a position on a scale, not a proportion. The work can no longer
state what percentage of skin a cell type represents.
Langerhans cells and cDC share a large part of their transcriptome, so their
signatures will correlate. The correlation is reported and the Langerhans
result is interpreted in light of it rather than independently of it.
The top-50 cutoff is conventional rather than derived; the 100-gene
robustness check exists for that reason.

## Retained as a result
The deconvolution failure is reported, not discarded: whole-tissue
deconvolution against a multi-study single-cell atlas did not recover the
immune compartment, and the cell size factors derived from merged datasets
were implausible by an order of magnitude for the cell types most affected
by dissociation.

---

# Amendment 6 - 2026-10-25
EXPLORATORY. Written and committed before the analysis it describes is run,
but after the confirmatory results of Amendments 4 and 5 were seen. Nothing
here is confirmatory and no result from it revises any pre-specified outcome.

## Question
Whether any of the cell-type signatures differs between women before and
after the menopause, beyond what ageing alone would produce.

## Why the obvious comparison is not valid
GTEx records no menopausal status. The only available proxy is age, so
"postmenopausal" and "older" are the same variable within women. A
within-women comparison of under-50 against 50-and-over cannot distinguish
menopause from five further decades of ageing and will not be made.

## Design
Men are used as the ageing control, since they age without menopause:
  score ~ POST50 * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN
  POST50 = 1 for age brackets 50-59, 60-69, 70-79; 0 otherwise
The main effect of POST50 is ageing common to both sexes. The menopause-
specific quantity is the difference between the POST50 effect in women and
the POST50 effect in men, that is the negative of the POST50 x male
interaction coefficient. Scores are standardised, so effects are in SD.

## Signatures tested - three, fixed here
  TOTAL_immune      primary outcome
  Langerhans cell   primary outcome
  Mast cell         the only immune signature with a sex main effect
                    surviving BH correction (q = 0.046, 2026-10-24)
Testing all 21 after seeing that result would be selection on the outcome.

## Power, stated before the result
Cell sizes: women 72 before / 134 after; men 136 / 309.
The standard error of the interaction is approximately
  sqrt(1/72 + 1/134 + 1/136 + 1/309) = 0.18 SD
so 80 per cent power corresponds to an effect of about 0.50 SD. For
comparison, the largest sex difference observed across all 21 signatures was
0.478 SD (Pilosebaceous Unit). This analysis can therefore detect only a
menopause effect larger than the largest sex dimorphism measured in this
tissue.

## Rules of interpretation, fixed here
Effect sizes with 95 per cent confidence intervals are the reported output.
P-values are secondary.
A null result does not exclude effects smaller than 0.50 SD and will not be
described as evidence of no effect.
A significant result is to be treated as hypothesis-generating. At this power
a nominally significant finding is more likely to be a false positive than a
true one, and any true effect it reflects will be overestimated in size.
No result from this analysis will appear as a poster panel unless the point
estimate exceeds 0.50 SD and survives sensitivity analysis S1.

## Known misclassification
The 40-49 bracket contains perimenopausal and postmenopausal women; the
50-59 bracket contains some premenopausal women. Misclassification in both
directions biases the estimate toward zero. One sensitivity analysis is
pre-specified: repeat with the 40-49 bracket removed from both sexes. With
33 premenopausal women remaining it is reported for completeness only.

---

# Amendment 7 - 2026-10-26
EXPLORATORY. Written and committed before the analysis is run, after the
confirmatory results of Amendments 4 to 6 were seen. Nothing here revises a
pre-specified outcome.

## Question
Whether senescence-associated transcriptional burden changes with age in
sun-protected skin, and whether any such change is separable from immune
cell content.

## What cannot be claimed
Bulk tissue gives one value per gene for the whole sample. Senescence cannot
be attributed to fibroblasts or to any other cell type, because CDKN2A and
the SASP genes are expressed by several cell types. The measured quantity is
tissue-level senescence-associated transcriptional burden, and it will be
named that way throughout.

## Gene sets - fixed here, taken from MSigDB, not assembled by us
  SAUL_SEN_MAYO                              124   standard burden score
  FRIDMAN_SENESCENCE_UP                       77   human fibroblast-derived
  REACTOME_CELLULAR_SENESCENCE               212   pathway machinery
  REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP  118  secretory arm
  FRIDMAN_SENESCENCE_DN                       13   directional control
Rejected: CHICAS_RB1_TARGETS_SENESCENT (708; effectively a proliferation
set), GOBP_CELLULAR_SENESCENCE (redundant with Reactome), the WP metabolic
subsets (too narrow to score reliably).

## The circularity problem and how it is handled
Senescence sets contain chemokines and cytokines that are also markers of
immune cells. A rise in such a score could reflect senescence or immune
infiltration. Two safeguards, both fixed here:
  1. Each score is reported twice: on the full set, and after removing every
     gene that also appears in any of the 21 immune marker sets derived in
     Amendment 5. The number of genes removed is reported for each set.
  2. The Spearman correlation between each senescence score and the total
     immune signature is reported before any model is interpreted. Above
     0.70 the two are not separable in this data and that is the finding.

## Method
Rank-based scores (singscore), as in Amendment 5, computed on the same
31,745-gene analysis set. Model unchanged:
  score ~ AGE_MID * SEXF + factor(DTHHRDY) + SMTSISCH + SMRIN
All 651 samples. Benjamini-Hochberg across the five sets.

## Note on the expression matrix
The primary signature scores were computed from read counts on the VM. These
scores are computed from the TPM matrix, which is the copy held locally.
Ranks differ slightly between the two because TPM is length-normalised. A
TPM-based total immune score is therefore computed alongside, and its
correlation with the counts-based version is reported. If that correlation is
high the two bases are interchangeable for rank-based scoring; if it is not,
this analysis is repeated on the counts matrix before anything is reported.

## Pre-stated interpretation
A rise in the machinery sets with flat immune signatures, surviving removal
of immune-overlapping genes, supports senescence accumulating without
immune infiltration.
A rise confined to the secretory set that disappears on gene removal
indicates immune signal wearing a senescence label, and will be reported as
such.

### Amendment 7 - addendum, 2026-10-27
Amendment 7 above carries the date 2026-10-26 in its heading. It was written
and committed on 2026-10-25; the git history is authoritative. The date in
the heading is a transcription error and is corrected here rather than by
editing the original text.

---

# Amendment 8 - 2026-10-28
EXPLORATORY. Written and committed before any sun-exposed sample is scored.
The confirmatory analyses of Amendments 4 and 5 are complete and unaffected.

## Question
Whether immune content and senescence burden differ between photoexposed
and sun-protected skin, and whether any such difference widens with age.

## Why this design is stronger than the age analysis
559 GTEx donors contributed both Skin - Sun Exposed (Lower leg) and
Skin - Not Sun Exposed (Suprapubic). Comparing the two within the same donor
removes every donor-level confounder by construction: age, sex, Hardy scale,
and all unmeasured donor characteristics are identical between the paired
samples. The Hardy confounding established in the senescence analysis of
2026-10-27 cannot operate here.

## Sample set
Primary: the 559 paired donors, 1118 samples.
Excluded from the primary: 195 exposed-only and 92 protected-only samples.
These are used only in a sensitivity analysis (S5) comparing the groups
unpaired with donor covariates, to check that the paired donors are not
unrepresentative.
No donor contributes more than one sample per tissue.

## Measurement
The marker sets of Amendment 5 and the senescence sets of Amendment 7,
unchanged. Scores computed by singscore on the TPM matrix of each tissue,
over the same 31,745-gene analysis set. Gene identity between the two
expression files is verified before scoring and the script stops if it
differs.

## Model
For each donor, the within-donor difference is formed:
  delta = score(exposed) - score(protected)
Donor-level covariates cancel in the difference. The two samples of a donor
may still differ in RNA integrity and ischemic time, so:
  delta ~ 1 + d_RIN + d_ischemic
The intercept tests whether photoexposure shifts the score.

Secondary, and the question of primary interest:
  delta ~ AGE_MID + SEX + d_RIN + d_ischemic
A positive age coefficient would indicate that the gap between exposed and
protected skin widens with age, which is what cumulative photodamage
predicts.

## Outcomes
Primary: total immune signature; CDKN2A.
Secondary: the 19 cell-type signatures, the five senescence sets, and the
senotherapeutic target genes.
Benjamini-Hochberg across the 19 cell-type signatures, and separately across
the senescence sets, as in the earlier amendments.

## Stated confound, fixed here before any result
The two tissues differ in anatomical site (lower leg versus suprapubic), not
only in sun exposure. Any difference found is a site-plus-exposure
difference and will be described that way throughout. This is the standard
comparison used in the photoaging literature and it is confounded there too.
The pilosebaceous signature is designated in advance as the illustration of
this limitation: hair follicle density differs greatly between leg and
pubic skin for reasons unrelated to sun, so a large difference there is
expected and is evidence of the site effect rather than of photoaging.

## Interpretation fixed in advance
A difference in the immune signature between tissues does not revise the
null finding for age in sun-protected skin; they are different questions.
An age-dependent widening of the difference would be the result that
connects photoexposure to ageing, and is the one to report if found.

---

# Amendment 9 - 2026-11-01
Exploratory deconvolution with a homogeneous reference. Made before any
deconvolution has been run on the reference described here. The
confirmatory rerun of the Amendment 4 analysis (2026-11-01) reproduced the
original estimates exactly (maximum absolute difference 0 for
Est.prop.weighted, Est.prop.allgene and R-squared).

## Audit findings that motivate this amendment
- Bulk and reference inputs meet the MuSiC requirements: raw integer
  counts in both, identical genes and order, no donor ID collisions, no
  duplicated cells in the reference.
- 84 per cent of the Neural group carries the atlas labels Neuron or
  CNTNAP2+ Neuron, and 3 per cent Neural progenitor. Neuronal cell bodies
  are not expected in a skin biopsy; these cells have low library sizes in
  nearly every contributing dataset.
- The reference mixes 10x 3' v1, v2, v3 and 5' v2 chemistry, realigned
  core datasets with author-provided matrices, and non-full-thickness
  sampling (suction blister, micrograft, microdissection).
- Removing Neural (Amendment 5, variant V2) moved the excess to
  melanocytes rather than resolving it.

## Reference
HSCA extended, label-transfer threshold 0.20 as in Amendment 3, restricted
to: 10x 3' v2 and v3 chemistry; sampling types other than suction blister,
micrograft and microdissection; datasets other than Ganier_Lynch_2024_2 and
Cheng_Cho_2018_2; atlas labels Neuron, CNTNAP2+ Neuron and Neural
progenitor removed, Schwann cells retained. Up to 1,500 cells per group,
spread across donors (seed 42).
Tier T2 was selected by the rule "strictest tier in which every group has
at least 5 donors and at least 100 cells", applied to metadata only
(results/logs/45_reference_feasibility.txt). Tier T3 failed on B lineage
alone (56 cells).

## Groups (14)
T/NK lymphocyte (CD4+ T, regulatory T, CD8+ T, gamma-delta T,
proliferating T, NK); Myeloid (macrophage, monocyte, cDC, mature DC,
proliferating DC); Langerhans cell; Mast cell; B lineage; Interfollicular
epidermis; Fibroblast; Vascular EC; Lymphatic EC; Muscle; Pilosebaceous
unit; Eccrine sweat gland; Melanocyte; Schwann cell.

## Genes
The shared gene set of Amendment 3, excluding mitochondrial (MT-),
ribosomal (RPL, RPS) and dissociation-response genes (FOS, FOSB, JUN, JUNB,
JUND, EGR1, ATF3, IER2, IER3, HSPA1A, HSPA1B, HSPA8, HSPB1, DNAJB1, DUSP1,
ZFP36, NR4A1, KLF2, KLF4, KLF6, SOCS3, PPP1R15A), passed to music_prop
through the markers argument.

## Step 1 - pseudobulk validation
Reference donors are split in half (seed 42). Pseudobulk samples are built
from one half and deconvolved against a reference built from the other.
Pass criterion: Pearson r >= 0.70 between true and estimated fractions for
every group with true mean >= 1 per cent, and overall RMSE <= 0.05.
If Step 1 fails, GTEx deconvolution is not run.

## Step 2 - GTEx suprapubic, 651 samples
Success requires all of:
  (a) Mast cell and Myeloid estimated above zero in >= 90 per cent of samples;
  (b) no group other than interfollicular epidermis and fibroblast above
      30 per cent mean fraction;
  (c) median per-sample R-squared above 0.20;
  (d) Spearman rho >= 0.50 between estimated Mast cell fraction and
      TPSAB1 + CPA3 CPM, and between estimated Myeloid fraction and
      CD68 + CD163 CPM.
Criterion (d) is an external check independent of MuSiC.

## Secondary
Tier T3 (core datasets only) without B lineage, same steps and criteria.

## Status
Exploratory. The primary outcome remains the signature scores of
Amendment 5. Lower-leg deconvolution is considered only if Step 2
succeeds, and then with the same reference.

---

# Amendment 10 - 2026-11-02
Exploratory deconvolution with Bisque. Made before any Bisque run.

## Results of Amendment 9
- T2, Step 1 (pseudobulk): PASS. All 14 groups Pearson r >= 0.806;
  overall RMSE 0.0153. Immune groups r 0.92-0.98, with level bias for
  T/NK (-17 per cent), Mast (-12 per cent) and B lineage (+25 per cent).
- T2, Step 2 (GTEx suprapubic): FAIL. (a) Mast > 0 in 0.3 per cent of
  samples, Myeloid in 0.9 per cent; (b) pass; (c) median R-squared 0.008;
  (d) Mast rho -0.04, Myeloid rho 0.02.
- T3 secondary (core datasets, without B lineage): Step 1 PASS; Step 2
  FAIL: Myeloid > 0 in 76 per cent of samples, rho 0.28; Mast rho -0.07;
  median R-squared 0.18.
- Conclusion: MuSiC recovers composition from single-cell-derived
  pseudobulk but not from GTEx bulk. The failure is attributed to the
  difference between bulk and 3' single-cell measurement (full-length
  versus 3' UMI counting, dissociation, post-mortem tissue); this design
  cannot separate those components.

## Method
Bisque reference-based decomposition (R package BisqueRNA, CRAN),
use.overlap = FALSE (no individual has both bulk and single-cell data),
old.cpm = TRUE. The package version is recorded at run time.

## Reference
- T2 cell filters of Amendment 9, then datasets restricted to full-
  thickness skin: at least 10 per cent Cutaneous Epithelial and at least
  10 per cent Stroma among all T2 cells, by atlas level-1 labels
  (results/logs/51_dataset_composition.txt).
- Excluded datasets: Ahlers_Siracusa_2022, Cheng_Cho_2018_1,
  Chu_Midha_2022, Ganier_Lynch_2024_1, Kim_Krüger_2022,
  Mariottoni_MacLeod_2021, Wang_Atwood_2020, Zou_Liu_2021.
- The rule is defined on tissue structure, not on immune content, because
  Bisque anchors its estimates to the reference composition.
- All cells of the 14 groups of Amendment 9, without a per-group cap:
  363,515 cells, 78 donors (results/logs/52_bisque_feasibility.txt).
  Natural per-donor proportions are kept because Bisque derives its
  transformation from them.
- Fallback, used only if memory is exhausted: a random 50 per cent of
  cells within each donor (seed 42).
- Reference anchor recorded before any run (mean per-donor composition):
  epidermis 25.7, fibroblast 24.3, vascular EC 13.4, muscle 12.3,
  T/NK 7.8, eccrine 4.6, myeloid 3.8, pilosebaceous 2.3, lymphatic EC 1.8,
  melanocyte 1.8, mast 1.7, Langerhans 0.27, Schwann 0.19, B lineage 0.06
  per cent; total immune 13.7 per cent.

## Markers
- Rule of Amendment 5 (R/18) applied to this reference: detection in at
  least 25 per cent of the cells of the group; ranking by log2 fold change
  of mean CPM in the group against the mean of the other groups' means;
  top 50 per group; union of the 14 sets.
- Candidates: the 31,745 shared genes, excluding sex-linked genes
  (Amendment 3), mitochondrial, ribosomal and dissociation-response genes
  (Amendment 9), and the held-out check genes TPSAB1, CPA3, CD68, CD163,
  CD207, CD1A, CD3E, CD2, NKG7, MS4A1 and CD79A, so that criterion (d)
  remains independent of the fit.

## Step 1 - pseudobulk validation
Reference donors are split in half (seed 42). The reference is built from
half A. One pseudobulk is built per half-B donor by summing that donor's
cells; the truth is that donor's composition. Pass: Pearson r >= 0.70 for
every group with true mean >= 1 per cent, and overall RMSE <= 0.05.
Groups below 1 per cent are reported, not judged. If Step 1 fails, GTEx
is not run.

## Step 2 - GTEx suprapubic, 651 samples
Pass requires both:
  (a) Mast cell and Myeloid estimated above zero in >= 90 per cent of
      samples;
  (d) Spearman rho >= 0.50 between estimated Mast cell fraction and
      TPSAB1 + CPA3 CPM, and between estimated Myeloid fraction and
      CD68 + CD163 CPM.
Criteria (b) and (c) of Amendment 9 do not apply: mean levels are anchored
to the reference, and Bisque reports no R-squared. The mean composition
and the residual norm (rnorm) are reported descriptively.

## Interpretation
Bisque estimates are read as differences between samples, not as tissue
proportions. If Step 2 passes, the age analysis follows the model of
Amendment 5, with the signature scores as reference.

## Status
Exploratory. The primary outcome remains the signature scores of
Amendment 5. BayesPrism follows under a separate amendment.

---

# Amendment 11 - 2026-11-02 (post hoc)
Written after the Bisque pseudobulk result (Amendment 10, Step 1) was seen,
and before any Bisque run on GTEx. It narrows the question; it does not
change the Amendment 10 verdict, which stands and is reported as such.

## Results of Amendment 10, Step 1: FAIL
Reference 363,515 cells, 78 donors, 699 marker genes; BisqueRNA 1.0.5
(CRAN archive, archived June 2025 for a dependency). One pseudobulk per
half-B donor (39 donors).
- r >= 0.70: epidermis 0.85, fibroblast 0.73, vascular EC 0.85, muscle
  0.89, T/NK lymphocyte 0.82, eccrine 0.77, Myeloid 0.77, melanocyte 0.84.
- Failing: pilosebaceous unit 0.36, lymphatic EC 0.39, mast cell 0.45.
- Not judged (true mean < 1 per cent): Langerhans 0.08, Schwann 0.56,
  B lineage 0.23.
- Overall RMSE 0.0551 (criterion <= 0.05). GTEx not run under Amendment 10.

## Narrowed question
Bisque is used only for T/NK lymphocyte and Myeloid, the immune groups
that met the pseudobulk criterion. Mast cell, Langerhans and B lineage
estimates are not interpreted. Reference, markers, settings and
decomposition are unchanged from Amendment 10: all 14 groups enter the
fit; only two are read.

## GTEx suprapubic, 651 samples
Pass requires both, per group:
  (a) estimate above zero in >= 90 per cent of samples;
  (d) Spearman rho >= 0.50 between estimated Myeloid and CD68 + CD163 CPM,
      and between estimated T/NK and CD3E + CD2 + NKG7 CPM. All five genes
      were held out of the Bisque markers (Amendment 10).
A group failing (a) or (d) is not carried forward; a passing group is
carried forward on its own. Mean composition and residual norm are
reported descriptively. No criterion is revised after the GTEx result.

## Age analysis, only for groups that pass
Model of Amendment 5 with the Bisque estimate as outcome:
estimate ~ AGE_MID * SEX + factor(DTHHRDY) + SMTSISCH + SMRIN; all 651
samples; sensitivity analyses S1-S3 of Amendment 5; Benjamini-Hochberg
across the groups carried forward. Each age slope is reported beside the
slope of the matching signature score (Amendment 5), as a check of
agreement in direction.

## Lower leg (sun-exposed)
Only for groups that pass on suprapubic skin, with the same reference and
criteria (a) and (d) applied first to the lower-leg samples. Requires the
GTEx gene-read file for lower leg.

## Descriptive, post hoc, not affecting any verdict
MuSiC is run on the same per-donor pseudobulk, to report whether the
per-donor design is harder for both methods.

## Status
Exploratory and post hoc. The primary outcome remains the signature
scores of Amendment 5.

---

# Amendment 12 - 2026-11-03 (exploratory)
Results of Amendment 11: Bisque on GTEx suprapubic, T/NK nonzero in 94.5
per cent of samples, Myeloid 92.6 per cent; Spearman rho with held-out
markers 0.28 (T/NK) and 0.26 (Myeloid); carried forward: none. Mean
estimates close to the reference anchor.

## Aim
Describe what three deconvolution methods estimate in GTEx suprapubic
skin and how each estimate changes with age. Exploratory and descriptive:
no pass/fail gates; support levels are labels.

## Methods
- MuSiC: T2 reference and settings of Amendment 9.
- Bisque: full-thickness reference and settings of Amendment 10.
- BayesPrism: capped T2 reference (19,275 cells, 14 groups), Bisque marker
  genes as gene set, cell state = cell type, default settings, 4 cores;
  package version recorded at run time.
- MuSiC and Bisque are rerun with the held-out genes below removed; these
  reruns supersede the Amendment 9-11 estimates for this comparison only.

## Held-out check genes (removed from every method's gene set)
melanocyte TYR, PMEL, DCT; fibroblast COL1A1, DCN; interfollicular
epidermis KRT14, KRT5; vascular EC PECAM1, VWF, CDH5; muscle DES, MYH11;
eccrine gland DCD, SCGB2A2, MUCL1; pilosebaceous unit AWAT2, ELOVL3;
Schwann cell MPZ, PRX; lymphatic EC PROX1, CCL21; mast cell TPSAB1, CPA3;
myeloid CD68, CD163; Langerhans CD207, CD1A; T/NK CD3E, CD2, NKG7;
B lineage MS4A1, CD79A.
Genes shared with other lineages were avoided (S100B, PMP22, PLIN2, MGST1,
LYVE1 not used). Marker expression reflects activity as well as cell
number; a low rho is reported with that caveat.

## Reported per method and cell type
Mean estimate; Spearman rho between estimate and the sum of its check-gene
CPM; age slope from the model of Amendment 5 (estimate ~ AGE_MID * SEX +
factor(DTHHRDY) + SMTSISCH + SMRIN), with 95 per cent confidence interval.

## Support levels
- Supported: rho >= 0.50 in at least two methods, and the same direction
  of age slope in all methods with rho >= 0.50.
- Weak: rho between 0.30 and 0.50 in the best method, or directions
  disagree among methods with rho >= 0.50.
- Not measurable: rho < 0.30 in all methods.

## Positive control
Melanocyte age slope, expected negative (signature scores, Amendment 5
analyses). A method that does not recover a negative slope has its other
age slopes flagged as unreliable.

## Also reported
Per-method composition; Amendment 9-11 results; BayesPrism pseudobulk
(Dirichlet design of R/48) if time allows. Lower leg only if time allows,
with the same references.

---

# Amendment 13 - 2026-11-17 (exploratory)
Papillary/reticular fibroblast balance. Made before any papillary or
reticular score has been computed.

## Candidate genes
Consensus papillary (22) and reticular (23) genes of Sole-Boldo et al. 2020
(Commun Biol 3:188), Supplementary Fig. 3: genes reported in at least two
of Philippeos, Nauroy, Janson and Haydont.
Papillary: DCN, COL18A1, APCDD1, HSPB3, NPTX2, ROBO2, COL23A1, AXIN2, PTGDS,
PDPN, NTF3, COL7A1, CSPG4, TGFB2, PLXNC1, COLEC12, LOXL3, COL10A1, S100A8,
IL15, INHBB, CTSC.
Reticular: MFAP5, TGM2, MGP, SFRP4, FGF7, ADAMTSL1, ACAN, BMP6, COL14A1,
A2M, ANGPTL1, COMP, COL11A1, IGF1, PCOLCE2, EFEMP1, GPC4, CRLF1, PCSK5,
TAGLN, MAP1B, PPP1R14A, CDH2.

## Specificity filter (atlas T2 reference, equal cells per group)
A gene is kept if the Fibroblast group accounts for >= 50 per cent of the
summed mean CPM across the 14 groups and it is detected in >= 10 per cent
of fibroblasts. If either set keeps fewer than 4 genes, the threshold is
lowered to 33 per cent for both sets (R/66).

## Score and outcome
Rank-based singscore per sample on GTEx TPM, as in Amendment 8, for each
set separately. Primary outcome: balance = papillary score - reticular
score. Test: paired tissue x age interaction as in R/61 (559 donors).
Expected direction (test two-sided): balance decreases with age, more in
sun-exposed skin (Sole-Boldo et al.: aged papillary fibroblasts lose
papillary and gain reticular expression).

## Sensitivity analyses
- Sole-Boldo green-marked lists (papillary 5, reticular 10), unfiltered.
- S-HF: the paired test repeated with the exposed - protected difference in
  the pilosebaceous unit signature score as an additional covariate, since
  hair-follicle fibroblasts share Wnt-related papillary genes and hair
  density differs between sites and with age.

## Deferred (after 2026-11-20)
Gene-level hair-follicle filter: exclude candidates expressed more in atlas
hair-follicle fibroblasts (dermal papilla/sheath, HSCA groups C and D) than
in papillary fibroblasts (A2); and a direction check (papillary genes higher
in A2 than A1, reticular the reverse). Requires the fine labels of the h5ad.

## Status
Exploratory.

---

# Amendment 14 - 2026-11-19 (exploratory, descriptive)
Genes driving the immune estimates. Made before any of these correlations
were computed.

For Bisque and BayesPrism, Spearman correlation between the estimated total
immune fraction (sum of T/NK, myeloid, Langerhans, mast and B lineage) and
the bulk CPM of each of the 683 genes used by both methods (Bisque markers
of Amendment 10 minus the held-out genes of Amendment 12), across the 651
suprapubic samples; the 10 genes with the highest correlation are reported
per method. Because Bisque transforms each gene linearly, the Spearman
correlation with raw CPM equals that with its transformed input.
Repeated in the 754 lower-leg samples (robustness: overlap of the top 10
between tissues) and for each immune subtype (supplementary).
Each gene is annotated with its mean CPM across the 14 groups of the T2
reference and the group where it is highest.
For BayesPrism, the expression allocated to immune cells (get.exp) is
reported as a check.
No pass/fail criteria. MuSiC is not analysed: its immune estimate is close
to zero and nearly constant.

---

# Amendment 15 - 2026-11-19 (exploratory)
Deconvolution with an unrelated, immune-only reference (PBMC). Made before
the PBMC data were downloaded and before any run.

## Question
Does a reference built from blood immune cells, with no skin cell types,
detect immune variation in GTEx skin that the skin atlas (HSCA, T2) does
not? Suggested by the thesis tutor, 2026-11-19.

## Reference
Hao et al. 2021 (Cell 184:3573), PBMC data GSE164378, 10x 3' v3 only,
day-0 (pre-vaccination) samples only, 8 donors. Level-1 types grouped as
T/NK lymphocyte (CD4 T, CD8 T, other T, NK), Myeloid (Mono, DC) and
B lineage (B); "other" (platelets, erythrocytes, progenitors) removed.
Up to 1,500 cells per group, allocated equally across donors and topped up
at random where a donor has too few cells (seed 42). Cells with zero counts
over the genes used are removed. Group names match the T2 reference so that
results can be joined.

## Genes
Genes matched to the 31,745 shared genes by symbol (symbols duplicated in
either source removed). Held-out check genes of Amendment 12 excluded from
every method.
- MuSiC: all matched genes except mitochondrial, ribosomal and
  dissociation-response genes (as Amendment 9).
- Bisque and BayesPrism: top 50 markers per group by the Amendment 5 rule
  (detection >= 25 per cent, log2 fold change of mean CPM against the mean
  of the other groups), sex-linked, mitochondrial, ribosomal and
  dissociation genes excluded; union of the three sets.
Settings otherwise as in Amendments 9, 10 and 12.

## Samples
651 suprapubic (protected) and 754 lower-leg (exposed) samples.

## Expectations, stated before running
- The three groups will sum to 1 in every sample, so levels are not tissue
  proportions; only between-sample ranking is interpreted.
- Mast cells and Langerhans cells cannot be estimated (absent from blood).
- PBMC marker genes are chosen against other blood cells, not against
  skin; genes shared with keratinocytes or fibroblasts (for example
  S100A8/S100A9 among myeloid markers) may drive the estimates.

## Readouts
1. Agreement with held-out marker genes (Spearman rho with summed TPM,
   as R/73): T/NK (CD3E, CD2, NKG7), Myeloid (CD68, CD163), B lineage
   (MS4A1, CD79A); per method and tissue, next to the same method with the
   T2 reference. "Detected by PBMC but not by HSCA": rho >= 0.50 with PBMC
   and < 0.50 with HSCA, same method and tissue.
2. Paired tissue x age interaction (R/61 model, 559 donors) for the three
   groups and three methods; Benjamini-Hochberg within these 9 tests;
   compared descriptively with HSCA BayesPrism.
No pass/fail criteria.

## Next step (separate amendment)
Hybrid reference: HSCA non-immune groups plus PBMC immune groups. 
## Addendum - 2026-11-19, after the reference build, before deconvolution
The PBMC myeloid top 10 includes genes expressed in skin by keratinocytes
(S100A8, S100A9, S100A12), fibroblasts (VCAN) and endothelium (CD36); the
T/NK top 10 contains cytotoxic genes only (PRF1, GNLY, GZMA, GZMH, GZMM,
KLRD1, FGFBP2, CST7, CTSW, IL2RB), so that estimate mainly reflects NK and
effector CD8 cells. The marker rule is unchanged.
Added descriptive check (R/79): Spearman correlation of each PBMC estimate
with (a) the HSCA BayesPrism epidermis and fibroblast estimates and (b) the
summed TPM of S100A8 + S100A9, in both tissues. An estimate whose absolute
correlation with (a) or (b) exceeds its correlation with its own held-out
markers is reported as following the epidermis, not immune cells.

## Status
Exploratory.

---

# Amendment 16 - 2026-11-20 (exploratory)
BayesPrism on the per-donor pseudobulk design. Made before the run.

## Rationale
BayesPrism carries the primary immune results but was validated only on
the random-cell (Dirichlet) pseudobulk of R/48 (R/63). Bisque failed the
harder per-donor design (Amendment 11). This applies that design to
BayesPrism.

## Design
- Donor split identical to R/54 (78 full-thickness donors, seed 42);
  one pseudobulk per half-B donor (39), summing all its cells; truth is
  that donor's composition.
- Reference: the capped T2 reference used for GTEx (R/58) with all cells
  from half-B donors removed. Genes and settings as R/58.

## Reported (descriptive, labels as Amendment 10, no gate)
Per group: true and estimated mean, Pearson r, Spearman rho, RMSE; label
r >= 0.70 for groups with true mean >= 1 per cent; overall RMSE (label
<= 0.05). Bisque (R/54) and BayesPrism Dirichlet (R/63) r alongside.
Immune groups of interest: T/NK, myeloid and mast cell (judged);
Langerhans and B lineage reported, not judged (true mean < 1 per cent).

## Status
Exploratory.

## Results (2026-11-21; R/80, log results/logs/80_bayesprism_perdonor_pseudobulk.txt)
Reference 13,356 cells after removing the 39 half-B donors; 683 genes,
45 removed by BayesPrism as outliers.
- r >= 0.70 in 9 of 11 judged groups (Bisque, R/54: 8 of 11): epidermis
  0.92, fibroblast 0.80, vascular EC 0.83, muscle 0.95, T/NK 0.94,
  eccrine 0.93, myeloid 0.91, lymphatic EC 0.91, melanocyte 0.94.
- Below the label: pilosebaceous unit 0.36, mast cell 0.63 (Spearman 0.90).
- Not judged (true mean < 1 per cent): Langerhans 0.46 (Spearman 0.32;
  true mean 0.2 per cent), Schwann 0.64, B lineage 0.64.
- Overall RMSE 0.0587, above the 0.05 label (Bisque 0.0551).
- Level bias: T/NK underestimated (0.051 vs 0.082), myeloid overestimated
  (0.047 vs 0.033), mast cell underestimated (0.006 vs 0.017).
Reading: by the Amendment 10 labels BayesPrism does not pass this design
either. T/NK and myeloid are supported by both pseudobulk designs and by
held-out markers in both tissues; mast cell ranks donors well but has
lower linear agreement; Langerhans cells are too rare in the per-donor
truth to be evaluated, and rest on the held-out-marker check only.
