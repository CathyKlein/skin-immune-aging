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
