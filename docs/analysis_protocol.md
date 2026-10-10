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
