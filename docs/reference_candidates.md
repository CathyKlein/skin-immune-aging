
---

## Verified against the published Duz paper (read 2026-10-10)
Duz T, Torocsik D, Momnougui SME, Oubounyt M, Al B, Gallinat S, Baumbach J,
Holzscheck N. "An integrated skin cell atlas decodes the pilosebaceous unit."
J Invest Dermatol 2026. doi:10.1016/j.jid.2026.06.1282. CC BY 4.0.

CORRECTION: the Zenodo DOI is 10.5281/zenodo.17088022 (as given in the paper).
Code: github.com/TolgaDuz/HSCA. Visium HD data (not needed here): GSE308929.

Confirmed figures: 34 datasets, 159 donors, 176 samples, 818,951 cells,
108 cell types across 5 hierarchical annotation levels. HSCA core = 293,827 cells,
98 cell types. Objects contain raw AND normalised counts as .rds and .h5ad.

Immune compartment (Supplementary Figure S12): 161,546 cells at level 5 -
  T:          CD4+, CD8+, naive CD4+, naive CD8+, gamma-delta T, Reg. T, Prolif. T
  NK:         SPINK2+, GZMK+, FGFBP2+
  B:          naive B, plasma cell
  DC:         cDC1, cDC2, pDC, mature DC, prolif. DC, LANGERHANS CELLS (LC)
  Macrophage: C3+, LPL+, inflammatory, anti-inflammatory
  Monocyte:   cMono, ncMono, EREG+
  Other:      mast cell, neutrophil
=> Covers the full Amendment 1 primary cell-type list, with Langerhans cells as a
   separate population. Neutrophils ARE annotated; keep them exploratory on grounds
   of low abundance in skin, not of missing annotation.
Structural cells also present: fibroblasts A/B/C, IFE keratinocyte compartments,
vascular and lymphatic endothelium, pericytes/SMC, melanocytes, adipocytes, Schwann.

### Caveats established from the paper
1. The HSCA CORE is PSU-enriched by design: datasets were screened for pilosebaceous
   unit content, and 20 of 34 PSU-free datasets were excluded from the core. The core
   therefore over-represents scalp and face. USE THE EXTENDED ATLAS, not the core.
2. The extended atlas is mostly transfer-learned: of 161,546 immune cells, only
   21,538 (13%) are directly annotated core cells; 140,006 are scArches projections.
   The objects carry a label-transfer uncertainty score (their Figure 7c-d).
   Filter on it before building the signature matrix and report the threshold.
3. Donor metadata is incomplete. The paper states that sex, age, ethnicity and
   anatomical site are missing for a substantial fraction of samples, which "limits
   population-level analyses, such as age- or [sex-related]" work. An explicit "nan"
   category appears among the anatomical regions. This does not invalidate a signature
   matrix, which encodes cell-type profiles rather than proportions, but it may make
   two Amendment 1 selection rules unverifiable: both sexes present, and age range.
4. Funded by Beiersdorf AG; five authors are Beiersdorf employees. CC BY, so reuse is
   unrestricted. Disclose in the methods in one line.

Anatomical regions listed: face, scalp, neck, hand, foot, elbow, forearm, arm,
breast, abdomen, hip, flank, lower back, trunk, pelvic region, genitalia, nan.
Sun-protected sites are represented; usability depends on field completeness.

### Gate before adoption
Download Supplementary Table S1 (per-dataset metadata master table) and record:
  (a) how many of 176 samples have SEX recorded, and the split;
  (b) how many have AGE, and the range;
  (c) how many have ANATOMICAL SITE, and how many of those are sun-protected.
If sex and site are populated for a usable majority, adopt the HSCA extended.
If mostly NA, choose explicitly between adopting it with a stated limitation and
waiting for the Michigan atlas. Record the decision here.

### Practical note for the signature matrix
CIBERSORTx custom signature construction does not take 160,000 cells. Subsample to a
few hundred cells per cell type and pre-specify the seed and depth so the matrix is
reproducible.

## Michigan atlas - exact citation for tracking
Marella S, ... Gudjonsson JE, et al. "A Transcriptomic Atlas of Healthy Human Skin
Links Regional Identity to Inflammatory Disease." bioRxiv, 10 May 2025.
doi:10.1101/2025.05.10.653184. PMC12132489.
Duz et al. cite this work and classify it as a standalone resource with no accession,
confirming it was still unreleased as of their March 2026 submission.
Set a PubMed alert on the title and on "Gudjonsson JE".
