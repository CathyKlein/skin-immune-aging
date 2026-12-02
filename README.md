# From single-cell to bulk RNA-seq: can deconvolution methods measure the immune compartment of aging skin?

Benchmark of three single-cell-based deconvolution methods on paired
sun-exposed and sun-protected GTEx skin (n = 559 donors), and application of
the validated estimates to age-related change in immune composition.

Catherine Klein (1), Juan Francisco Calderón (2).
(1) PhD Program in Sciences and Innovation in Medicine (DCIM), ICIM, Facultad
de Medicina Clínica Alemana - Universidad del Desarrollo, Santiago, Chile.
(2) Center for Genetics and Genomics, ICIM, Facultad de Medicina Clínica
Alemana - Universidad del Desarrollo.

Poster, 3 December 2026.

## Question

Can single-cell-based deconvolution methods measure skin immune cells well
enough to detect how immune composition changes with age in sun-exposed
versus sun-protected skin?

## Protocol

The analysis was pre-specified on 2026-10-10 to test an age x sex interaction
in dermal immune composition. It moved to the present question once measuring
the immune compartment proved to be the limiting step. The original
specification and the sixteen amendments recording the change are in
`docs/analysis_protocol.md`.

## Data

Public data only. `data/` is untracked; `R/00_download.sh` retrieves the GTEx
files.

GTEx v11 bulk RNA-seq, gene TPM and gene counts: Skin - Not Sun Exposed
(Suprapubic), n = 651, and Skin - Sun Exposed (Lower leg), n = 754; 1,405
samples in total. 559 donors contributed both sites (179 female, 32%; 380
male, 68%; 20-79 years) and are analysed within donor, so each donor serves
as their own control and the age coefficient on the paired difference
estimates a tissue-by-age interaction. Age is supplied in ten-year brackets.
Covariates: sex, RIN, ischemic time, and Hardy scale as a factor, the last
because its median ischemic time is non-monotone across levels.

Single-cell reference: the integrated human skin cell atlas of Düz et al.
(2026), 34 datasets, 818,951 cells, 159 donors, 108 annotated cell types, of
which 13 datasets constitute a uniformly reprocessed core. Labels are
collapsed to 14 groups in `python/46_build_reference_t2.py`.

## Deconvolution and validation

MuSiC, Bisque and BayesPrism were run against the same reference and gene
set. Thirty-two canonical marker genes were held out of every method's gene
set before fitting (`R/heldout_genes.R`) and reserved for independent
validation.

Three validation references, of decreasing permissiveness:

1. Random-mixture pseudobulk (`R/48`, `R/63`): 100 mixtures of 2,000 cells,
   compositions drawn from a Dirichlet, donors pooled.
2. Per-donor pseudobulk (`R/54`, `R/80`): donors split in half (seed 42); the
   cells of each held-out donor summed into one pseudobulk, with that donor's
   own composition as truth. Donor-level compositional variation is retained.
3. Held-out markers in real GTEx samples, in both tissues.

Minimum agreement for a cell type to be interpreted: Pearson r >= 0.70
against known pseudobulk composition, Spearman rho >= 0.50 against held-out
markers.

The three methods returned different compositions from the same data. Total
immune content was 0.3-0.9% (MuSiC), 13.7-13.9% (Bisque) and 2.9-3.4%
(BayesPrism). Only BayesPrism's immune estimate tracked immune-specific
genes. MuSiC returned exactly zero for five immune cell types in all 651
sun-protected samples; cell number was not limiting. A 34-dataset atlas
violates the assumption that the ratio of average library size between cell
types is constant across subjects and studies, and NNLS resolves the
resulting collinearity by setting rare, collinear profiles to zero.
Restricting the reference to the reprocessed core
(`python/46b_build_reference_t3.py`) raised non-zero myeloid estimates from
0.9% to 76% of samples and median R-squared from 0.008 to 0.18, still below
the pre-specified threshold (Amendment 10). A PBMC reference was also tested
(`R/77`-`R/79`, Amendment 15 addendum) without resolving it.

## Results

Myeloid and T/NK met all four validation checks, mast cells and Langerhans
cells three; B-lineage estimates were not interpreted.

Within-donor, exposed minus protected, adjusted for sex, RIN and ischemic
time, Benjamini-Hochberg FDR across 49 tests: myeloid and mast cells
increased with age in exposed relative to protected skin (q = 0.0041 each)
and Langerhans cells decreased (q = 0.0063). T/NK lymphocytes showed no
site-by-age difference (q = 0.43).

Secondary, epidermal and dermal composition: the exposed-minus-protected
fibroblast difference rose by 0.17-0.22 SD per decade (q <= 0.0002) and the
epidermal difference fell by 0.12-0.14 SD per decade (q <= 0.017),
consistently across all three methods. Papillary/reticular balance, scored
per sample with singscore on fibroblast subtype genes filtered for
fibroblast specificity in the atlas: protected dermis shifted papillary with
age while exposed dermis remained reticular-biased (-0.10 SD per decade,
p = 0.0096).

## Limitations

Post-mortem, cross-sectional data: age effects are differences between
people, not changes within a person. The two sites differ in anatomy as well
as sun exposure. The immune findings rest on a single method. The cohort is
unbalanced: 68% male, 64% of donors aged 50-69.

Langerhans cells have a true mean of 0.2% in the per-donor pseudobulk, too
rare for that design to evaluate, and rest on the held-out-marker checks
alone; their age trend is better supported than their absolute level. Mast
cells rank donors well (Spearman 0.90) with weaker linear agreement
(r = 0.63). The per-donor design shows level bias, with T/NK underestimated
and myeloid overestimated, and an overall RMSE of 0.0587 against a
pre-specified label of 0.05 (Amendment 16). Deconvolution returns
proportions, not counts, so estimates are compositional. Bracketed age is
Berkson error: slopes are unbiased, residual variance inflated.

## Layout

```
R/        numbered analysis scripts, in execution order
python/   atlas inspection and reference construction
docs/     analysis_protocol.md, r_environment.txt, poster references
results/  tables, logs, figures; fit objects excluded (.gitignore)
data/     untracked, populated by R/00_download.sh
```

Scripts, logs and tables share a number, so each poster figure traces to the
script that produced it.

## Reproducing

```bash
./R/00_download.sh
Rscript R/01_explore_metadata.R   # then in numerical order
```

R versions in `docs/r_environment.txt`, Python in `python/requirements.txt`.
Fit objects (~1.4 GB) are untracked and regenerated by rerunning the
corresponding script.

## References

Full poster reference list: `docs/Poster_references.pdf`.

Data

- GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects
  across human tissues. Science 2020;369(6509):1318-1330.
  doi:10.1126/science.aaz1776
- GTEx Portal, release v11: gene read counts and TPM, Skin - Sun Exposed
  (Lower leg) and Skin - Not Sun Exposed (Suprapubic). https://gtexportal.org
- Düz T, Torocsik D, Momnougui SME, Oubounyt M, Al B, Gallinat S, et al. An
  integrated skin cell atlas decodes the pilosebaceous unit. J Invest
  Dermatol 2026. doi:10.1016/j.jid.2026.06.1282

Methods

- Wang X, Park J, Susztak K, Zhang NR, Li M. Bulk tissue cell type
  deconvolution with multi-subject single-cell expression reference. Nat
  Commun 2019;10:380. doi:10.1038/s41467-018-08023-x  [MuSiC]
- Jew B, Alvarez M, Rahmani E, Miao Z, Ko A, Garske KM, et al. Accurate
  estimation of cell composition in bulk expression through robust
  integration of single-cell information. Nat Commun 2020;11:1971.
  doi:10.1038/s41467-020-15816-6  [Bisque]
- Chu T, Wang Z, Pe'er D, Danko CG. Cell type and gene expression
  deconvolution with BayesPrism enables Bayesian integrative analysis across
  bulk and single-cell RNA sequencing in oncology. Nat Cancer
  2022;3(4):505-517. doi:10.1038/s43018-022-00356-3  [BayesPrism]
- Solé-Boldo L, Raddatz G, Schütz S, Mallm JP, Rippe K, Lonsdorf AS, et al.
  Single-cell transcriptomes of the human skin reveal age-related loss of
  fibroblast priming. Commun Biol 2020;3:188. doi:10.1038/s42003-020-0922-4
- Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample
  scoring of molecular phenotypes. BMC Bioinformatics 2018;19:404.
  doi:10.1186/s12859-018-2435-4  [singscore]
