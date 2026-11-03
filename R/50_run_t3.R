# R/50_run_t3.R  -  Amendment 9, secondary: tier T3 without B lineage.
# Runs R/47, R/48 and R/49 with exact, checked substitutions.
# Step 2 (GTEx) runs only if Step 1 (pseudobulk) passes.
run_variant <- function(file, reps, drop_line = NULL) {
  src <- paste(readLines(file), collapse = "\n")
  for (r in reps) {
    n <- lengths(regmatches(src, gregexpr(r[1], src, fixed = TRUE)))
    if (n != 1) stop(sprintf("%s: expected 1 match for [%s], found %d", file, r[1], n))
    src <- sub(r[1], r[2], src, fixed = TRUE)
  }
  if (!is.null(drop_line)) {
    ln <- strsplit(src, "\n", fixed = TRUE)[[1]]
    hit <- grepl(drop_line, ln, fixed = TRUE)
    if (sum(hit) != 1) stop(sprintf("%s: expected 1 line with [%s], found %d", file, drop_line, sum(hit)))
    src <- paste(ln[!hit], collapse = "\n")
  }
  cat("\n==================", file, "(T3) ==================\n")
  env <- new.env()
  eval(parse(text = src), envir = env)
  env
}

run_variant("R/47_music_inputs_t2.R", list(
  c('"data/processed/reference_t2"', '"data/processed/reference_t3"'),
  c('"data/processed/music_t2"',     '"data/processed/music_t3"')))

e48 <- run_variant("R/48_pseudobulk_validation.R", list(
  c('IN <- "data/processed/music_t2"; OUT <- "results/music_t2"',
    'IN <- "data/processed/music_t3"; OUT <- "results/music_t3"'),
  c('stopifnot(length(groups) == 14)', 'stopifnot(length(groups) == 13)'),
  c('"Interfollicular Epidermis" = .34,', '"Interfollicular Epidermis" = .355,'),
  c('"Mast cell" = .02, "B lineage" = .015)', '"Mast cell" = .02)'),
  c('"results/tables/48_pseudobulk_validation.csv"', '"results/tables/48_pseudobulk_validation_t3.csv"')))

if (!isTRUE(e48$verdict)) {
  cat("\nT3 Step 1 failed: GTEx not run (Amendment 9).\n")
} else {
  run_variant("R/49_gtex_t2.R", list(
    c('"data/processed/music_t2/reference_sce.rds"', '"data/processed/music_t3/reference_sce.rds"'),
    c('"data/processed/music_t2/markers.rds"',       '"data/processed/music_t3/markers.rds"'),
    c('OUT <- "results/music_t2"', 'OUT <- "results/music_t3"'),
    c('length(groups) == 14', 'length(groups) == 13'),
    c('imm <- c("T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell", "B lineage")',
      'imm <- c("T/NK lymphocyte", "Myeloid", "Langerhans cell", "Mast cell")'),
    c('"results/tables/music_t2_suprapubic_proportions.csv"', '"results/tables/music_t3_suprapubic_proportions.csv"'),
    c('"results/tables/49_gtex_t2_criteria.csv"', '"results/tables/49_gtex_t3_criteria.csv"')),
    drop_line = 'rho("B lineage"')
}
