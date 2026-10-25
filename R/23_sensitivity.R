# R/23_sensitivity.R
# Sensitivity analyses S1-S4 (Amendments 4 and 5) and the 100-gene
# robustness check (Amendment 5).
#
#   S0  primary, all 651
#   S1  exclude the 22 QC-flagged samples
#   S2  restrict to DTHHRDY == 0
#   S3  add SMEXNCRT + SMRRNART + SMDPMPRT
#   S4  adjust for the interfollicular epidermis signature score
#
# Outcomes: the two primaries, mast cell (the only immune signature with a
# sex effect surviving BH), and melanocyte as a positive control. If
# melanocyte collapses under a sensitivity, that sensitivity is broken
# rather than the biology.
#
# Run with: Rscript R/23_sensitivity.R

suppressMessages(library(data.table))

OUTCOMES <- c("TOTAL_immune", "Langerhans cell", "Mast cell", "Melanocyte")
EPI      <- "Interfollicular Epidermis"

meta <- fread("data/processed/suprapubic_metadata.csv")
if ("SMAFRZE" %in% names(meta)) meta <- meta[SMAFRZE == "RNASEQ"]
cov3 <- c("SMEXNCRT", "SMRRNART", "SMDPMPRT")
stopifnot(all(cov3 %in% names(meta)))

prep <- function(path) {
  S <- fread(path)
  keep <- intersect(c("SAMPID","AGE","SEX","DTHHRDY","SMTSISCH","SMRIN", cov3),
                    names(meta))
  d <- merge(S, meta[, ..keep], by = "SAMPID", all.x = TRUE)
  stopifnot(nrow(d) == nrow(S))
  d[, AGE_MID := {
    p <- tstrsplit(as.character(AGE), "-", fixed = TRUE)
    (as.numeric(p[[1]]) + as.numeric(p[[2]])) / 2
  }]
  d[, SEXF  := factor(tolower(trimws(SEX)), levels = c("female","male"))]
  d[, HARDY := factor(DTHHRDY)]
  stopifnot(sum(d$SEXF == "female") == 206, sum(d$SEXF == "male") == 445)
  d[]
}

fit <- function(d, outcome, extra = "", drop_hardy = FALSE) {
  d <- copy(d)
  d[, Y   := as.numeric(scale(d[[outcome]]))]
  d[, EPI := as.numeric(scale(d[[EPI]]))]
  base <- if (drop_hardy) "Y ~ AGE_MID * SEXF + SMTSISCH + SMRIN" else
          "Y ~ AGE_MID * SEXF + HARDY + SMTSISCH + SMRIN"
  m1 <- lm(as.formula(paste0(base, extra)), data = d)
  m0 <- lm(as.formula(paste0(sub("\\*", "+", base), extra)), data = d)
  s0 <- summary(m0)$coefficients
  s1 <- summary(m1)$coefficients
  data.table(n = length(m0$residuals),
             age = s0["AGE_MID",1]*10, p_age = s0["AGE_MID",4],
             sex = s0["SEXFmale",1],  p_sex = s0["SEXFmale",4],
             p_int = s1["AGE_MID:SEXFmale",4])
}

run_set <- function(path, label) {
  d <- prep(path)
  cat("\n", strrep("=", 76), "\n", label, "\n", strrep("=", 76), "\n", sep = "")
  out <- list()
  for (k in OUTCOMES) {
    cat(sprintf("\n%s\n", k))
    cat(sprintf("  %-4s %5s %9s %9s %9s %9s %9s\n",
                "", "n", "age/dec", "p(age)", "sex M-F", "p(sex)", "p(int)"))
    specs <- list(
      S0 = list(d, "", FALSE),
      S1 = list(d[QC_FAIL == FALSE], "", FALSE),
      S2 = list(d[DTHHRDY == 0], "", TRUE),
      S3 = list(d, paste0(" + ", paste(cov3, collapse = " + ")), FALSE),
      S4 = list(d, " + EPI", FALSE)
    )
    for (s in names(specs)) {
      dd <- specs[[s]][[1]]; ex <- specs[[s]][[2]]; dh <- specs[[s]][[3]]
      r <- fit(dd, k, ex, dh)
      cat(sprintf("  %-4s %5d %+9.3f %9.3g %+9.3f %9.3g %9.3g\n",
                  s, r$n, r$age, r$p_age, r$sex, r$p_sex, r$p_int))
      out[[length(out)+1]] <- cbind(data.table(geneset = label,
                                               outcome = k, analysis = s), r)
    }
  }
  rbindlist(out)
}

a <- run_set("results/tables/signature_scores_50.csv",  "50-gene scores")
b <- run_set("results/tables/signature_scores_100.csv", "100-gene scores")

res <- rbind(a, b)
fwrite(res, "results/tables/sensitivity_analyses.csv")

cat("\n", strrep("=", 76), "\n", sep = "")
cat("mast cell sex effect across every specification\n")
print(res[outcome == "Mast cell",
          .(geneset, analysis, n, sex = round(sex, 3),
            p_sex = signif(p_sex, 3))])

cat("\nmelanocyte age effect across every specification (control)\n")
print(res[outcome == "Melanocyte",
          .(geneset, analysis, n, age = round(age, 3),
            p_age = signif(p_age, 3))])

cat("\nwritten: results/tables/sensitivity_analyses.csv\n")
