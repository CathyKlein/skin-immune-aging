old <- readRDS("results/music/run_2026-10-23/music_fit.rds")
new <- readRDS("results/music/music_fit.rds")
for (k in c("Est.prop.weighted", "Est.prop.allgene")) {
  o <- old[[k]]; n <- new[[k]][rownames(o), colnames(o)]
  cat(sprintf("%-18s max abs difference: %.2e   identical: %s\n",
              k, max(abs(o - n)), isTRUE(all.equal(o, n))))
}
cat("R-squared identical:", isTRUE(all.equal(old$r.squared.full, new$r.squared.full)), "\n")
