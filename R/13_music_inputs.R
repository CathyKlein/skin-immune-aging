# R/13_music_inputs.R
# Build the two objects MuSiC 1.0.0 requires:
#   bulk.mtx : plain matrix, genes x samples
#   sc.sce   : SingleCellExperiment, genes x cells, with cell-type and donor
#              columns in colData (passed to music_prop as clusters/samples)
#
# Both are restricted to the 31,745 genes shared between the reference and
# GTEx, in the same order, with Ensembl IDs as row names.  The 542 reference
# genes that occupy two rows (old and new symbol for one gene) are summed;
# see docs/analysis_protocol.md, Amendment 3 addendum of 2026-10-21.
#
# All 651 bulk samples are retained.  QC_FAIL travels alongside as a label
# for sensitivity analysis S1; it is not used to filter here.
#
# Run with: Rscript R/13_music_inputs.R     (from the repository root)

t0 <- Sys.time()
library(data.table)
library(Matrix)
stopifnot(requireNamespace("SingleCellExperiment", quietly = TRUE))
library(SingleCellExperiment)

SHARED <- "data/processed/shared_genes.tsv"
GCT    <- "data/raw/gene_reads_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
REFDIR <- "data/processed/reference"
QCF    <- "results/tables/qc_flags.csv"
OUTDIR <- "data/processed/music"

step <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(
  difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

## ---- 1. the gene map ------------------------------------------------------
shared <- fread(SHARED, colClasses = list(character = c("gene_id", "gtex_name",
                                                        "symbol", "ref_rows")))
step("shared genes: ", nrow(shared),
     "  reference rows used: ", sum(shared$n_rows))
stopifnot(!anyDuplicated(shared$gene_id))

## ---- 2. bulk --------------------------------------------------------------
step("reading GTEx counts ...")
bulk <- fread(cmd = paste("zcat", GCT), skip = 2, showProgress = FALSE)
step("gct read: ", nrow(bulk), " x ", ncol(bulk))
stopifnot(all(c("Name", "Description") %in% names(bulk)))

idx <- match(shared$gtex_name, bulk$Name)
stopifnot(!anyNA(idx))

samp <- setdiff(names(bulk), c("Name", "Description"))
BULK <- as.matrix(bulk[idx, ..samp])
rownames(BULK) <- shared$gene_id
storage.mode(BULK) <- "double"
rm(bulk); gc()
step("bulk matrix: ", nrow(BULK), " x ", ncol(BULK))

## ---- 3. reference ---------------------------------------------------------
step("reading reference matrix (slow, no progress output) ...")
M <- readMM(gzfile(file.path(REFDIR, "matrix.mtx.gz")))
M <- as(M, "CsparseMatrix")
genes <- fread(file.path(REFDIR, "genes.tsv"))
meta  <- fread(file.path(REFDIR, "cell_metadata.csv"))
step("reference matrix: ", nrow(M), " x ", ncol(M),
     "  nonzeros: ", format(length(M@x), big.mark = ","))
stopifnot(nrow(M) == nrow(genes), ncol(M) == nrow(meta))

# aggregation matrix A: one row per final gene, 1 in each contributing column
rr <- strsplit(shared$ref_rows, ",", fixed = TRUE)
j  <- as.integer(unlist(rr)) + 1L            # python 0-based -> R 1-based
i  <- rep.int(seq_len(nrow(shared)), lengths(rr))
stopifnot(max(j) <= nrow(M), !anyDuplicated(j))

A <- sparseMatrix(i = i, j = j, x = 1,
                  dims = c(nrow(shared), nrow(M)))
REF <- A %*% M
rownames(REF) <- shared$gene_id
colnames(REF) <- meta$cell
step("reference after summing: ", nrow(REF), " x ", ncol(REF))

## ---- 4. checks ------------------------------------------------------------
cat("\n--- checks ---\n")
cat("rownames identical            : ",
    identical(rownames(BULK), rownames(REF)), "\n")

tot_before <- sum(M[j, , drop = FALSE])
tot_after  <- sum(REF)
cat("total counts before summing   : ", format(tot_before, big.mark = ","), "\n")
cat("total counts after summing    : ", format(tot_after,  big.mark = ","), "\n")
cat("totals match                  : ", isTRUE(all.equal(tot_before, tot_after)), "\n")

multi <- which(shared$n_rows > 1)
ok <- vapply(multi[seq_len(min(50, length(multi)))], function(k) {
  rows <- as.integer(strsplit(shared$ref_rows[k], ",", fixed = TRUE)[[1]]) + 1L
  isTRUE(all.equal(sum(REF[k, ]), sum(M[rows, , drop = FALSE])))
}, logical(1))
cat("multi-row genes              : ", length(multi), "\n")
cat("first ", length(ok), " verified row by row : ", all(ok), "\n", sep = "")

cat("negative or NA in bulk        : ",
    any(is.na(BULK)) || any(BULK < 0), "\n")
cat("negative or NA in reference   : ",
    any(is.na(REF@x)) || any(REF@x < 0), "\n")

rm(M, A); gc()

stopifnot(identical(rownames(BULK), rownames(REF)))
stopifnot(isTRUE(all.equal(tot_before, tot_after)))
stopifnot(all(ok))

## ---- 5. cell annotation ---------------------------------------------------
stopifnot(all(c("cell", "group", "donor") %in% names(meta)))
cd <- DataFrame(cell  = meta$cell,
                group = factor(meta$group),
                donor = factor(meta$donor),
                compartment = factor(meta$compartment),
                row.names = meta$cell)

sce <- SingleCellExperiment(assays = list(counts = REF), colData = cd)

cat("\ncells per group\n")
print(table(cd$group))
cat("\ndonors per group\n")
print(tapply(cd$donor, cd$group, function(x) length(unique(x))))

## ---- 6. sample annotation -------------------------------------------------
qc <- fread(QCF)
m  <- match(colnames(BULK), qc$SAMPID)
cat("\nbulk samples matched to qc_flags : ", sum(!is.na(m)), " of ", ncol(BULK), "\n")
stopifnot(!anyNA(m))
sinfo <- data.table(SAMPID    = colnames(BULK),
                    QC_FAIL   = qc$QC_FAIL[m],
                    QC_REASON = qc$QC_REASON[m])
cat("flagged samples retained         : ", sum(sinfo$QC_FAIL), "\n")

## ---- 7. write -------------------------------------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
saveRDS(BULK,  file.path(OUTDIR, "bulk_counts.rds"))
saveRDS(sce,   file.path(OUTDIR, "reference_sce.rds"))
saveRDS(sinfo, file.path(OUTDIR, "bulk_sample_info.rds"))

cat("\n")
for (f in c("bulk_counts.rds", "reference_sce.rds", "bulk_sample_info.rds"))
  cat(sprintf("%-24s %8.1f MB\n", f,
              file.size(file.path(OUTDIR, f)) / 1e6))
step("done")
