# Write a tiny synthetic SingleR reference: a SummarizedExperiment with a "logcounts" assay
# and the colData columns "label.main" (three labels) and "label.fine" (six labels), saved
# with saveRDS.
#
# Usage: Rscript make_singler_reference.R OUTPUT_RDS
#
# Rows are gene IDs: the nine features of the placeholder reference in
# scrnaseq/pipeline/reference (PHG0001 to PHG0008 and the transgene PHTG0001), then 24
# synthetic marker genes PHS0001 to PHS0024. Columns are 24 synthetic reference profiles, four
# per fine label. Every value is drawn from one seeded stream (seed 42).

suppressPackageStartupMessages(library(SummarizedExperiment))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(42)

fine_to_main <- c(
  "Naive B cells" = "B cells",
  "Memory B cells" = "B cells",
  "Classical monocytes" = "Monocytes",
  "Non-classical monocytes" = "Monocytes",
  "CD4+ T cells" = "T cells",
  "CD8+ T cells" = "T cells"
)
fine <- names(fine_to_main)
main <- unique(unname(fine_to_main))
profiles_per_label <- 4

label_fine <- rep(fine, each = profiles_per_label)
label_main <- unname(fine_to_main[label_fine])

placeholder_genes <- c(sprintf("PHG%04d", 1:8), "PHTG0001")
synthetic_genes <- sprintf("PHS%04d", 1:24)
genes <- c(placeholder_genes, synthetic_genes)

n_genes <- length(genes)
n_cols <- length(label_fine)
logcounts <- matrix(rnorm(n_genes * n_cols, mean = 2, sd = 0.3), nrow = n_genes,
                    dimnames = list(genes, sprintf("ref%02d", seq_len(n_cols))))

# GENE1 to GENE6 (PHG0001 to PHG0006): one per fine label
for (i in seq_along(fine)) {
  cols <- label_fine == fine[i]
  logcounts[sprintf("PHG%04d", i), cols] <- logcounts[sprintf("PHG%04d", i), cols] + 3
}
# PHS0001 to PHS0018: three markers per fine label
for (i in seq_along(fine)) {
  rows <- synthetic_genes[(3 * i - 2):(3 * i)]
  cols <- label_fine == fine[i]
  logcounts[rows, cols] <- logcounts[rows, cols] + 4
}
# PHS0019 to PHS0024: two markers per main label
for (i in seq_along(main)) {
  rows <- synthetic_genes[18 + (2 * i - 1):(2 * i)]
  cols <- label_main == main[i]
  logcounts[rows, cols] <- logcounts[rows, cols] + 3
}
logcounts <- round(pmax(logcounts, 0), 3)

se <- SummarizedExperiment(
  assays = list(logcounts = logcounts),
  colData = DataFrame(label.main = label_main, label.fine = label_fine,
                      row.names = colnames(logcounts))
)
saveRDS(se, file = args[1])
cat(args[1], "\n")
