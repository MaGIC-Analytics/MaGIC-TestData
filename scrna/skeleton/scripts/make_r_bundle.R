# Write the synthetic bundle PRJ042.mock_r_anndata (manifest schema 1.1).
#
# Usage: Rscript make_r_bundle.R <bundles directory>
#
# Runs in the R tier image (anndataR, jsonlite; no Python). Reads the AnnData checkpoint of
# <bundles directory>/PRJ042.mock_py_gpu/ with anndataR and writes
# <bundles directory>/PRJ042.mock_r_anndata/ with:
#   tables/PRJ042.cluster_means.tsv  mean count of every gene in every cluster
#   manifest.json                    module mock_r_anndata, one artifact, status ok
# Every value is derived from the synthetic checkpoint. Repeated runs give the same files.

args <- commandArgs(trailingOnly = TRUE)
bundles <- args[1]
src <- file.path(bundles, "PRJ042.mock_py_gpu")
out <- file.path(bundles, "PRJ042.mock_r_anndata")
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)

src_manifest <- jsonlite::fromJSON(file.path(src, "manifest.json"), simplifyVector = FALSE)
checkpoint <- Filter(function(a) a$kind == "checkpoint", src_manifest$artifacts)[[1]]$path
adata <- anndataR::read_h5ad(file.path(src, checkpoint), as = "InMemoryAnnData")

counts <- as.matrix(adata$X)
cluster <- adata$obs$cluster
genes <- adata$var_names
rows <- list()
for (cl in levels(cluster)) {
  m <- colMeans(counts[cluster == cl, , drop = FALSE])
  rows[[cl]] <- data.frame(cluster = cl, gene = genes, mean_count = sprintf("%.4f", m))
}
means <- do.call(rbind, rows)
write.table(means, file.path(out, "tables", "PRJ042.cluster_means.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

manifest <- list(
  schema_version = "1.1",
  module = "mock_r_anndata",
  analysis_id = "PRJ042",
  status = "ok",
  status_reason = NULL,
  params = list(source_module = "mock_py_gpu"),
  artifacts = list(list(
    id = "mock_r_anndata.cluster_means", type = "table", format = "tsv",
    path = "tables/PRJ042.cluster_means.tsv", section = "single_cell", kind = "cluster_means",
    contrast_id = NULL, title = "Mean count per gene and cluster",
    caption = "Read from the AnnData checkpoint of the Python stage with anndataR."
  )),
  metrics = list(n_cells = adata$n_obs(), n_genes = adata$n_vars()),
  warnings = I(character(0))
)
writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", pretty = 2, digits = NA),
           file.path(out, "manifest.json"))
