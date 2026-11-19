attach_predictions <- function(object, predictions) {
  if (anyDuplicated(rownames(predictions)) || !all(colnames(object) %in% rownames(predictions)))
    stop("Prediction rows must uniquely cover the query cell barcodes.")
  SeuratObject::AddMetaData(object, predictions[colnames(object), , drop = FALSE])
}

prediction_proportions <- function(object, label_column = "predicted_scArches_id",
                                   score_column = "prediction_score_max", cutoff = 0.5) {
  meta <- object[[]]
  require_fields(meta, c("sample", label_column, score_column))
  meta <- meta[!is.na(meta[[score_column]]) & meta[[score_column]] > cutoff, , drop = FALSE]
  tab <- as.data.frame(table(sample = meta$sample, label = meta[[label_column]]))
  tab$proportion <- tab$Freq / ave(tab$Freq, tab$sample, FUN = sum)
  tab
}

sample_expression <- function(objects, gene) {
  if (length(gene) != 1L || !nzchar(gene)) stop("Provide one gene.")
  sapply(objects, function(obj) {
    expr <- matrix_layer(obj, layer = "data")
    if (!gene %in% rownames(expr)) stop("Requested gene is absent from a cohort.")
    mean(expr[gene, ])
  })
}

age_regression <- function(expression, metadata) {
  require_fields(metadata, c("sample", "age", "site_group"))
  if (anyDuplicated(metadata$sample) || any(!metadata$sample %in% names(expression)))
    stop("Sample metadata must match the expression vector.")
  dat <- metadata
  dat$expression <- as.numeric(expression[dat$sample])
  if (anyNA(dat[, c("age", "expression", "site_group")])) stop("Incomplete regression inputs.")
  if (!is.numeric(dat$age)) stop("Age must be numeric.")
  craniofacial <- dat[dat$site_group == "Craniofacial", , drop = FALSE]
  if (nrow(craniofacial) < 3L) stop("At least three craniofacial samples are required.")
  list(data = dat, all_sites = lm(expression ~ age, dat),
       craniofacial = lm(expression ~ age, craniofacial))
}

export_h5ad <- function(object, path, raw_x = FALSE) {
  need(c("zellkonverter", "SingleCellExperiment", "SummarizedExperiment"))
  SeuratObject::DefaultAssay(object) <- "RNA"
  sce <- Seurat::as.SingleCellExperiment(object, assay = "RNA")
  for (name in intersect(c("pca", "umap", "harmony"), names(object@reductions)))
    SingleCellExperiment::reducedDim(sce, paste0("X_", name)) <- SeuratObject::Embeddings(object, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  zellkonverter::writeH5AD(sce, path, X_name = if (raw_x) "counts" else "logcounts")
}
