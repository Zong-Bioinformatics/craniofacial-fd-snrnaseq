need <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  invisible(lapply(packages, function(x) suppressPackageStartupMessages(
    library(x, character.only = TRUE))))
}

require_fields <- function(x, fields) {
  absent <- setdiff(fields, colnames(x))
  if (length(absent)) stop("Missing columns: ", paste(absent, collapse = ", "))
  invisible(x)
}

read_table <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)

write_table <- function(x, path, row_names = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = row_names)
}

save_result <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, path)
  invisible(x)
}

matrix_layer <- function(object, assay = "RNA", layer = "counts") {
  need("Seurat")
  if (!assay %in% Seurat::Assays(object)) stop("Missing assay: ", assay)
  available <- SeuratObject::Layers(object[[assay]], search = NA)
  if (!layer %in% available) stop("Missing joined layer: ", layer, "; join layers first.")
  SeuratObject::LayerData(object, assay = assay, layer = layer)
}

select_cells <- function(object, column, values) {
  require_fields(object[[]], column)
  cells <- colnames(object)[as.character(object[[]][[column]]) %in% values]
  if (!length(cells)) stop("No cells match the requested selection.")
  subset(object, cells = cells)
}

annotate <- function(object, annotation) {
  require_fields(annotation, c("cluster", "label", "celltype"))
  if (anyDuplicated(annotation$cluster)) stop("Duplicated annotation cluster IDs.")
  idx <- match(as.character(object$seurat_clusters), as.character(annotation$cluster))
  if (anyNA(idx)) stop("Annotation table does not cover all clusters.")
  object$clusters <- annotation$label[idx]
  object$celltype <- annotation$celltype[idx]
  SeuratObject::Idents(object) <- "clusters"
  object
}

aggregate_samples <- function(object, cells = colnames(object), assay = "raw_counts") {
  need(c("Seurat", "Matrix"))
  require_fields(object[[]], c("sample", "group"))
  if (!length(cells) || any(!cells %in% colnames(object))) stop("Invalid cell selection.")
  meta <- object[[]][cells, c("sample", "group"), drop = FALSE]
  if (anyNA(meta) || any(!nzchar(as.character(meta$sample)))) stop("Incomplete sample metadata.")
  info <- unique(meta)
  if (anyDuplicated(info$sample)) stop("Each sample must belong to exactly one group.")
  by_sample <- split(cells, meta$sample, drop = TRUE)
  counts <- matrix_layer(object, assay = assay)[, cells, drop = FALSE]
  mat <- do.call(cbind, lapply(by_sample, function(ids)
    Matrix::rowSums(counts[, ids, drop = FALSE])))
  rownames(mat) <- rownames(counts)
  colnames(mat) <- names(by_sample)
  rownames(info) <- info$sample
  info <- info[colnames(mat), , drop = FALSE]
  list(counts = mat, samples = info,
       n_cells = vapply(by_sample, length, integer(1)))
}

validate_groups <- function(info, groups) {
  if (length(groups) != 2L || anyDuplicated(groups)) stop("Provide reference and case groups.")
  if (!setequal(unique(as.character(info$group)), groups)) stop("Unexpected group labels.")
  info$group <- factor(info$group, levels = groups)
  if (any(table(info$group) < 2L)) stop("At least two biological samples per group are required.")
  info
}

read_gene_sets <- function(path, min_size = 10, max_size = 500) {
  need("clusterProfiler")
  tab <- clusterProfiler::read.gmt(path)
  sets <- lapply(split(tab$gene, tab$term), unique)
  sizes <- lengths(sets)
  sets[sizes >= min_size & sizes <= max_size]
}

read_result <- function(path) {
  if (tolower(tools::file_ext(path)) == "rds") readRDS(path) else
    read.csv(path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
}
