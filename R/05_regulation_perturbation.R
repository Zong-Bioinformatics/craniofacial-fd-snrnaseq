regulon_analysis <- function(object, auc, ligand_tf, ligands,
                             groups = c("reference", "case"), top_n = 2000) {
  need("Seurat")
  if (anyDuplicated(rownames(auc)) || !all(colnames(object) %in% rownames(auc)))
    stop("AUC rows must uniquely cover the selected cell barcodes.")
  auc <- as.matrix(auc[colnames(object), , drop = FALSE])
  colnames(auc) <- gsub("\\(\\+\\)", "", colnames(auc))
  if (anyDuplicated(colnames(auc))) stop("Duplicated regulon names after suffix removal.")
  object[["AUC"]] <- Seurat::CreateAssayObject(data = t(auc))
  SeuratObject::DefaultAssay(object) <- "AUC"
  object$cluster_group <- paste(object$clusters, object$group, sep = "__")
  SeuratObject::Idents(object) <- "cluster_group"
  differential <- lapply(unique(object$clusters), function(label) {
    ids <- paste(label, groups, sep = "__")
    if (!all(ids %in% levels(SeuratObject::Idents(object)))) return(NULL)
    Seurat::FindMarkers(object, ident.1 = ids[2], ident.2 = ids[1],
                        logfc.threshold = 0.05, only.pos = TRUE)
  })
  names(differential) <- unique(object$clusters)
  active <- unique(unlist(lapply(differential, function(x)
    rownames(x)[!is.na(x$p_val_adj) & x$p_val_adj < 0.05])))
  if (any(!ligands %in% colnames(ligand_tf))) stop("Ligand absent from prior matrix.")
  candidates <- setNames(lapply(ligands, function(ligand) {
    weights <- ligand_tf[, ligand]
    intersect(active, names(head(sort(weights, decreasing = TRUE), top_n)))
  }), ligands)
  list(differential = differential, candidates = candidates,
       specificity = regulon_specificity(auc, object$clusters))
}

regulon_specificity <- function(auc, labels) {
  if (any(!is.finite(auc)) || any(auc < 0) || anyNA(labels)) stop("Invalid AUC or labels.")
  auc <- auc[, colSums(auc) > 0, drop = FALSE]
  prob <- sweep(auc, 2, colSums(auc), "/")
  entropy <- function(x) -sum(x[x > 0] * log2(x[x > 0]))
  labels <- as.character(labels)
  out <- do.call(cbind, lapply(unique(labels), function(label) {
    q <- as.numeric(labels == label)
    q <- q / sum(q)
    apply(prob, 2, function(p) {
      js <- entropy((p + q) / 2) - (entropy(p) + entropy(q)) / 2
      1 - sqrt(max(0, js))
    })
  }))
  colnames(out) <- unique(labels)
  rownames(out) <- colnames(prob)
  out
}

ligand_footprint <- function(object, ligand_target, ligand, seed = 123) {
  need("Seurat")
  if (length(ligand) != 1L || !ligand %in% colnames(ligand_target))
    stop("Provide a ligand present in the prior matrix.")
  targets <- names(head(sort(ligand_target[, ligand], decreasing = TRUE), 100))
  targets <- intersect(targets, rownames(object))
  if (!length(targets)) stop("No footprint genes found in the expression matrix.")
  object <- Seurat::AddModuleScore(object, features = list(targets),
                                  name = "ligand_score", seed = seed)
  setNames(object$ligand_score1, colnames(object))
}

mediation_analysis <- function(object, auc, fate_probabilities, footprint,
                               cluster, tf, lineage, seed = 123) {
  need("mediation")
  if (!tf %in% colnames(auc) || !lineage %in% colnames(fate_probabilities))
    stop("Requested mediator or fate lineage is absent.")
  ids <- colnames(object)[object$clusters == cluster]
  ids <- Reduce(intersect, list(ids, rownames(auc), rownames(fate_probabilities), names(footprint)))
  dat <- na.omit(data.frame(X = footprint[ids], M = auc[ids, tf],
                             Y = fate_probabilities[ids, lineage], row.names = ids))
  if (nrow(dat) < 4L || any(vapply(dat, stats::sd, numeric(1)) == 0))
    stop("Insufficient variation for mediation analysis.")
  set.seed(seed)
  # Exploratory cell-level associations; not patient-level causal inference.
  fit_m <- lm(M ~ X, data = dat)
  fit_y <- lm(Y ~ X + M, data = dat)
  result <- mediation::mediate(fit_m, fit_y, treat = "X", mediator = "M", boot = TRUE, sims = 500)
  list(result = result, input = dat)
}

virtual_knockout <- function(object, group, target_gene, retain_genes = character(),
                             workers = 1, seed = 2026) {
  need(c("Seurat", "scTenifoldKnk", "clusterProfiler", "org.Hs.eg.db"))
  if (length(target_gene) != 1L || !nzchar(target_gene)) stop("Provide a target gene.")
  obj <- select_cells(object, "group", group)
  obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
  counts <- matrix_layer(obj)
  if (!target_gene %in% rownames(counts)) stop("Target gene absent from counts.")
  genes <- intersect(unique(c(SeuratObject::VariableFeatures(obj), target_gene, retain_genes)),
                     rownames(counts))
  set.seed(seed)
  result <- scTenifoldKnk::scTenifoldKnk(countMatrix = counts[genes, , drop = FALSE],
    gKO = target_gene, qc = FALSE, nc_nNet = 10, nc_nCells = min(500, ncol(counts)), nCores = workers)
  diff <- result$diffRegulation
  symbols <- diff$gene[!is.na(diff$p.adj) & diff$p.adj < 0.05]
  enrichment <- if (length(symbols)) clusterProfiler::enrichGO(gene = symbols,
    OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
    pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2) else NULL
  list(perturbation = result, enrichment = enrichment)
}
