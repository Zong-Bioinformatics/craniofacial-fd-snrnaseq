pseudobulk_de <- function(object, cells = colnames(object), groups = c("reference", "case"),
                          assay = "raw_counts") {
  need("DESeq2")
  pb <- aggregate_samples(object, cells, assay)
  info <- validate_groups(pb$samples, groups)
  counts <- round(pb$counts)
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, info, design = ~ group)
  dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 2, ]
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  tab <- as.data.frame(DESeq2::results(dds, contrast = c("group", groups[2], groups[1])))
  tab$gene <- rownames(tab)
  list(results = tab, counts = counts, samples = info,
       normalized = DESeq2::counts(dds, normalized = TRUE))
}

go_markers <- function(markers, top_n = 200) {
  need(c("clusterProfiler", "org.Hs.eg.db"))
  lapply(split(markers, markers$cluster), function(x) {
    genes <- head(x$gene[order(x$avg_log2FC, decreasing = TRUE)], top_n)
    as.data.frame(clusterProfiler::enrichGO(gene = genes, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
      pvalueCutoff = 0.05, qvalueCutoff = 0.05))
  })
}

gsea_de <- function(de, rank_by = "stat", seed = 123) {
  need(c("clusterProfiler", "org.Hs.eg.db"))
  set.seed(seed)
  require_fields(de, c("gene", rank_by))
  ranked <- setNames(de[[rank_by]], de$gene)
  ranked <- ranked[is.finite(ranked) & !duplicated(names(ranked))]
  clusterProfiler::gseGO(geneList = sort(ranked, decreasing = TRUE),
    OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
    pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10,
    maxGSSize = 200, verbose = FALSE, scoreType = "std")
}

gsva_samples <- function(object, gene_sets, cells = colnames(object),
                         groups = c("reference", "case"), assay = "RNA") {
  need(c("GSVA", "edgeR", "limma"))
  pb <- aggregate_samples(object, cells, assay)
  info <- validate_groups(pb$samples, groups)
  expr <- edgeR::cpm(pb$counts, log = TRUE, prior.count = 1)
  scores <- GSVA::gsva(GSVA::gsvaParam(expr, gene_sets, kcdf = "Gaussian"))
  design <- model.matrix(~ group, info)
  fit <- limma::eBayes(limma::lmFit(scores, design))
  list(scores = scores, samples = info,
       results = limma::topTable(fit, coef = 2, number = Inf))
}

gsva_cells <- function(object, gene_sets) {
  need("GSVA")
  scores <- GSVA::gsva(GSVA::gsvaParam(matrix_layer(object, layer = "data"),
                                     gene_sets, kcdf = "none"))
  object[["GSVA"]] <- Seurat::CreateAssayObject(data = scores)
  object
}

ucell_scores <- function(object, gene_sets) {
  need(c("UCell", "BiocParallel"))
  UCell::AddModuleScore_UCell(object, features = gene_sets, name = "_UCell",
                             BPPARAM = BiocParallel::SerialParam())
}

compare_populations <- function(object, populations, gene_sets,
                                groups = c("reference", "case"), assay = "raw_counts") {
  if (!length(populations)) {
    types <- c("Mesenchymal progenitors", "Fibroblasts", "Osteoblasts")
    populations <- c(list(Total_stroma = colnames(object)), setNames(lapply(types,
      function(x) colnames(object)[object$celltype == x]), types))
    populations <- populations[lengths(populations) > 0]
  }
  lapply(populations, function(cells) {
    de <- pseudobulk_de(object, cells, groups, assay)
    list(de = de, gsea = gsea_de(de$results),
         gsva = gsva_samples(object, gene_sets, cells, groups))
  })
}
