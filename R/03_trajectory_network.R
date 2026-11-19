monocle_trajectory <- function(object, root_cells, close_loop = TRUE, seed = 123) {
  need(c("monocle3", "SeuratWrappers", "SummarizedExperiment"))
  if (!length(root_cells) || any(!root_cells %in% colnames(object)))
    stop("Provide root-cell barcodes present in the selected object.")
  set.seed(seed)
  cds <- SeuratWrappers::as.cell_data_set(object)
  cds <- monocle3::estimate_size_factors(cds)
  SummarizedExperiment::rowData(cds)$gene_short_name <- rownames(cds)
  SummarizedExperiment::colData(cds)$clusters <- as.character(SeuratObject::Idents(object))
  cds <- monocle3::cluster_cells(cds, random_seed = seed)
  cds <- monocle3::learn_graph(cds, use_partition = TRUE, close_loop = close_loop,
    learn_graph_control = list(minimal_branch_len = 10, geodesic_distance_ratio = 0.5))
  cds <- monocle3::order_cells(cds, root_cells = root_cells)
  list(cds = cds, pseudotime = monocle3::pseudotime(cds),
       graph_test = monocle3::graph_test(cds, neighbor_graph = "principal_graph", cores = 1))
}

slingshot_trajectory <- function(object, start_cluster, end_clusters, reduction = "UMAP") {
  need(c("slingshot", "SingleCellExperiment", "SummarizedExperiment"))
  sce <- Seurat::as.SingleCellExperiment(object)
  SummarizedExperiment::colData(sce)$ident <- SeuratObject::Idents(object)
  sce <- slingshot::slingshot(sce, clusterLabels = "ident", reducedDim = reduction,
                             start.clus = start_cluster, end.clus = end_clusters)
  list(sce = sce, pseudotime = slingshot::slingPseudotime(sce),
       weights = slingshot::slingCurveWeights(sce))
}

cytotrace_scores <- function(object, workers = 1) {
  need("CytoTRACE2")
  CytoTRACE2::cytotrace2(matrix_layer(object), is_seurat = FALSE,
                       species = "human", ncores = workers)
}

coexpression_network <- function(object, target_cluster, soft_power = 12,
                                 gene_pair = character(), tom_name = "network", seed = 123) {
  need(c("hdWGCNA", "WGCNA"))
  set.seed(seed)
  WGCNA::disableWGCNAThreads()
  SeuratObject::Idents(object) <- "clusters"
  object <- hdWGCNA::SetupForWGCNA(object, gene_select = "fraction", fraction = 0.05,
                                  wgcna_name = "network")
  object <- hdWGCNA::MetacellsByGroups(object, group.by = c("clusters", "sample"),
                                     k = 25, max_shared = 10, ident.group = "clusters")
  object <- hdWGCNA::NormalizeMetacells(object)
  object <- hdWGCNA::SetDatExpr(object, group_name = target_cluster, group.by = "clusters",
                               assay = "RNA", slot = "data")
  object <- hdWGCNA::TestSoftPowers(object, networkType = "signed")
  object <- hdWGCNA::ConstructNetwork(object, soft_power = soft_power,
    tom_name = basename(tom_name),
    tom_outdir = dirname(tom_name), overwrite_tom = FALSE)
  object <- hdWGCNA::ModuleEigengenes(object, group.by.vars = "sample")
  object <- hdWGCNA::ModuleConnectivity(object, group.by = "clusters", group_name = target_cluster)
  correlation <- NULL
  if (length(gene_pair)) {
    if (length(gene_pair) != 2L) stop("Provide exactly two genes for correlation.")
    meta <- hdWGCNA::GetMetacellObject(object)
    expr <- SeuratObject::FetchData(meta, vars = gene_pair)
    correlation <- stats::cor.test(expr[[1]], expr[[2]], method = "pearson")
  }
  list(object = object, modules = hdWGCNA::GetModules(object), correlation = correlation)
}
