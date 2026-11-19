preprocess_samples <- function(manifest, seed = 123, pcs = 1:20) {
  need(c("Seurat", "Matrix", "celda", "SingleCellExperiment", "DoubletFinder"))
  require_fields(manifest, c("sample", "group", "matrix_dir", "min_features",
    "max_features", "min_counts", "max_counts", "max_mt", "doublet_rate"))
  if (anyDuplicated(manifest$sample)) stop("Sample IDs must be unique.")
  objects <- vector("list", nrow(manifest))
  qc <- vector("list", nrow(manifest))
  for (i in seq_len(nrow(manifest))) {
    set.seed(seed + i - 1L)
    s <- manifest[i, ]
    counts <- Seurat::Read10X(s$matrix_dir)
    if (is.list(counts)) counts <- counts[["Gene Expression"]]
    obj <- Seurat::CreateSeuratObject(counts, project = s$sample,
                                     min.cells = 3, min.features = 200)
    obj$sample <- s$sample
    obj$group <- s$group
    obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = "^MT-")
    meta <- obj[[]]
    cells <- rownames(meta)[meta$nFeature_RNA > s$min_features &
      meta$nFeature_RNA < s$max_features & meta$nCount_RNA > s$min_counts &
      meta$nCount_RNA < s$max_counts & meta$percent.mt < s$max_mt]
    obj <- subset(obj, cells = cells)
    raw <- matrix_layer(obj)
    sce <- celda::decontX(Seurat::as.SingleCellExperiment(obj))
    contamination <- SingleCellExperiment::colData(sce)$decontX_contamination
    obj[["raw_counts"]] <- Seurat::CreateAssayObject(counts = raw)
    obj <- SeuratObject::SetAssayData(obj, assay = "RNA", layer = "counts",
                                     new.data = celda::decontXcounts(sce))
    obj$decontX_contamination <- contamination
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    obj <- Seurat::RunPCA(obj, verbose = FALSE)
    sweep <- DoubletFinder::paramSweep(obj, PCs = pcs, sct = FALSE)
    stats <- DoubletFinder::summarizeSweep(sweep)
    pk <- DoubletFinder::find.pK(stats)
    best <- as.numeric(as.character(pk$pK[which.max(pk$BCmetric)]))
    obj <- DoubletFinder::doubletFinder(obj, PCs = pcs, pN = 0.25, pK = best,
      nExp = round(s$doublet_rate * ncol(obj)), reuse.pANN = NULL, sct = FALSE)
    column <- grep("^DF.classifications", colnames(obj[[]]), value = TRUE)
    if (length(column) != 1L) stop("Ambiguous DoubletFinder classifications.")
    qc[[i]] <- data.frame(sample = s$sample, cell = colnames(obj), obj[[]][,
      c("nFeature_RNA", "nCount_RNA", "percent.mt", "decontX_contamination"), drop = FALSE],
      classification = obj[[]][[column]], check.names = FALSE)
    obj <- subset(obj, cells = colnames(obj)[obj[[]][[column]] == "Singlet"])
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::CellCycleScoring(obj, s.features = Seurat::cc.genes$s.genes,
                                   g2m.features = Seurat::cc.genes$g2m.genes)
    objects[[i]] <- obj
  }
  names(objects) <- manifest$sample
  obj <- if (length(objects) == 1L) objects[[1]] else
    merge(objects[[1]], y = objects[-1], add.cell.ids = names(objects))
  obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  list(object = obj, qc = do.call(rbind, qc))
}

cluster_object <- function(object, dims = 1:10, resolution = 0.3,
                           normalize = FALSE, seed = 123) {
  need(c("Seurat", "harmony"))
  set.seed(seed)
  SeuratObject::DefaultAssay(object) <- "RNA"
  if (normalize) object <- Seurat::NormalizeData(object, verbose = FALSE)
  object <- Seurat::FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)
  object <- Seurat::ScaleData(object, vars.to.regress = c("S.Score", "G2M.Score"),
                              features = SeuratObject::VariableFeatures(object))
  object <- Seurat::RunPCA(object, features = SeuratObject::VariableFeatures(object), npcs = 50)
  object <- harmony::RunHarmony(object, group.by.vars = "sample", reduction.use = "pca",
    dims.use = 1:20, reduction.save = "harmony", theta = 1, plot_convergence = FALSE)
  object <- Seurat::FindNeighbors(object, reduction = "harmony", dims = dims)
  object <- Seurat::FindClusters(object, resolution = resolution, random.seed = seed)
  Seurat::RunUMAP(object, reduction = "harmony", dims = dims, seed.use = seed)
}

cluster_markers <- function(object, top_n = 200) {
  need("Seurat")
  markers <- Seurat::FindAllMarkers(object, only.pos = TRUE)
  top <- do.call(rbind, lapply(split(markers, markers$cluster), function(x)
    head(x[order(x$avg_log2FC, decreasing = TRUE), , drop = FALSE], top_n)))
  list(all = markers, top = top)
}

composition <- function(object, column = "clusters") {
  need("speckle")
  meta <- object[[]]
  require_fields(meta, c(column, "sample", "group"))
  info <- unique(meta[, c("sample", "group")])
  if (anyNA(info) || anyDuplicated(info$sample)) stop("Invalid sample/group metadata.")
  tab <- as.data.frame(table(sample = meta$sample, label = meta[[column]]))
  tab$proportion <- tab$Freq / ave(tab$Freq, tab$sample, FUN = sum)
  tab$group <- info$group[match(tab$sample, info$sample)]
  test <- speckle::propeller(clusters = meta[[column]], sample = meta$sample,
                            group = meta$group, transform = "asin")
  list(proportions = tab, test = test)
}

cell_cycle_summary <- function(object) {
  meta <- object[[]]
  require_fields(meta, c("sample", "group", "clusters", "Phase", "S.Score", "G2M.Score"))
  meta$proliferating <- as.integer(meta$Phase %in% c("S", "G2M"))
  meta$proliferation_score <- meta$S.Score + meta$G2M.Score
  aggregate(cbind(proliferating, proliferation_score) ~ sample + group + clusters,
            data = meta, FUN = mean)
}
