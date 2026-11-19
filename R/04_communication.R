cellchat_groups <- function(object, groups = c("reference", "case")) {
  need("CellChat")
  labels <- sort(unique(as.character(object$clusters)))
  objects <- lapply(groups, function(group) {
    obj <- select_cells(object, "group", group)
    meta <- data.frame(labels = factor(obj$clusters), row.names = colnames(obj))
    cc <- CellChat::createCellChat(matrix_layer(obj, layer = "data"), meta = meta,
                                   group.by = "labels")
    cc@DB <- CellChat::CellChatDB.human
    cc <- CellChat::subsetData(cc)
    cc <- CellChat::identifyOverExpressedGenes(cc)
    cc <- CellChat::identifyOverExpressedInteractions(cc)
    cc <- CellChat::computeCommunProb(cc)
    cc <- CellChat::filterCommunication(cc, min.cells = 10)
    cc <- CellChat::computeCommunProbPathway(cc)
    cc <- CellChat::aggregateNet(cc)
    CellChat::liftCellChat(cc, labels)
  })
  names(objects) <- groups
  list(groups = objects, merged = CellChat::mergeCellChat(objects, add.names = groups))
}

ligand_activities <- function(object, sender_clusters, receiver_clusters, de,
                              ligand_target, lr_network, ligand = character()) {
  need(c("nichenetr", "Matrix"))
  require_fields(de, c("gene", "padj", "log2FoldChange"))
  require_fields(lr_network, c("from", "to"))
  expressed <- function(obj) {
    counts <- matrix_layer(obj)
    rownames(counts)[Matrix::rowSums(counts > 0) > ncol(counts) * 0.1]
  }
  sender <- expressed(select_cells(object, "clusters", sender_clusters))
  background <- intersect(expressed(select_cells(object, "clusters", receiver_clusters)),
                          rownames(ligand_target))
  interest <- intersect(de$gene[!is.na(de$padj) & de$padj < 0.05 &
                                abs(de$log2FoldChange) > 1], background)
  candidates <- unique(lr_network$from[lr_network$from %in% sender &
                                        lr_network$to %in% background])
  candidates <- intersect(candidates, colnames(ligand_target))
  if (!length(interest) || !length(candidates)) stop("No eligible targets or ligands.")
  activity <- nichenetr::predict_ligand_activities(geneset = interest,
    background_expressed_genes = background, ligand_target_matrix = ligand_target,
    potential_ligands = candidates)
  activity <- activity[order(activity$pearson, decreasing = TRUE), , drop = FALSE]
  links <- if (length(ligand)) nichenetr::get_weighted_ligand_target_links(
    ligand = ligand, geneset = interest, ligand_target_matrix = ligand_target, n = 250) else NULL
  list(activities = activity, target_links = links, background = background, targets = interest)
}

communication_difference <- function(cellchat, reference, case) {
  tables <- lapply(cellchat$groups[c(reference, case)], CellChat::subsetCommunication)
  keys <- c("source", "target", "interaction_name")
  merged <- merge(tables[[1]][, c(keys, "prob")], tables[[2]][, c(keys, "prob")],
                  by = keys, all = TRUE, suffixes = c("_reference", "_case"))
  merged$prob_reference[is.na(merged$prob_reference)] <- 0
  merged$prob_case[is.na(merged$prob_case)] <- 0
  merged$difference <- merged$prob_case - merged$prob_reference
  merged
}
