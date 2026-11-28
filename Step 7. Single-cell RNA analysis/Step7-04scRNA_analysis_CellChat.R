#@author: Li Na, SCU, SKLB

# NOTE: The code below uses DEM as an example.
# DEM data
# load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
# AD data (subset)
# load("./03_snRNA_qc/DEM/seurat_ad.Rdata")
# MDD data
# load("./03_snRNA_qc/MDD/final_seurat_mdd.Rdata")
# DEM: Exclude Ependymal cell; MDD: Exclude Mixed/Unknown

# ============================================================
# CellChat: Control vs DEM
# ============================================================
set.seed(123)

library(CellChat)
data(CellChatDB.human)
future::plan("multicore", workers = 6)
group.ctrl <- "Control"
group.case <- "DEM"
outdir <- "./06_snRNA_CellChat/DEM"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Read the Seurat data
# ============================================================
load(file = "./03_snRNA_qc/DEM/seurat_dem.Rdata")
seurat_obj <- seu.obj
DefaultAssay(seurat_obj)
table(seurat_obj$diagnosis)
table(seurat_obj$celltype_short, seurat_obj$diagnosis)
Layers(seurat_obj[["RNA"]])
DefaultAssay(seurat_obj) <- "RNA"
meta <- seurat_obj@meta.data
meta <- meta[meta$celltype_short != "Epend", , drop = FALSE]
meta$labels <- factor(meta$celltype_short)
meta$labels <- factor(meta$labels, levels = c("Oligo","Astro","OPC","Micro","ExN","InN","Endo"))
meta$diagnosis <- as.character(meta$diagnosis)
meta$samples <- factor(meta$sample)

data.input <- GetAssayData(
  seurat_obj,
  assay = "RNA",
  layer = "data"
)
data.input <- data.input[, rownames(meta), drop = FALSE]
min.cells <- 10
table(meta$labels, meta$diagnosis)

# ============================================================
# 2. Create CellChat objects for Control and DEM respectively
# ============================================================

cells.ctrl <- rownames(meta)[meta$diagnosis == group.ctrl]
cells.dem <- rownames(meta)[meta$diagnosis == group.case]

cellchat_ctrl <- createCellChat(
  object = data.input[, cells.ctrl, drop = FALSE],
  meta = droplevels(meta[cells.ctrl, , drop = FALSE]),
  group.by = "labels"
)

cellchat_dem <- createCellChat(
  object = data.input[, cells.dem, drop = FALSE],
  meta = droplevels(meta[cells.dem, , drop = FALSE]),
  group.by = "labels"
)

rm(data.input)
gc()


# ============================================================
# 3. CellChat Communication Probability Calculation
# ============================================================

run_cellchat <- function(cellchat) {
  
  cellchat@DB <- CellChatDB.human
  
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  cellchat <- computeCommunProb(
    cellchat,
    type = "triMean",
    population.size = FALSE,
    nboot = 100,
    seed.use = 123
  )
  
  cellchat <- filterCommunication(cellchat, min.cells = min.cells)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  
  return(cellchat)
}

# Control
cellchat_ctrl <- run_cellchat(cellchat_ctrl)
saveRDS(cellchat_ctrl, file.path(outdir, "cellchat_Control.rds"))

# DEM
cellchat_dem <- run_cellchat(cellchat_dem)
saveRDS(cellchat_dem, file.path(outdir, "cellchat_DEM.rds"))


# ============================================================
# 4. Merge Control and DEM
# ============================================================

object.list <- list(Control = cellchat_ctrl, DEM = cellchat_dem)

cellchat_merged <- mergeCellChat(
  object.list,
  add.names = names(object.list)
)

saveRDS(cellchat_merged, file.path(outdir, "cellchat_merged.rds"))


# ============================================================
# 5. Compare the number and intensity of communications
# ============================================================

p1 <- compareInteractions(cellchat_merged, show.legend = FALSE)
p2 <- compareInteractions(cellchat_merged, show.legend = FALSE, measure = "weight")

p <- p1 + p2
print(p)
ggsave(file.path(outdir, "01_Overall_communication.pdf"), p, width = 9, height = 4)


# ============================================================
# 6. The overall communication networks
# ============================================================

max.count <- max(sapply(object.list, function(x) max(x@net$count)))
max.weight <- max(sapply(object.list, function(x) max(x@net$weight)))

pdf(file.path(outdir, "02_Overall_network_circle.pdf"), width = 13, height = 12)
par(mfrow = c(2, 2), xpd = TRUE)

for (nm in names(object.list)) {
  netVisual_circle(object.list[[nm]]@net$count, weight.scale = TRUE,
                   edge.weight.max = max.count, edge.width.max = 10,
                   title.name = paste(nm, "- Number"))
}

for (nm in names(object.list)) {
  netVisual_circle(object.list[[nm]]@net$weight, weight.scale = TRUE,
                   edge.weight.max = max.weight, edge.width.max = 10,
                   title.name = paste(nm, "- Weight"))
}

dev.off()


# ============================================================
# 7. Difference in Communication Network between DEM and Control
# ============================================================

pdf(file.path(outdir, "03_Differential_network.pdf"), width = 13, height = 6)
par(mfrow = c(1, 2), xpd = TRUE)

netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, measure = "count")
netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, measure = "weight")

dev.off()


# ============================================================
# 8. Differential communication heatmap
# ============================================================

ht1 <- netVisual_heatmap(cellchat_merged, measure = "count")
ht2 <- netVisual_heatmap(cellchat_merged, measure = "weight")

pdf(file.path(outdir, "04_Differential_heatmap.pdf"), width = 13, height = 7)
ComplexHeatmap::draw(ht1 + ht2, ht_gap = grid::unit(6, "mm"))
dev.off()


# ============================================================
# 9. Outgoing / Incoming Communication role
# ============================================================

num.link <- sapply(object.list, function(x) {
  rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
})

weight.MinMax <- range(num.link)

p1 <- netAnalysis_signalingRole_scatter(
  cellchat_ctrl, title = "Control", weight.MinMax = weight.MinMax
)

p2 <- netAnalysis_signalingRole_scatter(
  cellchat_dem, title = "DEM", weight.MinMax = weight.MinMax
)

p <- p1 + p2
print(p)
ggsave(file.path(outdir, "05_Signaling_role_scatter.pdf"), p, width = 12, height = 6)


# ============================================================
# 10. Outgoing / Incoming Signal pathway heatmap
# ============================================================

pathway.union <- union(cellchat_ctrl@netP$pathways, cellchat_dem@netP$pathways)
heat.height <- max(8, length(pathway.union) * 0.22)

for (pattern.use in c("outgoing", "incoming")) {
  
  ht1 <- netAnalysis_signalingRole_heatmap(
    cellchat_ctrl, pattern = pattern.use, signaling = pathway.union,
    title = "Control", width = 5, height = heat.height, font.size = 8
  )
  
  ht2 <- netAnalysis_signalingRole_heatmap(
    cellchat_dem, pattern = pattern.use, signaling = pathway.union,
    title = "DEM", width = 5, height = heat.height, font.size = 8
  )
  
  pdf(file.path(outdir, paste0("06_Signaling_role_", pattern.use, ".pdf")),
      width = 14, height = heat.height + 2)
  ComplexHeatmap::draw(ht1 + ht2, ht_gap = grid::unit(6, "mm"))
  dev.off()
}


# ============================================================
# 11. Comparison of all signal pathways Information flow
# ============================================================

p1 <- rankNet(
  cellchat_merged, mode = "comparison", measure = "weight",
  stacked = TRUE, do.stat = FALSE, show.raw = TRUE
)

p2 <- rankNet(
  cellchat_merged, mode = "comparison", measure = "weight",
  stacked = FALSE, do.stat = FALSE, show.raw = TRUE
)

p <- p1 + p2
print(p)
ggsave(file.path(outdir, "07_Pathway_information_flow.pdf"), p, width = 15, height = 8)


# ============================================================
# 12. Export all signal pathway communication intensities
# ============================================================

flow.ctrl <- apply(cellchat_ctrl@netP$prob, 3, sum)
flow.dem <- apply(cellchat_dem@netP$prob, 3, sum)

pathways <- union(names(flow.ctrl), names(flow.dem))

pathway_df <- data.frame(
  pathway = pathways,
  Control = as.numeric(flow.ctrl[pathways]),
  DEM = as.numeric(flow.dem[pathways])
)

pathway_df$detected_Control <- pathway_df$pathway %in% names(flow.ctrl)
pathway_df$detected_DEM <- pathway_df$pathway %in% names(flow.dem)

pathway_df$Control[is.na(pathway_df$Control)] <- 0
pathway_df$DEM[is.na(pathway_df$DEM)] <- 0

pathway_df$delta <- pathway_df$DEM - pathway_df$Control
pathway_df$direction <- ifelse(pathway_df$delta > 0, "DEM higher",
                               ifelse(pathway_df$delta < 0, "Control higher", "Unchanged"))

pathway_df <- pathway_df[order(abs(pathway_df$delta), decreasing = TRUE), ]
rownames(pathway_df) <- NULL

write_xlsx(pathway_df, file.path(outdir, "08_All_pathway_information_flow.xlsx"))


# ============================================================
# 13. Export the total number and intensity of communication for all cell types
# ============================================================

get_net_df <- function(cellchat) {
  count <- as.data.frame(as.table(cellchat@net$count), stringsAsFactors = FALSE)
  weight <- as.data.frame(as.table(cellchat@net$weight), stringsAsFactors = FALSE)
  
  data.frame(
    source = count$Var1,
    target = count$Var2,
    count = count$Freq,
    weight = weight$Freq
  )
}

cellpair_ctrl <- get_net_df(cellchat_ctrl)
cellpair_dem <- get_net_df(cellchat_dem)

cellpair_df <- merge(
  cellpair_ctrl, cellpair_dem,
  by = c("source", "target"),
  suffixes = c("_Control", "_DEM")
)

cellpair_df$delta_count <- cellpair_df$count_DEM - cellpair_df$count_Control
cellpair_df$delta_weight <- cellpair_df$weight_DEM - cellpair_df$weight_Control

cellpair_df <- cellpair_df[order(abs(cellpair_df$delta_weight), decreasing = TRUE), ]

write_xlsx(cellpair_df, file.path(outdir, "09_Cellpair_differential_communication.xlsx"))


# ============================================================
# 14. Export all ligand-receptor communications
# ============================================================

net_ctrl <- subsetCommunication(cellchat_ctrl, slot.name = "net")
net_dem <- subsetCommunication(cellchat_dem, slot.name = "net")

lr.cols <- c("source", "target", "interaction_name",
             "ligand", "receptor", "pathway_name")

lr_diff <- merge(
  net_ctrl[, c(lr.cols, "prob")],
  net_dem[, c(lr.cols, "prob")],
  by = lr.cols,
  all = TRUE,
  suffixes = c("_Control", "_DEM")
)

lr_diff$detected_Control <- !is.na(lr_diff$prob_Control)
lr_diff$detected_DEM <- !is.na(lr_diff$prob_DEM)

lr_diff$prob_Control[is.na(lr_diff$prob_Control)] <- 0
lr_diff$prob_DEM[is.na(lr_diff$prob_DEM)] <- 0

lr_diff$delta <- lr_diff$prob_DEM - lr_diff$prob_Control
lr_diff$direction <- ifelse(lr_diff$delta > 0, "DEM higher",
                            ifelse(lr_diff$delta < 0, "Control higher", "Unchanged"))

lr_diff <- lr_diff[order(abs(lr_diff$delta), decreasing = TRUE), ]
rownames(lr_diff) <- NULL

write_xlsx(
  list(Control = net_ctrl, DEM = net_dem, Comparison = lr_diff),
  file.path(outdir, "10_All_Ligand_Receptor_communication.xlsx")
)

# ============================================================
# 15. Save results
# ============================================================
saveRDS(cellchat_ctrl, file.path(outdir, "cellchat_Control.rds"))
saveRDS(cellchat_dem, file.path(outdir, "cellchat_DEM.rds"))
saveRDS(cellchat_merged, file.path(outdir, "cellchat_merged.rds"))

