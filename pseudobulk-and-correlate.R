################################################################################
# Part 1 (HPC): assign single-guide cells and pseudobulk by guide
################################################################################
.libPaths(c("/hpc/group/gersbachlab/sjr72/R_packages", .libPaths()))
suppressPackageStartupMessages(library(Seurat))

sf_ln124 <- readRDS("/hpc/group/gersbachlab/sjr72/230330_scAtN/SF_ln124/rds/sf_ln124_QC_filtered_norm.rds")

guide.cats <- data.frame(sf_ln124@assays$CRISPR@counts)
guide.cats2 <- apply(guide.cats, 2, function(x) if (sum(x > 0) > 1) rep(0, length(x)) else x)
rownames(guide.cats2) <- rownames(guide.cats)
guide.cats2[guide.cats2 > 0] <- 1
guide.cats3 <- guide.cats2[, apply(guide.cats2, 2, any)]
non_zero_rows <- which(guide.cats3 > 0, arr.ind = TRUE)[, 1]
guide.cats3[guide.cats3 > 0] <- rownames(guide.cats3)[non_zero_rows]

guide.cats4 <- data.frame(
  cell = colnames(guide.cats3),
  cat = apply(guide.cats3, 2, function(x) x[x != 0])
)
guide.cats4$cell <- lapply(guide.cats4$cell, function(x) gsub("\\.", "-", x))

cell.names <- colnames(sf_ln124@assays$CRISPR@counts)
metadata <- rep("NA", length(cell.names))
names(metadata) <- cell.names
for (i in 1:length(guide.cats4$cell)) {
  metadata[as.character(guide.cats4$cell[i])] <- guide.cats4$cat[i]
}

sf_ln124 <- AddMetaData(sf_ln124, metadata = metadata, col.name = "guide.category")
sf_ln124 <- SetIdent(sf_ln124, value = "guide.category")

sf_ln124.pb.RNA <- AverageExpression(sf_ln124, by = "ident", slot = "counts", assay = "RNA")
RNApb <- sf_ln124.pb.RNA$RNA[, !colnames(sf_ln124.pb.RNA$RNA) == "NA"]
sf_ln124.pb <- CreateSeuratObject(counts = RNApb, project = "scAtN")

sf_ln124.pb.SCT <- AverageExpression(sf_ln124, by = "ident", slot = "counts", assay = "SCT")
SCTpb <- sf_ln124.pb.SCT$SCT[, !colnames(sf_ln124.pb.SCT$SCT) == "NA"]
sf_ln124.pb[["SCT.pre.pb"]] <- CreateAssayObject(counts = SCTpb)

#saveRDS(sf_ln124.pb.SCT, "/hpc/group/gersbachlab/sjr72/230330_scAtN/SF_ln124/rds/sf_ln124_pseudobulked-with-sct.rds", compress = FALSE)

################################################################################
# Part 2 (local): Pearson distance heatmap of pos + no-target guides
################################################################################
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(factoextra))
suppressPackageStartupMessages(library(Matrix))

sf_ln124.pb <- readRDS("/Users/samreisman/Library/CloudStorage/OneDrive-DukeUniversity/Gersbach Lab/AtN scScreens/analysis/single-factor_ln124/pseudobulked_analysis/sf_ln124_pseudobulked-with-sct.rds")

cats <- read.csv("/Users/samreisman/Library/CloudStorage/OneDrive-DukeUniversity/Gersbach Lab/AtN scScreens/analysis/guidelist-category.csv")
sf_ln124.pb <- AddMetaData(sf_ln124.pb, metadata = setNames(cats$class, cats$gRNA), col.name = "class")

sf_ln124.pb@active.assay <- "SCT.pre.pb"
sf_ln124.pb <- FindVariableFeatures(sf_ln124.pb)

Idents(sf_ln124.pb) <- "class"
sf_ln124.pb.pos <- subset(sf_ln124.pb, idents = c("pos", "no-target"))

var_genes <- VariableFeatures(sf_ln124.pb.pos)
var_feat_mtx.t.scaled <- scale(t(GetAssayData(sf_ln124.pb.pos)[var_genes, ]))

distance <- get_dist(var_feat_mtx.t.scaled, method = "pearson")
fviz_dist(distance,
          order = TRUE,
          gradient = list(low = RColorBrewer::brewer.pal(8, "RdBu")[[1]],
                          mid = "white",
                          high = RColorBrewer::brewer.pal(8, "RdBu")[[8]]))

