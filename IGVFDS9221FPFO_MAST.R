project_dir <- "."
sf_dir <- file.path(project_dir, "SF_ln124")

### Load libraries
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(EnsDb.Hsapiens.v86))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(magrittr))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(GenomicRanges))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(purrr))

sf_ln124 <- readRDS(file.path(sf_dir, "rds", "sf_ln124_QC_filtered_norm.rds"))

#mini <- subset(x = sf_ln124, downsample = 100) #can specify this subset for fast testing
mini <- sf_ln124
all.genes = row.names(mini)

DefaultAssay(mini) = "CRISPR"

gRNA_lib_size = nrow(mini)
cell.indices = vector("list", gRNA_lib_size)

for (i in 1:gRNA_lib_size){
  cells = mini@assays[["CRISPR"]]@counts[i,]
  cell.indices[[i]] = unname(which(cells > 0)) #threshold > 0 because filters have already been applied
}

names(cell.indices) = row.names(mini)

nt_masks = grepl("^NO-TARGET", row.names(mini[['CRISPR']]))

cells_with_targeting_gRNA = unlist(cell.indices[!nt_masks])
cells_with_nt_gRNA = unlist(cell.indices[nt_masks])

cells_with_only_nt = setdiff(cells_with_nt_gRNA, cells_with_targeting_gRNA)
min_umi_thres = 1 ### change umi threshold to consider ambient guides (here not the case, matrices were pre-filtered)

test.genes <- read.csv(file.path(project_dir, "guide.targets.csv"))
de_test = lapply(which(!nt_masks), function(grna_ix){
  tryCatch({
    Idents(object = mini) = 0
    Idents(object = mini, cells = which(as.vector(mini[['CRISPR']][grna_ix,]>=min_umi_thres))) = 1
    Idents(object = mini, cells = cells_with_only_nt) = 2
    test_markers <- FindMarkers(
      mini,
      ident.1=1,
      ident.2=2,
      test.use= "MAST",
      latent.vars = c("nCount_RNA","lane"),
      assay='RNA',
      features= test.genes$target.genes, #guide target genes; use all.genes for transcriptome-wide testing
      logfc.threshold=0,
      min.pct=0,
      min.diff.pct=-Inf,
      min.cells.feature=0,
      min.cells.group=0,
      pseudocount.use=0.001,
      verbose = TRUE)
    test_markers['grna'] <- row.names(mini[['CRISPR']])[grna_ix]
    test_markers
  }, error = function(e) {
    cat(row.names(mini[['CRISPR']])[grna_ix], ": ", conditionMessage(e), "\n", sep = "")
    NA
  })
})

de_test_all <- data.table::rbindlist(de_test[!is.na(de_test)])
de_test_all[,target_gene := unlist(lapply(de_test[!is.na(de_test)], rownames))]

out_dir <- file.path(sf_dir, "DE_testing", "MAST")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(de_test_all, file = file.path(out_dir, "MASTde_eachGuideVSntGuides_guide-targets.rds"), compress=FALSE)
