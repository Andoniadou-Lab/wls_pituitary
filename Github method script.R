#The code below was written by Dr Thea Willis

#E14 control merged with mutant - total
{E14_cntl <- Read10X("C:/pathway")
E14_cntl <- CreateSeuratObject(counts = E14_cntl, project = "E14_cntl", min.cells = 3, min.features = 200)
E14_cntl[["percent.mt"]] <- PercentageFeatureSet(object = E14_cntl, pattern = "^mt-")
E14_cntl <- subset(x = E14_cntl, subset = nFeature_RNA > 1000 & nFeature_RNA < 5500 & percent.mt < 10)
E14_cntl$group <- "Control" #change for Mutant
##repeat for mutant with same parameters

combined <- merge(E14_cntl, y= E14_mut, add.cell.ids = c("E14_cntl", "E14_mut"), project = "E14")
combined <- SCTransform(combined, verbose = FALSE)

# Perform dimensionality reduction by PCA and UMAP embedding
combined <- RunPCA(combined, verbose = FALSE)
combined <- RunUMAP(combined, reduction = "pca", dims = 1:40)
# Cluster the cells using K-nearest neighbor
combined <- FindNeighbors(combined, reduction = "pca", dims = 1:40)
combined <- FindClusters(combined)
}

#E14 control merged with mutant - RP cells only
{
  
{cell_names_control <- WhichCells(E14_cntl, slot = "counts", idents = nonRP) #make vector of non-RP cell names in control
cell_names_mutant <- WhichCells(E14_mut, slot = "counts", idents = nonRP)#make vector of non-RP cell names in mutant

Cntl_RP.raw.data <- as.matrix(GetAssayData(E14_cntl, slot = "counts", assay = 'RNA')[, cell_names_control])
Mut_RP.raw.data <- as.matrix(GetAssayData(E14_mut, slot = "counts", assay = 'RNA')[, cell_names_mutant])

Cntl_RP <- CreateSeuratObject(counts = Cntl_RP.raw.data, project = "cntl_RP", min.cells = 3, min.features = 200)
Cntl_RP[["percent.mt"]] <- PercentageFeatureSet(object = Cntl_RP, pattern = "^mt-")
Mut_RP <- CreateSeuratObject(counts = Mut_PitCells.raw.data, project = "Mut_RP", min.cells = 3, min.features = 200)
Mut_RP[["percent.mt"]] <- PercentageFeatureSet(object = Mut_RP, pattern = "^mt-")

Cntl_RP$group <- "Control"
Mut_RP$group <- "Mutant"

combined.RP <- merge(Cntl_RP, y= Mut_RP, project = "E14_RP")
combined.RP <- SCTransform(combined.RP, verbose = FALSE)
combined.RP <- RunPCA(combined.RP, verbose = FALSE)
ElbowPlot(combined.RP)
combined.RP <- RunUMAP(combined.RP, reduction = "pca", dims = 1:15)
combined.RP <- FindNeighbors(combined.RP, reduction = "pca", dims = 1:15)
combined.RP <- FindClusters(combined.RP)
} # cell cycle not regressed
  
{RP_CC <- merge(Cntl_RP, y= Mut_RP, project = "E14_RP_CC")
RP_CC <- SCTransform(RP_CC, verbose = FALSE)
RP_CC <- CellCycleScoring(RP_CC, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
RP_CC$CC.Difference <- RP_CC$S.Score - RP_CC$G2M.Score
RP_CC <- SCTransform(RP_CC, vars.to.regress = c('percent.mt', "CC.Difference"), verbose = FALSE)
RP_CC <- RunPCA(RP_CC, verbose = FALSE)
RP_CC <- RunUMAP(RP_CC, reduction = "pca", dims = 1:15)
RP_CC <- FindNeighbors(RP_CC, reduction = "pca", dims = 1:15)
RP_CC <- FindClusters(RP_CC)
} # cell cycle regressed
  
}

