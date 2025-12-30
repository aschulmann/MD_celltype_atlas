
# Using R/4.0

# load libraries

library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
library(harmony)
sessionInfo() # Seurat v 4.0.2

# define the following variables using Brain ID (BrNum)
# samplenames_mdt_mssm4 
# samplenames_mdt_mssm6

# define MSSM sample pseudonyms
# MDT_mssm6$pseudonym

# run SoupX for MSSM (on HPC, same way as for HBCC)

# initial QC
MDT_mssm6 = readRDS("MDT_soupX_mssm6.rds")

qc_bar=ggplot(data = MDT_mssm6@meta.data, aes(x=Sample_name, fill=Sample_name)) + geom_bar(color="black") + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_mssm6@meta.data, aes(x=Sample_name, y=log10(pct.MT), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_mssm6@meta.data, aes(x=Sample_name, y=log10(nCount_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_mssm6@meta.data, aes(x=Sample_name, y=log10(nFeature_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

MDT_mssm6_f = subset(MDT_mssm6, subset = nCount_RNA > 500 & nFeature_RNA > 200 & pct.MT < 5)

MDT_mssm6_f = NormalizeData(MDT_mssm6_f, normalization.method = "LogNormalize", scale.factor = 10000)
MDT_mssm6_f = FindVariableFeatures(MDT_mssm6_f, selection.method = "vst", nfeatures = 2000)
MDT_mssm6_f = ScaleData(MDT_mssm6_f)

MDT_mssm6_f = RunPCA(MDT_mssm6_f, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm6_f, ndims = 50)
DimHeatmap(MDT_mssm6_f, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm6_f, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm6_f <- RunUMAP(MDT_mssm6_f, dims = 1:30)
DimPlot(MDT_mssm6_f, reduction = "umap", pt.size = 0.1, group.by = "Sample_name")

# Harmony for batch correction
MDT_mssm6_fh <- RunHarmony(MDT_mssm6_f, group.by.vars = "Sample_name") # converges after 7 iterations
MDT_mssm6_fh <- RunUMAP(MDT_mssm6_fh, reduction = "harmony", dims = 1:30)
MDT_mssm6_fh <- FindNeighbors(MDT_mssm6_fh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #29 clusters

DimPlot(MDT_mssm6_fh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm6_fh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm6_fh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

# Doublet removal
library(scDblFinder)
library(BiocParallel)
set.seed(123)
split_MDT_mssm6_fh = SplitObject(MDT_mssm6_fh, split.by = "Sample_name")

for (i in names(split_MDT_mssm6_fh)) {
  print(paste("Converting Sample", i))
  split_MDT_mssm6_fh[[i]]=as.SingleCellExperiment(split_MDT_mssm6_fh[[i]])
  print(paste("Processing Sample", i))
  split_MDT_mssm6_fh[[i]]=scDblFinder(split_MDT_mssm6_fh[[i]])
  print(paste("Converting Sample", i))
  split_MDT_mssm6_fh[[i]]=as.Seurat(split_MDT_mssm6_fh[[i]])
}

MDT_mssm6_fh_scDbl = merge (..., # merge Seurat objects from list
                            merge.data = FALSE)

MDT_mssm6_fh$scDblFinder.class = MDT_mssm6_fh_scDbl$scDblFinder.class
DimPlot(MDT_mssm6_fh, reduction = "umap", pt.size = 0.1, group.by = "scDblFinder.class", raster = 10^4)

table(MDT_mssm6_fh$scDblFinder.class, MDT_mssm6_fh$orig.ident) # check predicted doublet number by sample
rm(MDT_mssm6_fh_scDbl, MDT_mssm6_f, split_MDT_mssm6_fh)

# Quality filtering (explore QC by cluster and define thresholds)

qc_bar=ggplot(data = MDT_mssm6_fh@meta.data, aes(x=seurat_clusters, fill=seurat_clusters)) + geom_bar(color="black", show.legend = F) + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_mssm6_fh@meta.data, aes(x=seurat_clusters, y=log10(pct.MT), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_mssm6_fh@meta.data, aes(x=seurat_clusters, y=log10(nCount_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_mssm6_fh@meta.data, aes(x=seurat_clusters, y=log10(nFeature_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

clust_mean_nCount=tapply(MDT_mssm6_fh$nCount_RNA, MDT_mssm6_fh$seurat_clusters, mean)
clust_mean_nCount[order(clust_mean_nCount)]
clust_mean_nGenes=tapply(MDT_mssm6_fh$nFeature_RNA, MDT_mssm6_fh$seurat_clusters, mean)
clust_mean_nGenes[order(clust_mean_nGenes)]
clust_mean_MT=tapply(MDT_mssm6_fh$pct.MT, MDT_mssm6_fh$seurat_clusters, mean)
clust_mean_MT[order(clust_mean_MT)]

bad_clust_mssm6_fh = c(levels(MDT_mssm6_fh$seurat_clusters)[clust_mean_MT>2.5 | clust_mean_nGenes < 800])

MDT_mssm6_ffh = subset(MDT_mssm6_fh, subset = scDblFinder.class == "singlet" & !MDT_mssm6_fh$seurat_clusters %in% bad_clust_mssm6_fh)

MDT_mssm6_ffh = RunPCA(MDT_mssm6_ffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm6_ffh, ndims = 50)
DimHeatmap(MDT_mssm6_ffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm6_ffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm6_ffh <- RunHarmony(MDT_mssm6_ffh, group.by.vars = "Sample_name", plot_convergence=T) # converges after 9 iterations
MDT_mssm6_ffh <- RunUMAP(MDT_mssm6_ffh, reduction = "harmony", dims = 1:30)
MDT_mssm6_ffh <- FindNeighbors(MDT_mssm6_ffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #30 clusters

DimPlot(MDT_mssm6_ffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm6_ffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm6_ffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mssm6_ffh = FindAllMarkers(MDT_mssm6_ffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_mssm6_ffh,"markers_MDT_mssm6_ffh.csv") # suspected doublet cluster (Astro-Micro): 23

good_clust_mssm6_ffh = c(0,(1:29)[-23])
idx_mitoribo_mssm6 = grep("^MT-|^RPL|^RPS",rownames(MDT_mssm6_ffh))
MDT_mssm6_fffh = subset(MDT_mssm6_ffh, subset = seurat_clusters %in% good_clust_mssm6_ffh, features = rownames(MDT_mssm6_ffh)[-idx_mitoribo_mssm6])

MDT_mssm6_fffh = FindVariableFeatures(MDT_mssm6_fffh, selection.method = "vst", nfeatures = 2000)
MDT_mssm6_fffh = ScaleData(MDT_mssm6_fffh)

MDT_mssm6_fffh = RunPCA(MDT_mssm6_fffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm6_fffh, ndims = 50)
DimHeatmap(MDT_mssm6_fffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm6_fffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm6_fffh <- RunHarmony(MDT_mssm6_fffh, group.by.vars = "Sample_name", plot_convergence=T) 
MDT_mssm6_fffh <- RunUMAP(MDT_mssm6_fffh, reduction = "harmony", dims = 1:30)
MDT_mssm6_fffh <- FindNeighbors(MDT_mssm6_fffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #29 clusters

DimPlot(MDT_mssm6_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm6_fffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm6_fffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mssm6_fffh = FindAllMarkers(MDT_mssm6_fffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_mssm6_fffh,"markers_MDT_mssm6_fffh.csv")

### Repeat analysis for 4 MSSM samples with deeper sequencing (2 of 6 samples were outliers based on cell class annotation, likely due to dissection issues)

# initial QC

MDT_mssm4 = readRDS("MDT_soupX_mssm4.rds")

qc_bar=ggplot(data = MDT_mssm4@meta.data, aes(x=Sample_name, fill=Sample_name)) + geom_bar(color="black") + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_mssm4@meta.data, aes(x=Sample_name, y=log10(pct.MT), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_mssm4@meta.data, aes(x=Sample_name, y=log10(nCount_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_mssm4@meta.data, aes(x=Sample_name, y=log10(nFeature_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

MDT_mssm4_f = subset(MDT_mssm4, subset = nCount_RNA > 500 & nFeature_RNA > 200 & pct.MT < 5)

MDT_mssm4_f = NormalizeData(MDT_mssm4_f, normalization.method = "LogNormalize", scale.factor = 10000)
MDT_mssm4_f = FindVariableFeatures(MDT_mssm4_f, selection.method = "vst", nfeatures = 2000)
MDT_mssm4_f = ScaleData(MDT_mssm4_f)

MDT_mssm4_f = RunPCA(MDT_mssm4_f, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm4_f, ndims = 50)
DimHeatmap(MDT_mssm4_f, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm4_f, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm4_f <- RunUMAP(MDT_mssm4_f, dims = 1:30)
DimPlot(MDT_mssm4_f, reduction = "umap", pt.size = 0.1, group.by = "Sample_name")

# Harmony for batch effect correction
MDT_mssm4_fh <- RunHarmony(MDT_mssm4_f, group.by.vars = "Sample_name")
MDT_mssm4_fh <- RunUMAP(MDT_mssm4_fh, reduction = "harmony", dims = 1:30)
MDT_mssm4_fh <- FindNeighbors(MDT_mssm4_fh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #30 clusters

DimPlot(MDT_mssm4_fh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm4_fh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm4_fh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

# Doublet removal
set.seed(123)
split_MDT_mssm4_fh = SplitObject(MDT_mssm4_fh, split.by = "Sample_name")

for (i in names(split_MDT_mssm4_fh)) {
  print(paste("Converting Sample", i))
  split_MDT_mssm4_fh[[i]]=as.SingleCellExperiment(split_MDT_mssm4_fh[[i]])
  print(paste("Processing Sample", i))
  split_MDT_mssm4_fh[[i]]=scDblFinder(split_MDT_mssm4_fh[[i]])
  print(paste("Converting Sample", i))
  split_MDT_mssm4_fh[[i]]=as.Seurat(split_MDT_mssm4_fh[[i]])
}

MDT_mssm4_fh_scDbl = merge(..., # merge Seurat objects from list
                            merge.data = FALSE)

MDT_mssm4_fh$scDblFinder.class = MDT_mssm4_fh_scDbl$scDblFinder.class
DimPlot(MDT_mssm4_fh, reduction = "umap", pt.size = 0.1, group.by = "scDblFinder.class", raster = 10^4)

table(MDT_mssm4_fh$scDblFinder.class, MDT_mssm4_fh$orig.ident) #check doublets by sample
rm(MDT_mssm4_fh_scDbl, MDT_mssm4_f, split_MDT_mssm4_fh)


# Quality filtering (explore QC by cluster and define thresholds)

qc_bar=ggplot(data = MDT_mssm4_fh@meta.data, aes(x=seurat_clusters, fill=seurat_clusters)) + geom_bar(color="black", show.legend = F) + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_mssm4_fh@meta.data, aes(x=seurat_clusters, y=log10(pct.MT), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_mssm4_fh@meta.data, aes(x=seurat_clusters, y=log10(nCount_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_mssm4_fh@meta.data, aes(x=seurat_clusters, y=log10(nFeature_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

clust_mean_nCount=tapply(MDT_mssm4_fh$nCount_RNA, MDT_mssm4_fh$seurat_clusters, mean)
clust_mean_nCount[order(clust_mean_nCount)]
clust_mean_nGenes=tapply(MDT_mssm4_fh$nFeature_RNA, MDT_mssm4_fh$seurat_clusters, mean)
clust_mean_nGenes[order(clust_mean_nGenes)]
clust_mean_MT=tapply(MDT_mssm4_fh$pct.MT, MDT_mssm4_fh$seurat_clusters, mean)
clust_mean_MT[order(clust_mean_MT)]

bad_clust_mssm4_fh = c(levels(MDT_mssm4_fh$seurat_clusters)[clust_mean_MT>2.5 | clust_mean_nGenes < 800]) # this removes cluster 9 (mito)

MDT_mssm4_ffh = subset(MDT_mssm4_fh, subset = scDblFinder.class == "singlet" & !MDT_mssm4_fh$seurat_clusters %in% bad_clust_mssm4_fh)

MDT_mssm4_ffh = RunPCA(MDT_mssm4_ffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm4_ffh, ndims = 50)
DimHeatmap(MDT_mssm4_ffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm4_ffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm4_ffh <- RunHarmony(MDT_mssm4_ffh, group.by.vars = "Sample_name", plot_convergence=T) # converges after 8 iterations
MDT_mssm4_ffh <- RunUMAP(MDT_mssm4_ffh, reduction = "harmony", dims = 1:30)
MDT_mssm4_ffh <- FindNeighbors(MDT_mssm4_ffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #20 clusters

DimPlot(MDT_mssm4_ffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm4_ffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm4_ffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mssm4_ffh = FindAllMarkers(MDT_mssm4_ffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_mssm4_ffh,"markers_MDT_mssm4_ffh.csv")

good_clust_mssm4_ffh = c(0,(1:20)[-c(18, 19)])

idx_mitoribo_mssm4 = grep("^MT-|^RPL|^RPS",rownames(MDT_mssm4_ffh))
MDT_mssm4_fffh = subset(MDT_mssm4_ffh, subset = seurat_clusters %in% good_clust_mssm4_ffh, features = rownames(MDT_mssm4_ffh)[-idx_mitoribo_mssm4])

MDT_mssm4_fffh = FindVariableFeatures(MDT_mssm4_fffh, selection.method = "vst", nfeatures = 2000)
MDT_mssm4_fffh = ScaleData(MDT_mssm4_fffh)

MDT_mssm4_fffh = RunPCA(MDT_mssm4_fffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mssm4_fffh, ndims = 50)
DimHeatmap(MDT_mssm4_fffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mssm4_fffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mssm4_fffh <- RunHarmony(MDT_mssm4_fffh, group.by.vars = "Sample_name", plot_convergence=T) #converged after 7 iterations
MDT_mssm4_fffh <- RunUMAP(MDT_mssm4_fffh, reduction = "harmony", dims = 1:30)
MDT_mssm4_fffh <- FindNeighbors(MDT_mssm4_fffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #24 clusters

DimPlot(MDT_mssm4_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mssm4_fffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mssm4_fffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mssm4_fffh = FindAllMarkers(MDT_mssm4_fffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_mssm4_fffh,"markers_MDT_mssm4_fffh.csv")

# Cell class annotation (manually based on markers)

thal_mssm4_cclass=plyr::mapvalues(MDT_mssm4_fffh$seurat_clusters, 
                                  from = c(6,14, 0,2,3, 1,12, 18, 19, 5,15,17, 10, 13, 16),
                                  to = c(rep("Astro",2),rep("Oligo",3),rep("OPC",2),"Epend","ChPl",rep("Micro",2),"T.cell","Endo","Peri","VLMC"))

thal_mssm4_cclass=plyr::mapvalues(thal_mssm4_cclass, 
                                  from = c(7,8, 4,9,11),
                                  to = c(rep("InN",2), rep("ExN",3)))

levels_thal_mssm4_cclass = c(dodgerblue="ExN", forestgreen="InN", indianred="Astro", orange="Oligo", tomato="OPC", purple="Epend", purple3="ChPl", maroon="Micro", maroon="T.cell", hotpink="Endo", hotpink3="Peri", hotpink4="VLMC")
MDT_mssm4_fffh$cclass = factor(thal_mssm4_cclass, levels = levels_thal_mssm4_cclass)

Idents(MDT_mssm4_fffh) = "cclass"

DimPlot(MDT_mssm4_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, cols = names(levels_thal_mssm4_cclass), label.size = 3, repel = T)

qc_MDT_mssm4_bycclass = MDT_mssm4_fffh@meta.data %>% group_by(pseudonym, cclass) %>% summarise(n = n(), 
                                                                                               mean_nCount_RNA = mean(nCount_RNA), se_nCount_RNA = sd(nCount_RNA)/sqrt(n()),
                                                                                               mean_nFeature_RNA = mean(nFeature_RNA), se_nFeature_RNA = sd(nFeature_RNA)/sqrt(n()),
                                                                                               mean_pct_MT = mean(pct.MT), se_pct_MT = sd(pct.MT)/sqrt(n()))
colnames(qc_MDT_mssm4_bycclass)[1:2]=c("Sample_ID","Cell_Class")
saveRDS(qc_MDT_mssm4_bycclass, "qc_MDT_mssm4_bycclass.rds") # for Suppl. Data Table 1
