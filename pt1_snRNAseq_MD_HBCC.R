
# Using R/4.0

# load libraries

library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
library(harmony)
sessionInfo() # Seurat v 4.0.2

# define the following variables using Brain ID (BrNum)
# samplenames_mdt_hbcc


# Ambient RNA removal
# Run on HPC cluster (HBCC shown here as example)

library(data.table)
library(SoupX)


MDT_hbcc = list()
pdf("rho_est_soupX.pdf", w=6,h=4, useDingbats = F)
for (i in samplenames_mdt_hbcc){
  print(paste("Working on Sample", i))
  MDT_hbcc[[paste0("HBCC",i)]] = load10X(paste0("/path/to/", i,"/outs/"))
  MDT_hbcc[[paste0("HBCC",i)]]  = autoEstCont(MDT_hbcc[[paste0("HBCC",i)]])
  title(main = paste("BrNum",i))
  MDT_hbcc[[paste0("HBCC",i)]]  = adjustCounts(MDT_hbcc[[paste0("HBCC",i)]])
  MDT_hbcc[[paste0("HBCC",i)]] = CreateSeuratObject(MDT_hbcc[[paste0("HBCC",i)]], project = paste0("HBCC",i))
}
dev.off()

MDT_hbcc = merge (..., # merge Seurat objects from list into one
                  add.cell.ids =  paste0("HBCC",samplenames_mdt_hbcc), merge.data = FALSE)

# intial QC

MDT_hbcc[["pct.MT"]] <- PercentageFeatureSet(MDT_hbcc, pattern = "^MT-")
MDT_hbcc$Sample_name = factor(MDT_hbcc$orig.ident, levels = paste0("HBCC",samplenames_mdt_hbcc))

my_theme = theme_bw() + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))
qc_bar=ggplot(data = MDT_hbcc@meta.data, aes(x=Sample_name, fill=Sample_name)) + geom_bar(color="black") + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_hbcc@meta.data, aes(x=Sample_name, y=log10(pct.MT), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_hbcc@meta.data, aes(x=Sample_name, y=log10(nCount_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_hbcc@meta.data, aes(x=Sample_name, y=log10(nFeature_RNA), fill=Sample_name)) + geom_violin(show.legend = F) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme

gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)
FeatureScatter(MDT_hbcc, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)

MDT_hbcc_f = subset(MDT_hbcc, subset = nCount_RNA > 500 & nFeature_RNA > 200 & pct.MT < 5)

MDT_hbcc_f = NormalizeData(MDT_hbcc_f, normalization.method = "LogNormalize", scale.factor = 10000)
MDT_hbcc_f = FindVariableFeatures(MDT_hbcc_f, selection.method = "vst", nfeatures = 2000)
MDT_hbcc_f = ScaleData(MDT_hbcc_f)

MDT_hbcc_f = RunPCA(MDT_hbcc_f, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_hbcc_f, ndims = 50)
DimHeatmap(MDT_hbcc_f, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_hbcc_f, dims = c(16:30), cells = 500, balanced = TRUE)

# define genes to look at (markers_neurons, markers_glia)

MDT_hbcc_f <- RunUMAP(MDT_hbcc_f, dims = 1:30)
FeaturePlot(MDT_hbcc_f, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_hbcc_f, reduction = "umap", pt.size = 0.1, group.by = "Sample_name")

# Harmony for batch effect correction
set.seed(123)
MDT_hbcc_fh <- RunHarmony(MDT_hbcc_f, group.by.vars = "Sample_name") # converged after 7 iterations
MDT_hbcc_fh <- RunUMAP(MDT_hbcc_fh, reduction = "harmony", dims = 1:30)
MDT_hbcc_fh <- FindNeighbors(MDT_hbcc_fh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #33 clusters

DimPlot(MDT_hbcc_fh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_hbcc_fh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_hbcc_fh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

# Doublet removal

library(scDblFinder)
library(BiocParallel)
set.seed(123)
split_MDT_hbcc_fh = SplitObject(MDT_hbcc_fh, split.by = "Sample_name")

for (i in names(split_MDT_hbcc_fh)) {
  print(paste("Converting Sample", i))
  split_MDT_hbcc_fh[[i]]=as.SingleCellExperiment(split_MDT_hbcc_fh[[i]])
  print(paste("Processing Sample", i))
  split_MDT_hbcc_fh[[i]]=scDblFinder(split_MDT_hbcc_fh[[i]])
  print(paste("Converting Sample", i))
  split_MDT_hbcc_fh[[i]]=as.Seurat(split_MDT_hbcc_fh[[i]])
}

MDT_hbcc_fh_scDbl = merge (..., # merge Seurat objects from list into one
                           merge.data = FALSE)
MDT_hbcc_fh$scDblFinder.class = MDT_hbcc_fh_scDbl$scDblFinder.class
DimPlot(MDT_hbcc_fh, reduction = "umap", pt.size = 0.05, group.by = "scDblFinder.class", raster = 10^5)

table(MDT_hbcc_fh$scDblFinder.class, MDT_hbcc_fh$orig.ident) # samples with more cells contribute more doublets
rm(MDT_hbcc_fh_scDbl, MDT_hbcc_f, split_MDT_hbcc_fh)

# Quality filtering (explore QC by cluster and define thresholds)

my_theme = theme_bw() + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))
qc_bar=ggplot(data = MDT_hbcc_fh@meta.data, aes(x=seurat_clusters, fill=seurat_clusters)) + geom_bar(color="black", show.legend = F) + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_hbcc_fh@meta.data, aes(x=seurat_clusters, y=log10(pct.MT), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_hbcc_fh@meta.data, aes(x=seurat_clusters, y=log10(nCount_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_hbcc_fh@meta.data, aes(x=seurat_clusters, y=log10(nFeature_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

clust_mean_nCount=tapply(MDT_hbcc_fh$nCount_RNA, MDT_hbcc_fh$seurat_clusters, mean)
clust_mean_nCount[order(clust_mean_nCount)]
clust_mean_nGenes=tapply(MDT_hbcc_fh$nFeature_RNA, MDT_hbcc_fh$seurat_clusters, mean)
clust_mean_nGenes[order(clust_mean_nGenes)]
clust_mean_MT=tapply(MDT_hbcc_fh$pct.MT, MDT_hbcc_fh$seurat_clusters, mean)
clust_mean_MT[order(clust_mean_MT)]

clust_median_nCount=tapply(MDT_hbcc_fh$nCount_RNA, MDT_hbcc_fh$seurat_clusters, median)
clust_median_nCount[order(clust_median_nCount)]
clust_median_nGenes=tapply(MDT_hbcc_fh$nFeature_RNA, MDT_hbcc_fh$seurat_clusters, median)
clust_median_nGenes[order(clust_median_nGenes)]
clust_median_MT=tapply(MDT_hbcc_fh$pct.MT, MDT_hbcc_fh$seurat_clusters, median)
clust_median_MT[order(clust_median_MT)]

bad_clust_hbcc_fh = levels(MDT_hbcc_fh$seurat_clusters)[clust_mean_MT>2 | clust_mean_nGenes < 800] # this removes clusters 1 (genes), 13 (genes), 19 (genes & mito), 23 (mito)

MDT_hbcc_ffh = subset(MDT_hbcc_fh, subset = scDblFinder.class == "singlet" & !MDT_hbcc_fh$seurat_clusters %in% bad_clust_hbcc_fh)

MDT_hbcc_ffh = RunPCA(MDT_hbcc_ffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_hbcc_ffh, ndims = 50)
DimHeatmap(MDT_hbcc_ffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_hbcc_ffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_hbcc_ffh <- RunHarmony(MDT_hbcc_ffh, group.by.vars = "Sample_name", plot_convergence=T) #converged ad=fter 7 iterations
MDT_hbcc_ffh <- RunUMAP(MDT_hbcc_ffh, reduction = "harmony", dims = 1:30)
MDT_hbcc_ffh <- FindNeighbors(MDT_hbcc_ffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #25 clusters

DimPlot(MDT_hbcc_ffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_hbcc_ffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_hbcc_ffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_hbcc_ffh = FindAllMarkers(MDT_hbcc_ffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_hbcc_ffh,"markers_MDT_hbcc_ffh.csv") # suspected doublet clusters (Astro-Micro, Astro-OPC): 12, 20

good_clust_hbcc_ffh = c(0,(1:24)[-c(12, 20)])
idx_mitoribo_hbcc = grep("^MT-|^RPL|^RPS",rownames(MDT_hbcc_ffh))
MDT_hbcc_fffh = subset(MDT_hbcc_ffh, subset = seurat_clusters %in% good_clust_hbcc_ffh, features = rownames(MDT_hbcc_ffh)[-idx_mitoribo_hbcc])

MDT_hbcc_fffh = FindVariableFeatures(MDT_hbcc_fffh, selection.method = "vst", nfeatures = 2000)
MDT_hbcc_fffh = ScaleData(MDT_hbcc_fffh)
MDT_hbcc_fffh = RunPCA(MDT_hbcc_fffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_hbcc_fffh, ndims = 50)
DimHeatmap(MDT_hbcc_fffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_hbcc_fffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_hbcc_fffh <- RunHarmony(MDT_hbcc_fffh, group.by.vars = "Sample_name", plot_convergence=T) # converged after 3 iterations
MDT_hbcc_fffh <- RunUMAP(MDT_hbcc_fffh, reduction = "harmony", dims = 1:30)
MDT_hbcc_fffh <- FindNeighbors(MDT_hbcc_fffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #24 clusters
DimPlot(MDT_hbcc_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)

DimPlot(MDT_hbcc_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_hbcc_fffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.MT"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_hbcc_fffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_hbcc_fffh = FindAllMarkers(MDT_hbcc_fffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_hbcc_fffh,"markers_MDT_hbcc_fffh.csv")

# Cell class annotation (manually based on markers)

thal_hbcc_cclass=plyr::mapvalues(MDT_hbcc_fffh$seurat_clusters, 
                                 from = c(13, 0,8, 5, 11, 22, 2,23, 10,19, 21, 18),
                                 to = c("Astro",rep("Oligo",2),"OPC","Epend","ChPl","Micro","T.cell",rep("Endo",2),"Peri","VLMC"))

thal_hbcc_cclass=plyr::mapvalues(thal_hbcc_cclass, 
                                 from = c(3,6,7, 1,4,9,12,14,15,16,17,20),
                                 to = c(rep("InN",3), rep("ExN",9)))

levels_thal_hbcc_cclass = c(dodgerblue="ExN", forestgreen="InN", indianred="Astro", orange="Oligo", tomato="OPC", purple="Epend", purple="ChPl", maroon="Micro", maroon="T.cell", hotpink="Endo", violet="Peri", violet="VLMC")
MDT_hbcc_fffh$cclass = factor(thal_hbcc_cclass, levels = levels_thal_hbcc_cclass)
Idents(MDT_hbcc_fffh) = "cclass"

DimPlot(MDT_hbcc_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, cols = names(levels_thal_hbcc_cclass), label.size = 5, repel = T)

MDT_hbcc_fffh$pseudonym = factor(plyr::mapvalues(MDT_hbcc_fffh$Sample_name, from = levels(MDT_hbcc_fffh$Sample_name), to = paste0("HBCC",1:6)))

qc_MDT_hbcc_bycclass = MDT_hbcc_fffh@meta.data %>% group_by(pseudonym, cclass) %>% summarise(n = n(), 
                                                                                             mean_nCount_RNA = mean(nCount_RNA), se_nCount_RNA = sd(nCount_RNA)/sqrt(n()),
                                                                                             mean_nFeature_RNA = mean(nFeature_RNA), se_nFeature_RNA = sd(nFeature_RNA)/sqrt(n()),
                                                                                             mean_pct_MT = mean(pct.MT), se_pct_MT = sd(pct.MT)/sqrt(n()))

colnames(qc_MDT_hbcc_bycclass)[1:2]=c("Sample_ID","Cell_Class")
saveRDS(qc_MDT_hbcc_bycclass, "qc_MDT_hbcc_bycclass.rds") # for Suppl. Data Table 1

# Fig. 1b-c

fig1b = DimPlot(MDT_hbcc_fffh, reduction = "umap", pt.size = 0.05, label=T, raster = 10^4, cols = alpha(names(levels_thal_hbcc_cclass),.5), label.size = 4.5) + NoLegend()

markers_cclass = c("TCF7L2","SLC17A6","DRD2","GAD1","RELN","SOX14","GFAP","FGFR3","ST18","MOG","OLIG1","PDGFRA","DNAH3","FOXJ1","TTR","HTR2C","C3","CX3CR1","PTPRC","VWF","PDGFRB","DCN")

fig1c = DotPlot(object = MDT_hbcc_fffh, assay = "RNA", features = markers_cclass) +  theme(axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1), axis.title = element_blank()) +  scale_y_discrete(limits=rev)
