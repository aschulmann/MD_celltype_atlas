
# load libraries

library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
library(harmony)
sessionInfo()

# define the following variables using Brain ID (BrNum)
# samplenames_mdt_hbcc

# Ambient RNA removal
# Run on HPC cluster (HBCC shown here as example)

# run SoupX for Mouse data (on HPC, same way as for human data, see HBCC)
# MDT_mouse_soupX

# initial filtering & Harmony

MDT_mm_f = subset(MDT_mouse_soupX, subset = nCount_RNA > 500 & nFeature_RNA > 200 & pct.mt < 5)
MDT_mm_f = NormalizeData(MDT_mm_f, normalization.method = "LogNormalize", scale.factor = 10000) %>% FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% ScaleData() %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)

ElbowPlot(MDT_mm_f, ndims = 50)
DimHeatmap(MDT_mm_f, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mm_f, dims = c(16:30), cells = 500, balanced = TRUE)

set.seed(123)
MDT_mm_fh <- RunHarmony(MDT_mm_f, group.by.vars = "Sample_name") # converges after 6 iterations
MDT_mm_fh <- RunUMAP(MDT_mm_fh, reduction = "harmony", dims = 1:30)
MDT_mm_fh <- FindNeighbors(MDT_mm_fh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = .8) #30 clusters

# define mouse genes to look at (markers_neurons, markers_glia)
DimPlot(MDT_mm_fh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mm_fh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.mt"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mm_fh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

# Doublet removal

library(scDblFinder)
library(BiocParallel)
split_MDT_mouse = SplitObject(MDT_mm_fh, split.by = "Sample_name")
for (i in names(split_MDT_mouse)) {
  print(paste("Converting Sample", i))
  split_MDT_mouse[[i]]=as.SingleCellExperiment(split_MDT_mouse[[i]])
  print(paste("Processing Sample", i))
  split_MDT_mouse[[i]]=scDblFinder(split_MDT_mouse[[i]], )
  print(paste("Converting Sample", i))
  split_MDT_mouse[[i]]=as.Seurat(split_MDT_mouse[[i]])
}

MDT_mm_fh_scDbl = merge (split_MDT_mouse$Male_1, c(split_MDT_mouse$Male_2, split_MDT_mouse$Female_1, split_MDT_mouse$Female_2),
                         merge.data = FALSE)
MDT_mm_fh$scDblFinder.class = MDT_mm_fh_scDbl$scDblFinder.class
DimPlot(MDT_mm_fh, reduction = "umap", pt.size = 0.1, group.by = "scDblFinder.class", raster = 10^4)
table(MDT_mm_fh_scDbl$scDblFinder.class, MDT_mm_fh_scDbl$orig.ident) # check doublet number by sample

# Quality filtering (QC by cluster)

my_theme = theme_bw() + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))
qc_bar=ggplot(data = MDT_mm_fh@meta.data, aes(x=seurat_clusters, fill=seurat_clusters)) + geom_bar(color="black", show.legend = F) + geom_hline(yintercept = 8000, linetype = "dashed") + xlab("") + my_theme
qc_mt=ggplot(data = MDT_mm_fh@meta.data, aes(x=seurat_clusters, y=log10(pct.mt), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(10), linetype = "dashed") + xlab("") + my_theme
qc_umi=ggplot(data = MDT_mm_fh@meta.data, aes(x=seurat_clusters, y=log10(nCount_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(500), linetype = "dashed") + xlab("") + my_theme
qc_gd=ggplot(data = MDT_mm_fh@meta.data, aes(x=seurat_clusters, y=log10(nFeature_RNA), fill=seurat_clusters)) + geom_violin(show.legend = F, position = position_dodge(width = 5)) + geom_hline(yintercept = log10(200), linetype = "dashed") + xlab("") + my_theme
gridExtra::grid.arrange(qc_bar,qc_mt,qc_umi,qc_gd,ncol=2)

clust_mean_nCount=tapply(MDT_mm_fh$nCount_RNA, MDT_mm_fh$seurat_clusters, mean)
clust_mean_nCount[order(clust_mean_nCount)]
clust_mean_nGenes=tapply(MDT_mm_fh$nFeature_RNA, MDT_mm_fh$seurat_clusters, mean)
clust_mean_nGenes[order(clust_mean_nGenes)]
clust_mean_MT=tapply(MDT_mm_fh$pct.mt, MDT_mm_fh$seurat_clusters, mean)
clust_mean_MT[order(clust_mean_MT)]

# all clusters are pct.mt < 2% and nGenes > 800
# no cluster filtering needed

rm(split_MDT_mouse, MDT_mm_fh_scDbl)

MDT_mm_ffh = subset(MDT_mm_fh, subset = scDblFinder.class=="singlet") %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mm_ffh, ndims = 50, reduction = "pca")
DimHeatmap(MDT_mm_ffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mm_ffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mm_ffh <- RunHarmony(MDT_mm_ffh, group.by.vars = "Sample_name") # converged after 6 iterations
MDT_mm_ffh <- RunUMAP(MDT_mm_ffh, reduction = "harmony", dims = 1:30)
MDT_mm_ffh <- FindNeighbors(MDT_mm_ffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = .8) #30 clusters

DimPlot(MDT_mm_ffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mm_ffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.mt"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mm_ffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mm_ffh = FindAllMarkers(MDT_mm_ffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 1000, only.pos = T)
write.csv(markers_MDT_mm_ffh, "markers_MDT_mm_ffh.csv")

# Potential doublet clusters: 27 (Astro-Oligo)
good_clust_mm_ffh = c(0,(1:29)[-27])
idx_mitoribo_mm = grep("^mt-|^Rpl|^Rps",rownames(MDT_mm_ffh))
rm(MDT_mm_f, MDT_mm_fh, MDT_mouse_soupX)

MDT_mm_fffh = subset(MDT_mm_ffh, subset = seurat_clusters %in% good_clust_mm_ffh, features = rownames(MDT_mm_ffh)[-idx_mitoribo_mm])
MDT_mm_fffh = FindVariableFeatures(MDT_mm_fffh, selection.method = "vst", nfeatures = 2000)
MDT_mm_fffh = ScaleData(MDT_mm_fffh)

MDT_mm_fffh = RunPCA(MDT_mm_fffh, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDT_mm_fffh, ndims = 50)
DimHeatmap(MDT_mm_fffh, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_mm_fffh, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_mm_fffh <- RunHarmony(MDT_mm_fffh, group.by.vars = "Sample_name", plot_convergence=T) #converged after 6 iterations
MDT_mm_fffh <- RunUMAP(MDT_mm_fffh, reduction = "harmony", dims = 1:30)
MDT_mm_fffh <- FindNeighbors(MDT_mm_fffh, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.8) #28 clusters

DimPlot(MDT_mm_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
FeaturePlot(MDT_mm_fffh, features = c(markers_neurons, markers_glia,  "nCount_RNA", "nFeature_RNA", "pct.mt"), reduction = "umap", combine = TRUE, ncol = 6, raster = 10^4)
DimPlot(MDT_mm_fffh, reduction = "umap", pt.size = 0.1, group.by = "Sample_name", raster = 10^4)

markers_MDT_mm_fffh = FindAllMarkers(MDT_mm_fffh, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_mm_fffh,"markers_MDT_mm_fffh.csv")

# cell class annotation (manually)

thal_mm_names=plyr::mapvalues(MDT_mm_fffh$seurat_clusters, 
                              from = c(3,15, 0,25, 13, 8,22, 19, 24,23,20),
                              to = c(rep("Astro",2),rep("Oligo",2),"OPC",rep("Epend",2), "Micro", "Endo","Peri","VLMC"))

thal_mm_names=plyr::mapvalues(thal_mm_names, 
                              from = c(1,2,4,9,10,12,17,18,28, 5,6,7,11,14,16,21,26,27,29),
                              to = c(rep("ExN (Thal)",9), rep("ExN (Hb&oth)",10)))

levels_thal_mm_names = c(dodgerblue="ExN (Thal)", dodgerblue3="ExN (Hb&oth)", indianred="Astro", orange="Oligo", tomato="OPC", purple="Epend", maroon="Micro", hotpink="Endo", hotpink="Peri", hotpink3="VLMC")

MDT_mm_fffh$cclass = factor(thal_mm_names, levels = levels_thal_mm_names)
Idents(MDT_mm_fffh) = "cclass"


DimPlot(MDT_mm_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, cols = names(levels_thal_mm_names), label.size = 3, repel = T)

qc_MDT_mm_bycclass = MDT_mm_fffh@meta.data %>% group_by(Sample_name, cclass) %>% summarise(n = n(), 
                                                                                           mean_nCount_RNA = mean(nCount_RNA), se_nCount_RNA = sd(nCount_RNA)/sqrt(n()),
                                                                                           mean_nFeature_RNA = mean(nFeature_RNA), se_nFeature_RNA = sd(nFeature_RNA)/sqrt(n()),
                                                                                           mean_pct_mt = mean(pct.mt), se_pct_mt = sd(pct.mt)/sqrt(n()))
colnames(qc_MDT_mm_bycclass)[1:2]=c("Sample_ID","Cell_Class")
saveRDS(qc_MDT_mm_bycclass, "~/qc_MDT_mm_bycclass.rds")

# Suppl. fig. 4a

sup_fig4a.1 = DimPlot(MDT_mm_fffh, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, cols = names(levels_thal_mm_names)) + NoLegend()

df_mdt_mm = data.frame(MDT_mm_fffh@meta.data)
sup_fig4a.2 = ggplot(data = df_mdt_mm, aes(x=Sample_name,fill=cclass)) + geom_bar(position="fill") + scale_fill_manual(values = names(levels_thal_mm_names))  +theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust=1), legend.title=element_blank()) + labs(x="Sample ID", y="Proportion")

markers_cclass_mm = c("Tcf7l2","Slc17a6","Slc17a7","Fgfr3","St18","Mog","Olig1","Pdgfra","Dnah3","Cx3cr1","Tie1","Pdgfrb","Dcn")
sup_fig4a.3 = DotPlot(object = MDT_mm_fffh, assay = "RNA", features = markers_cclass_mm) +  theme(axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1)) +  scale_y_discrete(limits=rev) + theme(axis.title = element_blank())


# Focus on ExN
# Integration with ThalamoSeq (prefrontal-projecting cells)

thal_sc_counts = t(read.csv("GSE133912_thal_singlecell_counts.csv.gz", row.names = 1, check.names = F))
thal_sc_meta = read.csv("GSE133912_thal_singlecell_metadata.csv.gz", row.names = 1)

thal_sc_all = CreateSeuratObject(counts = thal_sc_counts, project = "thalamoseq", meta.data = thal_sc_meta)
thal_sc_Pfr = subset(thal_sc_all, subset = Projection =="Prefrontal")

idx_mitoribo_thal_sc = grep("^mt-|^Rpl|^Rps",rownames(thal_sc_Pfr))
thal_sc_Pfr[["pct.mt"]] <- PercentageFeatureSet(thal_sc_Pfr, pattern = "^mt-")
max(thal_sc_Pfr$pct.mt) # <4.5%
thal_sc_Pfr = subset(thal_sc_Pfr, features = rownames(thal_sc_Pfr)[-idx_mitoribo_thal_sc])

MDT_mm_ExN = subset(MDT_mm_fffh, cclass=="ExN")
thal_sc_Pfr$data_set = "mouse_ThalamoSeq"
MDT_mm_ExN$data_set = "mouse_MDT_NIMH"

thal_ExN_mm_merge = merge (MDT_mm_ExN, thal_sc_Pfr, merge.data = FALSE)

table(thal_ExN_mm_merge$data_set)

thal_ExN_mm_merge = SplitObject(thal_ExN_mm_merge, split.by = "data_set")
thal_ExN_mm_merge <- lapply(X = thal_ExN_mm_merge, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
features_thal_mm <- SelectIntegrationFeatures(object.list = thal_ExN_mm_merge)
thal_ExN_mm_merge <- lapply(X = thal_ExN_mm_merge, FUN = function(x) {
  x <- ScaleData(x, features = features_thal_mm, verbose = FALSE)
  x <- RunPCA(x, features = features_thal_mm, verbose = FALSE)
})
thal_ExN_mm_merge_cca <- FindIntegrationAnchors(object.list = thal_ExN_mm_merge, anchor.features = features_thal_mm, reduction="cca")

rm(thal_ExN_mm_merge)

thal_ExN_mm_merge_cca <- IntegrateData(anchorset = thal_ExN_mm_merge_cca)
DefaultAssay(thal_ExN_mm_merge_cca) <- "integrated"

thal_ExN_mm_merge_cca = ScaleData(thal_ExN_mm_merge_cca, verbose = FALSE) %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(thal_ExN_mm_merge_cca, ndims = 50)
DimHeatmap(thal_ExN_mm_merge_cca, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(thal_ExN_mm_merge_cca, dims = c(16:30), cells = 500, balanced = TRUE)

thal_ExN_mm_merge_cca <- RunUMAP(thal_ExN_mm_merge_cca, dims = 1:10)
DimPlot(thal_ExN_mm_merge_cca, group.by = "data_set", reduction = "umap", pt.size = 0.1, label=F, raster = 10^4, label.size = 3, repel = T)
DimPlot(thal_ExN_mm_merge_cca, group.by = "cluster", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3, repel = T)

thal_ExN_mm_merge_cca <- FindNeighbors(thal_ExN_mm_merge_cca, reduction = "pca", dims = 1:10) %>% FindClusters(resolution = 0.8) #14 clusters
DimPlot(thal_ExN_mm_merge_cca, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)

# Explore scores from top PCs
FeaturePlot(thal_ExN_mm_merge_cca, features = "PC_1", reduction = "umap", raster = 10^4, cols = colorspace::darken(rev(matlab::jet.colors(20))))
FeaturePlot(thal_ExN_mm_merge_cca, features = "PC_2", reduction = "umap", raster = 10^4, cols = colorspace::darken(rev(matlab::jet.colors(20))))
# PC_1: MDT/Thal vs habenula
# PC_2: MDT vs. PVT (primary-secondary-tertiary)

pc1ord_thal_ExN_mm_merge_cca=tapply(thal_ExN_mm_merge_cca@reductions$pca@cell.embeddings[,"PC_1"], thal_ExN_mm_merge_cca$integrated_snn_res.0.8, median)
pc1ord_thal_ExN_mm_merge_cca[order(pc1ord_thal_ExN_mm_merge_cca)]
pc2ord_thal_ExN_mm_merge_cca=tapply(thal_ExN_mm_merge_cca@reductions$pca@cell.embeddings[,"PC_2"], thal_ExN_mm_merge_cca$integrated_snn_res.0.8, median)
pc2ord_thal_ExN_mm_merge_cca[order(pc2ord_thal_ExN_mm_merge_cca)]
Idents(thal_ExN_mm_merge_cca) = "integrated_snn_res.0.8"
hclust_thal_ExN_mm_merge_cca <- BuildClusterTree(thal_ExN_mm_merge_cca, dims = 1:10)
PlotClusterTree(hclust_thal_ExN_mm_merge_cca)

# ExN cluster names: order clusters by PC_2 score (but keep major groupings separate)
thal_ExN_clust_mm=plyr::mapvalues(thal_ExN_mm_merge_cca$integrated_snn_res.0.8, 
                                  from = c(9,1,4,0,6,5,2, 14, 13, 15, 17, 16, 8,12,10,11,18,7,3),
                                  to = paste0("ExN_M", 1:19))#
thal_ExN_mm_merge_cca$ExN_clusters_mm = factor(thal_ExN_clust_mm, levels = paste0("ExN_M",1:19))
Idents(thal_ExN_mm_merge_cca) = "ExN_clusters_mm"

DimPlot(thal_ExN_mm_merge_cca, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3, repel = T)

# annotate nuclei based on marker genes and Allen ISH (see suppl. fig. 5f)
thal_ExN_nuclei_mm=plyr::mapvalues(thal_ExN_mm_merge_cca$integrated_snn_res.0.8, 
                                   from = c(9,1,4,0,6,5,2, 14, 13, 15, 17, 16, 8,12,10,11,18,7,3),
                                   to = c(rep("MDT",3),rep("MDT/PVT",2),rep("PVT",2),"VB","AD","PF",rep("Other",2), rep("LHb",2), rep("MHb",5)))

levels_nuclei_mm = c("MDT","MDT/PVT","PVT","VB","AD","PF","Other","LHb","MHb")
thal_ExN_mm_merge_cca$nuclei = factor(thal_ExN_nuclei_mm, levels = levels_nuclei_mm)

DimPlot(thal_ExN_mm_merge_cca, group.by = "nuclei", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 5)

DimPlot(thal_ExN_mm_merge_cca, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3, repel = T, group.by = "integrated_snn_res.0.8")
Idents(thal_ExN_mm_merge_cca) = "integrated_snn_res.0.8"

markers_thal_ExN_mm_merge_cca = FindAllMarkers(thal_ExN_mm_merge_cca, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_thal_ExN_mm_merge_cca,"markers_thal_ExN_mm_merge_cca.csv")

# Suppl. fig. 4b

sup_fig4b.1 = DimPlot(thal_ExN_mm_merge_cca, group.by = "ExN_clusters_mm", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3) + NoLegend() + theme(plot.title = element_blank())

sup_fig4b.2 = DimPlot(thal_ExN_mm_merge_cca, group.by = "cluster", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, repel = T) + NoLegend() + theme(plot.title = element_blank())


# Integration with PVT (Gao et al., GSE208707)

pvt_mouse = readRDS("2023-01-11_pvt-labeled_clusters.rds")
pvt_mouse$data_set = "mouse_PVT_NIMH"
idx_mitoribo_pvt = grep("^mt-|^Rpl|^Rps",rownames(pvt_mouse))
pvt_mouse = subset(pvt_mouse, features = rownames(pvt_mouse)[-idx_mitoribo_pvt])

PVT_mmerge = merge (thal_ExN_mm_merge_cca, pvt_mouse, merge.data = FALSE)
table(PVT_mmerge$data_set)

PVT_mmerge = SplitObject(PVT_mmerge, split.by = "data_set")
PVT_mmerge <- lapply(X = PVT_mmerge, FUN = function(x) {
  DefaultAssay(x) = "RNA"
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
features_PVT_mmerge <- SelectIntegrationFeatures(object.list = PVT_mmerge)
PVT_mmerge <- lapply(X = PVT_mmerge, FUN = function(x) {
  x <- ScaleData(x, features = features_PVT_mmerge, verbose = FALSE)
  x <- RunPCA(x, features = features_PVT_mmerge, verbose = FALSE)
})
PVT_mmerge_rpca <- FindIntegrationAnchors(object.list = PVT_mmerge, anchor.features = features_PVT_mmerge, reduction="rpca")
rm(PVT_mmerge)
PVT_mmerge_rpca <- IntegrateData(anchorset = PVT_mmerge_rpca)
DefaultAssay(PVT_mmerge_rpca) <- "integrated"

PVT_mmerge_rpca = ScaleData(PVT_mmerge_rpca, verbose = FALSE) %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(PVT_mmerge_rpca, ndims = 50)
DimHeatmap(PVT_mmerge_rpca, dims = c(1:15), cells = 500, balanced = TRUE)

PVT_mmerge_rpca <- RunUMAP(PVT_mmerge_rpca, dims = 1:10)
PVT_mmerge_rpca$PVT_clust = plyr::mapvalues(PVT_mmerge_rpca$cluster.ids, from = paste0("PVT",1:5), to = paste0("PVT",1:5, c(" (P)", " (edge)", " (AL)", " (AM)", " (pan)")))

DimPlot(PVT_mmerge_rpca, group.by = "data_set", reduction = "umap", pt.size = 0.1, label=F, raster = 10^4, label.size = 3, repel = T)
DimPlot(PVT_mmerge_rpca, group.by = "PVT_clust", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, repel = T)
DimPlot(PVT_mmerge_rpca, group.by = "ExN_clusters_mm", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, repel = T)

library(lolR)
idx_pvt_predict = PVT_mmerge_rpca$data_set=='mouse_PVT_NIMH'
idx_pvt_train = PVT_mmerge_rpca$data_set!='mouse_PVT_NIMH'

mat_pvt_train = PVT_mmerge_rpca@reductions$pca@cell.embeddings[idx_pvt_train,1:10]
mat_pvt_predict = PVT_mmerge_rpca@reductions$pca@cell.embeddings[idx_pvt_predict,1:10]

nc_pvt_train = lol.classify.nearestCentroid (X = mat_pvt_train,
                                             Y = PVT_mmerge_rpca$ExN_clusters_mm[idx_pvt_train])
nc_pvt_predict = predict(nc_pvt_train, mat_pvt_predict)

df_nc_pvt_pred = data.frame(predicted=factor(nc_pvt_predict, levels = paste0("ExN_M",1:19)), original=factor(PVT_mmerge_rpca$PVT_clust[idx_pvt_predict]))
tbl_nc_pvt_pred = as.data.frame.matrix(table(df_nc_pvt_pred))
tbl_nc_pvt_pred = apply(tbl_nc_pvt_pred, 2, function(x){x/sum(x)})


library(ComplexHeatmap)
hm_pvt_pred = Heatmap(tbl_nc_pvt_pred,col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_names_side = "bottom",
                      heatmap_legend_param = list(color_bar="continuous", title="Fraction    "), cluster_columns = F, cluster_rows = F)

# Integration with Habenula neurons (Wallace et al., need to recluster)
#from:  https://doi.org/10.7910/DVN/2VFWF6

hb_data = readRDS("hab_batch1.rds")
hb_data = UpdateSeuratObject(hb_data)

hb_data = NormalizeData(hb_data, normalization.method = "LogNormalize", scale.factor = 10000)
hb_data = FindVariableFeatures(hb_data, selection.method = "vst", nfeatures = 2000)
hb_data = ScaleData(hb_data)

hb_data = RunPCA(hb_data, npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(hb_data, ndims = 50)
DimHeatmap(hb_data, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(hb_data, dims = c(16:30), cells = 500, balanced = TRUE)

hb_data <- RunUMAP(hb_data, dims = 1:30)
DimPlot(hb_data, reduction = "umap", pt.size = 0.1, label=T)
FeaturePlot(hb_data, features = "Snap25", reduction = "umap", raster = 10^4)
FeaturePlot(hb_data, features = "nFeature_RNA", reduction = "umap", raster = 10^4)

hb_data <- FindNeighbors(hb_data, reduction = "pca", dims = 1:30) %>% FindClusters(resolution = 0.5) #20 clusters
labels_hb_neuron = plyr::mapvalues(hb_data$RNA_snn_res.0.5, from = c(1:4,7,9,10,12,14, 0,5,6,8,11,13,15:19), 
                                   to = c(rep("Neurons", 9), rep("Non-neurons",11)))

hb_data$labels_neuron = labels_hb_neuron
DimPlot(hb_data, reduction = "umap", pt.size = 0.1, label=T, group.by = "labels_neuron")

idx_mitoribo_hb = grep("^mt-|^Rpl|^Rps",rownames(hb_data))
hb_neurons = subset(hb_data, subset = labels_neuron == "Neurons" & nFeature_RNA > 1000, features = rownames(hb_data)[-idx_mitoribo_hb])
hb_neurons$data_set = "mouse_habenula"

hb_neurons = NormalizeData(hb_neurons, normalization.method = "LogNormalize", scale.factor = 10000)
hb_neurons = FindVariableFeatures(hb_neurons, selection.method = "vst", nfeatures = 2000)
hb_neurons = ScaleData(hb_neurons)

hb_neurons = RunPCA(hb_neurons, npcs = 50, ndims.print = 1:30, nfeatures.print = 5)
ElbowPlot(hb_neurons, ndims = 50)
DimHeatmap(hb_neurons, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(hb_neurons, dims = c(16:30), cells = 500, balanced = TRUE)

hb_neurons <- RunUMAP(hb_neurons, dims = 1:20)
DimPlot(hb_neurons, reduction = "umap", pt.size = 0.1, label=T)
FeaturePlot(hb_neurons, features = c("Tac2","Gap43"))
hb_neurons <- FindNeighbors(hb_neurons, reduction = "pca", dims = 1:20) %>% FindClusters(resolution = 0.5) #12 clusters

DimPlot(hb_neurons, reduction = "umap", pt.size = 0.1, label=T)

#check markers for Hb subpopulations (hb_markers)
FeaturePlot(hb_neurons, features = hb_markers, ncol = 4)
markers_hb_neurons = FindAllMarkers(hb_neurons, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_hb_neurons, "markers_hb_neurons.csv")
# cluster 11 is partly contaminated by glia (oligos)

# re-annotate Hb neuronal clusters (using names and markers reported in Wallace et al)
hb_neurons$Hb_clust=plyr::mapvalues(hb_neurons$RNA_snn_res.0.5, 
                                    from = c(1,4, 2,0, 11, 5,3,8, 7, 10, 6, 9),
                                    to = c(rep("MHb (V)",2), rep("MHb (L)",2), "MHb-Oligo", rep("MHb (DS)",3), "LHb (HbX)", "LHb (L)", "LHb (OM)", "Thalamus"))

DimPlot(hb_neurons, reduction = "umap", pt.size = 0.1, label=T, group.by = "Hb_clust")


# Integrate re-clustered (and re-annotated) Hb dataset
hbn_mmerge = merge (thal_ExN_mm_merge_cca, hb_neurons, merge.data = FALSE)
table(hbn_mmerge$data_set)

hbn_mmerge = SplitObject(hbn_mmerge, split.by = "data_set")
hbn_mmerge <- lapply(X = hbn_mmerge, FUN = function(x) {
  DefaultAssay(x) = "RNA"
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
features_hbn_mmerge <- SelectIntegrationFeatures(object.list = hbn_mmerge)
hbn_mmerge <- lapply(X = hbn_mmerge, FUN = function(x) {
  x <- ScaleData(x, features = features_hbn_mmerge, verbose = FALSE)
  x <- RunPCA(x, features = features_hbn_mmerge, verbose = FALSE)
})
hbn_mmerge_rpca <- FindIntegrationAnchors(object.list = hbn_mmerge, anchor.features = features_hbn_mmerge, reduction="rpca")
rm(hbn_mmerge)
hbn_mmerge_rpca <- IntegrateData(anchorset = hbn_mmerge_rpca)
DefaultAssay(hbn_mmerge_rpca) <- "integrated"

hbn_mmerge_rpca = ScaleData(hbn_mmerge_rpca, verbose = FALSE) %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(hbn_mmerge_rpca, ndims = 50)
DimHeatmap(hbn_mmerge_rpca, dims = c(1:15), cells = 500, balanced = TRUE)

hbn_mmerge_rpca <- RunUMAP(hbn_mmerge_rpca, dims = 1:10)

DimPlot(hbn_mmerge_rpca, group.by = "data_set", reduction = "umap", pt.size = 0.1, label=F, raster = 10^4, label.size = 3)
DimPlot(hbn_mmerge_rpca, group.by = "Hb_clust", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)
DimPlot(hbn_mmerge_rpca, group.by = "ExN_clusters_mm", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)

library(lolR)
idx_hb_predict = hbn_mmerge_rpca$data_set=='mouse_habenula'
idx_hb_train = hbn_mmerge_rpca$data_set!='mouse_habenula'

mat_hb_train = hbn_mmerge_rpca@reductions$pca@cell.embeddings[idx_hb_train,1:10]
mat_hb_predict = hbn_mmerge_rpca@reductions$pca@cell.embeddings[idx_hb_predict,1:10]

nc_hb_train = lol.classify.nearestCentroid (X = mat_hb_train,
                                            Y = hbn_mmerge_rpca$ExN_clusters_mm[idx_hb_train])
nc_hb_predict = predict(nc_hb_train, mat_hb_predict)

df_nc_hb_pred = data.frame(predicted=factor(nc_hb_predict, levels = paste0("ExN_M",1:19)), original=factor(hbn_mmerge_rpca$Hb_clust[idx_hb_predict]))
tbl_nc_hb_pred = as.data.frame.matrix(table(df_nc_hb_pred))
tbl_nc_hb_pred = apply(tbl_nc_hb_pred, 2, function(x){x/sum(x)})

levels_hb = c("LHb (OM)", "LHb (L)", "LHb (HbX)", "MHb (DS)", "MHb (L)", "MHb (V)", "MHb-Oligo", "Thalamus")

library(ComplexHeatmap)
hm_hb_pred = Heatmap(tbl_nc_hb_pred[,levels_hb],col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_names_side = "bottom",
                     heatmap_legend_param = list(color_bar="continuous", title="Fraction"), cluster_columns = F, cluster_rows = F)

hm_hb_pred

# Suppl. fig. 4c-e

markers_ExN_clust_mm = c("Adarb2","Shisa6","Prkcd","Gabrd",
                         "Calb2","Snca","Col12a1","Sulf1",
                         "Heg1","Adcy2",
                         "Lypd6b","Nova1","Lpar1","Wif1",
                         "Tacr1","Lmo3")

thal_ExN_mm_merge_cca$clust_nuclei = plyr::mapvalues(thal_ExN_mm_merge_cca$ExN_clusters_mm, 
                                                     from = paste0("ExN_M",1:19), 
                                                     to = paste0("ExN_M",1:19, " (", c(rep("MDT",3),rep("MDT/PVT",2),rep("PVT",2),"VB","AD","PF",rep("Other",2), rep("LHb",2), rep("MHb",5)), ")"))

DotPlot(object = thal_ExN_mm_merge_cca, group.by = "clust_nuclei", assay = "RNA", features = markers_ExN_clust_mm) +  theme(axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1)) +  scale_y_discrete(limits=rev) + theme(axis.title = element_blank())

# check if there are some markers distinguishing primary MD (MDc, ExN_M1) from primary somatomotor (VB/VL, ExN_M8)
markers_mm_1v8 = FindMarkers(thal_ExN_mm_merge_cca, ident.1 = "ExN_M1", ident.2 = "ExN_M8")

sup_fig4c.1 = DimPlot(PVT_mmerge_rpca, group.by = "PVT_clust", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, repel = T) + NoLegend() + theme(plot.title = element_blank())

sup_fig4c.2 = grid.grabExpr(draw(Heatmap(tbl_nc_pvt_pred,col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_names_side = "bottom", heatmap_legend_param = list(color_bar="continuous", title="Fraction"), cluster_columns = F, cluster_rows = F)))


sup_fig4d.1 = DimPlot(hbn_mmerge_rpca, group.by = "Hb_clust", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, repel = T) + NoLegend() + theme(plot.title = element_blank())

sup_fig4d.2 = grid.grabExpr(draw(Heatmap(tbl_nc_hb_pred[,levels_hb],col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_names_side = "bottom",heatmap_legend_param = list(color_bar="continuous", title="Fraction"), cluster_columns = F, cluster_rows = F)))

sup_fig4e.1 = DotPlot(object = thal_ExN_mm_merge_cca, group.by = "clust_nuclei", assay = "RNA", features = markers_ExN_clust_mm) +  theme(axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1, colour = c(1,1,2, 1,1,2, 1,1,rep(2,3), rep(1,5)))) +  scale_y_discrete(limits=rev) + theme(axis.title = element_blank())

library(cowplot)

sup_fig4_ab = plot_grid(sup_fig4a.1, sup_fig4a.2, sup_fig4a.3, sup_fig4b.1, sup_fig4b.2, 
                        rel_widths = c(1,.6,1.4, 1,1), labels = c("a","","","b",""), nrow = 1)

sup_fig4_cde = plot_grid(sup_fig4c.1, sup_fig4c.2, sup_fig4d.1, sup_fig4d.2, NULL, sup_fig4e.1,
                         rel_widths = c(1,.54, 1,.66, .02, 1.78),  labels = c("c","","d","", "", "e"), nrow = 1)

sup_fig4_all = plot_grid(sup_fig4_ab, sup_fig4_cde, NULL, rel_heights = c(1,1,.65), labels = c("","","f"), nrow = 3)

pdf("sup_fig4_all.pdf", w=5*4.8, h=2.65*4.6, useDingbats = F)
sup_fig4_all
dev.off()
