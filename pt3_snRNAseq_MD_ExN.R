
# Using R/4.0

# load libraries

library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
library(harmony)
sessionInfo() # Seurat v 4.0.2

# defined in script for HBCC and MSSM:
# MDT_hbcc_fffh
# MDT_mssm4_fffh

# subset to ExN
MDT_hbcc_ExN = subset(MDT_hbcc_fffh, subset = cclass == "ExN")
MDT_mssm_ExN = subset(MDT_mssm4_fffh, subset = cclass == "ExN")

# integrate HBCC & MSSM (CCA)
MDT_hbcc_mssm_ExN = merge (MDT_hbcc_ExN, MDT_mssm_ExN, merge.data = FALSE)
MDT_hbcc_mssm_ExN$brainbank = factor(strtrim(MDT_hbcc_mssm_ExN$orig.ident, 4))

MDT_ExN_split_bb = SplitObject(MDT_hbcc_mssm_ExN, split.by = "brainbank")

MDT_ExN_split_bb = lapply(X = MDT_ExN_split_bb, FUN = function(x) {
  x = NormalizeData(x)
  x = FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

features_ExN_bb <- SelectIntegrationFeatures(object.list = MDT_ExN_split_bb)

MDT_ExN_split_bb <- lapply(X = MDT_ExN_split_bb, FUN = function(x) {
  x <- ScaleData(x, features = features_ExN_bb, verbose = FALSE)
  x <- RunPCA(x, features = features_ExN_bb, verbose = FALSE)
})

MDT_ExN_cca_bb <- FindIntegrationAnchors(object.list = MDT_ExN_split_bb, anchor.features = features_ExN_bb, reduction="cca")

rm(MDT_hbcc_mssm_ExN, MDT_ExN_split_bb)

MDT_ExN_cca_bb <- IntegrateData(anchorset = MDT_ExN_cca_bb)
DefaultAssay(MDT_ExN_cca_bb) <- "integrated"

MDT_ExN_cca_bb = ScaleData(MDT_ExN_cca_bb, verbose = FALSE)
MDT_ExN_cca_bb = RunPCA(MDT_ExN_cca_bb, ndims.print = 1:5, nfeatures.print = 5)

ElbowPlot(MDT_ExN_cca_bb, ndims = 50)
DimHeatmap(MDT_ExN_cca_bb, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(MDT_ExN_cca_bb, dims = c(16:30), cells = 500, balanced = TRUE)

MDT_ExN_cca_bb <- RunUMAP(MDT_ExN_cca_bb, dims = 1:5)

DimPlot(MDT_ExN_cca_bb, group.by = "brainbank", reduction = "umap", pt.size = 0.1, raster = 10^4)

# Define clusters (naming ordered by PC1)

MDT_ExN_cca_bb <- FindNeighbors(MDT_ExN_cca_bb, reduction = "pca", dims = 1:5) %>% FindClusters(resolution = 0.5) #13 clusters
DimPlot(MDT_ExN_cca_bb, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4)

pc1ord_MDT_ExN_cca_bb=tapply(MDT_ExN_cca_bb@reductions$pca@cell.embeddings[,"PC_1"], MDT_ExN_cca_bb$integrated_snn_res.0.5, median)
pc1ord_MDT_ExN_cca_bb[order(pc1ord_MDT_ExN_cca_bb)]
Idents(MDT_ExN_cca_bb) = "integrated_snn_res.0.5"
hclust_MDT_ExN_cca_bb <- BuildClusterTree(MDT_ExN_cca_bb, dims = 1:5)
PlotClusterTree(hclust_MDT_ExN_cca_bb)

# merge closest clusters (with lowest PC scores): 2,10,8,4
# order clusters by PC_1 score within each subregions)

thal_ExN_clust=plyr::mapvalues(MDT_ExN_cca_bb$integrated_snn_res.0.5, 
                               from = c(2,4,8,10, 5, 0, 3, 1, 7, 9, 11, 6, 12),
                               to = paste0("ExN_H", c(rep(1,4), 2:10)))

MDT_ExN_cca_bb$ExN_clusters = factor(thal_ExN_clust, levels = paste0("ExN_H",1:10))
Idents(MDT_ExN_cca_bb) = "ExN_clusters"

MDT_ExN_cca_bb$ExN_fineclust = factor(paste0("Seurat_clust",MDT_ExN_cca_bb$integrated_snn_res.0.5))

DefaultAssay(MDT_ExN_cca_bb) <- "RNA"
markers_MDT_ExN_cca_bb = FindAllMarkers(MDT_ExN_cca_bb, logfc.threshold = .25, min.pct = .25, max.cells.per.ident = 5000, only.pos = T)
write.csv(markers_MDT_ExN_cca_bb,"markers_MDT_ExN_cca_bb.csv")

FeaturePlot(MDT_ExN_cca_bb, features = "PC_1", reduction = "umap", raster = 10^4, cols = colorspace::darken(rev(matlab::jet.colors(20))))
FeaturePlot(MDT_ExN_cca_bb, features = c("PVALB","GRM1","SHISA6","CALB2","SNCA","FOXP2"), reduction = "umap", combine = TRUE, ncol = 3, raster = 10^4)

# Fig. 1d-f

fig1d = DimPlot(MDT_ExN_cca_bb, reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 4.5) + NoLegend() + aes(alpha = .5)

fig1e = FeaturePlot(MDT_ExN_cca_bb, features = "PC_1", reduction = "umap", raster = 10^4, cols = colorspace::darken(rev(matlab::jet.colors(20)))) + labs(color = "PC1 score") + theme(plot.title = element_blank()) + aes(alpha = .5)

fig1f = DimHeatmap(MDT_ExN_cca_bb, dims = 1, fast=FALSE) + labs(fill = "Z-score") 

# Fig. 1: combine plots 
library(cowplot)
fig1_abc = plot_grid(NULL, fig1b, fig1c, labels = letters[1:3], nrow = 1, rel_widths = c(.6, 1, 1.5))
fig1_def = plot_grid(fig1d, fig1e, fig1f, labels = letters[4:6], nrow = 1, rel_widths = c(1, 1.25, 0.85))

fig1_all = plot_grid(fig1_abc, fig1_def, nrow = 2)

pdf("fig1_all.pdf", w=8.4*2, h=5*2, useDingbats = F)
fig1_all
dev.off()

# Suppl. fig. 1e-h

# for Suppl. fig. 1a-d, see script for Siletti)
# use pseudonyms for sample IDs: MDT_ExN_cca_bb$pseudonym

p_exn_pseudonym = DimPlot(MDT_ExN_cca_bb, reduction = "umap", raster = Inf, group.by = "pseudonym", label = F, pt.size = .2) + theme(plot.title = element_blank())
p_exn_pseudonym$data$clust = MDT_ExN_cca_bb$integrated_snn_res.0.5

sup_fig1e = LabelClusters(p_exn_pseudonym, id = "clust")
sup_fig1e$layers[[1]]$aes_params$stroke <- 0

rafalib::mypar()
PlotClusterTree(hclust_MDT_ExN_cca_bb)
sup_fig1f = recordPlot()

sup_fig1g = FeaturePlot(MDT_ExN_cca_bb, features = c("PVALB","ADARB2","CALB2","SNCA"), reduction = "umap", raster = F, pt.size = .05) 

# use published mouse ThalamoSeq data
# PC1 loadings for 500 variable genes across thalamus
# use Ensembl BioMart to select homologs across species

loadings_pc1_mm_tseq = read.csv("tseq_pc1_loadings.csv", row.names = 1)

genes_human2mouse = read.delim("ens105_human2mouse.txt")
genes_human2mouse_f = genes_human2mouse %>% filter(Mouse.homology.type=="ortholog_one2one", Mouse.orthology.confidence..0.low..1.high.==1, Gene.name!="", Mouse.gene.name!="") %>% dplyr::select(Gene.name, Mouse.gene.name)
idx_dupname = duplicated(paste0(genes_human2mouse_f$Gene.name,"_", genes_human2mouse_f$Mouse.gene.name))
genes_human2mouse_f=droplevels(genes_human2mouse_f[!idx_dupname,])

table(genes_human2mouse_f$Mouse.gene.name %in% rownames(loadings_pc1_mm_tseq)) # 453 conserved genes
loadings_pc1_hs_mdt = MDT_ExN_cca_bb@reductions$pca@feature.loadings[,"PC_1"]
DefaultAssay(MDT_ExN_cca_bb) # integrated assay
table(rownames(MDT_ExN_cca_bb@reductions$pca@feature.loadings) %in% genes_human2mouse_f$Gene.name) # 1,119 conserved genes

df_loadings_pc1 = genes_human2mouse_f %>% filter(Mouse.gene.name %in% rownames(loadings_pc1_mm_tseq), 
                                                 Gene.name %in% rownames(MDT_ExN_cca_bb@reductions$pca@feature.loadings))
df_loadings_pc1$mouse_PC1_loading = loadings_pc1_mm_tseq$PC1[match(df_loadings_pc1$Mouse.gene.name, rownames(loadings_pc1_mm_tseq))]
df_loadings_pc1$human_PC1_loading = loadings_pc1_hs_mdt = MDT_ExN_cca_bb@reductions$pca@feature.loadings[match(df_loadings_pc1$Gene.name, rownames(MDT_ExN_cca_bb@reductions$pca@feature.loadings)),"PC_1"]

library(ggpubr)
sup_fig1h = ggplot(df_loadings_pc1, aes(x=human_PC1_loading, y=mouse_PC1_loading, label=Gene.name)) + geom_point() + geom_smooth(method = "lm") + theme_bw() + geom_text(data = df_loadings_pc1[df_loadings_pc1$Gene.name %in% c("PVALB","ADARB2","CALB2","SNCA"),], vjust=1, hjust = .8, size=3) + labs(x="human PC1 loading (MDT)", y="mouse PC1 loading (transthalamic)")


sup_fig1_efgh = plot_grid(sup_fig1e, sup_fig1f, NULL, sup_fig1g, NULL, sup_fig1h, align = "hv",
                          rel_widths = c(2, 1.4, .1, 2, .1, 1.8), ncol = 6, labels = c("e","f","g","","h",""))

# Random Forest classification for cluster separability

library(caret)
library(doParallel)
cl <- makePSOCKcluster(4)
registerDoParallel(cl)

ctrl=trainControl(method = 'cv', number = 5, savePred=T, classProb=T, verboseIter = TRUE)

#run Random Forest classifier to classify clusters in each projection system using the same genes as used for clustering
df_MDT_ExN.class = data.frame(t(MDT_ExN_cca_bb@assays$integrated@scale.data[MDT_ExN_cca_bb@assays$integrated@var.features,]), classes=MDT_ExN_cca_bb$ExN_clusters)

rf.MDT_ExN=train(classes~., data=df_MDT_ExN.class, method = "rf", tuneGrid=data.frame(mtry=500), trControl = ctrl, verbose=T)

#class probabilities (based on vote from 500 trees)
#rows need to be reordered
prob.rf.MDT_ExN=rf.MDT_ExN$pred[order(rf.MDT_ExN$pred$rowIndex),]
prob.rf.MDT_ExN_summary = apply(prob.rf.MDT_ExN, 1, function(x){x[x[2]]})

#plot UMAP as before, but now use class probabilities as alpha value
df_rf=data.frame(MDT_ExN_cca_bb@reductions$umap@cell.embeddings, cluster=MDT_ExN_cca_bb$ExN_clusters, prob=as.numeric(prob.rf.MDT_ExN_summary))
p_rf=ggplot(aes(x=UMAP_1, y=UMAP_2, color=cluster, alpha=prob), data = df_rf) + geom_point(size=.1) + theme_classic() 

df_clust_medians <- df_rf %>%
  group_by(cluster) %>%
  summarise(
    median_x = median(UMAP_1),
    median_y = median(UMAP_2)
  )

df_rf_intermed = df_rf[df_rf$prob<.75,]

p_rf_wintermed = p_rf + 
  geom_point(data = df_rf_intermed, size=.1, color = "gray", mapping = aes(alpha = prob)) + 
  geom_text(data = df_clust_medians,aes(x = median_x, y = median_y, label = cluster), color = "black", size = 3, inherit.aes = F) + 
  theme(legend.position="none")

prob.rf.MDT_ExN_melt = reshape2::melt(prob.rf.MDT_ExN[,c(2:12)])
colnames(prob.rf.MDT_ExN_melt)[2:3] = c("cluster", "prob")

p_boxplot_rf_prob = ggplot(aes(x=cluster, y=prob, fill=cluster), data = prob.rf.MDT_ExN_melt) + geom_boxplot(outliers = F) + facet_wrap(~obs, ncol=5) + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust=1), legend.position="none")

library(cowplot)

pdf("sup_fig_rf.pdf", width = 16, height = 5, useDingbats = F)
plot_grid(p_rf_wintermed, p_boxplot_rf_prob, rel_widths = c(3,5))
dev.off()
