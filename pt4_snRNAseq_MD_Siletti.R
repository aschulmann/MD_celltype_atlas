
library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
sessionInfo()

# Variables defined in scripts for HBCC and MSSM:
# MDT_hbcc_fffh
# MDT_mssm6_fffh

# Annotate cell classes for MSSM (6 samples, incl. 2 outliers)
thal_mssm6_cclass=plyr::mapvalues(MDT_mssm6_fffh$seurat_clusters, 
                                  from = c(3,21, 0,1, 2,27, 25,26, 5,24, 10,13, 17),
                                  to = c(rep("Astro",2),rep("Oligo",2),rep("OPC",2),rep("Epend.ChPl",2),"Micro","T.cell",rep("Endo.Peri",2),"VLMC"))

thal_mssm6_cclass=plyr::mapvalues(thal_mssm6_cclass, 
                                  from = c(6,7, 16,22,23,28, 4,8,12, 9,11,14,15,18,19,20),
                                  to = c(rep("InN_SOX14.pos",2), rep("InN_SOX14.neg",4), rep("ExN_SLC17A6",3), rep("ExN_SLC17A7",7)))

levels_thal_mssm6_cclass = c(dodgerblue="ExN_SLC17A6", dodgerblue4="ExN_SLC17A7", forestgreen="InN_SOX14.pos", darkolivegreen="InN_SOX14.neg", indianred="Astro", orange="Oligo", tomato="OPC", purple="Epend.ChPl", maroon="Micro", maroon="T.cell", hotpink="Endo.Peri", hotpink3="VLMC")
MDT_mssm6_fffh$cclass = factor(thal_mssm6_cclass, levels = levels_thal_mssm6_cclass)
Idents(MDT_mssm6_fffh) = "cclass"

# Re-annotate cell classes for HBCC (following similar nomenclature)
thal_hbcc_cclass=plyr::mapvalues(MDT_hbcc_fffh$seurat_clusters, 
                                 from = c(13, 0,8, 5, 11, 22, 2,23, 10,19, 21, 18),
                                 to = c("Astro",rep("Oligo",2),"OPC",rep("Epend.ChPl",2),"Micro","T.cell",rep("Endo.Peri",3),"VLMC"))

thal_hbcc_cclass=plyr::mapvalues(thal_hbcc_cclass, 
                                 from = c(3,6,7, 1,4,9,12,14,15,16,17,20),
                                 to = c(rep("InN (SOX14.pos)",3), rep("ExN (SLC17A6)",9)))

levels_thal_hbcc_cclass = c(dodgerblue="ExN (SLC17A6)", forestgreen="InN (SOX14.pos)", indianred="Astro", orange="Oligo", tomato="OPC", purple="Epend.ChPl", maroon="Micro", maroon="T.cell", hotpink="Endo.Peri", hotpink3="VLMC")
MDT_hbcc_fffh$cclass = factor(thal_hbcc_cclass, levels = levels_thal_hbcc_cclass)
Idents(MDT_hbcc_fffh) = "cclass"

# Download Siletti data for medial thalamus and epithalamus from cellxgene
# Reformat, filter, and recluster

mdt_siletti = readRDS("85e9895c-290e-4637-b772-8569e792815a.rds")
hb_siletti = readRDS("fb6148b1-20ab-4e0e-bb6d-e5d8bb2147f2.rds")

mdt_siletti_count = mdt_siletti@assays$RNA@data
rownames(mdt_siletti_count) = mdt_siletti@assays$RNA@meta.features$Gene

hb_siletti_count = hb_siletti@assays$RNA@data
rownames(hb_siletti_count) = hb_siletti@assays$RNA@meta.features$Gene

unique(rownames(hb_siletti_count)[duplicated(rownames(hb_siletti_count))])

genes_mitoribo_dup_siletti = unique(rownames(hb_siletti_count)[grepl("^MT-|^RPL|^RPS",rownames(hb_siletti_count)) | duplicated(rownames(hb_siletti_count))])

mdt_siletti_count = mdt_siletti_count[!rownames(mdt_siletti_count) %in% genes_mitoribo_dup_siletti,]
hb_siletti_count = hb_siletti_count[!rownames(hb_siletti_count) %in% genes_mitoribo_dup_siletti,]

mdt_siletti_obj = CreateSeuratObject(counts = mdt_siletti_count, meta.data = mdt_siletti@meta.data, min.cells = 10)
hb_siletti_obj = CreateSeuratObject(counts = hb_siletti_count, meta.data = hb_siletti@meta.data, min.cells = 10)

mdt_siletti_obj$data_set = "Siletti"
hb_siletti_obj$data_set = "Siletti"
MDT_hbcc_fffh$data_set = "HBCC"
MDT_mssm6_fffh$data_set = "MSSM"

rm(mdt_siletti,hb_siletti)

# Integrate HBCC & Siletti (CCA)
MDT_hbcc_siletti = merge (MDT_hbcc_fffh, c(mdt_siletti_obj, hb_siletti_obj), merge.data = FALSE)
MDT_hbcc_siletti = SplitObject(MDT_hbcc_siletti, split.by = "data_set")

MDT_hbcc_siletti = lapply(X = MDT_hbcc_siletti, FUN = function(x) {
  x = NormalizeData(x)
  x = FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

features_hbcc_siletti <- SelectIntegrationFeatures(object.list = MDT_hbcc_siletti)

MDT_hbcc_siletti <- lapply(X = MDT_hbcc_siletti, FUN = function(x) {
  x <- ScaleData(x, features = features_hbcc_siletti, verbose = FALSE)
  x <- RunPCA(x, features = features_hbcc_siletti, verbose = FALSE)
})

MDT_hbcc_siletti_cca <- FindIntegrationAnchors(object.list = MDT_hbcc_siletti, anchor.features = features_hbcc_siletti, reduction="cca")
rm(MDT_hbcc_siletti)

MDT_hbcc_siletti_cca <- IntegrateData(anchorset = MDT_hbcc_siletti_cca)
DefaultAssay(MDT_hbcc_siletti_cca) <- "integrated"

# Integrate MSSM (6 samples) & Siletti
MDT_mssm6_siletti = merge (MDT_mssm6_fffh, c(mdt_siletti_obj, hb_siletti_obj), merge.data = FALSE)
MDT_mssm6_siletti = SplitObject(MDT_mssm6_siletti, split.by = "data_set")

MDT_mssm6_siletti = lapply(X = MDT_mssm6_siletti, FUN = function(x) {
  x = NormalizeData(x)
  x = FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

features_mssm6_siletti <- SelectIntegrationFeatures(object.list = MDT_mssm6_siletti)

MDT_mssm6_siletti <- lapply(X = MDT_mssm6_siletti, FUN = function(x) {
  x <- ScaleData(x, features = features_mssm6_siletti, verbose = FALSE)
  x <- RunPCA(x, features = features_mssm6_siletti, verbose = FALSE)
})

MDT_mssm6_siletti_cca <- FindIntegrationAnchors(object.list = MDT_mssm6_siletti, anchor.features = features_mssm6_siletti, reduction="cca")
rm(MDT_mssm6_siletti)

MDT_mssm6_siletti_cca <- IntegrateData(anchorset = MDT_mssm6_siletti_cca)
DefaultAssay(MDT_mssm6_siletti_cca) <- "integrated"

# Make UMAPs and figures (MSSM6 & Siletti)
MDT_mssm6_siletti_cca = ScaleData(MDT_mssm6_siletti_cca, verbose = FALSE)
MDT_mssm6_siletti_cca = RunPCA(MDT_mssm6_siletti_cca, ndims.print = 1:5, nfeatures.print = 5)
MDT_mssm6_siletti_cca <- RunUMAP(MDT_mssm6_siletti_cca, dims = 1:30)

# consolidate names when only few cells (MSSM6 & Siletti)
MDT_mssm6_siletti_cca$superclust = plyr::mapvalues(MDT_mssm6_siletti_cca$supercluster_term, from = levels_Siletti, 
                                                   to = c("Thalamic excitatory", "Midbrain-derived inhibitory","Splatter",
                                                          "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
                                                          "Upper-layer IT", rep("Deep-layer IT, CT and 6b",2), 
                                                          "Upper rhombic lip", rep("Other neurons",3),
                                                          "Astrocyte", "Oligodendrocyte","Oligodendrocyte precursor","Committed oligodendrocyte precursor",
                                                          "Ependymal", "Microglia", "Miscellaneous", "Vascular","Fibroblast"))

MDT_mssm6_siletti_cca$superclust = factor(MDT_mssm6_siletti_cca$superclust, 
                                          levels = levels_superclust)

MDT_mssm6_siletti_cca$cclass = factor(MDT_mssm6_siletti_cca$cclass, levels = levels_thal_mssm6_cclass)

p_mssm6_siletti$data$superclust = MDT_mssm6_siletti_cca$superclust

# Make UMAPs and figures (HBCC & Siletti)
MDT_hbcc_siletti_cca = readRDS("MDT_hbcc_siletti_cca.rds")
MDT_hbcc_siletti_cca = ScaleData(MDT_hbcc_siletti_cca, verbose = FALSE)
MDT_hbcc_siletti_cca = RunPCA(MDT_hbcc_siletti_cca, ndims.print = 1:5, nfeatures.print = 5)
MDT_hbcc_siletti_cca <- RunUMAP(MDT_hbcc_siletti_cca, dims = 1:30)

MDT_mssm6_siletti_cca = readRDS("MDT_mssm6_siletti_cca.rds")
MDT_mssm6_siletti_cca = ScaleData(MDT_mssm6_siletti_cca, verbose = FALSE)
MDT_mssm6_siletti_cca = RunPCA(MDT_mssm6_siletti_cca, ndims.print = 1:5, nfeatures.print = 5)
MDT_mssm6_siletti_cca <- RunUMAP(MDT_mssm6_siletti_cca, dims = 1:30)

# consolidate names & define factor levels (HBCC & Siletti, MSSM4 & Siletti)
levels_Siletti = c("Thalamic excitatory", "Midbrain-derived inhibitory","Splatter",
                   "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
                   "Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer corticothalamic and 6b", 
                   "Upper rhombic lip", "Eccentric medium spiny neuron", "Amygdala excitatory", "Cerebellar inhibitory",
                   "Astrocyte", "Oligodendrocyte","Oligodendrocyte precursor","Committed oligodendrocyte precursor",
                   "Ependymal", "Microglia", "Miscellaneous", "Vascular","Fibroblast")

levels_superclust = c("Thalamic excitatory", "Midbrain-derived inhibitory","Splatter",
                      "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
                      "Upper-layer IT", "Deep-layer IT, CT and 6b", 
                      "Upper rhombic lip", "Other neurons",
                      "Astrocyte", "Oligodendrocyte","Oligodendrocyte precursor","Committed oligodendrocyte precursor",
                      "Ependymal", "Microglia", "Miscellaneous", "Vascular","Fibroblast")

MDT_hbcc_siletti_cca$superclust = plyr::mapvalues(MDT_hbcc_siletti_cca$supercluster_term, from = levels_Siletti, 
                                                  to = c("Thalamic excitatory", "Midbrain-derived inhibitory","Splatter",
                                                         "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
                                                         "Upper-layer IT", rep("Deep-layer IT, CT and 6b",2), 
                                                         "Upper rhombic lip", rep("Other neurons",3),
                                                         "Astrocyte", "Oligodendrocyte","Oligodendrocyte precursor","Committed oligodendrocyte precursor",
                                                         "Ependymal", "Microglia", "Miscellaneous", "Vascular","Fibroblast"))

MDT_hbcc_siletti_cca$superclust = factor(MDT_hbcc_siletti_cca$superclust, 
                                         levels = levels_superclust)

MDT_mssm6_siletti_cca$superclust = plyr::mapvalues(MDT_mssm6_siletti_cca$supercluster_term, from = levels_Siletti, 
                                                   to = c("Thalamic excitatory", "Midbrain-derived inhibitory","Splatter",
                                                          "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
                                                          "Upper-layer IT", rep("Deep-layer IT, CT and 6b",2), 
                                                          "Upper rhombic lip", rep("Other neurons",3),
                                                          "Astrocyte", "Oligodendrocyte","Oligodendrocyte precursor","Committed oligodendrocyte precursor",
                                                          "Ependymal", "Microglia", "Miscellaneous", "Vascular","Fibroblast"))

MDT_hbcc_siletti_cca$cclass = factor(MDT_hbcc_siletti_cca$cclass, levels = levels_thal_hbcc_cclass)

# Nearest neighbor classification (HBCC & Siletti)
library(lolR)
idx_hbcc_siletti_train = MDT_hbcc_siletti_cca$data_set=='Siletti'
idx_hbcc_siletti_predict = MDT_hbcc_siletti_cca$data_set=='HBCC'

mat_hbcc_siletti_train = MDT_hbcc_siletti_cca@reductions$pca@cell.embeddings[idx_hbcc_siletti_train,1:30]
mat_hbcc_siletti_predict = MDT_hbcc_siletti_cca@reductions$pca@cell.embeddings[idx_hbcc_siletti_predict,1:30]

nc_hbcc_siletti_train = lol.classify.nearestCentroid (X = mat_hbcc_siletti_train,
                                                      Y = MDT_hbcc_siletti_cca$superclust[idx_hbcc_siletti_train])
nc_hbcc_siletti_predict = predict(nc_hbcc_siletti_train, mat_hbcc_siletti_predict)

df_nc_hbcc_siletti_pred = data.frame(predicted=factor(nc_hbcc_siletti_predict), orig_clust=factor(MDT_hbcc_siletti_cca$cclass[idx_hbcc_siletti_predict]), orig_pseudonym=MDT_hbcc_siletti_cca$pseudonym[idx_hbcc_siletti_predict])
tbl_nc_hbcc_siletti_pred_clust = as.data.frame.matrix(table(df_nc_hbcc_siletti_pred[,1:2]))
tbl_nc_hbcc_siletti_pred_clust = apply(tbl_nc_hbcc_siletti_pred_clust, 2, function(x){x/sum(x)})

library(ComplexHeatmap)
hm_hbcc_siletti_pred_clust = Heatmap(tbl_nc_hbcc_siletti_pred_clust[levels_superclust,levels_thal_hbcc_cclass],
                                     col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2),
                                     heatmap_legend_param = list(color_bar="continuous", title="Fraction         "), cluster_columns = F, cluster_rows = F, row_names_side = "left")

# Nearest neighbor classification (MSSM6 & Siletti)
idx_mssm6_siletti_train = MDT_mssm6_siletti_cca$data_set=='Siletti'
idx_mssm6_siletti_predict = MDT_mssm6_siletti_cca$data_set=='MSSM'

mat_mssm6_siletti_train = MDT_mssm6_siletti_cca@reductions$pca@cell.embeddings[idx_mssm6_siletti_train,1:30]
mat_mssm6_siletti_predict = MDT_mssm6_siletti_cca@reductions$pca@cell.embeddings[idx_mssm6_siletti_predict,1:30]

nc_mssm6_siletti_train = lol.classify.nearestCentroid (X = mat_mssm6_siletti_train,
                                                       Y = MDT_mssm6_siletti_cca$superclust[idx_mssm6_siletti_train])
nc_mssm6_siletti_predict = predict(nc_mssm6_siletti_train, mat_mssm6_siletti_predict)

df_nc_mssm6_siletti_pred = data.frame(predicted=factor(nc_mssm6_siletti_predict), orig_clust=factor(MDT_mssm6_siletti_cca$cclass[idx_mssm6_siletti_predict]), orig_pseudonym=MDT_mssm6_siletti_cca$pseudonym[idx_mssm6_siletti_predict])
tbl_nc_mssm6_siletti_pred_clust = as.data.frame.matrix(table(df_nc_mssm6_siletti_pred[,1:2]))
tbl_nc_mssm6_siletti_pred_clust = apply(tbl_nc_mssm6_siletti_pred_clust, 2, function(x){x/sum(x)})

library(ComplexHeatmap)
hm_mssm6_siletti_pred_clust = Heatmap(tbl_nc_mssm6_siletti_pred_clust[levels_superclust,levels_thal_mssm6_cclass],
                                      col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2),
                                      heatmap_legend_param = list(color_bar="continuous", title="Fraction"), cluster_columns = F, cluster_rows = F, row_names_side = "left")

# Suppl. fig. 1a-d

p_hbcc_pseudonym = DimPlot(MDT_hbcc_fffh, reduction = "umap", raster = Inf, group.by = "pseudonym", label = F, pt.size = .05) + theme(plot.title = element_blank())
p_hbcc_pseudonym$data$cclass = MDT_hbcc_fffh$cclass
sup_fig1a.1 = LabelClusters(p_hbcc_pseudonym, id = "cclass")
sup_fig1a.1$layers[[1]]$aes_params$stroke <- 0

p_mssm6_pseudonym = DimPlot(MDT_mssm6_fffh, reduction = "umap", raster = Inf, group.by = "pseudonym", label = F, pt.size = .05) + theme(plot.title = element_blank())
p_mssm6_pseudonym$data$cclass = MDT_mssm6_fffh$cclass
sup_fig1a.2 = LabelClusters(p_mssm6_pseudonym, id = "cclass")
sup_fig1a.2$layers[[1]]$aes_params$stroke <- 0

df_mdt_hbcc = data.frame(MDT_hbcc_fffh@meta.data)
sup_fig1b.1 = ggplot(data = df_mdt_hbcc, aes(x=pseudonym,fill=cclass)) + geom_bar(position="fill") + scale_fill_manual(values = names(levels_thal_hbcc_cclass))  +theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust=1), legend.title=element_blank()) + labs(x="Sample ID", y="Proportion")

df_mdt_mssm6 = data.frame(MDT_mssm6_fffh@meta.data)
sup_fig1b.2 = ggplot(data = df_mdt_mssm6, aes(x=pseudonym,fill=cclass)) + geom_bar(position="fill") + scale_fill_manual(values = names(levels_thal_mssm6_cclass))  +theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust=1), legend.title=element_blank()) + labs(x="Sample ID", y="Proportion")

p_hbcc_siletti = DimPlot(MDT_hbcc_siletti_cca, reduction = "umap", raster = Inf, group.by = "data_set", label = F, pt.size = .05) + theme(plot.title = element_blank())
p_hbcc_siletti$data$cclass = MDT_hbcc_siletti_cca$cclass
sup_fig1c.1 = LabelClusters(p_hbcc_siletti, id = "cclass", max.overlaps =100)
sup_fig1c.1$layers[[1]]$aes_params$stroke <- 0

p_mssm6_siletti = DimPlot(MDT_mssm6_siletti_cca, reduction = "umap", raster = Inf, group.by = "data_set", label = F, pt.size = .05) + theme(plot.title = element_blank())
p_mssm6_siletti$data$cclass = MDT_mssm6_siletti_cca$cclass
sup_fig1c.2 = LabelClusters(p_mssm6_siletti, id = "cclass", max.overlaps =100)
sup_fig1c.2$layers[[1]]$aes_params$stroke <- 0

library(grid)
sup_fig1d.1 = grid.grabExpr(draw(hm_hbcc_siletti_pred_clust))
sup_fig1d.2 = grid.grabExpr(draw(hm_mssm6_siletti_pred_clust))

# combine plots
library(cowplot)
sup_fig1_abcd = plot_grid(sup_fig1a.1, sup_fig1b.1, sup_fig1c.1, NULL, sup_fig1d.1,
                          sup_fig1a.2, sup_fig1b.2, sup_fig1c.2, NULL, sup_fig1d.2, 
                          rel_widths = c(2, 1.4, 2, .15, 1.85), ncol = 5, labels = letters[1:4])

# ExN (HBCC & MSSM4) integration with Siletti

# download thalamic excitatory neuron subset (from any ROIs) from cellxgene, reformat & filter
Thal_ExN_siletti = readRDS("Thal_ExN_5616e2f9-0c26-45b8-9a23-a589d32c4dde.rds")
Thal_ExN_siletti_count = Thal_ExN_siletti@assays$RNA@data
rownames(Thal_ExN_siletti_count) = Thal_ExN_siletti@assays$RNA@meta.features$Gene
genes_mitoribo_dup_siletti = unique(rownames(Thal_ExN_siletti_count)[grepl("^MT-|^RPL|^RPS",rownames(Thal_ExN_siletti_count)) | duplicated(rownames(Thal_ExN_siletti_count))])
Thal_ExN_siletti_count = Thal_ExN_siletti_count[!rownames(Thal_ExN_siletti_count) %in% genes_mitoribo_dup_siletti,]
Thal_ExN_siletti_obj = CreateSeuratObject(counts = Thal_ExN_siletti_count, meta.data = Thal_ExN_siletti@meta.data, min.cells = 10)
rm(Thal_ExN_siletti,Thal_ExN_siletti_count)

# integrate with ExN (HBCC & Siletti)
# MDT_ExN_cca_bb defined in script for ExN

MDT_ExN_cca_bb$data_set = MDT_ExN_cca_bb$brainbank
Thal_ExN_siletti_obj$data_set = "Siletti"

Thal_ExN_hbcc_mssm_siletti = merge (MDT_ExN_cca_bb, Thal_ExN_siletti_obj, merge.data = FALSE)
Thal_ExN_hbcc_mssm_siletti = SplitObject(Thal_ExN_hbcc_mssm_siletti, split.by = "data_set")

Thal_ExN_hbcc_mssm_siletti = lapply(X = Thal_ExN_hbcc_mssm_siletti, FUN = function(x) {
  DefaultAssay(x) = "RNA"
  x = NormalizeData(x)
  x = FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

features_ExN_hbcc_mssm_siletti <- SelectIntegrationFeatures(object.list = Thal_ExN_hbcc_mssm_siletti)

Thal_ExN_hbcc_mssm_siletti <- lapply(X = Thal_ExN_hbcc_mssm_siletti, FUN = function(x) {
  x <- ScaleData(x, features = features_ExN_hbcc_mssm_siletti, verbose = FALSE)
  x <- RunPCA(x, features = features_ExN_hbcc_mssm_siletti, verbose = FALSE)
})

Thal_ExN_hbcc_mssm_siletti_cca <- FindIntegrationAnchors(object.list = Thal_ExN_hbcc_mssm_siletti, anchor.features = features_ExN_hbcc_mssm_siletti, reduction="rpca")
rm(Thal_ExN_hbcc_mssm_siletti)

Thal_ExN_hbcc_mssm_siletti_cca <- IntegrateData(anchorset = Thal_ExN_hbcc_mssm_siletti_cca)
DefaultAssay(Thal_ExN_hbcc_mssm_siletti_cca) <- "integrated"

Thal_ExN_hbcc_mssm_siletti_cca = ScaleData(Thal_ExN_hbcc_mssm_siletti_cca, verbose = FALSE)
Thal_ExN_hbcc_mssm_siletti_cca = RunPCA(Thal_ExN_hbcc_mssm_siletti_cca, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(Thal_ExN_hbcc_mssm_siletti_cca, ndims = 50)
DimHeatmap(Thal_ExN_hbcc_mssm_siletti_cca, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(Thal_ExN_hbcc_mssm_siletti_cca, dims = c(16:30), cells = 500, balanced = TRUE)

Thal_ExN_hbcc_mssm_siletti_cca <- RunUMAP(Thal_ExN_hbcc_mssm_siletti_cca, dims = 1:30)
p_hbcc_mssm_siletti = DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = Inf, group.by = "data_set", label = F, pt.size = .05) + theme(plot.title = element_blank())

DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = 10^4, group.by = "roi", label = T, repel = T) + NoLegend()
DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = 10^4, group.by = "ExN_clusters", label = T) + NoLegend()
DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = 10^4, group.by = "cluster_id", label = T) + NoLegend()

# Nearest neighbor classification
library(lolR)

idx_ExN_hbcc_mssm_siletti_train = Thal_ExN_hbcc_mssm_siletti_cca$data_set=='Siletti'
idx_ExN_hbcc_mssm_predict = Thal_ExN_hbcc_mssm_siletti_cca$data_set!='Siletti'

mat_ExN_hbcc_mssm_siletti_train = Thal_ExN_hbcc_mssm_siletti_cca@reductions$pca@cell.embeddings[idx_ExN_hbcc_mssm_siletti_train,1:30]
mat_ExN_hbcc_mssm_predict = Thal_ExN_hbcc_mssm_siletti_cca@reductions$pca@cell.embeddings[idx_ExN_hbcc_mssm_predict,1:30]

nc_ExN_hbcc_mssm_siletti_train = lol.classify.nearestCentroid (X = mat_ExN_hbcc_mssm_siletti_train,
                                                               Y = Thal_ExN_hbcc_mssm_siletti_cca$cluster_id[idx_ExN_hbcc_mssm_siletti_train])
nc_ExN_hbcc_mssm_siletti_predict = predict(nc_ExN_hbcc_mssm_siletti_train, mat_ExN_hbcc_mssm_predict)

df_nc_ExN_hbcc_mssm_siletti_pred = data.frame(predicted=factor(nc_ExN_hbcc_mssm_siletti_predict), ExN_cluster=factor(Thal_ExN_hbcc_mssm_siletti_cca$ExN_clusters[idx_ExN_hbcc_mssm_predict]))
tbl_nc_ExN_hbcc_mssm_siletti_pred_clust = as.data.frame.matrix(table(df_nc_ExN_hbcc_mssm_siletti_pred[,1:2]))
tbl_nc_ExN_hbcc_mssm_siletti_pred_clust = apply(tbl_nc_ExN_hbcc_mssm_siletti_pred_clust, 2, function(x){x/sum(x)})

library(ComplexHeatmap)
hm_ExN_hbcc_mssm_siletti_pred = Heatmap(tbl_nc_ExN_hbcc_mssm_siletti_pred_clust[,paste0("ExN_H",1:7)],
                                        col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), row_title = "HBCA thalamic excitatory\ncluster number",
                                        heatmap_legend_param = list(color_bar="continuous", title="Fraction   "), cluster_columns = F, cluster_rows = F, row_names_side = "left")

# Suppl. Fig. 1i-l
hm_ExN_hbcc_mssm_siletti_pred = grid.grabExpr(draw(hm_ExN_hbcc_mssm_siletti_pred))

Thal_ExN_hbcc_mssm_siletti_cca$specROI = gsub("Human MD$","MD",Thal_ExN_hbcc_mssm_siletti_cca$roi)
Thal_ExN_hbcc_mssm_siletti_cca$specROI = gsub("Human ETH","ETH",Thal_ExN_hbcc_mssm_siletti_cca$specROI)
Thal_ExN_hbcc_mssm_siletti_cca$specROI = gsub("Human .*",NA,Thal_ExN_hbcc_mssm_siletti_cca$specROI)

p_silettispecROI = DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = F, pt.size = .05, group.by = "specROI", label = T, repel = T) + NoLegend() + theme(plot.title = element_blank())
p_silettispecROI$layers[[1]]$aes_params$stroke <- 0

p_siletti_exn_clust = DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = F, pt.size = .05, group.by = "ExN_clusters", label = T) + NoLegend() + theme(plot.title = element_blank())
p_siletti_exn_clust$layers[[1]]$aes_params$stroke <- 0

p_siletti_thal_clust_id = DimPlot(Thal_ExN_hbcc_mssm_siletti_cca, reduction = "umap", raster = F, pt.size = .05, group.by = "cluster_id", label = T) + NoLegend() + theme(plot.title = element_blank())
p_siletti_thal_clust_id$layers[[1]]$aes_params$stroke <- 0

# combine plots
library(cowplot)
sup_fig1_ijkl = plot_grid(p_siletti_thal_clust_id, p_siletti_exn_clust, p_silettispecROI, NULL, hm_ExN_hbcc_mssm_siletti_pred, nrow=1, rel_widths = c(1,1,1, .05,.65), labels = c(letters[9:12],""))

pdf("sup_fig1_all.pdf", w=22, h=18, useDingbats = F)
plot_grid(sup_fig1_abcd, sup_fig1_efgh, sup_fig1_ijkl, nrow = 3, rel_heights = c(2,1,1))
dev.off()
