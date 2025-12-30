
# load libraries

library(data.table)
library(dplyr)
library(ggplot2)
library(Seurat)
library(harmony)
sessionInfo()

# Select genes for cross-species integration: 1-to-1 orthologs
genes_human2mouse = read.delim("Downloads/ens105_human2mouse.txt")
genes_human2mouse_f = genes_human2mouse %>% filter(Mouse.homology.type=="ortholog_one2one", Mouse.orthology.confidence..0.low..1.high.==1, Gene.name!="", Mouse.gene.name!="") %>% dplyr::select(Gene.name, Mouse.gene.name)
idx_dupname = duplicated(paste0(genes_human2mouse_f$Gene.name,"_", genes_human2mouse_f$Mouse.gene.name))
genes_human2mouse_f=droplevels(genes_human2mouse_f[!idx_dupname,])

DefaultAssay(thal_ExN_mm_merge_cca)="RNA"
intergenes_mouse = intersect(rownames(thal_ExN_mm_merge_cca), genes_human2mouse_f$Mouse.gene.name)
genes_human2mouse_ff = droplevels(genes_human2mouse_f[match(intergenes_mouse, genes_human2mouse_f$Mouse.gene.name),])

length(intergenes_mouse) # 15,178 # make sure "RNA" was active assay to consider all genes

# Cross-species integration (CCA)
MDT_mm_ExN_merge = thal_ExN_mm_merge_cca@assays$RNA@counts[intergenes_mouse,]
rownames(MDT_mm_ExN_merge)=genes_human2mouse_ff$Gene.name
MDT_mm_ExN_merge = CreateSeuratObject(counts = MDT_mm_ExN_merge, assay = "RNA", meta.data = thal_ExN_mm_merge_cca@meta.data)

DefaultAssay(MDT_ExN_cca_bb) = "RNA"
MDT_ExN_cca_bb$data_set = paste0("human_MDT_",MDT_ExN_cca_bb$brainbank)
mdt_xspecies = merge(MDT_ExN_cca_bb, MDT_mm_ExN_merge, merge.data = FALSE)
table(mdt_xspecies$data_set)

mdt_xspecies = SplitObject(mdt_xspecies, split.by = "data_set")
mdt_xspecies <- lapply(X = mdt_xspecies, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
features_xspecies <- SelectIntegrationFeatures(object.list = mdt_xspecies)
mdt_xspecies <- lapply(X = mdt_xspecies, FUN = function(x) {
  x <- ScaleData(x, features = features_xspecies, verbose = FALSE)
  x <- RunPCA(x, features = features_xspecies, verbose = FALSE)
})
mdt_xspecies_cca <- FindIntegrationAnchors(object.list = mdt_xspecies, anchor.features = features_xspecies, reduction="cca")
rm(mdt_xspecies)
mdt_xspecies_cca <- IntegrateData(anchorset = mdt_xspecies_cca)
DefaultAssay(mdt_xspecies_cca) <- "integrated"

mdt_xspecies_cca = ScaleData(mdt_xspecies_cca, verbose = T) %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(mdt_xspecies_cca, ndims = 50)
DimHeatmap(mdt_xspecies_cca, dims = c(1:15), cells = 500, balanced = TRUE)
DimHeatmap(mdt_xspecies_cca, dims = c(16:30), cells = 500, balanced = TRUE)

mdt_xspecies_cca <- RunUMAP(mdt_xspecies_cca, dims = 1:10) 

mdt_xspecies_cca$nuclei = factor(mdt_xspecies_cca$nuclei, levels = levels_nuclei_mm)
DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.1, group.by = "nuclei", raster = 10^4, label = T) #+ NoLegend()

mdt_xspecies_cca$ExN_clusters = factor(mdt_xspecies_cca$ExN_clusters, levels = paste0("ExN_H",1:10))
mdt_xspecies_cca$ExN_clusters_mm = factor(mdt_xspecies_cca$ExN_clusters_mm, levels = paste0("ExN_M",1:19))
DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.05, group.by = "ExN_clusters", raster = 10^4, label = T)
DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.05, group.by = "ExN_clusters_mm", raster = 10^4, label = T)

mdt_xspecies_cca$data_set = plyr::mapvalues(mdt_xspecies_cca$data_set, from = c("human_MDT_HBCC", "human_MDT_MSSM", "mouse_MDT_NIMH", "mouse_ThalamoSeq"), to = c("Human (HBCC)", "Human (MSSM)", "Mouse (anatomical)", "Mouse (retrograde)"))
DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.1, group.by = "data_set", raster = 10^6) & scale_color_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)])

# Nearest neighbor classification
library(lolR)
mdt_xspecies_cca$species = gsub(" \\(.*","",mdt_xspecies_cca$data_set)
table(mdt_xspecies_cca$species)

idx_hs = mdt_xspecies_cca$species=='Human'
idx_mm = mdt_xspecies_cca$species=='Mouse'

mat_xspecies_train_human = mdt_xspecies_cca@reductions$pca@cell.embeddings[idx_hs,1:10]
mat_xspecies_predict_mouse = mdt_xspecies_cca@reductions$pca@cell.embeddings[idx_mm,1:10]

nc_xspecies_train_human = lol.classify.nearestCentroid (X = mat_xspecies_train_human,
                                                        Y = mdt_xspecies_cca$ExN_clusters[idx_hs])
nc_xspecies_predict_mouse = predict(nc_xspecies_train_human, mat_xspecies_predict_mouse)

df_nc_xspecies_m2h = data.frame(predicted=factor(nc_xspecies_predict_mouse, levels = paste0("ExN_H", 1:10)), original=factor(mdt_xspecies_cca$ExN_clusters_mm[idx_mm], levels = paste0("ExN_M", 1:19)))
tbl_nc_xspecies_m2h = as.data.frame.matrix(table(df_nc_xspecies_m2h))
tbl_nc_xspecies_m2h = apply(tbl_nc_xspecies_m2h, 2, function(x){x/sum(x)})

library(ComplexHeatmap)
Heatmap(tbl_nc_xspecies_m2h[,c(-4)],col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2),
        heatmap_legend_param = list(color_bar="continuous", title="fraction"), cluster_columns = F, cluster_rows = F)

idx_tseq = mdt_xspecies_cca$data_set == "Mouse (retrograde)"
mat_xspecies_predict_tseq = mdt_xspecies_cca@reductions$pca@cell.embeddings[idx_tseq,1:10]

nc_xspecies_predict_tseq = predict(nc_xspecies_train_human, mat_xspecies_predict_tseq)

df_nc_xspecies_m2h_tseq = data.frame(predicted=factor(nc_xspecies_predict_tseq, levels = paste0("ExN_H", 1:10)), original=factor(mdt_xspecies_cca$cluster[idx_tseq], levels = paste0("Pfr_",1:4)))
df_nc_xspecies_m2h_tseq = as.data.frame.matrix(table(df_nc_xspecies_m2h_tseq))
df_nc_xspecies_m2h_tseq = apply(df_nc_xspecies_m2h_tseq, 2, function(x){x/sum(x)})

col_fun_nuclei = scales::hue_pal()(9)
names(col_fun_nuclei) = levels(mdt_xspecies_cca$nuclei)

names_nuclei = c(rep("MDT",3),rep("MDT/PVT",2),rep("PVT",2),"VB","AD","PF",rep("Other",2), rep("LHb",2), rep("MHb",5))
names_nuclei = factor(names_nuclei, levels = unique(names_nuclei))
ha_nuclei = HeatmapAnnotation(df = data.frame(Nuclei = names_nuclei), col = list(Nuclei = col_fun_nuclei))

ha_nuclei_tseq = HeatmapAnnotation(df = data.frame(nuclei =c("MDT","MDT","PVT","PVT")), col = list(nuclei = col_fun_nuclei), show_legend = F, show_annotation_name = F)

hm_m2h = Heatmap(tbl_nc_xspecies_m2h,col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_title = "Anatomical", top_annotation = ha_nuclei,
                 heatmap_legend_param = list(color_bar="continuous", title="Fraction"), cluster_columns = F, cluster_rows = F)

hm_m2h_tseq = Heatmap(df_nc_xspecies_m2h_tseq,col=circlize::colorRamp2(seq(0,.7, length = 9), RColorBrewer::brewer.pal(9, "Greens")), rect_gp = gpar(col = 1, lwd = 2), column_title = "Retrograde", 
                      top_annotation = ha_nuclei_tseq, show_heatmap_legend = F, cluster_columns = F, cluster_rows = F)

hm_m2h_tseq + hm_m2h 

# Fig. 3a-b

fig3a = DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.1, group.by = "data_set", raster = 10^6) + theme(plot.title = element_blank(), legend.position = c(0.05,0.9)) & scale_color_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)])

fig3b = DimPlot(mdt_xspecies_cca, reduction = "umap", pt.size = 0.1, group.by = "nuclei", raster = 10^4, label = T) + theme(plot.title = element_blank()) + NoLegend()

# Suppl. fig. 5a-b

sup_fig5a.1 = DimPlot(mdt_xspecies_cca, group.by = "ExN_clusters", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3, repel = T) + NoLegend() + theme(plot.title = element_blank())

sup_fig5a.2 = DimPlot(mdt_xspecies_cca, group.by = "ExN_clusters_mm", reduction = "umap", pt.size = 0.1, label=T, raster = 10^4, label.size = 3, repel = T) + NoLegend() + theme(plot.title = element_blank())

sup_fig5b = grid.grabExpr(draw(hm_m2h_tseq + hm_m2h))


# Subset to MD & PVT (exclude other thalamic nuclei) & re-integrate across species

MDTx_ExN_hs = subset(MDT_ExN_cca_bb, subset = ExN_clusters %in% paste0("ExN_H",c(1:4)))

MDTx_ExN_mm = subset(MDT_mm_ExN_merge, subset = nuclei %in% c("MDT","MDT/PVT","PVT"))

MDTx_ExN_hs$data_set = paste0("human_MDT_",MDTx_ExN_hs$brainbank)

MDTx_xspecies = merge(MDTx_ExN_hs, MDTx_ExN_mm, merge.data = FALSE)
table(MDTx_xspecies$data_set)

MDTx_xspecies = SplitObject(MDTx_xspecies, split.by = "data_set")
MDTx_xspecies <- lapply(X = MDTx_xspecies, FUN = function(x) {
  DefaultAssay(x) = "RNA"
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
features_xspecies <- SelectIntegrationFeatures(object.list = MDTx_xspecies)
MDTx_xspecies <- lapply(X = MDTx_xspecies, FUN = function(x) {
  x <- ScaleData(x, features = features_xspecies, verbose = FALSE)
  x <- RunPCA(x, features = features_xspecies, verbose = FALSE)
})
MDTx_xspecies_cca <- FindIntegrationAnchors(object.list = MDTx_xspecies, anchor.features = features_xspecies, reduction="cca")
rm(MDTx_xspecies)
MDTx_xspecies_cca <- IntegrateData(anchorset = MDTx_xspecies_cca)
DefaultAssay(MDTx_xspecies_cca) <- "integrated"

MDTx_xspecies_cca = ScaleData(MDTx_xspecies_cca, verbose = T) %>% RunPCA(npcs = 50, ndims.print = 1:5, nfeatures.print = 5)
ElbowPlot(MDTx_xspecies_cca, ndims = 50)
DimHeatmap(MDTx_xspecies_cca, dims = c(1:15), cells = 500, balanced = TRUE) # PC_1 corresponds to primary-secondary-tertiary axis
DimHeatmap(MDTx_xspecies_cca, dims = c(16:30), cells = 500, balanced = TRUE)

MDTx_xspecies_cca <- RunUMAP(MDTx_xspecies_cca, dims = 1:5) 

DimPlot(MDTx_xspecies_cca, reduction = "umap", pt.size = 0.02, group.by = "ExN_clusters", raster = 10^6, label = T) 
FeaturePlot(MDTx_xspecies_cca, features = "PC_1", reduction = "umap", raster = 10^4, cols = colorspace::darken(matlab::jet.colors(20)))

DimPlot(MDTx_xspecies_cca, reduction = "umap", pt.size = 0.02, group.by = "data_set", raster = 10^6) & scale_color_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)])

MDTx_xspecies_cca@meta.data$PC1_score = MDTx_xspecies_cca@reductions$pca@cell.embeddings[,"PC_1"]
MDTx_xspecies_cca$data_set = plyr::mapvalues(MDTx_xspecies_cca$data_set, from = c("human_MDT_HBCC", "human_MDT_MSSM", "mouse_MDT_NIMH", "mouse_ThalamoSeq"), to = c("Human (HBCC)", "Human (MSSM)", "Mouse (anatomical)", "Mouse (retrograde)"))

# Violin plot of PC_1 scores across species (to investigate shifts along axis)
ggplot(data = MDTx_xspecies_cca@meta.data, aes(y=data_set, x=PC1_score, fill=data_set)) + geom_violin(bw=5, color=NA) + scale_y_discrete(limits=rev) + theme_bw() & scale_fill_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)])

# Fig. 3c

fig3c = ggplot(data = MDTx_xspecies_cca@meta.data, aes(y=data_set, x=PC1_score, fill=data_set)) + geom_violin(bw=5, color=NA) + scale_y_discrete(limits=rev) + theme_bw() + scale_fill_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)]) + ggtitle("\u2193\nSubset to MDT & PVT\n\u2193") + theme(legend.position = "none", plot.title = element_text(hjust = 0.5), axis.title.y = element_blank())

# Suppl. fig. 5a-d

sup_fig5c.1 = DimPlot(MDTx_xspecies_cca, reduction = "umap", pt.size = 0.1, group.by = "data_set", raster = 10^6) + theme(plot.title = element_blank()) & scale_color_discrete(type = RColorBrewer::brewer.pal(8,"Dark2")[c(1,5,2,6)])

sup_fig5c.2 = FeaturePlot(MDTx_xspecies_cca, features = "PC_1", reduction = "umap", raster = 10^4, cols = colorspace::darken(matlab::jet.colors(20))) + labs(color = "PC1 score") + theme(plot.title = element_blank())


sup_fig5d.1 = DimHeatmap(MDTx_xspecies_cca, dims = 1, fast=FALSE) + labs(fill = "Z-score") 

# compare with PC1 from ThalamoSeq (see also ExN script)
loadings_pc1_mm_tseq = read.csv("tseq_pc1_loadings.csv", row.names = 1)
table(genes_human2mouse_f$Mouse.gene.name %in% rownames(loadings_pc1_mm_tseq)) # 453 conserved genes
loadings_pc1_xsp_mdt = MDTx_xspecies_cca@reductions$pca@feature.loadings[,"PC_1"]

DefaultAssay(MDTx_xspecies_cca) # integrated assay
table(rownames(MDTx_xspecies_cca@reductions$pca@feature.loadings) %in% genes_human2mouse_f$Gene.name) # 1,393 conserved genes

df_loadings_pc1 = genes_human2mouse_f %>% filter(Mouse.gene.name %in% rownames(loadings_pc1_mm_tseq), 
                                                 Gene.name %in% rownames(MDTx_xspecies_cca@reductions$pca@feature.loadings))
df_loadings_pc1$mouse_PC1_loading = loadings_pc1_mm_tseq$PC1[match(df_loadings_pc1$Mouse.gene.name, rownames(loadings_pc1_mm_tseq))]
df_loadings_pc1$xsp_PC1_loading = MDTx_xspecies_cca@reductions$pca@feature.loadings[match(df_loadings_pc1$Gene.name, rownames(MDTx_xspecies_cca@reductions$pca@feature.loadings)),"PC_1"]

library(ggpubr)
sup_fig5d.2 = ggplot(df_loadings_pc1, aes(x=xsp_PC1_loading, y=mouse_PC1_loading, label=Gene.name)) + geom_point() + geom_smooth(method = "lm") + theme_bw() + stat_cor(label.y.npc =  "bottom") + geom_text(data = df_loadings_pc1[df_loadings_pc1$Gene.name %in% c("PVALB","ADARB2","CALB2","SNCA"),], vjust=1, hjust = .2, size=3) + labs(x="cross-species PC1 loading (MDT)", y="mouse PC1 loading (transthalamic)")

# Functional enrichment
library(fgsea)
library(gage)
data(egSymb)

go_genes = go.gsets(species = "human")
go_genes = lapply(go_genes$go.sets, gage::eg2sym)
go_genes = lapply(go_genes, function(x){return(x[!is.na(x)])})

MDTx_xspecies_cca_wpca = ProjectDim(MDTx_xspecies_cca)

set.seed(123)
gsea_pc1_MDTx_xspecies_cca = fgsea(go_genes, 
                                   abs(MDTx_xspecies_cca_wpca@reductions$pca@feature.loadings.projected[,"PC_1"]),
                                   minSize  = 10, maxSize  = 200, nproc=1, scoreType = "pos")

df_gsea20_xsp1 = head(gsea_pc1_MDTx_xspecies_cca[order(pval), ],20)

df_gsea20_xsp1$pathway = gsub("^.{0,11}", "", df_gsea20_xsp1$pathway) # cut pathway number from term name
df_gsea20_xsp1$pathway =  factor(df_gsea20_xsp1$pathway, levels = df_gsea20_xsp1$pathway[rev(c(grep("neur|proj",df_gsea20_xsp1$pathway),grep("channel|transport",df_gsea20_xsp1$pathway),grep("synap",df_gsea20_xsp1$pathway)))])

ggplot(data = df_gsea20_xsp1, aes(y=pathway, x=-log10(pval), size=size, color=NES)) + geom_point() + theme_bw() + xlim(0,6) + scale_color_gradientn(colours = RColorBrewer::brewer.pal(9, "YlOrRd"), limits = c(1,1.5))

# Fig. 3d

fig3d = ggplot(data = df_gsea20_xsp1, aes(y=pathway, x=-log10(pval), size=size, color=NES)) + geom_point() + theme_bw() + xlim(0,6) + scale_color_gradientn(colours = RColorBrewer::brewer.pal(9, "YlOrRd"), limits = c(1,1.5)) + theme(axis.title.y = element_blank())

# Focus on neurotransmitter receptors (from IUPHAR/BPS database)
# Summarize gene expression for both species in 100 bins alomg PC1 

iuphar_bps = read.csv("~/../Downloads/targets_and_families.csv")
genes_rec=iuphar_bps$HGNC.symbol[grep("glutamate r|GABA.*rec|cholin.* rec|Adrenoceptors|tamine|pamine rec|HT|Opioid|Glycine rec|xytocin|annabin|denosine rec|eurotensin|VIP|omatostat|cystokin|alanin|peptide Y",iuphar_bps$Family.name)]
genes_rec = genes_rec[genes_rec %in% rownames(MDTx_xspecies_cca@assays$RNA)]

mat_rec_hs=as.matrix(MDTx_xspecies_cca@assays$RNA@data[genes_rec,idx_MDTx_hs])
mat_rec_hs = apply(mat_rec_hs,1, FUN=function(x){tapply(x, cut_number(MDTx_xspecies_cca@reductions$pca@cell.embeddings[idx_MDTx_hs,"PC_1"], n = 100), mean)})

mat_rec_mm=as.matrix(MDTx_xspecies_cca@assays$RNA@data[genes_rec,idx_MDTx_mm])
mat_rec_mm = apply(mat_rec_mm,1, FUN=function(x){tapply(x, cut_number(MDTx_xspecies_cca@reductions$pca@cell.embeddings[idx_MDTx_mm,"PC_1"], n = 100), mean)})

colnames(mat_rec_mm) = iuphar_bps$MGI.symbol[match(colnames(mat_rec_hs),iuphar_bps$HGNC.symbol)]
ord_rec_hs = order(apply(mat_rec_hs, 2, which.max))

Heatmap(t(scale(mat_rec_hs[,ord_rec_hs])), cluster_columns = F, cluster_rows = F, row_names_side = "left", show_column_names = F) + Heatmap(t(scale(mat_rec_mm[,ord_rec_hs])), cluster_columns = F, cluster_rows = F, show_column_names = F) 

# Create heat map annotation for PC1 aggregated scores 
# test visualization on a few example receptor genes (ex_rec)
idx_ex_rec = match(ex_rec, colnames(mat_rec_hs))

score_PC1_hs = MDTx_xspecies_cca@reductions$pca@cell.embeddings[idx_MDTx_hs,"PC_1"]

score100_PC1_hs = tapply(score_PC1_hs, cut_number(score_PC1_hs, n = 100), mean)

score_PC1_mm = MDTx_xspecies_cca@reductions$pca@cell.embeddings[idx_MDTx_mm,"PC_1"]
score100_PC1_mm = tapply(score_PC1_mm, cut_number(score_PC1_mm, n = 100), mean)

col_fun_hs = circlize::colorRamp2(breaks = seq(min(score100_PC1_hs), max(score100_PC1_hs), length=20), colors = colorspace::darken(matlab::jet.colors(20)))
col_fun_mm = circlize::colorRamp2(breaks = seq(min(score100_PC1_mm), max(score100_PC1_mm), length=20), colors = colorspace::darken(matlab::jet.colors(20)))

ha_pc1_hs = HeatmapAnnotation(df = data.frame(PC_1 = score100_PC1_hs), col = list(PC_1 = col_fun_hs), show_legend = F, show_annotation_name = F)
ha_pc1_mm = HeatmapAnnotation(df = data.frame(PC_1 = score100_PC1_mm), col = list(PC_1 = col_fun_mm), show_legend = F, show_annotation_name = F)

Heatmap(t(scale(mat_rec_hs[,idx_ex_rec])), cluster_columns = F, cluster_rows = F, row_names_side = "left", heatmap_legend_param = list(title="Z-score"), column_title = "Human", top_annotation = ha_pc1_hs, show_column_names = F) + Heatmap(t(scale(mat_rec_mm[,idx_ex_rec])), cluster_columns = F, cluster_rows = F, show_heatmap_legend = F, column_title = "Mouse", top_annotation = ha_pc1_mm, show_column_names = F)

# Spearman's correlations across species: select genes to visualize

df_corS_rec = data.frame(ncol=3, nrow=ncol(mat_rec_hs))
for(i in 1:ncol(mat_rec_hs)){
  df_corS_rec[i,1]=cor(mat_rec_hs[,i],score100_PC1_hs, method = "spearman")
  df_corS_rec[i,2]=cor(mat_rec_mm[,i],score100_PC1_mm, method = "spearman")
  df_corS_rec[i,3]=cor(mat_rec_hs[,i], mat_rec_mm[,i], method = "spearman")
}

colnames(df_corS_rec) = c("human","mouse", "human_mouse")
df_corS_rec = data.frame(gene_names=colnames(mat_rec_hs),df_corS_rec) %>% na.omit()

df_corS_rec %>% top_n(5,human_mouse)

genes_rec_concordant14 = df_corS_rec %>% na.omit() %>% mutate(pos=human>0) %>% top_n(14,human_mouse) %>% arrange(pos,rev(human_mouse)) # top 14 equivalent to human_mouse > .75
genes_rec_concordant14 = genes_rec_concordant14$gene_names
genes_rec_discordant2 = df_corS_rec %>% na.omit() %>% mutate(pos=human>0) %>% top_n(-2,human_mouse) %>% arrange(pos,human_mouse) # top 2 equivalent to human mouse <.5 
genes_rec_discordant2 = genes_rec_discordant2$gene_names

# get mouse gene names
genes_xsp_hs = c(genes_rec_concordant14,genes_rec_discordant2)
genes_xsp_mm = iuphar_bps$MGI.symbol[match(genes_xsp_hs,iuphar_bps$HGNC.symbol)]

colnames(mat_rec_mm) = iuphar_bps$MGI.symbol[match(colnames(mat_rec_hs),iuphar_bps$HGNC.symbol)]

Heatmap(t(scale(mat_rec_hs[,genes_xsp_hs])), cluster_columns = F, cluster_rows = F, row_names_side = "left", heatmap_legend_param = list(title="Z-score"), column_title = "Human", top_annotation = ha_pc1_hs, show_column_names = F, split = c(rep("concordant",14), rep("discordant",2))) + Heatmap(t(scale(mat_rec_mm[,genes_xsp_mm])), cluster_columns = F, cluster_rows = F, show_heatmap_legend = F, column_title = "Mouse", top_annotation = ha_pc1_mm, show_column_names = F)

# Fig. 3e

fig3e = grid.grabExpr(draw(Heatmap(t(scale(mat_rec_hs[,genes_xsp_hs])), cluster_columns = F, cluster_rows = F, row_names_side = "left", heatmap_legend_param = list(title="Z-score"), column_title = "Human", top_annotation = ha_pc1_hs, show_column_names = F, split = c(rep("concordant",14), rep("discordant",2))) + Heatmap(t(scale(mat_rec_mm[,genes_xsp_mm])), cluster_columns = F, cluster_rows = F, show_heatmap_legend = F, column_title = "Mouse", top_annotation = ha_pc1_mm, show_column_names = F)))

# Suppl. fig. 5e: Visualize all expressed receptors by type

rec_anno = iuphar_bps %>% filter(HGNC.symbol %in% genes_rec, HGNC.symbol %in% colnames(mat_rec_hs), Type %in% c("gpcr","lgic"))

rec_anno$Ligand = NA
rec_anno$Ligand[grep("glutamate r",rec_anno$Family.name)] = "Glutamate"
rec_anno$Ligand[grep("GABA.*rec",rec_anno$Family.name)] = "GABA"
rec_anno$Ligand[grep("Glycine rec",rec_anno$Family.name)] = "Glycine"
rec_anno$Ligand[grep("cholin.* rec",rec_anno$Family.name)] = "Acetylcholine"
rec_anno$Ligand[grep("HT|Hydroxytryptamine",rec_anno$Family.name)] = "5HT"
rec_anno$Ligand[grep("Dopamine",rec_anno$Family.name)] = "DA"
rec_anno$Ligand[grep("Adrenoceptors",rec_anno$Family.name)] = "NE"
rec_anno$Ligand[grep("Histamine",rec_anno$Family.name)] = "HA"
rec_anno$Ligand[grep("Opioid|xytocin|eurotensin|VIP|omatostat|cystokin|alanin|peptide Y",rec_anno$Family.name)] = "Neuropeptides"
rec_anno$Ligand[grep("Adenosine|Cannabinoid",rec_anno$Family.name)] = "Other"

levels_ligands = c("Glutamate","GABA","Glycine","Acetylcholine","5HT","DA","NE","HA","Neuropeptides","Other")
rec_anno$Ligand = factor(rec_anno$Ligand, levels = levels_ligands)

df_corS_rec = df_corS_rec %>% mutate(abs_max=pmax(abs(human),abs(mouse))) %>% na.omit() %>% mutate(pos=human>0) 
df_corS_rec$Ligand = rec_anno$Ligand[match(df_corS_rec$gene_names, rec_anno$HGNC.symbol)]
df_corS_rec$Type = rec_anno$Type[match(df_corS_rec$gene_names, rec_anno$HGNC.symbol)]

df_corS_rec = df_corS_rec %>% arrange(Ligand,pos,human)

avg_rec_hs = apply(mat_rec_hs, 2, mean)
avg_rec_mm = apply(mat_rec_mm, 2, mean)

# get mouse gene names
genes_xsp_hs_all = df_corS_rec$gene_names
genes_xsp_mm_all = iuphar_bps$MGI.symbol[match(genes_xsp_hs_all,iuphar_bps$HGNC.symbol)]

df_corS_rec$avg_hs = avg_rec_hs[genes_xsp_hs_all]
df_corS_rec$avg_mm = avg_rec_mm[genes_xsp_mm_all]

idx_rec_keep = df_corS_rec$avg_hs>.05| df_corS_rec$avg_mm>.05
colnames(mat_rec_mm) = iuphar_bps$MGI.symbol[match(colnames(mat_rec_hs),iuphar_bps$HGNC.symbol)]

ha_rec_type = HeatmapAnnotation(df = data.frame(Type = df_corS_rec$Type[idx_rec_keep]), which="row", col = list(Type=c("lgic"="seagreen", "gpcr"="salmon")), show_annotation_name = F, width = unit(5,"mm")) 

hm_xsp_rec_all_hs = Heatmap(t(scale(mat_rec_hs[,genes_xsp_hs_all[idx_rec_keep]])), cluster_columns = F, cluster_rows = F, row_names_side = "left", heatmap_legend_param = list(title="Z-score"), column_title = "Human", top_annotation = ha_pc1_hs, show_column_names = F, split = df_corS_rec$Ligand[idx_rec_keep], row_title_gp = gpar(fontsize=12), left_annotation = ha_rec_type)
hm_xsp_rec_all_mm = Heatmap(t(scale(mat_rec_mm[,genes_xsp_mm_all[idx_rec_keep]])), cluster_columns = F, cluster_rows = F, row_names_side = "right", column_title = "Mouse", top_annotation = ha_pc1_mm, show_column_names = F, show_heatmap_legend = F, right_annotation = ha_rec_type)

col_expr = circlize::colorRamp2(seq(0,4, length = 100), viridis::viridis(100))
hm_avg_rec_hs = Heatmap(as.matrix(data.frame(Mean_Human=df_corS_rec$avg_hs[idx_rec_keep], row.names = genes_xsp_hs_all[idx_rec_keep])), col=col_expr, heatmap_legend_param = list(color_bar="continuous", title="Expression\nLevel"), show_column_names = F, cluster_rows = F, width = unit(5,"mm"))
hm_avg_rec_mm = Heatmap(as.matrix(data.frame(Mean_Mouse=df_corS_rec$avg_mm[idx_rec_keep], row.names = genes_xsp_mm_all[idx_rec_keep])), col=col_expr, heatmap_legend_param = list(color_bar="continuous", title="Expression/nLevel"), show_heatmap_legend = F, show_column_names = F, cluster_rows = F, width = unit(5,"mm"))

hm_xsp_rec_all_hs + hm_avg_rec_hs + hm_avg_rec_mm + hm_xsp_rec_all_mm

sup_fig5e = grid.grabExpr(draw(hm_xsp_rec_all_hs + hm_avg_rec_hs + hm_avg_rec_mm + hm_xsp_rec_all_mm))

# combine plots for Supple. fig. 5
library(cowplot)

sup_fig5_a = plot_grid(sup_fig5a.1, sup_fig5a.2, nrow = 1, labels = "a")
sup_fig5_b = plot_grid(NULL,sup_fig5b, NULL, rel_widths = c(.05,.92,.03), nrow = 1, labels = "b")
sup_fig5_c = plot_grid(sup_fig5c.1, NULL, sup_fig5c.2, rel_widths = c(.97, .13, 1.2), nrow = 1, labels = "c")
sup_fig5_d = plot_grid(sup_fig5d.1, sup_fig5d.2, nrow = 2, labels = "d")

sup_fig5_ab = plot_grid(sup_fig5_a, sup_fig5_b, rel_heights = c(1.1, .9), nrow = 2)
sup_fig5_abd = plot_grid(sup_fig5_ab, sup_fig5_d, rel_widths = c(2,1), nrow = 1)
sup_fig5_abcd = plot_grid(sup_fig5_abd, sup_fig5_c, rel_heights = c(2.05, 0.95), nrow = 2)
sup_fig5_all = plot_grid(sup_fig5_abcd, NULL, sup_fig5e, labels = c("","e"), rel_widths = c(3,.05,1.95), nrow = 1)

pdf("sup_fig5_all.pdf", w=23, h=12, useDingbats = F)
sup_fig5_all
dev.off()
