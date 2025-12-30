
library(Seurat)
library(data.table)
library(dplyr)
library(ggplot2)

#devtools::install_github("iaaka/visutils")
library(visutils) # installed on R/4.3

# BiocManager::install('glmGamPoi')
# for faster SCTransform

# devtools::install_github("immunogenomics/harmony")
library(harmony)

#load the SpaceRanger run
visium_anterior = Load10X_Spatial("/path/to/anterior", slice = "anterior")
visium_posterior = Load10X_Spatial("/path/to/posterior", slice = "posterior")

SpatialFeaturePlot(visium_anterior, features = "nCount_Spatial", crop = F)
SpatialFeaturePlot(visium_posterior, features = "nCount_Spatial", crop = F)

# rotate Visium data to match atlas orientation
visium_anterior = rotateVisium(visium_anterior, n = 3, mirror = T)
visium_posterior = rotateVisium(visium_posterior, n = 1, mirror = T)

visium_anterior$slide = "anterior"
visium_posterior$slide = "posterior"

# split Seurat object by sample name
split_visium_ff = list(anterior = visium_anterior,
                       posterior = visium_posterior)

# filter spots with lowe QC and apply SCTransform
for (i in names(split_visium_ff)) {
  print(paste("Subsetting Sample", i))
  split_visium_ff[[i]] <- PercentageFeatureSet(split_visium_ff[[i]], "^MT-", col.name = "pct_mito")
  split_visium_ff[[i]]=subset(split_visium_ff[[i]], subset = nCount_Spatial > 5000 & nFeature_Spatial > 2500 & pct_mito < 15)
  print(paste("Transforming Sample", i))
  split_visium_ff[[i]]=SCTransform(split_visium_ff[[i]],  assay = "Spatial", verbose = T)
}

visium.merge_ff = merge (split_visium_ff$anterior, split_visium_ff$posterior)
SpatialFeaturePlot(visium.merge_ff, features = "nCount_Spatial", crop = F) # check to ensure spot coverage does not drive clustering


# load snRNA-seq data
# MDT_hbcc_fffh 
# MDT_ExN_cca_bb

# add new label (cell type) combining cell class & ExN subtype 
cellnames_ExN_hbcc = colnames(MDT_ExN_cca_bb)[MDT_ExN_cca_bb$brainbank == "HBCC"]
table(cellnames_ExN_hbcc %in% colnames(MDT_hbcc_fffh))

MDT_hbcc_fffh$ExN_clusters = ""
MDT_hbcc_fffh$ExN_clusters[cellnames_ExN_hbcc] = as.character(MDT_ExN_cca_bb$ExN_clusters[cellnames_ExN_hbcc])
MDT_hbcc_fffh$ctypes = paste0(MDT_hbcc_fffh$cclass, sub("ExN_","_",MDT_hbcc_fffh$ExN_clusters))
MDT_hbcc_fffh$ctypes = factor(MDT_hbcc_fffh$ctypes, 
                             levels = c(paste0("ExN_H",1:10), levels(MDT_hbcc_fffh$cclass)[-1]))
Idents(MDT_hbcc_fffh) = "ctypes"

# Use spot deconvolution using RCTD

library(spacexr)

ref_MDT_hbcc_ctypes <- Reference(counts = round(MDT_hbcc_fffh@assays$RNA$counts), MDT_hbcc_fffh$ctypes, colSums(round(MDT_hbcc_fffh@assays$RNA$counts)))

RCTD=list()
for (i in names(split_visium_ff)) {
  print(paste("Prepare dataset for Sample", i))
  coord = GetTissueCoordinates(split_visium_ff[[i]] )
  colnames(coord) <- c("x", "y")
  coord[is.na(colnames(coord))] <- NULL
  puck <- SpatialRNA(coord, split_visium_ff[[i]]@assays$Spatial$counts, colSums(split_visium_ff[[i]]@assays$Spatial$counts))
  print(paste("Create RCTD for Sample", i))
  RCTD[[i]] <- create.RCTD(puck, ref_MDT_hbcc_ctypes, max_cores = 16)
  print(paste("Run RCTD for Sample", i))
  RCTD[[i]] <- run.RCTD(RCTD[[i]], doublet_mode = "full")
}

split_visium_ff[["anterior"]] = AddMetaData(split_visium_ff[["anterior"]], metadata = RCTD[["anterior"]]@results$weights)
split_visium_ff[["posterior"]] = AddMetaData(split_visium_ff[["posterior"]], metadata = RCTD[["posterior"]]@results$weights)
visium.merge_ff = merge (split_visium_ff$anterior, split_visium_ff$posterior)

# Fig. 2b

# select cell types to plot for main Fig. 2 (ExN clusters within MD and PVT, and InN)
main_ctypes = colnames(RCTD[["anterior"]]@results$weights)[c(1:4,11)]

spatial_main_ctypes = SpatialFeaturePlot(visium.merge_ff, features = main_ctypes, crop = F, combine=F, stroke = 0)

num2col(d=rnorm(100), col = RColorBrewer::brewer.pal(11,"Spectral"))

# position labels for thalamic nuclei on the plot (annotated manually based on atlas, H&E and adjacent stained sections)

df_coord_ant = data.frame(nuclei = c("MDmc", "MDpc", "MDdc", "PVT", "PVT/PT", "VL", "CM"),
                          x = c(35, 90, 145, 30, 60, 165, 115),
                          y = c(170,135,215, 125,235,105, 90))

df_coord_post = data.frame(nuclei = c("MDmc", "MDpc", "MDdc", "PVT", "PVT/PT", "VB", "LD", "CL", "PCN"),
                           x = c(30, 100, 120, 15, 30, 150, 60, 158, 100),
                           y = c(220,200,270, 155,275, 155,300, 260, 150))

label_nuclei_ant = function(x){text(df_coord_ant[,2:3], labels = df_coord_ant$nuclei, cex = 2)}
label_nuclei_post = function(x){text(df_coord_post[,2:3], labels = df_coord_post$nuclei, cex = 2)}

pdf("fig2b_10panel.pdf", w=15,h=8)
rafalib::mypar()
par(mfrow=c(2,5))
plotVisium_v2(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H1, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H1");label_nuclei_ant()
plotVisium_v2(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H2, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H2");label_nuclei_ant()
plotVisium_v2(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H3, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H3");label_nuclei_ant()
plotVisium_v2(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H4, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H4");label_nuclei_ant()
plotVisium_v2(split_visium_ff$anterior, split_visium_ff$anterior$InN, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="InN");label_nuclei_ant()
plotVisium_v2(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H1, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium_v2(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H2, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium_v2(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H3, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium_v2(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H4, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium_v2(split_visium_ff$posterior, split_visium_ff$posterior$InN, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
dev.off()


# Suppl. fig. 2

# filter low-abundance cell types
rctd_wts = rbindlist(list(data.frame(RCTD[["anterior"]]@results$weights), data.frame(RCTD[["posterior"]]@results$weights)))
apply(rctd_wts, 2, function(x){sum(x>.1)})
# remove cell types with too few cells per spot (<40 cells with >10% proportion)
# ExN_H8 (34); ExN_H9 (17); ExN_H10 (0); OPC (16); Epend (5); ChPl (0); T.cell (1) 

pdf("sup_fig2_18panel_a.pdf", w=27,h=8)
rafalib::mypar()
par(mfrow=c(2,9))
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H5");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H6, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H6");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H7, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H7");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Astro, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Astro");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Oligo, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Oligo");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Micro, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Micro");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Endo, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Endo");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Peri, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Peri");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$VLMC, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="VLMC");label_nuclei_ant()

plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H6, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H7, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Astro, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Oligo, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Micro, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Endo, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Peri, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$VLMC, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
dev.off()

# Project PC1 from snRNA-seq ExN data

MDT_ExN_cca_bb@reductions$pca@feature.loadings[,"PC_1"]

genes_2k_pc1 = rownames(MDT_ExN_cca_bb@reductions$pca@feature.loadings)
table(genes_2k_pc1 %in% rownames(split_visium_ff$anterior)) # 1181 of 2000 genes found
table(genes_2k_pc1 %in% rownames(split_visium_ff$posterior)) # 1184 of 2000 genes found
table(genes_2k_pc1 %in% intersect(rownames(split_visium_ff$anterior), rownames(split_visium_ff$posterior))) # 1174 of 2000 genes found

genes_int_pc1 = intersect(genes_2k_pc1, intersect(rownames(split_visium_ff$anterior), rownames(split_visium_ff$posterior)))

mat_ant_genesPC1 = split_visium_ff$anterior@assays$SCT@data[genes_int_pc1,]
mat_post_genesPC1 = split_visium_ff$posterior@assays$SCT@data[genes_int_pc1,]

split_visium_ff$anterior$proj_PC_1 = t(as.matrix(mat_ant_genesPC1)) %*% MDT_ExN_cca_bb@reductions$pca@feature.loadings[genes_int_pc1,"PC_1"]
split_visium_ff$posterior$proj_PC_1 = t(as.matrix(mat_post_genesPC1)) %*% MDT_ExN_cca_bb@reductions$pca@feature.loadings[genes_int_pc1,"PC_1"]

pdf("sup_fig2_18panel_a.pdf", w=27,h=8)
rafalib::mypar()
par(mfrow=c(2,9))
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H5, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H5");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H6, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H6");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$ExN_H7, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="ExN_H7");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Astro, img.alpha = .5, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Astro");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Oligo, img.alpha = .5, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Oligo");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Micro, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Micro");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Endo, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Endo");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$Peri, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="Peri");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$VLMC, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});title(main="VLMC");label_nuclei_ant()

plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H5, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H6, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$ExN_H7, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Astro, img.alpha = .5, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Oligo, img.alpha = .5, zlim=c(0,.9), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Micro, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Endo, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$Peri, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$VLMC, img.alpha = .5, zlim=c(0,.6), z2col = function(d){num2col(d=d,col = rev(RColorBrewer::brewer.pal(11,"Spectral")))});label_nuclei_post()
dev.off()

pdf("sup_fig2_18panel_b.pdf", w=27,h=8)
rafalib::mypar()
par(mfrow=c(2,9))
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior$proj_PC_1, img.alpha = .5, z2col = function(d){num2col(d=d,col = rev(matlab::jet.colors(20)))});title(main="PC1 projection");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["PVALB",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="PVALB");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["ADARB2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="ADARB2");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["SHISA6",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="SHISA6");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["GRM1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="GRM1");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["CALB2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="CALB2");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["SNCA",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="SNCA");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["CALB1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="CALB1");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["FOXP2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="FOXP2");label_nuclei_ant()

plotVisium(split_visium_ff$posterior, split_visium_ff$posterior$proj_PC_1, img.alpha = .5, z2col = function(d){num2col(d=d,col = rev(matlab::jet.colors(20)))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["PVALB",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["ADARB2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["SHISA6",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["GRM1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["CALB2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["SNCA",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["CALB1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["FOXP2",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()

dev.off()


pdf("sup_fig2_18panel_c.pdf", w=27,h=8)
rafalib::mypar()
par(mfrow=c(2,9))
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["GAD1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="GAD1");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["SOX14",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="SOX14");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["GFAP",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="GFAP");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["AQP4",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="AQP4");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["PLP1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="PLP1");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["CX3CR1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="CX3CR1");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["VWF",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="VWF");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["PDGFRB",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="PDGFRB");label_nuclei_ant()
plotVisium(split_visium_ff$anterior, split_visium_ff$anterior@assays$SCT$data["DCN",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});title(main="DCN");label_nuclei_ant()

plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["GAD1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["SOX14",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["GFAP",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["AQP4",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["PLP1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["CX3CR1",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["VWF",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["PDGFRB",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()
plotVisium(split_visium_ff$posterior, split_visium_ff$posterior@assays$SCT$data["DCN",], img.alpha = .5, z2col = function(d){num2col(d=d,col = RColorBrewer::brewer.pal(9,"Greens"))});label_nuclei_post()

dev.off()
