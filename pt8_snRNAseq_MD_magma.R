
# load R packages
library(MungeSumstats)
library(data.table)
library(SNPlocs.Hsapiens.dbSNP155.GRCh37)
library(MAGMA.Celltyping)
library(EWCE)
library(Seurat)

# SCZ GWAS summary stats

scz_pgc3 = fread("PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv.gz")
scz_pgc3_reformatted <- MungeSumstats::format_sumstats(path=scz_pgc3,
                                                       ref_genome="GRCh37")
scz_pgc3_munged = "/path/to/munged/SCZ/sumstats.tsv.gz"

genome_ref_path <- MAGMA.Celltyping::get_genome_ref(method = "magma")

# map SNPs to genes with default setting (from 35kb upstream to 10kb downstream)
genesOut_scz_pgc3 <- MAGMA.Celltyping::map_snps_to_genes(
  path_formatted = scz_pgc3_munged, N = 320404, genome_ref_path = genome_ref_path,
  genome_build = "GRCh37")

# prepare reference data
# add new label (ctype) combining cell class & ExN subtype 
# as in script for Visium

MDT_hbcc_sce <- as.SingleCellExperiment(MDT_hbcc_fffh)

exp_MDT_ctypes_dropped <- drop_uninformative_genes(exp=MDT_hbcc_sce,
                                                   input_species = "human",
                                                   level2annot=MDT_hbcc_sce$ctypes)

MDT_anno_lvl_ctypes = list(ctypes = MDT_hbcc_sce$ctypes)

# get cell type specificity scores (EWCE package)
MDT_ctypes <- generate_celltype_data(exp=exp_MDT_ctypes_dropped,
                                     annotLevels=MDT_anno_lvl_ctypes,
                                     groupName="MDT_ctypes",
                                     savePath=getwd()) 

load("ctd_MDT_ctypes.rda") # saved as object called ctd

# run MAGMA for SCZ PGC3 summary stats on top 10 highest cell type specificity score for each cell type 
MDT_ctd_ctype_magma_scz <- MAGMA.Celltyping::celltype_associations_pipeline(
  magma_dirs = scz_pgc3_munged,
  ctd = ctd,
  ctd_species = "human", 
  ctd_name = "MDT_hbcc_ctypes", 
  run_linear = TRUE, 
  run_top10 = TRUE, save_dir = getwd())

MDT_ctd_ctype_magma_scz_merged <- MAGMA.Celltyping::merge_results(
  MAGMA_results = MDT_ctd_ctype_magma_scz, level = 1)


# BD GWAS summary stats 
bd_pgc2021 = fread("pgc-bip2021-all.vcf.tsv")
bd_pgc2021_reformatted <- MungeSumstats::format_sumstats(path=bd_pgc2021,
                                                         ref_genome="GRCh37")
bd_pgc2021_munged = "/path/to/munged/BD/sumstats.tsv.gz"
genesOut_bd_pgc2021 <- MAGMA.Celltyping::map_snps_to_genes(
  path_formatted = bd_pgc2021_munged, N = 413466, genome_ref_path = genome_ref_path,
  genome_build = "GRCh37")

# Run MAGMA for BD
MDT_ctd_ctype_magma_bd <- MAGMA.Celltyping::celltype_associations_pipeline(
  magma_dirs = bd_pgc2021_munged,
  ctd = ctd,
  ctd_species = "human", 
  ctd_name = "MDT_hbcc_ctypes", 
  run_linear = TRUE, 
  run_top10 = TRUE, save_dir = getwd())

MDT_ctd_ctype_magma_bd_merged <- MAGMA.Celltyping::merge_results(
  MAGMA_results = MDT_ctd_ctype_magma_bd)

# MDD GWAS summary stats
mdd_pgc_edinburgh_2019 = fread("mdd_edinburgh/PGC_UKB_depression_genome-wide.txt")
mdd_pgc2019_reformatted <- MungeSumstats::format_sumstats(path=mdd_pgc_edinburgh_2019,
                                                          ref_genome="GRCh37")
mdd_pgc2019_munged = "/path/to/munged/MDD/sumstats.tsv.gz"
genesOut_mdd_pgc2019 <- MAGMA.Celltyping::map_snps_to_genes(
  path_formatted = mdd_pgc2019_munged, N = 807553, genome_ref_path = genome_ref_path,
  genome_build = "GRCh37")

# Run MAGMA for MDD
MDT_ctd_ctype_magma_mdd <- MAGMA.Celltyping::celltype_associations_pipeline(
  magma_dirs = mdd_pgc2019_munged,
  ctd = ctd,
  ctd_species = "human", 
  ctd_name = "MDT_hbcc_ctypes", 
  run_linear = TRUE, 
  run_top10 = TRUE, save_dir = getwd())

MDT_ctd_ctype_magma_mdd_merged <- MAGMA.Celltyping::merge_results(
  MAGMA_results = MDT_ctd_ctype_magma_mdd)

# Height GWAS summary stats
giant_height_2022 = fread("GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_ALL.gz")
colnames(giant_height_2022)[1:2] = c("LOCATION","SNP")
height_giant2022_reformatted <- MungeSumstats::format_sumstats(path=giant_height_2022, 
                                                               ref_genome="GRCh37")
height_giant_munged = "/path/to/munged/Height/sumstats.tsv.gz"
genesOut_height_giant2022 <- MAGMA.Celltyping::map_snps_to_genes(
  path_formatted = height_giant_munged, genome_ref_path = genome_ref_path,
  genome_build = "GRCh37")

# Run MAGMA for Height
MDT_ctd_ctype_magma_height <- MAGMA.Celltyping::celltype_associations_pipeline(
  magma_dirs = height_giant_munged,
  ctd = ctd,
  ctd_species = "human", 
  ctd_name = "MDT_hbcc_ctypes", 
  run_linear = TRUE, 
  run_top10 = TRUE, save_dir = getwd())

MDT_ctd_magma_height_merged <- MAGMA.Celltyping::merge_results(
  MAGMA_results = MDT_ctd_ctype_magma_height)


# Alzheimer's disease GWAS summary stats

alz_pgc2021 = fread("PGCALZ2sumstatsExcluding23andMe.txt.gz")
alz_pgc2021_reformatted <- MungeSumstats::format_sumstats(path=alz_pgc2021,
                                                          ref_genome="GRCh37")
alz_pgc2021_munged = "/path/to/munged/Alz/sumstats.tsv.gz"
genesOut_alz_pgc2021 <- MAGMA.Celltyping::map_snps_to_genes(
  path_formatted = alz_pgc2021_munged, genome_ref_path = genome_ref_path,
  genome_build = "GRCh37")

# Run MAGMA for Alzheimer's disease
MDT_ctd_ctype_magma_alz <- MAGMA.Celltyping::celltype_associations_pipeline(
  magma_dirs = alz_pgc2021_munged,
  ctd = ctd,
  ctd_species = "human", 
  ctd_name = "MDT_hbcc_ctypes", 
  run_linear = TRUE, 
  run_top10 = TRUE, save_dir = getwd())

MDT_ctd_magma_alz_merged <- MAGMA.Celltyping::merge_results(
  MAGMA_results = MDT_ctd_ctype_magma_alz)

# Summarize MAGMA results for all cell types and GWAS

library(ggplot2)
library(cowplot)
res_magma = rbindlist( list(SCZ=MDT_ctd_ctype_magma_scz_merged[,-1],
                            BD=MDT_ctd_ctype_magma_bd_merged[,-1], 
                            MDD=MDT_ctd_ctype_magma_mdd_merged[,-1],
                            Alz=MDT_ctd_magma_alz_merged[,-1],
                            Height=MDT_ctd_magma_height_merged[,-1]), 
                       idcol = "GWAS")
res_gs = droplevels(res_magma[res_magma$TYPE=="SET",])

res_gs$stars <- cut(res_gs$P, breaks=c(-Inf, 0.001, 0.01, 0.05, Inf), label=c("***", "**", "*", ""))  # Create column of significance labels
res_gs$GWAS = factor(res_gs$GWAS, levels = c("SCZ","BD", "MDD", "Alz","Height"))
res_gs$Celltype_id = factor(res_gs$Celltype_id, levels = rev(gsub("\\.","_",levels(MDT_hbcc_new$ctypes))))

# use annotated cell type labels
res_gs$Celltype_label=plyr::mapvalues(res_gs$Celltype_id, 
                                      from = paste0("ExN_H",1:10),
                                      to = paste0(c("MDmc","MDpc","PVT/rIL","PVT","VB/VAL","LD","PF/cIL","LHb/other","LHb","MHb")," (ExN_H",1:10, ")" ) )

# Fig. 3f

fig3f = ggplot(data = res_gs, aes(x=GWAS,y=Celltype_label, fill=log10(P))) + geom_tile(color = "black") + theme_bw() +
  scale_fill_gradient2(low="#D7191C", mid="white", high="#2C7BB6", position="top") +  geom_text(aes(label=stars), color="black", size=5) + scale_x_discrete(position="top") +
  theme(panel.grid = element_blank(),panel.border = element_blank(), text = element_text(size = 15), axis.text.x=element_text(angle=45, hjust=0), axis.title = element_blank())

# combine plots (Fig. 3)
library(cowplot)
fig3_abcd = plot_grid(fig3a, fig3b, fig3c, fig3d, labels = letters[1:4], nrow = 2)
fig3_ef = plot_grid(fig3e, fig3f, labels = c("e","f"), nrow = 1, rel_widths = c(1.6,1))
fig3_all = plot_grid(fig3_abcd, fig3_ef, nrow = 2, rel_heights = c(2,1.1))

pdf("fig3_6panels_v2.pdf", w=12, h=15, useDingbats = F)
fig3_all
dev.off()

# Supplementary Tables

# Import QC metrics saved in other scripts HBCC, MSSM, and mouse
qc_MDT_hbcc_bycclass = readRDS("qc_MDT_hbcc_bycclass.rds")
qc_MDT_mssm4_bycclass = readRDS("qc_MDT_mssm4_bycclass.rds")
qc_MDT_mm_bycclass = readRDS("qc_MDT_mm_bycclass.rds")

qc_bycclass = list("Human (HBCC)" = qc_MDT_hbcc_bycclass,
                   "Human (MSSM)" = qc_MDT_mssm4_bycclass,
                   "Mouse (anatomical)" = qc_MDT_mm_bycclass)
openxlsx::write.xlsx(qc_bycclass, file="sup_tab1.xlsx")

# Cell type markers for human data defined in other scripts (HBCC, MSSM)
sup_tab2 = list(CellClass_HBCC = markers_MDT_hbcc_fffh %>% dplyr::select(CellClass=cluster, gene, avg_log2FC, pct.1, pct.2, P=p_val, FDR=p_val_adj),
                CellClass_MSSM = markers_MDT_mssm6_fffh %>% dplyr::select(CellClass=cluster, gene, avg_log2FC, pct.1, pct.2, P=p_val, FDR=p_val_adj),
                ExN_Clusters = markers_MDT_ExN_cca_bb %>% dplyr::select(ExN_cluster=cluster, gene, avg_log2FC, pct.1, pct.2, P=p_val, FDR=p_val_adj))

openxlsx::write.xlsx(sup_tab2, file="sup_tab2.xlsx")

# Cell type markers for mouse data defined in other script
sup_tab3 = list(CellClass_Mouse_Anatomical = markers_MDT_mm_fffh %>% dplyr::select(CellClass=cluster, gene, avg_log2FC, pct.1, pct.2, P=p_val, FDR=p_val_adj),
                ExN_Mouse_Clusters = markers_thal_ExN_mm_merge_cca %>% dplyr::select(ExN_cluster=cluster, gene, avg_log2FC, pct.1, pct.2, P=p_val, FDR=p_val_adj))

openxlsx::write.xlsx(sup_tab3, file="sup_tab3.xlsx")

# GSEA results defined in xspecies script
sup_tab4 = gsea_pc1_MDTx_xspecies_cca %>% arrange(pval) %>% filter(pval<.05) %>% tidyr::separate(pathway, into = c("GO_term_id", "GO_term_name"), sep=11) %>% dplyr::select(GO_term_id,GO_term_name,leadingEdge, size, P=pval, FDR=padj, log2err, ES, NES)

openxlsx::write.xlsx(sup_tab4, file="sup_tab4.xlsx")

# MAGMA results defined in this script
sup_tab5 = res_gs %>% arrange(GWAS, desc(Celltype_label)) %>%  dplyr::select (GWAS, Celltype_label, Method, EnrichmentMode, TYPE, OBS_GENES, BETA, BETA_STD, SE, P, FDR)

sup_tab5 = split(sup_tab5, f = sup_tab5$GWAS)
openxlsx::write.xlsx(sup_tab5, file="sup_tab5.xlsx")
