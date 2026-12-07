#============================================================
#01_Mol_et_al_2024_Reanalysis.R
#re-analysis of the public ENA project PRJEB76891 (Mol et al., 2024).
#extracted from the original working script.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

#################################ENA project accession: PRJEB76891; Mol et al., 2024 Re-analysis#####################################################
####preparation of tximport data frames####
#setting working directory to salmon folder
#project paths are defined in config.R; no machine-specific working-directory change is required.
#library call
library(GenomicFeatures)
library(tximport)
library(grid)

#creating a table to pair transcript IDs with corresponding gene IDs
#function to create the tx2gene file
tx2gene_creation = function(gtf_file)
{
  #intaking the .gtf file as binary
  temp1 = txdbmaker::makeTxDbFromGFF(file = gtf_file, format = "gtf")
  #extracting the required information
  temp2 = AnnotationDbi::keys(x = temp1,
                              keytype = 'TXNAME')
  #selecting the required information
  temp = AnnotationDbi::select(temp1,
                               keys = temp2,
                               columns = 'GENEID',
                               keytype = 'TXNAME')
  return(temp)
}

#running the function to create tx2gene file
tx2gene = tx2gene_creation(annotation_gtf)

####importing salmon result files using tximport####
#one object for all the samples allows for direct comparison across cell types
files = c(file.path(mol_salmon_dir, "22160XR-01-07_ETOH", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-08_ETOH", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-09_ETOH", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-13_VD", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-14_VD", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-15_VD", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-25_PMA", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-26_PMA", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-27_PMA", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-37_PMA_VD", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-38_PMA_VD", "quant.sf"),
          file.path(mol_salmon_dir, "22160XR-01-39_PMA_VD", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#meta information table for the input to DESeq2
metadata <- data.frame(
  Cell = factor(c("Monocytes", "Monocytes", "Monocytes", "Monocytes", "Monocytes", "Monocytes", "MDMs", "MDMs", "MDMs", "MDMs", "MDMs", "MDMs")),
  VD = factor(c("No", "No", "No", "Yes", "Yes", "Yes", "No", "No", "No", "Yes", "Yes", "Yes")))

#set the reference levels for each factor
metadata$Cell <- relevel(metadata$Cell, ref = "Monocytes")
metadata$VD <- relevel(metadata$VD, ref = "No")

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

####running DESeq2#####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Cell*VD)

#running the differential expression analysis 
dds <- DESeq(object = dds,
             test = 'Wald')

#PCA
#get normalised counts from DESeq2
rld <- rlog(dds, blind = FALSE)  #variance-stabilising transformation
normalised_counts <- as.data.frame(assay(rld))  #extract normalised counts - 62 269 genes

#perform PCA on the normalized counts
pca_result <- prcomp(t(normalised_counts))  #transpose to have samples as rows

#get the PCA variance explained by each principal component
explained_variance <- summary(pca_result)$importance[2,] * 100  #percent variance explained

#prepare PCA results for plotting
pca_data <- data.frame(pca_result$x)  #PCA coordinates
pca_data$cell <- metadata$Cell
pca_data$vd <- metadata$VD
#need to create another column that combines Cell and VD-pretreatment to plot one PCA with all the samples
pca_data$vd_cell <- with(pca_data,
                         ifelse(vd == "No" & cell == "Monocytes", "Control Monocytes",
                                ifelse(vd == "Yes" & cell == "Monocytes", "1,25D3 Monocytes",
                                       ifelse(vd == "No" & cell == "MDMs", "Control MDMs",
                                              "1,25D3 MDMs"))))
#plot the PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = vd_cell)) +
  geom_point(size = 4) +
  labs(x = paste("PC1: ", round(explained_variance[1], 1), "% variance"),
       y = paste("PC2: ", round(explained_variance[2], 1), "% variance")) +
  theme_minimal() +
  scale_color_manual(
    values = c(
      "Control Monocytes" = "#DC3977",
      "1,25D3 Monocytes" = "#7C1D6F",
      "Control MDMs" = "steelblue3",
      "1,25D3 MDMs" = "#045275"),
    labels = c(
      "Control Monocytes" = "Control Monocytes",
      "1,25D3 Monocytes" = expression("1,25D"[3]~Monocytes),
      "Control MDMs" = "Control MDMs",
      "1,25D3 MDMs" = expression("1,25D"[3]~MDMs))) +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "lightgrey", size = 0.2),
        legend.title = element_blank(),
        text = element_text(size = 24))

resultsNames(dds) #lists the coefficients

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
#monocytes - VD-affected genes in the monocytes
result_mono = lfcShrink(dds, coef = "VD_Yes_vs_No", type = "ashr")

#MDMs - VD-affected genes in the MDMs
result_mdm = lfcShrink(dds, contrast = list(c("VD_Yes_vs_No", "CellMDMs.VDYes")), type = "ashr")

####adding annotation to DESeq2 results#####
gene_annot <- function(result = result, dds = dds, gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  #getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata_mono = gene_annot(result = result_mono, dds = dds, gtf_file = annotation_gtf)
#write.csv(resdata_mono,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMonocytes.csv"), row.names=FALSE)
resdata_mdm = gene_annot(result = result_mdm, dds = dds, gtf_file = annotation_gtf)
#write.csv(resdata_mdm,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMDMs.csv"), row.names=FALSE)

#monocytes
expressed_mono <- resdata_mono[rowSums(resdata_mono[ , c("V1", "V2", "V3")] >= 10) >= 2 | rowSums(resdata_mono[ , c("V4", "V5", "V6")] >= 10) >= 2, ] #15 411 genes
#write.csv(expressed_mono,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_Expressed.csv"), row.names=FALSE)
notexpressed_mono <- resdata_mono[rowSums(resdata_mono[ , c("V1", "V2", "V3")] < 10) >= 2 & rowSums(resdata_mono[ , c("V4", "V5", "V6")] < 10) >= 2, ] #46 585 genes
#write.csv(notexpressed_mono,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_NotExpressed.csv"), row.names=FALSE)

#MDMs
expressed_mdm <- resdata_mdm[rowSums(resdata_mdm[ , c("V7", "V8", "V9")] >= 10) >= 2 | rowSums(resdata_mdm[ , c("V10", "V11", "V12")] >= 10) >= 2, ] #15 493 genes
#write.csv(expressed_mdm,  file.path(analysis_intermediate_dir, "VDEffectMDMs_Expressed.csv"), row.names=FALSE)
notexpressed_mdm <- resdata_mdm[rowSums(resdata_mdm[ , c("V7", "V8", "V9")] < 10) >= 2 & rowSums(resdata_mdm[ , c("V10", "V11", "V12")] < 10) >= 2, ] #46 776 genes
#write.csv(notexpressed_mdm,  file.path(analysis_intermediate_dir, "VDEffectMDMs_NotExpressed.csv"), row.names=FALSE)

#DEGs with baseMean cutoff
sig_mono <- expressed_mono[expressed_mono$padj < 0.05 & abs(expressed_mono$log2FoldChange) > 1, ] #463 DEGs
#write.csv(sig_mono,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_DEGs.csv"), row.names=FALSE)
sig_mdm <- expressed_mdm[expressed_mdm$padj < 0.05 & abs(expressed_mdm$log2FoldChange) > 1, ] #640 DEGs
#write.csv(sig_mdm,  file.path(analysis_intermediate_dir, "VDEffectMDMs_DEGs.csv"), row.names=FALSE)

#generate UpSET plot
#process monocyte DEGs
upset_mono <- sig_mono %>%
  filter(!is.na(gene_name), gene_name != "", !is.na(log2FoldChange)) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  mutate(direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated")) %>%
  dplyr::select(gene = gene_name, direction) %>%
  mutate(group = paste0("1,25D3 Monocytes ", direction))

#process MDM DEGs
upset_mdm <- sig_mdm %>%
  filter(!is.na(gene_name), gene_name != "", !is.na(log2FoldChange)) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  mutate(direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated")) %>%
  dplyr::select(gene = gene_name, direction) %>%
  mutate(group = paste0("1,25D3 MDMs ", direction))

#combine and pivot to wide binary format
combined <- bind_rows(upset_mono, upset_mdm) %>%
  mutate(value = TRUE) %>%
  pivot_wider(
    names_from = group,
    values_from = value,
    values_fill = FALSE
  )

#define set columns
set_cols <- c("1,25D3 Monocytes Upregulated", "1,25D3 Monocytes Downregulated", "1,25D3 MDMs Upregulated", "1,25D3 MDMs Downregulated")

#define bar colours
combined <- combined %>%
  mutate(
    bar_color = case_when(
      `1,25D3 Monocytes Upregulated` | `1,25D3 MDMs Upregulated` ~ "Upregulated",
      TRUE ~ "Downregulated"
    )
  )

#now plot with colored bars using bar_color
upset(
  combined,
  intersect = set_cols,
  name = "Gene Direction",
  width_ratio = 0.15,
  base_annotations = list(
    'Number of DEGs' = intersection_size(
      aes(fill = bar_color),
      text = list(aes(label = after_stat(count)), vjust = -4, size = 3.5, color = "black")) + 
      scale_y_continuous(limits = c(0, 350)) + 
      scale_fill_manual(values = c("Upregulated" = "#DC3977", "Downregulated" = "#089099"),
                        labels = c("1,25D3 Monocytes Upregulated" = expression("1,25D"[3]~Monocytes~Upregulated),
                                   "1,25D3 Monocytes Downregulated" = expression("1,25D"[3]~Monocytes~Downregulated),
                                   "1,25D3 MDMs Upregulated" = expression("1,25D"[3]~MDMs~Upregulated),
                                   "1,25D3 MDMs Downregulated" = expression("1,25D"[3]~MDMs~Downregulated))) +
      labs(y = "Number of DEGs", fill = "Regulation") +
      theme(axis.line = element_line(color = "lightgrey", size = 0.2),
            panel.grid = element_blank(), panel.background = element_blank(),
            legend.title = element_blank())))

#plot ISG heatmap
#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use unique gene list to filter DEG list 
isgs_mono <- sig_mono %>% filter(gene_name %in% hallmark_ifn) #3 ISGs
#write.csv(isgs_mono,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_ISGs.csv"), row.names=FALSE)
isgs_mdm <- sig_mdm %>% filter(gene_name %in% hallmark_ifn) #11 ISGs
#write.csv(isgs_mdm,  file.path(analysis_intermediate_dir, "VDEffectMDMs_ISGs.csv"), row.names=FALSE)

#merge the filtered data frames
ifn_genes <- full_join(isgs_mono, isgs_mdm, by = "gene_name")
ifn_genes <- data.frame(Gene = ifn_genes$gene_name,
                        log2FoldChange_mono = ifelse(is.na(ifn_genes$log2FoldChange.x), 0, ifn_genes$log2FoldChange.x),
                        log2FoldChange_mdm = ifelse(is.na(ifn_genes$log2FoldChange.y), 0, ifn_genes$log2FoldChange.y))

#functional annotataions
functional_groups <- data.frame(
  Gene = c(
    "PARP9", "TRIM5", "IFIH1", "DHX58",
    "SP110", "STAT2", "NMI", "NCOA7", "IRF9", "IRF7", "IRF2", "IRF1", "IFI35", "GBP4", "ELF1", "EIF2AK2", "BATF2",
    "TENT5A", "HELZ2", "CMTR1",
    "TRAFD1", "PROCR", "PNPT1", "LGALS3BP", "CNP",
    "TRIM14", "RIPK2", "DDX60",
    "UBA7", "UBE2L6", "HERC6",
    "WARS1",
    "GMPR",
    "IFI30", "TAP1", "PSME2", "PSMB9", "PSMB8", "PSMA3", "LAMP3",
    "IFIT3", "IFI27", "PARP14", "GBP2", "EPSTI1", "CASP1",
    "IFITM3", "IFITM1", "IFITM2", "LY6E",
    "MX1", "ISG15", "ISG20", "TDRD7", "TMEM140", "SAMD9L", "SAMD9", "RTP4", "RSAD2", "PLSCR1", "PARP12", "OASL", "OAS1", "MOV10", "IFIT2", "IFI44", "IFI44L", "CMPK2", "BST2", "ADAR",
    "CXCL10", "CXCL11", "CCRL2",
    "TRIM26", "TRIM25", "TRIM21", "LAP3",
    "USP18",
    "SLC25A28",
    "SELL", "CD47",
    "OGFR", "NUB1",
    "IL15", "CSF1", "LPAR6",
    "CASP8",
    "MVB12A",
    "C1S"
  ),
  Group = c(
    rep("PRR", 4),
    rep("Transcriptional\nRegulation", 13),
    rep("mRNA\nStability", 3),
    rep("M2\nPolarisation", 5),
    rep("Signal\nTransduction", 3),
    rep("ISGylation", 3),
    rep("Angiostasis", 1),
    rep("Nucleotide\nMetabolism", 1),
    rep("Antigen\nPresentation", 7),
    rep("M1\nPolarisation", 6),
    rep("Endocytosis\nInhibitor", 4),
    rep("Viral\nRestriction", 20),
    rep("Chemoattraction", 3),
    rep("Protein\nDegradation", 4),
    rep("Deubiquitinase", 1),
    rep("Lipid\nMetabolism", 1),
    rep("Cell\nAdhesion", 2),
    rep("Cell\nDivision\nSuppression", 2),
    rep("Cell\nSurvival", 3),
    rep("Cell\nDeath", 1),
    rep("Exocytosis", 1),
    rep("Complement\nActivation", 1)))

#assign annotations to genes
ifn_genes_annotated <- merge(ifn_genes, functional_groups, by = "Gene", all.x = TRUE)
#if no annotation present, assign "other"
ifn_genes_annotated$Group[is.na(ifn_genes_annotated$Group)] <- "Other"

#order genes by group
ifn_genes_annotated <- ifn_genes_annotated[order(ifn_genes_annotated$Group), ]
ordered_genes <- ifn_genes_annotated$Gene

#create matrix and re-order
ifn_genes_mat <- as.matrix(ifn_genes_annotated[, c("log2FoldChange_mono", "log2FoldChange_mdm")])
rownames(ifn_genes_mat) <- ifn_genes_annotated$Gene
ifn_genes_mat <- ifn_genes_mat[ordered_genes, ]
ifn_genes_mat_transposed <- t(ifn_genes_mat)
ifn_genes_mat_list = ifn_genes_mat_transposed

#colour function
col_fun = colorRamp2(breaks = c(-3, 0, 4), colors = c("#089099", "white", "#DC3977"))

#circos settings
circos.clear()
circos.par("start.degree" = 90, track.margin = c(0.15, 0.00), cell.padding = c(0, 0, 0, 0), gap.degree = 40, canvas.xlim = c(-1, 1), canvas.ylim = c(-1, 1))

#initialise Circos
circos.initialize(factors = "a", xlim = c(0, nrow(ifn_genes_mat)))

#functional group annotation track (outermost ring)
group_positions <- tapply(1:length(ordered_genes), ifn_genes_annotated$Group, range)

circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.08, panel.fun = function(x, y) {
  for (grp in names(group_positions)) {
    pos <- group_positions[[grp]]
    mid <- mean(pos)
    group_size <- pos[2] - pos[1] + 1
    
    #label orientation and Y positioning
    label_facing <- "clockwise"
    label_y <- 2.5
    line_y <- 0.4
    
    #group name
    circos.text(mid - 0.5, label_y, labels = grp, facing = label_facing,
                niceFacing = TRUE, cex = 0.75, font = 2)
    
    #horizontal line under group name
    circos.lines(x = c(pos[1] - 1, pos[2]), y = c(line_y, line_y), col = "black", lwd = 1)
  }
})

#gene labels (middle ring)
circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.05, track.margin = c(0.01, 0.03), panel.fun = function(x, y) {
  for(i in seq_len(ncol(ifn_genes_mat_transposed))) {
    circos.text(i - 0.5, 0.5, colnames(ifn_genes_mat_transposed)[i],
                adj = c(0, 0.5), facing = "clockwise", niceFacing = TRUE, cex = 0.7)
  }
})

#heatmap (innermost ring) with labels for Monocytes and MDMs
circos.track(ylim = c(0, 2), bg.border = NA, track.height = 0.18, track.margin = c(0.2, 0), panel.fun = function(x, y) {
  m = ifn_genes_mat_list
  col_mat = col_fun(m)
  nr = nrow(m)  #2 rows: monocytes and MDMs
  nc = ncol(m)  #number of genes
  
  for(i in 1:nr) {
    circos.rect(1:nc - 1, rep(nr - i, nc),
                1:nc, rep(nr - i + 1, nc),
                border = "dimgrey", col = col_mat[i, ])
  }
  
  #add labels for rows
  circos.text(x = -0.05, y = 1.5, labels = "1,25D3 Monocytes", facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
  circos.text(x = -0.05, y = 0.5, labels = "1,25D3 MDMs", facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
})

#add legend
#reset circos so we can draw with grid
circos.clear()

#define position and size (normalised units: 0 to 1)
legend_x_start <- unit(0.75, "npc")  #move right
legend_y_start <- unit(0.05, "npc")  #move up
legend_width <- unit(0.15, "npc")
legend_height <- unit(0.02, "npc")

#create gradient colour legend
legend_seq <- seq(-3, 4, length.out = 100)
legend_colors <- col_fun(legend_seq)

#draw gradient bar using grid.rect()
for (i in seq_along(legend_seq)) {
  grid.rect(
    x = legend_x_start + (i - 1) * (legend_width / length(legend_seq)),
    y = legend_y_start,
    width = legend_width / length(legend_seq),
    height = legend_height,
    gp = gpar(col = NA, fill = legend_colors[i]),
    just = c("left", "bottom")
  )
}

#---add scale labels correctly positioned---
#compute relative position of "0" between -3 and 4
relative_pos_zero <- (0 - (-3)) / (4 - (-3))  
zero_x <- legend_x_start + legend_width * relative_pos_zero

#label at -3
grid.text("-3", x = legend_x_start, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "left", gp = gpar(cex = 0.9))

#label at 0 (centered over white region)
grid.text("0", x = zero_x, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "center", gp = gpar(cex = 0.9))

#label at 4
grid.text("4", x = legend_x_start + legend_width, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "right", gp = gpar(cex = 0.9))

#add title
grid.text("Log2FC", 
          x = legend_x_start + legend_width / 2, 
          y = legend_y_start + unit(0.06, "npc"), 
          just = "center", 
          gp = gpar(cex = 1, fontface = "bold"))

#________________________________________________________________________________________________________________________________________