#============================================================
#04_ISG_Heatmaps_and_GSEA.R
#circular ISG heatmaps and ranked-list GO Biological Process GSEA.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

#library call
library(grid)

#circular heatmap for core ISGs in non-pretreated and VD-pretreated IFN-stimulated monocytes

#read in DEG lists
mono_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"))
mono_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"))

#read in common DEG list
common_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared Monocyte DEGs.csv"))

#compare genes in common DEG list to DEG lists
deg_mono_ifn <- mono_ifn[mono_ifn$gene_name %in% common_degs$gene_name, ]
deg_mono_ifn_vd <- mono_ifn_vd[mono_ifn_vd$gene_name %in% common_degs$gene_name, ]

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG lists
isg_mono_ifn <- deg_mono_ifn %>% filter(gene_name %in% hallmark_ifn)
isg_mono_ifn_vd <- deg_mono_ifn_vd %>% filter(gene_name %in% hallmark_ifn)

#merge the filtered data frames
ifn_genes <- full_join(isg_mono_ifn, isg_mono_ifn_vd, by = "gene_name")

#clean data frame
ifn_genes <- data.frame(
  Gene = ifn_genes$gene_name,
  Mono_IFN = ifelse(is.na(ifn_genes$log2FoldChange.x), 0, ifn_genes$log2FoldChange.x),
  Mono_IFN_VD = ifelse(is.na(ifn_genes$log2FoldChange.y), 0, ifn_genes$log2FoldChange.y)
)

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
    "CXCL10", "CXCL11", "CCRL2", "IL7",
    "TRIM26", "TRIM25", "TRIM21", "LAP3",
    "USP18",
    "SLC25A28",
    "SELL", "CD47",
    "OGFR", "NUB1",
    "IL15", "CSF1", "LPAR6",
    "CASP8",
    "MVB12A"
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
    rep("Chemoattraction", 4),
    rep("Protein\nDegradation", 4),
    rep("Deubiquitinase", 1),
    rep("Lipid\nMetabolism", 1),
    rep("Cell\nAdhesion", 2),
    rep("Cell\nDivision\nSuppression", 2),
    rep("Cell\nSurvival", 3),
    rep("Cell\nDeath", 1),
    rep("Exocytosis", 1)))

#assign annotations to genes
ifn_genes_annotated <- merge(ifn_genes, functional_groups, by = "Gene", all.x = TRUE)
#if no annotation present, assign "other"
ifn_genes_annotated$Group[is.na(ifn_genes_annotated$Group)] <- "Other"

#order genes by group
ifn_genes_annotated <- ifn_genes_annotated[order(ifn_genes_annotated$Group), ]
ordered_genes <- ifn_genes_annotated$Gene

#create matrix and re-order
ifn_genes_mat <- as.matrix(ifn_genes_annotated[, c(
  "Mono_IFN",
  "Mono_IFN_VD")])

rownames(ifn_genes_mat) <- ifn_genes_annotated$Gene
ifn_genes_mat <- ifn_genes_mat[ordered_genes, ]

#transpose → rows = tracks
ifn_genes_mat_transposed <- t(ifn_genes_mat)
ifn_genes_mat_list <- ifn_genes_mat_transposed

#colour function
col_fun = colorRamp2(breaks = c(0, 0, 8), colors = c("white", "white", "#DC3977"))

#circos settings
circos.clear()
circos.par("start.degree" = 90, track.margin = c(0.15, 0.00), cell.padding = c(0, 0, 0, 0), gap.degree = 65, canvas.xlim = c(-1, 1), canvas.ylim = c(-1, 1))

#initialise Circos
circos.initialize(factors = "a", xlim = c(0, nrow(ifn_genes_mat)))

#functional group annotation track (outermost ring)
group_positions <- tapply(1:length(ordered_genes), ifn_genes_annotated$Group, range)

#annotations
circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.1,
             panel.fun = function(x, y) {
               
               for (grp in names(group_positions)) {
                 
                 pos <- group_positions[[grp]]
                 mid <- mean(pos)
                 
                 #draw group label
                 circos.text(mid - 0.5, 1.5,
                             labels = grp,
                             facing = "clockwise",
                             niceFacing = TRUE,
                             cex = 0.7,
                             font = 2)
                 
                 #draw underline
                 circos.lines(x = c(pos[1] - 1, pos[2]),
                              y = c(0.01, 0.01),
                              col = "black",
                              lwd = 1)
               }
             })

#gene labels
circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.06,
             track.margin = c(0.01, 0.03),
             panel.fun = function(x, y) {
               
               gene_names <- rownames(ifn_genes_mat)
               
               for(i in seq_along(gene_names)) {
                 circos.text(i - 0.5, 0.5, gene_names[i],
                             facing = "clockwise",
                             niceFacing = TRUE,
                             adj = c(0, 0.5),
                             cex = 0.6)
               }
             })

#heatmap
circos.track(ylim = c(0, 2), bg.border = NA, track.height = 0.2,
             track.margin = c(0.08, 0.01),
             panel.fun = function(x, y) {
               
               m = ifn_genes_mat_list
               col_mat = col_fun(m)
               
               nr = nrow(m)  #now = 4
               nc = ncol(m)
               
               for(i in 1:nr) {
                 circos.rect(1:nc - 1, rep(nr - i, nc),
                             1:nc, rep(nr - i + 1, nc),
                             border = "dimgrey", col = col_mat[i, ])
               }
               
               #row labels (LEFT side)
               circos.text(x = -0.45, y = 1.5, labels = "Monocytes IFN-α",
                           facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
               
               circos.text(x = -0.45, y = 0.5, labels = "1,25D3 Monocytes IFN-α",
                           facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
               
             })

#reset circos so we can draw with grid
circos.clear()

#define position and size (normalised units: 0 to 1)
legend_x_start <- unit(0.75, "npc")  #move right
legend_y_start <- unit(0.05, "npc")   #move up
legend_width <- unit(0.15, "npc")
legend_height <- unit(0.02, "npc")

#create gradient color legend
legend_seq <- seq(0, 8, length.out = 100)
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

#add scale labels correctly positioned
#compute relative position of "0" between 0 and 8
relative_pos_zero <- (0 - (0)) / (8 - (0))  
zero_x <- legend_x_start + legend_width * relative_pos_zero

#label at 0 (centered over white region)
grid.text("0", x = zero_x, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "center", gp = gpar(cex = 0.9))

#label at 8
grid.text("8", x = legend_x_start + legend_width, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "right", gp = gpar(cex = 0.9))

#add title
grid.text("Log2FC", 
          x = legend_x_start + legend_width / 2, 
          y = legend_y_start + unit(0.06, "npc"), 
          just = "center", 
          gp = gpar(cex = 1, fontface = "bold"))

#________________________________________________________________________________________

#circular heatmap for core ISGs in non-pretreated and VD-pretreated IFN-stimulated MDMs

#read in DEG lists
mdm_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))
mdm_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"))

#read in common DEG list
common_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared MDM DEGs.csv"))

#compare genes in common DEG list to DEG lists
deg_mdm_ifn <- mdm_ifn[mdm_ifn$gene_name %in% common_degs$gene_name, ]
deg_mdm_ifn_vd <- mdm_ifn_vd[mdm_ifn_vd$gene_name %in% common_degs$gene_name, ]

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG lists
isg_mdm_ifn <- deg_mdm_ifn %>% filter(gene_name %in% hallmark_ifn)
isg_mdm_ifn_vd <- deg_mdm_ifn_vd %>% filter(gene_name %in% hallmark_ifn)

#merge the filtered data frames
ifn_genes <- full_join(isg_mdm_ifn, isg_mdm_ifn_vd, by = "gene_name")

#clean data frame
ifn_genes <- data.frame(
  Gene = ifn_genes$gene_name,
  MDM_IFN = ifelse(is.na(ifn_genes$log2FoldChange.x), 0, ifn_genes$log2FoldChange.x),
  MDM_IFN_VD = ifelse(is.na(ifn_genes$log2FoldChange.y), 0, ifn_genes$log2FoldChange.y)
)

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
    "CXCL10", "CXCL11", "CCRL2", "IL7",
    "TRIM26", "TRIM25", "TRIM21", "LAP3",
    "USP18",
    "SLC25A28",
    "SELL", "CD47",
    "OGFR", "NUB1",
    "IL15", "CSF1", "LPAR6",
    "CASP8",
    "MVB12A"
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
    rep("Chemoattraction", 4),
    rep("Protein\nDegradation", 4),
    rep("Deubiquitinase", 1),
    rep("Lipid\nMetabolism", 1),
    rep("Cell\nAdhesion", 2),
    rep("Cell\nDivision\nSuppression", 2),
    rep("Cell\nSurvival", 3),
    rep("Cell\nDeath", 1),
    rep("Exocytosis", 1)))

#assign annotations to genes
ifn_genes_annotated <- merge(ifn_genes, functional_groups, by = "Gene", all.x = TRUE)
#if no annotation present, assign "other"
ifn_genes_annotated$Group[is.na(ifn_genes_annotated$Group)] <- "Other"

#order genes by group
ifn_genes_annotated <- ifn_genes_annotated[order(ifn_genes_annotated$Group), ]
ordered_genes <- ifn_genes_annotated$Gene

#create matrix and re-order
ifn_genes_mat <- as.matrix(ifn_genes_annotated[, c(
  "MDM_IFN",
  "MDM_IFN_VD"
)])

rownames(ifn_genes_mat) <- ifn_genes_annotated$Gene
ifn_genes_mat <- ifn_genes_mat[ordered_genes, ]

#transpose → rows = tracks
ifn_genes_mat_transposed <- t(ifn_genes_mat)
ifn_genes_mat_list <- ifn_genes_mat_transposed

#colour function
col_fun = colorRamp2(breaks = c(0, 0, 7), colors = c("white", "white", "#DC3977"))

#circos settings
circos.clear()
circos.par("start.degree" = 90, track.margin = c(0.15, 0.00), cell.padding = c(0, 0, 0, 0), gap.degree = 55, canvas.xlim = c(-1, 1), canvas.ylim = c(-1, 1))

#initialise Circos
circos.initialize(factors = "a", xlim = c(0, nrow(ifn_genes_mat)))

#functional group annotation track (outermost ring)
group_positions <- tapply(1:length(ordered_genes), ifn_genes_annotated$Group, range)

#annotations
circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.1,
             panel.fun = function(x, y) {
               
               for (grp in names(group_positions)) {
                 
                 pos <- group_positions[[grp]]
                 mid <- mean(pos)
                 
                 # Draw group label
                 circos.text(mid - 0.5, 1.5,
                             labels = grp,
                             facing = "clockwise",
                             niceFacing = TRUE,
                             cex = 0.7,
                             font = 2)
                 
                 # Draw underline
                 circos.lines(x = c(pos[1] - 1, pos[2]),
                              y = c(0.01, 0.01),
                              col = "black",
                              lwd = 1)
               }
             })

#gene labels
circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.06,
             track.margin = c(0.01, 0.03),
             panel.fun = function(x, y) {
               
               gene_names <- rownames(ifn_genes_mat)
               
               for(i in seq_along(gene_names)) {
                 circos.text(i - 0.5, 0.5, gene_names[i],
                             facing = "clockwise",
                             niceFacing = TRUE,
                             adj = c(0, 0.5),
                             cex = 0.6)
               }
             })

#heatmap
circos.track(ylim = c(0, 2), bg.border = NA, track.height = 0.2,
             track.margin = c(0.08, 0.01),
             panel.fun = function(x, y) {
               
               m = ifn_genes_mat_list
               col_mat = col_fun(m)
               
               nr = nrow(m)  #now = 4
               nc = ncol(m)
               
               for(i in 1:nr) {
                 circos.rect(1:nc - 1, rep(nr - i, nc),
                             1:nc, rep(nr - i + 1, nc),
                             border = "dimgrey", col = col_mat[i, ])
               }
               
               #row labels (LEFT side)
               
               circos.text(x = -0.45, y = 1.5, labels = "MDMs IFN-α",
                           facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
               
               circos.text(x = -0.45, y = 0.5, labels = "1,25D3 MDMs IFN-α",
                           facing = "bending.inside", cex = 0.8, adj = c(1, 0.5), font = 2)
             })

#add legend

#reset circos so we can draw with grid
circos.clear()

#define position and size (normalised units: 0 to 1)
legend_x_start <- unit(0.75, "npc")  #move right
legend_y_start <- unit(0.05, "npc")   #move up
legend_width <- unit(0.15, "npc")
legend_height <- unit(0.02, "npc")

#create gradient color legend
legend_seq <- seq(0, 7, length.out = 100)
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

#add scale labels correctly positioned
#compute relative position of "0" between 0 and 7
relative_pos_zero <- (0 - (0)) / (7 - (0))  
zero_x <- legend_x_start + legend_width * relative_pos_zero

#label at 0 (centered over white region)
grid.text("0", x = zero_x, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "center", gp = gpar(cex = 0.9))

#label at 7
grid.text("7", x = legend_x_start + legend_width, 
          y = legend_y_start + legend_height + unit(0.02, "npc"), 
          just = "right", gp = gpar(cex = 0.9))

#add title
grid.text("Log2FC", 
          x = legend_x_start + legend_width / 2, 
          y = legend_y_start + unit(0.06, "npc"), 
          just = "center", 
          gp = gpar(cex = 1, fontface = "bold"))

#####################################################################################################################
#________________________________________________________________________________________________________________________________________________________

#Perform GSEA to identify enriched GO terms using ranked gene lists

#### Preparation of tximport dataframes ####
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

####importing salmon result files for monocyte samples using tximport####
files = c(file.path(study_salmon_mono_dir, "22160XR-04-01_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-02_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-03_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-07_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-08_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-09_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-04_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-05_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-06_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-10_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-11_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-12_S0_L001", "quant.sf"))


#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#meta information table for the input to DESeq2
metadata <- data.frame(
  Replicate = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)),
  VD = factor(c("No", "No", "No", "No", "No", "No", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes")),
  IFN = factor(c("No", "No", "No", "Yes", "Yes", "Yes", "No", "No", "No", "Yes", "Yes", "Yes")))

#set the reference levels for each factor
metadata$Replicate <- relevel(metadata$Replicate, ref = "1")
metadata$VD <- relevel(metadata$VD, ref = "No")
metadata$IFN <- relevel(metadata$IFN, ref = "No")

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

####running DESeq2#####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)

#the above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

#get coefficient names
resultsNames(dds)

#extract results from DESeq2
#monocytes: IFN effect without VD
res_mono_noVD <- results(dds, contrast = c("IFN", "Yes", "No"))

#monocytes: IFN effect with VD
res_mono_VD <- results(dds, contrast = list(c("IFN_Yes_vs_No", "IFNYes.VDYes")))

####importing salmon result files for MDM samples using tximport####
files = c(file.path(study_salmon_mdm_dir, "22160XR-04-13_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-14_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-15_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-19_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-20_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-21_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-16_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-17_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-18_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-22_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-23_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-24_S0_L001", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#meta information table for the input to DESeq2
metadata <- data.frame(
  Replicate = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)),
  VD = factor(c("No", "No", "No", "No", "No", "No", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes")),
  IFN = factor(c("No", "No", "No", "Yes", "Yes", "Yes", "No", "No", "No", "Yes", "Yes", "Yes")))

#set the reference levels for each factor
metadata$Replicate <- relevel(metadata$Replicate, ref = "1")
metadata$VD <- relevel(metadata$VD, ref = "No")
metadata$IFN <- relevel(metadata$IFN, ref = "No")

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

####running DESeq2#####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)

#the above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

#get coefficient names
resultsNames(dds)

#MDMs: IFN effect without VD
res_mdm_noVD <- results(dds, contrast = c("IFN", "Yes", "No"))

#MDMs: IFN effect with VD
res_mdm_VD <- results(dds, contrast = list(c("IFN_Yes_vs_No", "IFNYes.VDYes")))

#define function to perform GO Biological Process GSEA
run_GO_GSEA <- function(res, analysis_name, seed_value = 1234) {
  
  #set random seed for reproducibility
  set.seed(seed_value)
  
  #convert DESeq2 results to a data frame
  res_df <- as.data.frame(res)
  res_df$ENSEMBL <- rownames(res_df)
  
  #remove Ensembl version suffixes, if present
  res_df$ENSEMBL <- sub("\\..*$", "", res_df$ENSEMBL)
  
  #retain genes with a finite Wald statistic
  res_df <- res_df[
    !is.na(res_df$stat) &
      is.finite(res_df$stat) &
      !is.na(res_df$ENSEMBL),
  ]
  
  #map Ensembl gene IDs to Entrez IDs
  gene_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(res_df$ENSEMBL),
    keytype = "ENSEMBL",
    columns = "ENTREZID"
  )
  
  #remove missing mappings
  gene_map <- gene_map[
    !is.na(gene_map$ENTREZID),
  ]
  
  #join the Wald statistics to the gene mapping
  mapped <- merge(
    res_df[, c("ENSEMBL", "stat")],
    gene_map,
    by = "ENSEMBL"
  )
  
  #where multiple Ensembl genes map to the same Entrez ID,
  #retain the entry with the largest absolute Wald statistic.
  mapped <- mapped[
    order(abs(mapped$stat), decreasing = TRUE),
  ]
  
  mapped <- mapped[
    !duplicated(mapped$ENTREZID),
  ]
  
  #create the ranked gene list required for GSEA
  gene_list <- mapped$stat
  names(gene_list) <- as.character(mapped$ENTREZID)
  
  #sort from highest to lowest Wald statistic
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  #run GO Biological Process GSEA
  gsea_result <- clusterProfiler::gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    by = "fgsea",
    seed = TRUE,
    verbose = FALSE
  )
  
  #extract statistically significant pathways
  significant_results <- as.data.frame(gsea_result) %>%
    filter(!is.na(p.adjust), p.adjust < 0.05)
  
  #plot significant pathways, if any are present
  if (nrow(significant_results) > 0) {
    
    gsea_plot <- dotplot(
      gsea_result,
      showCategory = 20,
      x = "NES",
      color = "p.adjust"
    ) +
      ggtitle(analysis_name) +
      theme_bw()
    
    print(gsea_plot)
  }
  return(gsea_result)
}

#run GSEA for each comparison - run spearately for monocytes and MDMs
gsea_mono_noVD <- run_GO_GSEA(res_mono_noVD, "Monocytes_IFN_without_VD", seed_value = 1234)

gsea_mono_VD <- run_GO_GSEA(res_mono_VD, "Monocytes_IFN_with_VD", seed_value = 1235)

gsea_mdm_noVD <- run_GO_GSEA(res_mdm_noVD, "MDMs_IFN_without_VD", seed_value = 1236)

gsea_mdm_VD <- run_GO_GSEA(res_mdm_VD, "MDMs_IFN_with_VD", seed_value = 1237)

#extract only significant pathways
#monocytes, without VD
sig_mono_noVD <- as.data.frame(gsea_mono_noVD) %>% filter(!is.na(p.adjust), p.adjust < 0.05)

#monocytes, with VD
sig_mono_VD <- as.data.frame(gsea_mono_VD) %>% filter(!is.na(p.adjust), p.adjust < 0.05)

#MDMs, without VD
sig_mdm_noVD <- as.data.frame(gsea_mdm_noVD) %>% filter(!is.na(p.adjust), p.adjust < 0.05)

#MDMs, with VD
sig_mdm_VD <- as.data.frame(gsea_mdm_VD) %>% filter(!is.na(p.adjust), p.adjust < 0.05)

#comparing the GSEA results across cell type to identify unique and similar enriched GO terms
#monocytes
unique_noVD_mono <- anti_join(
  sig_mono_noVD,
  sig_mono_VD,
  by = "ID"
)

unique_VD_mono <- anti_join(
  sig_mono_VD,
  sig_mono_noVD,
  by = "ID"
)

shared_terms_mono <- inner_join(
  sig_mono_noVD,
  sig_mono_VD,
  by = "ID",
  suffix = c("_noVD", "_VD")
)

#MDMs
unique_noVD_mdm <- anti_join(
  sig_mdm_noVD,
  sig_mdm_VD,
  by = "ID"
)

unique_VD_mdm <- anti_join(
  sig_mdm_VD,
  sig_mdm_noVD,
  by = "ID"
)

shared_terms_mdm <- inner_join(
  sig_mdm_noVD,
  sig_mdm_VD,
  by = "ID",
  suffix = c("_noVD", "_VD")
)

#select the top 15 enriched shared terms per condition based on absolute NES
#monocytes
top_shared_noVD_mono <- shared_terms_mono %>%
  arrange(desc(abs(NES_noVD))) %>%
  slice_head(n = 15) %>%
  transmute(
    ID,
    Description = Description_noVD,
    NES = NES_noVD,
    p.adjust = p.adjust_noVD,
    setSize = setSize_noVD,
    Condition = "IFN-α without VD"
  )

top_shared_VD_mono <- shared_terms_mono %>%
  arrange(desc(abs(NES_VD))) %>%
  slice_head(n = 15) %>%
  transmute(
    ID,
    Description = Description_VD,
    NES = NES_VD,
    p.adjust = p.adjust_VD,
    setSize = setSize_VD,
    Condition = "IFN-α with VD"
  )

#MDMs
top_shared_noVD_mdm <- shared_terms_mdm %>%
  arrange(desc(abs(NES_noVD))) %>%
  slice_head(n = 15) %>%
  transmute(
    ID,
    Description = Description_noVD,
    NES = NES_noVD,
    p.adjust = p.adjust_noVD,
    setSize = setSize_noVD,
    Condition = "IFN-α without VD"
  )

top_shared_VD_mdm <- shared_terms_mdm %>%
  arrange(desc(abs(NES_VD))) %>%
  slice_head(n = 15) %>%
  transmute(
    ID,
    Description = Description_VD,
    NES = NES_VD,
    p.adjust = p.adjust_VD,
    setSize = setSize_VD,
    Condition = "IFN-α with VD"
  )

#select the top 15 enriched unique terms per condition
#monocytes
top_noVD_mono <- unique_noVD_mono %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 15) %>%
  mutate(Condition = "IFN-α without VD")

top_VD_mono <- unique_VD_mono %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 15) %>%
  mutate(Condition = "IFN-α with VD")

#MDMs
top_noVD_mdm <- unique_noVD_mdm %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 15) %>%
  mutate(Condition = "IFN-α without VD")

top_VD_mdm <- unique_VD_mdm %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 15) %>%
  mutate(Condition = "IFN-α with VD")

#combine the selected terms
#monocytes
plot_shared_data_mono <- bind_rows(top_shared_noVD_mono, top_shared_VD_mono)
plot_unique_data_mono <- bind_rows(top_noVD_mono, top_VD_mono)

#MDMs
plot_shared_data_mdm <- bind_rows(top_shared_noVD_mdm, top_shared_VD_mdm)
plot_unique_data_mdm <- bind_rows(top_noVD_mdm, top_VD_mdm)

#plot
#monocytes
#shared terms
ggplot(
  plot_shared_data_mono,
  aes(
    x = NES,
    y = reorder(Description, NES),
    size = setSize,
    colour = p.adjust
  )
) +
  geom_point() +
  facet_wrap(~ Condition, scales = "free_y") +
  scale_colour_gradient(
    low = "#089099",
    high = "#DC3977",
    name = "Adjusted p-value"
  ) +
  labs(
    x = "Normalised Enrichment Score (NES)",
    y = NULL,
    size = "Gene count",
    title = "Shared GO terms enriched in each monocyte condition"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

#unique terms
ggplot(
  plot_unique_data_mono,
  aes(
    x = NES,
    y = reorder(Description, NES),
    size = setSize,
    colour = p.adjust
  )
) +
  geom_point() +
  facet_wrap(~ Condition, scales = "free_y") +
  scale_colour_gradient(
    low = "#089099",
    high = "#DC3977",
    name = "Adjusted p-value"
  ) +
  labs(
    x = "Normalised Enrichment Score (NES)",
    y = NULL,
    size = "Gene count",
    title = "GO terms uniquely enriched in each monocyte condition"
  ) +
  theme_bw() +
  coord_cartesian(xlim = c(-2.5, 2.5)) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

#MDMs
#shared terms
ggplot(
  plot_shared_data_mdm,
  aes(
    x = NES,
    y = reorder(Description, NES),
    size = setSize,
    colour = p.adjust
  )
) +
  geom_point() +
  facet_wrap(~ Condition, scales = "free_y") +
  scale_colour_gradient(
    low = "#089099",
    high = "#DC3977",
    name = "Adjusted p-value"
  ) +
  labs(
    x = "Normalised Enrichment Score (NES)",
    y = NULL,
    size = "Gene count",
    title = "Shared GO terms enriched in each MDM condition"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

#unique terms
ggplot(
  plot_unique_data_mdm,
  aes(
    x = NES,
    y = reorder(Description, NES),
    size = setSize,
    colour = p.adjust
  )
) +
  geom_point() +
  facet_wrap(~ Condition, scales = "free_y") +
  scale_colour_gradient(
    low = "#089099",
    high = "#DC3977",
    name = "Adjusted p-value"
  ) +
  labs(
    x = "Normalised Enrichment Score (NES)",
    y = NULL,
    size = "Gene count",
    title = "GO terms uniquely enriched in each MDM condition"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

#####################################################################################################################
#________________________________________________________________________________________________________________________________________________________
###############################################################################################################################

