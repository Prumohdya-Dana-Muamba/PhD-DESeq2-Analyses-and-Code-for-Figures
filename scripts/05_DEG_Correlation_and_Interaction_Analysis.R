#============================================================
#05_DEG_Correlation_and_Interaction_Analysis.R
#core/non-core DEG and ISG correlation plots plus IFN x VD interaction uncertainty estimates.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

####VD correlation plots for core DEGs ####

#read in annotated DESeq2 results for each cell type and condition
#for monocytes
background_mono_ifn <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMonocytes.csv"))
background_mono_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMonocytes.csv"))

#for MDMs
background_mdm_ifn <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMDMs.csv"))
background_mdm_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMDMs.csv"))

#read in common DEG lists
#monocytes
common_mono_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared Monocyte DEGs.csv"))
#MDMs
common_mdm_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared MDM DEGs.csv"))

#compare DEGs to annotated DESeq2 result
#for IFN monocytes
deg_results_mono_ifn <- background_mono_ifn[background_mono_ifn$gene_name %in% common_mono_degs$gene_name, ]
#for VD+IFN monocytes
deg_results_mono_ifn_vd <- background_mono_ifn_vd[background_mono_ifn_vd$gene_name %in% common_mono_degs$gene_name, ]
#for IFN MDMs
deg_results_mdm_ifn <- background_mdm_ifn[background_mdm_ifn$gene_name %in% common_mdm_degs$gene_name, ]
#for VD+IFN MDMs
deg_results_mdm_ifn_vd <- background_mdm_ifn_vd[background_mdm_ifn_vd$gene_name %in% common_mdm_degs$gene_name, ]

#clean the data frames (i.e. keep the most significant instance of the DEG)
#monocytes
deg_results_mono_ifn <- deg_results_mono_ifn %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>% 
  dplyr::slice(1) %>%
  ungroup()

deg_results_mono_ifn_vd <- deg_results_mono_ifn_vd %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%
  dplyr::slice(1) %>%
  ungroup()

#MDMs
deg_results_mdm_ifn <- deg_results_mdm_ifn %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%  
  dplyr::slice(1) %>%
  ungroup()

deg_results_mdm_ifn_vd <- deg_results_mdm_ifn_vd %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%
  dplyr::slice(1) %>%
  ungroup()

#merge the two DEG datasets to compare
#monocytes
merged_deg_mono <- inner_join(
  deg_results_mono_ifn %>% dplyr::select(gene_name, log2FoldChange, padj),
  deg_results_mono_ifn_vd %>% dplyr::select(gene_name, log2FoldChange, padj),
  by = "gene_name",
  suffix = c("_IFN", "_VD"),
  remove("padj" = NA)
)

#MDMs
merged_deg_mdm <- inner_join(
  deg_results_mdm_ifn %>% dplyr::select(gene_name, log2FoldChange, padj),
  deg_results_mdm_ifn_vd %>% dplyr::select(gene_name, log2FoldChange, padj),
  by = "gene_name",
  suffix = c("_IFN", "_VD"),
  remove("padj" = NA)
)

#calculate VD effect on core DEG expression
#monocytes
merged_deg_mono <- merged_deg_mono %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#MDMs
merged_deg_mdm <- merged_deg_mdm %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#plot
#monocytes
ggplot(merged_deg_mono, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  geom_point(aes(color = VD3Effect), size = 2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  scale_color_gradient2(low = "#089099", mid = "grey", high = "#DC3977", guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("Monocytes "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~Monocytes~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D"[3]-IFN*alpha]))))
  ) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

#MDMs
ggplot(merged_deg_mdm, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  geom_point(aes(color = VD3Effect), size = 2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  scale_color_gradient2(low = "#089099", mid = "grey", high = "#DC3977", guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("MDMs "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~MDMs~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D"[3]-IFN*alpha]))))
  ) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

###########################################################################################################################################
#_________________________________________________________________________________________________________________________________________#
###########################################################################################################################################

####VD correlation plots for core ISGs####
#read in annotated DESeq2 results for each cell type and condition
#for monocytes
background_mono_ifn <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMonocytes.csv"))
background_mono_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMonocytes.csv"))
#for MDMs
background_mdm_ifn <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMDMs.csv"))
background_mdm_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMDMs.csv"))

#read in common ISG lists
#monocytes
common_mono_isgs <- read.csv(file.path(analysis_intermediate_dir, "Shared Monocyte DEGs.csv"))
#MDMs
common_mdm_isgs <- read.csv(file.path(analysis_intermediate_dir, "Shared MDM DEGs.csv"))

#compare DEGs to annotated DESeq2 result
#for IFN monocytes
deg_results_mono_ifn <- background_mono_ifn[background_mono_ifn$gene_name %in% common_mono_isgs$gene_name, ]
#for VD+IFN monocytes
deg_results_mono_ifn_vd <- background_mono_ifn_vd[background_mono_ifn_vd$gene_name %in% common_mono_isgs$gene_name, ]
#for IFN MDMs
deg_results_mdm_ifn <- background_mdm_ifn[background_mdm_ifn$gene_name %in% common_mdm_isgs$gene_name, ]
#for VD+IFN MDMs
deg_results_mdm_ifn_vd <- background_mdm_ifn_vd[background_mdm_ifn_vd$gene_name %in% common_mdm_isgs$gene_name, ]

#clean the data frames (i.e. keep the most significant instance of the DEG)
#monocytes
deg_results_mono_ifn <- deg_results_mono_ifn %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>% 
  dplyr::slice(1) %>%
  ungroup()

deg_results_mono_ifn_vd <- deg_results_mono_ifn_vd %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%
  dplyr::slice(1) %>%
  ungroup()

#MDMs
deg_results_mdm_ifn <- deg_results_mdm_ifn %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%  
  dplyr::slice(1) %>%
  ungroup()

deg_results_mdm_ifn_vd <- deg_results_mdm_ifn_vd %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%
  dplyr::slice(1) %>%
  ungroup()

#merge the two DEG datasets to compare
#monocytes
merged_deg_mono <- inner_join(
  deg_results_mono_ifn %>% dplyr::select(gene_name, log2FoldChange, padj),
  deg_results_mono_ifn_vd %>% dplyr::select(gene_name, log2FoldChange, padj),
  by = "gene_name",
  suffix = c("_IFN", "_VD"),
  remove("padj" = NA)
)

#MDMs
merged_deg_mdm <- inner_join(
  deg_results_mdm_ifn %>% dplyr::select(gene_name, log2FoldChange, padj),
  deg_results_mdm_ifn_vd %>% dplyr::select(gene_name, log2FoldChange, padj),
  by = "gene_name",
  suffix = c("_IFN", "_VD"),
  remove("padj" = NA)
)

#calculate VD effect on core DEG expression
#monocytes
merged_deg_mono <- merged_deg_mono %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#MDMs
merged_deg_mdm <- merged_deg_mdm %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#define ISGs to highlight
hallmark_ifn_alpha_response_genes <- c("ADAR","B2M","BATF2","BST2","C1S","CASP1","CASP8","CCRL2","CD47","CD74",
                                       "CMPK2","CNP","CSF1","CXCL10","CXCL11","DDX60","DHX58","EIF2AK2","ELF1","EPSTI1",
                                       "MVB12A","TENT5A","CMTR1","GBP2","GBP4","GMPR","HERC6","HLA-C","IFI27","IFI30",
                                       "IFI35","IFI44","IFI44L","IFIH1","IFIT2","IFIT3","IFITM1","IFITM2","IFITM3","IL15",
                                       "IL4R","IL7","IRF1","IRF2","IRF7","IRF9","ISG15","ISG20","LAMP3","LAP3",
                                       "LGALS3BP","LPAR6","LY6E","MOV10","MX1","NCOA7","NMI","NUB1","OAS1","OASL",
                                       "OGFR","PARP12","PARP14","PARP9","PLSCR1","PNPT1","HELZ2","PROCR","PSMA3","PSMB8",
                                       "PSMB9","PSME1","PSME2","RIPK2","RNF31","RSAD2","RTP4","SAMD9","SAMD9L","SELL",
                                       "SLC25A28","SP110","STAT2","TAP1","TDRD7","TMEM140","TRAFD1","TRIM14","TRIM21","TRIM25",
                                       "TRIM26","TRIM5","TXNIP","UBA7","UBE2L6","USP18","WARS1")

#annotate merged data frames
#monocytes
merged_isg_mono <- merged_deg_mono %>% mutate(highlight = gene_name %in% hallmark_ifn_alpha_response_genes)

merged_isg_mono <- merged_isg_mono %>% mutate(vd_class = case_when(VD3Effect < 0 ~ "suppressed", VD3Effect > 0 ~ "enhanced", TRUE ~ "neutral"))

merged_isg_mono <- merged_isg_mono %>% mutate(label_col = case_when(vd_class == "suppressed" ~ "red4", vd_class == "enhanced" ~ "green4", TRUE ~ NA_character_))

#MDMs
merged_isg_mdm <- merged_deg_mdm %>% mutate(highlight = gene_name %in% hallmark_ifn_alpha_response_genes)

merged_isg_mdm <- merged_isg_mdm %>% mutate(vd_class = case_when(VD3Effect < 0 ~ "suppressed", VD3Effect > 0 ~ "enhanced", TRUE ~ "neutral"))

merged_isg_mdm <- merged_isg_mdm %>% mutate(label_col = case_when(vd_class == "suppressed" ~ "red4", vd_class == "enhanced" ~ "green4", TRUE ~ NA_character_))

#plot
#monocytes
ggplot(merged_isg_mono, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  
  #all non-highlight genes (always grey)
  geom_point(
    data = subset(merged_isg_mono, !highlight),
    color = "grey80",
    size = 2,
    alpha = 0.7
  ) +

  #suppressed (red)
  geom_point(
    data = subset(merged_isg_mono, highlight & vd_class == "suppressed"),
    color = "red4",
    size = 2.5
  ) +

  #enhanced (green)
  geom_point(
    data = subset(merged_isg_mono, highlight & vd_class == "enhanced"),
    color = "green4",
    size = 2.5
  ) +

  #labels ONLY for highlight genes
  geom_text_repel(
    data = subset(merged_isg_mono, highlight),
    aes(label = gene_name, color = label_col),
    fontface = "bold",
    size = 4,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +

  scale_color_identity() +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("Monocytes "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~Monocytes~IFN-alpha~log[2]*FC)),
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D3-IFN"*alpha]))))
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

#MDMs
ggplot(merged_isg_mdm, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +

  #all non-highlight genes (always grey)
  geom_point(
    data = subset(merged_isg_mdm, !highlight),
    color = "grey80",
    size = 2,
    alpha = 0.7
  ) +

  #suppressed (red)
  geom_point(
    data = subset(merged_isg_mdm, highlight & vd_class == "suppressed"),
    color = "red4",
    size = 2.5
  ) +

  #enhanced (green)
  geom_point(
    data = subset(merged_isg_mdm, highlight & vd_class == "enhanced"),
    color = "green4",
    size = 2.5
  ) +

  #labels ONLY for highlight genes
  geom_text_repel(
    data = subset(merged_isg_mdm, highlight),
    aes(label = gene_name, color = label_col),
    fontface = "bold",
    size = 4,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +

  scale_color_identity() +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("MDMs "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~MDMs~IFN-alpha~log[2]*FC)),
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D3-IFN"*alpha]))))
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14),
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

################################################################

#obtain lfcSEs for the Δlog₂FCs from the IFN x VD interaction terms (separately for the monocytes and MDMs)

####preparation of tximport data frames####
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

####importing salmon result files for samples using tximport####
#run separately for monocytes and MDMs
#monocytes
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

#MDMs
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

#### Running DESeq2 #####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)
#The above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

resultsNames(dds) #lists the interaction coefficients

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
mono_res <- lfcShrink(dds, coef = "IFNYes.VDYes", type = "ashr")
mdm_res <- lfcShrink(dds, coef = "IFNYes.VDYes", type = "ashr")

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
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
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
mono_resdata = gene_annot(result = mono_res, dds = dds, gtf_file = annotation_gtf)
mdm_resdata = gene_annot(result = mdm_res, dds = dds, gtf_file = annotation_gtf)

#filter the annotated DESeq2 results
#for monocytes
mono_degs_info <- mono_resdata[mono_resdata$gene_name %in% common_mono_degs$gene_name, ]
#for MDMs
mdm_degs_info <- mdm_resdata[mdm_resdata$gene_name %in% common_mdm_degs$gene_name, ]

#clean the data frames (i.e. keep the most significant instance of the DEG)
#monocytes
mono_degs_info <- mono_degs_info %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>% 
  dplyr::slice(1) %>%
  ungroup() %>%
  dplyr::select(gene_name, log2FoldChange, lfcSE, padj) %>%
  mutate(
    `ISG?` = if_else(
      gene_name %in% hallmark_ifn_alpha_response_genes,
      "Yes",
      "No"
    ),
    .after = gene_name
  )

#MDMs
mdm_degs_info <- mdm_degs_info %>%
  group_by(gene_name) %>%
  arrange(is.na(padj), padj) %>%
  dplyr::slice(1) %>%
  ungroup() %>%
  dplyr::select(gene_name, log2FoldChange, lfcSE, padj) %>%
  mutate(
    `ISG?` = if_else(
      gene_name %in% hallmark_ifn_alpha_response_genes,
      "Yes",
      "No"
    ),
    .after = gene_name
  )

#save the tables for thesis supplement
#write.csv(mono_degs_info,  file.path(analysis_intermediate_dir, "Uncertainty Estimates Monocytes.csv"), row.names=FALSE)
#write.csv(mdm_degs_info,  file.path(analysis_intermediate_dir, "Uncertainty Estimates MDMs.csv"), row.names=FALSE)

###########################################################################################################################################
#_________________________________________________________________________________________________________________________________________#
###########################################################################################################################################

#### VD Correlation Plots for Non-core DEGs ####
#read in DEGs
mono_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"))
mdm_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))
mono_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"))
mdm_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"))

#clean data (remove duplicates)
#monocytes
mono_ifn <- mono_ifn %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

mono_ifn_vd <- mono_ifn_vd %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

#MDMs
mdm_ifn <- mdm_ifn %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

mdm_ifn_vd <- mdm_ifn_vd %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

#handle Inf padj by assigning NA
#for monocytes
mono_ifn$padj[is.infinite(mono_ifn$padj)] <- NA
mono_ifn_vd$padj[is.infinite(mono_ifn_vd$padj)] <- NA
#for MDMs
mdm_ifn$padj[is.infinite(mdm_ifn$padj)] <- NA
mdm_ifn_vd$padj[is.infinite(mdm_ifn_vd$padj)] <- NA

#merge
#for monocytes
merged_mono <- full_join(
  mono_ifn,
  mono_ifn_vd,
  by = "gene_name",
  suffix = c("_IFN", "_VD"))

#for MDMs
merged_mdm <- full_join(
  mdm_ifn,
  mdm_ifn_vd,
  by = "gene_name",
  suffix = c("_IFN", "_VD"))

#assign 0 to missing log2FC
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    log2FoldChange_IFN = replace_na(log2FoldChange_IFN, 0),
    log2FoldChange_VD  = replace_na(log2FoldChange_VD, 0))

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    log2FoldChange_IFN = replace_na(log2FoldChange_IFN, 0),
    log2FoldChange_VD  = replace_na(log2FoldChange_VD, 0))

#read in common DEG lists
#monocytes
common_mono_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared Monocyte DEGs.csv"))
#MDMs
common_mdm_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared MDM DEGs.csv"))

#convert DEGs to a vector
degs_mono <- common_mono_degs$gene_name
degs_mdm <- common_mdm_degs$gene_name

#remove common ISGs from DEG lists
merged_mono <- merged_mono %>% filter(!gene_name %in% degs_mono)
merged_mdm <- merged_mdm %>% filter(!gene_name %in% degs_mdm)

#annotate
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    category = case_when(
      log2FoldChange_IFN == 0 & log2FoldChange_VD != 0 ~ "VD_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD == 0 ~ "IFN_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD != 0 ~ "Common_DEG",
      TRUE ~ "NS"))

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    category = case_when(
      log2FoldChange_IFN == 0 & log2FoldChange_VD != 0 ~ "VD_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD == 0 ~ "IFN_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD != 0 ~ "Common_DEG",
      TRUE ~ "NS"
    )
  )

#calculate VD effect on DEG expression
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#plot
#for monocytes
ggplot(merged_mono, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  geom_point(aes(color = VD3Effect), size = 2, alpha = 0.8) +
  coord_cartesian(xlim = c(-10, 10), ylim = c(-10, 10)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  scale_color_gradient2(low = "#089099", mid = "grey", high = "#DC3977", guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("Monocytes "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~Monocytes~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D"[3]-IFN*alpha]))))
  ) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

#for MDMs
ggplot(merged_mdm, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  geom_point(aes(color = VD3Effect), size = 2, alpha = 0.8) +
  coord_cartesian(xlim = c(-15, 15), ylim = c(-15, 15)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  scale_color_gradient2(low = "#089099", mid = "grey", high = "#DC3977", guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("MDMs "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~MDMs~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D"[3]-IFN*alpha]))))
  ) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

###########################################################################################################################################
#_________________________________________________________________________________________________________________________________________#
###########################################################################################################################################

#### VD Correlation Plots for Non-core ISGs ####
#read DEG lists
mono_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"))
mdm_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))
mono_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"))
mdm_ifn_vd <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"))

#clean data (remove duplicates)
#monocytes
mono_ifn <- mono_ifn %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

mono_ifn_vd <- mono_ifn_vd %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

#MDMs
mdm_ifn <- mdm_ifn %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

mdm_ifn_vd <- mdm_ifn_vd %>%
  group_by(gene_name) %>%
  summarise(
    log2FoldChange = mean(log2FoldChange, na.rm = TRUE),
    padj = min(padj, na.rm = TRUE),
    .groups = "drop")

#handle Inf padj by assigning NA
#for monocytes
mono_ifn$padj[is.infinite(mono_ifn$padj)] <- NA
mono_ifn_vd$padj[is.infinite(mono_ifn_vd$padj)] <- NA
#for MDMs
mdm_ifn$padj[is.infinite(mdm_ifn$padj)] <- NA
mdm_ifn_vd$padj[is.infinite(mdm_ifn_vd$padj)] <- NA

#merge
#for monocytes
merged_mono <- full_join(
  mono_ifn,
  mono_ifn_vd,
  by = "gene_name",
  suffix = c("_IFN", "_VD"))

#for MDMs
merged_mdm <- full_join(
  mdm_ifn,
  mdm_ifn_vd,
  by = "gene_name",
  suffix = c("_IFN", "_VD"))

#assign 0 to missing log2FC
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    log2FoldChange_IFN = replace_na(log2FoldChange_IFN, 0),
    log2FoldChange_VD  = replace_na(log2FoldChange_VD, 0))

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    log2FoldChange_IFN = replace_na(log2FoldChange_IFN, 0),
    log2FoldChange_VD  = replace_na(log2FoldChange_VD, 0))

#read in common DEG lists
#monocytes
common_mono_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared Monocyte DEGs.csv"))
#MDMs
common_mdm_degs <- read.csv(file.path(analysis_intermediate_dir, "Shared MDM DEGs.csv"))

#convert DEGs to a vector
degs_mono <- common_mono_degs$gene_name
degs_mdm <- common_mdm_degs$gene_name

#remove common ISGs from DEG lists
merged_mono <- merged_mono %>% filter(!gene_name %in% degs_mono)
merged_mdm <- merged_mdm %>% filter(!gene_name %in% degs_mdm)

#annotate
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    category = case_when(
      log2FoldChange_IFN == 0 & log2FoldChange_VD != 0 ~ "VD_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD == 0 ~ "IFN_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD != 0 ~ "Common_DEG",
      TRUE ~ "NS"))

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    category = case_when(
      log2FoldChange_IFN == 0 & log2FoldChange_VD != 0 ~ "VD_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD == 0 ~ "IFN_DEG",
      log2FoldChange_IFN != 0 & log2FoldChange_VD != 0 ~ "Common_DEG",
      TRUE ~ "NS"
    )
  )

#calculate VD effect on DEG expression
#for monocytes
merged_mono <- merged_mono %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#for MDMs
merged_mdm <- merged_mdm %>%
  mutate(
    VD3Effect = log2FoldChange_VD - log2FoldChange_IFN
  )

#define ISGs to highlight
hallmark_ifn_alpha_response_genes <- c("ADAR","B2M","BATF2","BST2","C1S","CASP1","CASP8","CCRL2","CD47","CD74",
                                       "CMPK2","CNP","CSF1","CXCL10","CXCL11","DDX60","DHX58","EIF2AK2","ELF1","EPSTI1",
                                       "MVB12A","TENT5A","CMTR1","GBP2","GBP4","GMPR","HERC6","HLA-C","IFI27","IFI30",
                                       "IFI35","IFI44","IFI44L","IFIH1","IFIT2","IFIT3","IFITM1","IFITM2","IFITM3","IL15",
                                       "IL4R","IL7","IRF1","IRF2","IRF7","IRF9","ISG15","ISG20","LAMP3","LAP3",
                                       "LGALS3BP","LPAR6","LY6E","MOV10","MX1","NCOA7","NMI","NUB1","OAS1","OASL",
                                       "OGFR","PARP12","PARP14","PARP9","PLSCR1","PNPT1","HELZ2","PROCR","PSMA3","PSMB8",
                                       "PSMB9","PSME1","PSME2","RIPK2","RNF31","RSAD2","RTP4","SAMD9","SAMD9L","SELL",
                                       "SLC25A28","SP110","STAT2","TAP1","TDRD7","TMEM140","TRAFD1","TRIM14","TRIM21","TRIM25",
                                       "TRIM26","TRIM5","TXNIP","UBA7","UBE2L6","USP18","WARS1")

#annotate merged data frames
#monocytes
merged_mono <- merged_mono %>% mutate(highlight = gene_name %in% hallmark_ifn_alpha_response_genes)

merged_mono <- merged_mono %>% mutate(vd_class = case_when(VD3Effect < 0 ~ "suppressed", VD3Effect > 0 ~ "enhanced", TRUE ~ "neutral"))

merged_mono <- merged_mono %>% mutate(label_col = case_when(vd_class == "suppressed" ~ "red4", vd_class == "enhanced" ~ "green4", TRUE ~ NA_character_))

#MDMs
merged_mdm <- merged_mdm %>% mutate(highlight = gene_name %in% hallmark_ifn_alpha_response_genes)

merged_mdm <- merged_mdm %>% mutate(vd_class = case_when(VD3Effect < 0 ~ "suppressed", VD3Effect > 0 ~ "enhanced", TRUE ~ "neutral"))

merged_mdm <- merged_mdm %>% mutate(label_col = case_when(vd_class == "suppressed" ~ "red4", vd_class == "enhanced" ~ "green4", TRUE ~ NA_character_))

#plot
#monocytes
ggplot(merged_mono, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  
  # ALL non-highlight genes (always grey)
  geom_point(
    data = subset(merged_mono, !highlight),
    color = "grey80",
    size = 2,
    alpha = 0.7
  ) +
  
  # suppressed (red)
  geom_point(
    data = subset(merged_mono, highlight & vd_class == "suppressed"),
    color = "red4",
    size = 2.5
  ) +
  
  # enhanced (green)
  geom_point(
    data = subset(merged_mono, highlight & vd_class == "enhanced"),
    color = "green4",
    size = 2.5
  ) +
  # labels ONLY for highlight genes
  geom_text_repel(
    data = subset(merged_mono, highlight),
    aes(label = gene_name, color = label_col),
    fontface = "bold",
    size = 4,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_color_identity() +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("Monocytes "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~Monocytes~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D3-IFN"*alpha]))))
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

#MDMs
ggplot(merged_mdm, aes(x = log2FoldChange_IFN, y = log2FoldChange_VD)) +
  
  # ALL non-highlight genes (always grey)
  geom_point(
    data = subset(merged_mdm, !highlight),
    color = "grey80",
    size = 2,
    alpha = 0.7
  ) +
  
  # suppressed (red)
  geom_point(
    data = subset(merged_mdm, highlight & vd_class == "suppressed"),
    color = "red4",
    size = 2.5
  ) +
  
  # enhanced (green)
  geom_point(
    data = subset(merged_mdm, highlight & vd_class == "enhanced"),
    color = "green4",
    size = 2.5
  ) +
  coord_cartesian(xlim = c(-15, 15), ylim = c(-15, 15)) +
  # labels ONLY for highlight genes
  geom_text_repel(
    data = subset(merged_mdm, highlight),
    aes(label = gene_name, color = label_col),
    fontface = "bold",
    size = 4,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  
  scale_color_identity() +
  annotate("text", x = 10, y = 10, label = "x = y", size = 5, face = "bold") +
  labs(
    x = expression(bold("MDMs "~IFN-alpha~log[2]*FC)),
    y = expression(bold("1,25D"[3]~MDMs~IFN-alpha~log[2]*FC)), 
    color = expression(bold(atop("1,25D"[3]~Effect, (Delta~log[2]*FC["1,25D3-IFN"*alpha]))))
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14, face = "bold"))

###############################################################################################################
#---------------------------------------------------------------------------------------------------------------
###############################################################################################################

