#============================================================
#06_VIPER_TF_Activity_Analysis.R
#DoRothEA/VIPER transcription-factor activity inference and visualisation.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

####TF activity inference####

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

#run each separately for monocyte/MDM analysis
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

#using rlog transformation to stabilise variance across expression levels and convert normalised counts from DESeq2 to a data frame
expression_matrix <- rlog(dds, blind = FALSE)
normalised_counts <- as.data.frame(assay(expression_matrix))

#convert Gencode IDs to HGNC symbols
#some gene names are repeated if they are in the PAR region of the Y chromosome. Since data frames can't have duplicate row names, leave these gene names as they are and rename the rest
whichgenes = which(!grepl('PAR', rownames(normalised_counts)))
#trimming version numbers from Gencode IDs
rownames(normalised_counts)[whichgenes] = unlist(lapply(strsplit(rownames(normalised_counts)[whichgenes], '\\.'), '[[',1))
#converting
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = rownames(normalised_counts),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

#add HGNC column to normalised counts data frame
normalised_counts$hgnc_symbol <- gene_symbols[rownames(normalised_counts)]

#add Ensembl ID as a column, add gene name column defaulting to Ensembl IDs if HGNC symbol is missing
normalised_counts <- normalised_counts %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(Gene = ifelse(is.na(hgnc_symbol) | hgnc_symbol == "", ensembl_gene_id, hgnc_symbol))

#remove the hgnc_symbol and ensembl_gene_id columns that was created during the merge
normalised_counts <- normalised_counts[, -which(names(normalised_counts) == "hgnc_symbol")]
normalised_counts <- normalised_counts[, -which(names(normalised_counts) == "ensembl_gene_id")]

#Gencode IDs may map to multiple HGNC symbols in some cases due to multiple transcripts for the same gene or alternative splicing. This results in duplicates which is problematic for downstream analyses
#aggregating expression data for duplicate HGNC symbols (by taking the mean)
expr_aggregated <- normalised_counts %>% group_by(Gene) %>% summarise(across(everything(), mean), .groups = "drop") %>% column_to_rownames("Gene")

#filtering high confidence TF-target interactions and infer TF activity using VIPER
regulons <- dorothea_hs %>% filter(confidence %in% c("A", "B", "C"))

#running VIPER
viper_results <- run_viper(expr_aggregated, regulons)

#converting matrix to long format (1 TF and 1 sample per row)
viper_long <- viper_results %>% as.data.frame() %>% rownames_to_column(var = "TF") %>% pivot_longer(-TF, names_to = "sample", values_to = "score")

#converting long format to wide format (1 TF per row and multiple samples per row)
viper_wide <- viper_long %>% pivot_wider(names_from = sample, values_from = score)

#calculating variance across samples per TF, sort and keep top 30 most variable TFs
top_tfs <- viper_wide %>% column_to_rownames("TF") %>% mutate(variance = apply(., 1, var)) %>% arrange(desc(variance)) %>% as.data.frame()

top_tfs <- top_tfs[1:20, -ncol(top_tfs)]  #select first 20 rows, remove variance column

#extracting condition info from metadata data frame (samples as rownames)
#for monocytes
annotation_col <- with(metadata,
                       ifelse(VD == "No" & IFN == "No", "Control Monocytes",
                              ifelse(VD == "No" & IFN == "Yes", "Monocytes IFN-\u03B1",
                                     ifelse(VD == "Yes" & IFN == "No", "1,25D3 Monocytes",
                                            "1,25D3 Monocytes IFN-\u03B1"))))
#for MDMs
annotation_col <- with(metadata,
                       ifelse(VD == "No" & IFN == "No", "Control MDMs",
                              ifelse(VD == "No" & IFN == "Yes", "MDMs IFN-\u03B1",
                                     ifelse(VD == "Yes" & IFN == "No", "1,25D3 MDMs",
                                            "1,25D3 MDMs IFN-\u03B1"))))

annotation_col <- data.frame(Condition = annotation_col)

#ploting heatmap
#match sample names to conditions
sample_conditions <- annotation_col$Condition
names(sample_conditions) <- rownames(metadata)  # sample names as names

#get the top 20 TFs' activity matrix (TFs x samples)
top_tfs_matrix <- as.matrix(top_tfs)

#create a data frame with conditions as columns and mean VIPER score per TF
#for monocytes
order <- c("Control Monocytes", "Monocytes IFN-α", "1,25D3 Monocytes", "1,25D3 Monocytes IFN-α")
#for MDMs
order <- c("Control MDMs", "MDMs IFN-α", "1,25D3 MDMs", "1,25D3 MDMs IFN-α")

top_tfs_by_condition <- as.data.frame(top_tfs_matrix) %>%
  t() %>%
  as.data.frame() %>%
  mutate(condition = sample_conditions[rownames(.)]) %>%
  group_by(condition) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  column_to_rownames("condition") %>%
  t() %>%
  as.data.frame() %>%
  dplyr::select(all_of(order))

# -------------------- QUICK CHECK - PLOT HEATMAP FOR CONDITION-LEVEL RAW VIPER SCORES --------------------
pheatmap(top_tfs_by_condition,
         scale = "none",
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         angle_col = 90,
         fontsize = 8,
         fontsize_row = 8,
         fontsize_col = 8,
         color = colorRampPalette(c("#0000ff", "white", "#ea5f94"))(100))

#CALCULATING MEANS AND STANDARD DEVIATIONS FROM RAW VIPER SCORES
#change to long format
viper_df <- as.data.frame(top_tfs_matrix) %>%
  t() %>%
  as.data.frame() %>%
  mutate(condition = sample_conditions[rownames(.)])

#calculate mean and standard deviation
tf_summary <- viper_df %>%
  group_by(condition) %>%
  summarise(across(everything(),
                   list(mean = mean, sd = sd),
                   .names = "{.col}_{.fn}"),
            .groups = "drop")

#specify the cell type being analysed
#change to "MDMs" when running the MDM analysis
cell_type <- "Monocytes"

#set the order of experimental conditions
#for monocytes
condition_order <- c("Control Monocytes", "Monocytes IFN-α", "1,25D3 Monocytes", "1,25D3 Monocytes IFN-α")

#for MDMs
condition_order <- c("Control MDMs", "MDMs IFN-α", "1,25D3 MDMs", "1,25D3 MDMs IFN-α")

#ensure conditions are plotted in the correct order
viper_df$condition <- factor(viper_df$condition, levels = condition_order)

tf_summary$condition <- factor(tf_summary$condition, levels = condition_order)

#function to plot sample-level scores and mean ± SD
plot_viper <- function(tf_name, cell_type) {
  
  #select the appropriate sample-level scores
  sample_data <- viper_df %>%
    select(all_of(c(tf_name, "condition")))
  
  #select the corresponding mean and SD values
  summary_data <- tf_summary %>%
    select(
      all_of(paste0(tf_name, "_mean")),
      all_of(paste0(tf_name, "_sd")),
      condition
    )
  
  #generate plot
  p <- ggplot() +
    
    #reference line at zero
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey60",
      linewidth = 0.5
    ) +
    
    #individual sample-level VIPER scores
    geom_point(
      data = sample_data,
      aes(
        x = condition,
        y = .data[[tf_name]]
      ),
      position = position_jitter(width = 0.08, height = 0),
      size = 4,
      colour = "grey40"
    ) +
    
    #mean ± SD
    geom_errorbar(
      data = summary_data,
      aes(
        x = condition,
        ymin = .data[[paste0(tf_name, "_mean")]] -
          (.data[[paste0(tf_name, "_sd")]]/2),
        ymax = .data[[paste0(tf_name, "_mean")]] +
          (.data[[paste0(tf_name, "_sd")]]/2)
      ),
      width = 0.20,
      linewidth = 0.8
    ) +
    
    #mean VIPER score
    geom_point(
      data = summary_data,
      aes(
        x = condition,
        y = .data[[paste0(tf_name, "_mean")]]
      ),
      shape = 23,
      size = 6,
      fill = "#B13CAD", #for monocytes: "#B13CAD"; for MDMs: "#00B0F6"
      colour = "#B13CAD" #for monocytes: "#B13CAD"; for MDMs: "#00B0F6"
    ) +
    
    #labels and formatting
    labs(
      title = paste(tf_name, "activity inference in", cell_type),
      x = NULL,
      y = "STAT1 VIPER activity score" #change as needed
    ) +
    
    scale_x_discrete(limits = condition_order) +
    
    scale_y_continuous(limits = c(6.5, 8)) + #for STAT1 monocytes: c(17, 21); for STAT3 monocytes: c(6.5, 8); for STAT1 MDMs: c(17, 22); for STAT3 MDMs: c(7.5, 9.5)
    
    theme_classic() +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 12
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        colour = "black",
        size = 20
      ),
      axis.text.y = element_text(
        colour = "black",
        size = 20
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 20
      )
    )
  
  return(p)
}

#generate STAT1 and STAT3 plots
p_STAT1 <- plot_viper("STAT1", cell_type)
p_STAT3 <- plot_viper("STAT3", cell_type)

#display plots
print(p_STAT1)
print(p_STAT3)

#############################################################################################################################################################################
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#############################################################################################################################################################################

