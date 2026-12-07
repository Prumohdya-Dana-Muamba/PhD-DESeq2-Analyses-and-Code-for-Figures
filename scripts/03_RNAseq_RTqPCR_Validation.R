#============================================================
#03_RNAseq_RTqPCR_Validation.R
#RNA-seq/RT-qPCR validation plots and reference-gene analysis.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

#RNA-seq Validation Using RT-qPCR - plotting mean normalised expression data as well as individual data points with SD

#==================================================
#read replicate-level data
#==================================================

#read in data
df <- read.csv2(qpcr_file, check.names = FALSE)

#standardise column names
df <- df %>%
  rename(
    Normalised.Count = `Normalised Count`,
    Normalised.Expression = `Normalised Expression`
  ) %>%
  mutate(
    Normalised.Count = as.numeric(Normalised.Count),
    Normalised.Expression = as.numeric(Normalised.Expression),
    Condition = factor(
      Condition,
      levels = c(
        "Control",
        "IFN-α",
        "1,25D3 Control",
        "1,25D3+IFN-α"
      )
    ),
    Replicate = factor(Replicate)
  )

#==================================================
#calculate means and standard deviations
#==================================================

summary_df <- df %>%
  group_by(Gene, Cell, Condition) %>%
  summarise(
    n_count = sum(!is.na(Normalised.Count)),
    Mean.Count = mean(Normalised.Count, na.rm = TRUE),
    SD.Count = sd(Normalised.Count, na.rm = TRUE),
    
    n_expr = sum(!is.na(Normalised.Expression)),
    Mean.Expression = mean(Normalised.Expression, na.rm = TRUE),
    SD.Expression = sd(Normalised.Expression, na.rm = TRUE),
    
    .groups = "drop"
  )

#==================================================
#function: plot one gene and cell type
#==================================================

plot_gene_cell <- function(data, gene, cell, offset = 0.20) {
  
  #individual replicate data
  sub_df <- data %>%
    filter(Gene == gene, Cell == cell) %>%
    mutate(
      x_base = as.numeric(Condition),
      Rep_num = as.numeric(Replicate),
      
      #slightly separate the replicate dots horizontally
      x_count = x_base - offset +
        (Rep_num - (n_distinct(Replicate) + 1) / 2) * 0.035,
      
      x_expr = x_base + offset +
        (Rep_num - (n_distinct(Replicate) + 1) / 2) * 0.035
    )
  
  #means and confidence intervals
  sum_df <- summary_df %>%
    filter(Gene == gene, Cell == cell) %>%
    mutate(
      x_base = as.numeric(Condition),
      x_count = x_base - offset,
      x_expr = x_base + offset
    )
  
  #automatically scale expression for the dual axis
  max_count <- max(
    c(sub_df$Normalised.Count,
      sum_df$Mean.Count + sum_df$SD.Count),
    na.rm = TRUE
  )
  
  max_expr <- max(
    c(sub_df$Normalised.Expression,
      sum_df$Mean.Expression + sum_df$SD.Expression),
    na.rm = TRUE
  )
  
  scale_factor <- if (max_expr > 0) {
    max_count * 0.8 / max_expr
  } else {
    1
  }
  
  #calculate y-axis limits, including data and SDs
  lower_values <- c(
    sub_df$Normalised.Count,
    sum_df$Mean.Count - sum_df$SD.Count,
    sub_df$Normalised.Expression * scale_factor,
    (sum_df$Mean.Expression - sum_df$SD.Expression) *
      scale_factor
  )
  
  upper_values <- c(
    sub_df$Normalised.Count,
    sum_df$Mean.Count + sum_df$SD.Count,
    sub_df$Normalised.Expression * scale_factor,
    (sum_df$Mean.Expression + sum_df$SD.Expression) *
      scale_factor
  )
  
  y_min <- min(0, lower_values, na.rm = TRUE)
  y_max <- max(upper_values, na.rm = TRUE)
  
  y_range <- y_max - y_min
  if (!is.finite(y_range) || y_range == 0) {
    y_range <- 1
  }
  
  y_min <- y_min - 0.08 * y_range
  y_max <- y_max + 0.12 * y_range
  
  #================================================
  #plot
  #================================================
  
  ggplot() +
    
  #----------------------------------------------
  #RNA-seq: individual biological replicates
  #----------------------------------------------
  
  geom_point(
    data = sub_df,
    aes(
      x = x_count,
      y = Normalised.Count,
      color = "Mean Normalised Count"
    ),
    size = 3
  ) +
    
    #RNA-seq: mean and SD
    geom_errorbar(
      data = sum_df,
      aes(
        x = x_count,
        ymin = Mean.Count - (SD.Count/2),
        ymax = Mean.Count + (SD.Count/2)
      ),
      color = "black",
      width = 0.12,
      linewidth = 0.7
    ) +
    
    geom_point(
      data = sum_df,
      aes(
        x = x_count,
        y = Mean.Count,
        color = "Mean Normalised Count"
      ),
      shape = 18,
      size = 8
    ) +
    
  #----------------------------------------------
  #RT-qPCR: individual biological replicates
  #----------------------------------------------
  
  geom_point(
    data = sub_df,
    aes(
      x = x_expr,
      y = Normalised.Expression * scale_factor,
      color = "Mean Normalised Expression"
    ),
    size = 3
  ) +
    
    #RT-qPCR: mean and SD
    geom_errorbar(
      data = sum_df,
      aes(
        x = x_expr,
        ymin = (Mean.Expression - (SD.Expression/2)) *
          scale_factor,
        ymax = (Mean.Expression + (SD.Expression/2)) *
          scale_factor
      ),
      color = "black",
      width = 0.12,
      linewidth = 0.7
    ) +
    
    geom_point(
      data = sum_df,
      aes(
        x = x_expr,
        y = Mean.Expression * scale_factor,
        color = "Mean Normalised Expression"
      ),
      shape = 18,
      size = 8
    ) +
    
  #----------------------------------------------
  #X-axis
  #----------------------------------------------
  
  scale_x_continuous(
    breaks = seq_along(levels(sub_df$Condition)),
    labels = levels(sub_df$Condition)
  ) +
    
  #----------------------------------------------
  #Y-axes
  #----------------------------------------------
  
  scale_y_continuous(
    name = paste0(
      "<i>", gene, "</i> Mean Normalised Count"
    ),
    limits = c(y_min, y_max),
    sec.axis = sec_axis(
      ~ . / scale_factor,
      name = paste0(
        "<i>", gene,
        "</i> Mean Normalised Expression"
      )
    )
  ) +
    
  #----------------------------------------------
  #colours
  #----------------------------------------------
  
  scale_color_manual(
    values = c(
      "Mean Normalised Count" = "#00B0F6",
      "Mean Normalised Expression" = "#B13CAD"
    ),
    name = NULL
  ) +
    
  #----------------------------------------------
  #theme
  #----------------------------------------------
  
  theme_minimal(base_size = 14) +
    
    theme(
      axis.title.y.left = element_markdown(
        color = "black",
        face = "bold"
      ),
      axis.title.y.right = element_markdown(
        color = "black",
        face = "bold"
      ),
      axis.title.x = element_blank(),
      text = element_text(size = 24),
      axis.text = element_text(
        color = "black",
        size = 20
      ),
      legend.position = "right",
      axis.line = element_line(
        color = "grey",
        linewidth = 0.2
      ),
      panel.grid = element_blank(),
      plot.title = element_blank()
    )
}

#==================================================
#generate plots
#==================================================

plot_gene_cell(df, "CCL2", "Monocytes")
plot_gene_cell(df, "CCL2", "MDMs")

plot_gene_cell(df, "CXCL10", "Monocytes")
plot_gene_cell(df, "CXCL10", "MDMs")

plot_gene_cell(df, "IL1B", "Monocytes")
plot_gene_cell(df, "IL1B", "MDMs")

plot_gene_cell(df, "RIG1", "Monocytes")
plot_gene_cell(df, "RIG1", "MDMs")

###########################################################################
#RNA-seq Validation Using RT-qPCR - plotting mean log2FCs as well as individual data points and SD

#------------------------------------------------------------
#read the Excel spreadsheet
#------------------------------------------------------------

df <- read.csv(qpcr_file, sep = ";")

#convert relevant columns to numeric.

to_numeric <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }
  
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x <- gsub(",", ".", x, fixed = TRUE)
  
  suppressWarnings(as.numeric(x))
}

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Condition = trimws(as.character(Condition)),
    Cell = trimws(as.character(Cell)),
    Replicate = as.character(Replicate),
    `DESeq2.log2FC` = to_numeric(`DESeq2.log2FC`),
    `DESeq2.lfcSE` = to_numeric(`DESeq2.lfcSE`),
    `RT.qPCR.log2FC` = to_numeric(`RT.qPCR.log2FC`),
    Comparison = trimws(as.character(Comparison))
  )

#treat blank comparison labels as missing.
df$Comparison[df$Comparison == ""] <- NA_character_

#------------------------------------------------------------
#extract the DESeq2 estimates and calculate the approximate 95% uncertainty interval of each estimated log₂ fold change.
#the lfcSE column represents the posterior standard deviation of the shrunken log₂FC estimate.
#it describes uncertainty in the estimated effect size under the shrinkage model.
#------------------------------------------------------------

deseq_data <- df %>%
  filter(
    !is.na(`DESeq2.log2FC`),
    !is.na(Comparison)
  ) %>%
  transmute(
    Gene,
    Cell,
    Comparison,
    DESeq2_log2FC = `DESeq2.log2FC`,
    lfcSE = `DESeq2.lfcSE`
  ) %>%
  distinct()

deseq_data <- deseq_data %>%
  mutate(
    Approx_lower = DESeq2_log2FC - 1.96 * lfcSE,
    Approx_upper = DESeq2_log2FC + 1.96 * lfcSE
  )

#------------------------------------------------------------
#extract the existing RT-qPCR replicate-level log2FCs
#------------------------------------------------------------

qpcr_data <- df %>%
  filter(!is.na(`RT.qPCR.log2FC`)) %>%
  transmute(
    Gene,
    Cell,
    Replicate,
    Condition,
    Comparison,
    RTqPCR_log2FC = `RT.qPCR.log2FC`
  )

#map the comparison labels to the two plot labels.
#these labels must match the values in your spreadsheet.

comparison_labels <- c(
  "IFN vs Control" = "IFN-α Response\n(- 1,25D3)",
  "VDIFN vs VDControl" = "IFN-α Response\n(+ 1,25D3)"
)

deseq_data <- deseq_data %>%
  mutate(
    PlotComparison = unname(comparison_labels[Comparison])
  )

#the RT-qPCR log2FC is already present.
#assign its comparison using the condition in which the value is stored.

qpcr_data <- qpcr_data %>%
  mutate(
    ComparisonKey = case_when(
      Condition == "IFN-α" ~ "IFN vs Control",
      Condition == "1,25D3+IFN-α" ~ "VDIFN vs VDControl",
      TRUE ~ NA_character_
    ),
    PlotComparison = unname(comparison_labels[ComparisonKey])
  )

#if the comparison column is populated on the same rows as the
#RT-qPCR values, use that information when available.
qpcr_data <- qpcr_data %>%
  mutate(
    PlotComparison = if_else(
      !is.na(Comparison) & Comparison %in% names(comparison_labels),
      unname(comparison_labels[Comparison]),
      PlotComparison
    )
  ) %>%
  filter(!is.na(PlotComparison))

#------------------------------------------------------------
#calculate RT-qPCR means and standard deviations
#------------------------------------------------------------

qpcr_summary <- qpcr_data %>%
  group_by(Gene, Cell, PlotComparison) %>%
  summarise(
    n = sum(!is.na(RTqPCR_log2FC)),
    Mean = mean(RTqPCR_log2FC, na.rm = TRUE),
    SD = sd(RTqPCR_log2FC, na.rm = TRUE),
    .groups = "drop"
  )

#------------------------------------------------------------
#plot function
#------------------------------------------------------------

plot_effect_size <- function(gene, cell) {
  
  #select data for the requested gene and cell type.
  plot_deseq <- deseq_data %>%
    filter(Gene == gene, Cell == cell)
  
  plot_qpcr <- qpcr_data %>%
    filter(Gene == gene, Cell == cell)
  
  plot_qpcr_summary <- qpcr_summary %>%
    filter(Gene == gene, Cell == cell)
  
  # Check that data exist.
  if (nrow(plot_deseq) == 0 && nrow(plot_qpcr) == 0) {
    stop("No data found for ", gene, " in ", cell, ".")
  }
  
  # Use the same comparison order in every plot.
  comparison_order <- c(
    "IFN-α Response\n(- 1,25D3)",
    "IFN-α Response\n(+ 1,25D3)"
  )
  
  plot_deseq <- plot_deseq %>%
    mutate(
      PlotComparison = factor(
        PlotComparison,
        levels = comparison_order
      )
    )
  
  plot_qpcr <- plot_qpcr %>%
    mutate(
      PlotComparison = factor(
        PlotComparison,
        levels = comparison_order
      )
    )
  
  plot_qpcr_summary <- plot_qpcr_summary %>%
    mutate(
      PlotComparison = factor(
        PlotComparison,
        levels = comparison_order
      )
    )
  
  # Position the RNA-seq and RT-qPCR summaries side by side.
  dodge <- position_dodge(width = 0.55)
  
  p <- ggplot() +
    
    # DESeq2 approximate posterior uncertainty intervals
    geom_errorbar(
      data = plot_deseq,
      aes(
        x = PlotComparison,
        ymin = Approx_lower,
        ymax = Approx_upper,
        group = "RNA-seq"
      ),
      position = position_nudge(x = -0.14),
      width = 0.10,
      linewidth = 0.8,
      colour = "navy",
      na.rm = TRUE
    ) +
    
    # One model-based DESeq2 log2FC estimate per comparison
    geom_point(
      data = plot_deseq,
      aes(
        x = PlotComparison,
        y = DESeq2_log2FC
      ),
      position = position_nudge(x = -0.14),
      colour = "navy",
      shape = 18,
      size = 8
    ) +
    
    # Individual RT-qPCR biological replicate values
    geom_point(
      data = plot_qpcr,
      aes(
        x = PlotComparison,
        y = RTqPCR_log2FC
      ),
      position = position_jitterdodge(
        jitter.width = 0.04,
        dodge.width = 0.55
      ),
      colour = "#56365C",
      size = 3
    ) +
    
    # RT-qPCR mean +/- SD
    geom_errorbar(
      data = plot_qpcr_summary,
      aes(
        x = PlotComparison,
        ymin = Mean - (SD/2),
        ymax = Mean + (SD/2)
      ),
      width = 0.10,
      linewidth = 0.8,
      colour = "#56365C",
      na.rm = TRUE
    ) +
    
    # RT-qPCR mean
    geom_point(
      data = plot_qpcr_summary,
      aes(
        x = PlotComparison,
        y = Mean
      ),
      colour = "#56365C",
      shape = 18,
      size = 8
    ) +
    
    # No change in expression
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey40",
      linewidth = 0.6
    ) +
    
    scale_x_discrete(
      limits = comparison_order,
      drop = FALSE
    ) +
    
    scale_colour_manual(
      values = c(
        "RNA-seq" = "navy",
        "RT-qPCR" = "#56365C"
      )
    ) +
    
    labs(
      x = NULL,
      y = bquote(italic(.(gene)) ~ log[2] ~ "Fold Change")
    ) +
    
    theme_minimal(base_size = 14) +
    
    theme(
      axis.text.x = element_text(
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
      ),
      legend.position = "right",
      axis.line = element_line(
        colour = "grey",
        linewidth = 0.3
      ),
      panel.grid = element_blank()
    )
  
  return(p)
}

#------------------------------------------------------------
#generate the eight plots
#------------------------------------------------------------

plot_effect_size("CCL2", "Monocytes")
plot_effect_size("CCL2", "MDMs")

plot_effect_size("CXCL10", "Monocytes")
plot_effect_size("CXCL10", "MDMs")

plot_effect_size("IL1B", "Monocytes")
plot_effect_size("IL1B", "MDMs")

plot_effect_size("RIG1", "Monocytes")
plot_effect_size("RIG1", "MDMs")

##########################################################################################################################################################################################################################################################################################################################################################################################################################################

#RNA-Seq Validation of UBC and YWHAZ as reference genes

#define variable with genes to label
selected_genes <- c("UBC", "YWHAZ")

#create a copy of the expressed data frame so we don't mess with those values, run each as needed
expressed_copy <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_Expressed.csv"))
expressed_copy <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_Expressed.csv"))
expressed_copy <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_Expressed.csv"))
expressed_copy <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_Expressed.csv"))

#create a basic function to create a volcano plot for any data
FixInfValuesForVolcano <- function(VolcanoDf, padj_colNumber, log2FC_colNumber) {
  #with the column numbers for the padj and log2FC - we need to rename those columns so they are easier to work with
  colnames(VolcanoDf)[padj_colNumber] <- "padj"
  colnames(VolcanoDf)[log2FC_colNumber] <- "log2FC"
  #remove rows (genes) that have NA values in the padj column
  VolcanoDf <- filter(VolcanoDf, !is.na(padj)) 
  #add a column for the log10 transformed values
  VolcanoDf <- mutate(VolcanoDf, padj_log = -log10(padj)) 
  #create VolcanoDfScale for y-axis scaling, regardless of Inf values
  VolcanoDfScale <- ggplot(VolcanoDf, aes(x = log2FC, y = padj_log)) + geom_point()
  yAxisBreaks <- ggplot_build(VolcanoDfScale)$layout$panel_params[[1]]$y$breaks
  #check if there are any Inf values in the padj_log column
  if (any(is.infinite(VolcanoDf$padj_log))) {
    #if there are Inf values, calculate ReplaceInf
    ReplaceInf <- (yAxisBreaks[2])/4 + yAxisBreaks[length(yAxisBreaks)]
    #create a new column replacing Inf values with ReplaceInf
    VolcanoDf <- mutate(VolcanoDf, padj_forVolcano = case_when(padj_log == Inf ~ ReplaceInf, padj_log != Inf ~ padj_log))
    #adjust plot scale with Inf label
    VolcanoBaseFixedInf <- ggplot(VolcanoDf, aes(x = log2FC, y = padj_forVolcano)) +
      geom_point() +
      coord_cartesian(ylim = c(0, (yAxisBreaks[length(yAxisBreaks)]) + ((yAxisBreaks[2])/2))) +
      scale_y_continuous(breaks = c(yAxisBreaks, ((yAxisBreaks[2])/4)+(yAxisBreaks[length(yAxisBreaks)])),
                         labels = c(as.character(ggplot_build(VolcanoDfScale)$layout$panel_params[[1]]$y$breaks), "Inf"))
  } else {
    #if no Inf values exist, just use the original padj_log for the plot
    VolcanoDf <- mutate(VolcanoDf, padj_forVolcano = padj_log)
    #adjust plot scale without Inf label
    VolcanoBaseFixedInf <- ggplot(VolcanoDf, aes(x = log2FC, y = padj_forVolcano)) +
      geom_point() +
      coord_cartesian(ylim = c(0, max(VolcanoDf$padj_forVolcano) + 1)) +
      scale_y_continuous(breaks = yAxisBreaks)
  }
  #store the df and volcano plot in a list
  volcanolist <- list(VolcanoDf, VolcanoBaseFixedInf)
  #return the volcano list
  return(volcanolist)
}

#using this function
Volc <- FixInfValuesForVolcano(expressed_copy, 6, 3)

Volc_df <- Volc[[1]]
Volc_plot <- Volc[[2]]

#subset the main dataframe
VolcanoSubsetDf <- filter(Volc_df, gene_name %in% selected_genes)

#edit the plot
Volc_plot <- Volc_plot +
  geom_point(aes(
    color = case_when(
      padj > 0.05 | abs(log2FC) < 1 ~ "NotSignificant",
      log2FC > 1 & padj < 0.05 ~ "Upregulated",
      log2FC < -1 & padj < 0.05 ~ "Downregulated"
    )
  )) +
  
  #overlay selected genes last
  geom_point(
    data = subset(VolcanoSubsetDf, gene_name %in% selected_genes),
    aes(x = log2FC, y = -log10(padj)),
    color = "red",
    size = 2.5
  ) +
  
  scale_color_manual(values = c(
    "NotSignificant" = "lightgrey",
    "Upregulated" = "#DC3977",
    "Downregulated" = "#089099"
  )) +
  
  #labels
  geom_text_repel(
    data = VolcanoSubsetDf,
    aes(label = gene_name),
    size = 6,
    box.padding = 0.6,
    point.padding = 0.4,
    max.overlaps = Inf,
    segment.size = 0.3,
    segment.curvature = 0.2,
    segment.ncp = 3,
    min.segment.length = 0,
    force = 5,
    force_pull = 0.05,
    seed = 42
  ) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "#7C1D6F"
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "#045275"
  ) +
  
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.line = element_line(color = "lightgrey", size = 0.2)
  ) +
  labs(
    y = "-log10(Adjusted P-value)",
    x = "log2(Fold Change)"
  ) +
  annotate("text", x = 13, y = 3, label = "FDR", color = "black", hjust = 0) +
  annotate("text", x = -2.5, y = 100, label = "-1 fold", color = "black", hjust = 0) +
  annotate("text", x = 1.2, y = 100, label = "+1 fold", color = "black", hjust = 0)

Volc_plot

######################################################################################################################################################################################
#_____________________________________________________________________________________________________________________________________________________________________________________
#####################################################################################################################################################################################
