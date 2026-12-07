#============================================================
#07_STAT1_STAT3_Western_Blot.R
#STAT1/STAT3 western blot densitometry data analysis and visualisation.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

#Western blot data plotting

#read in raw STAT data
stat_raw <- read.csv(western_blot_file, sep = ";")

#prepare dataset
stat_data <- stat_raw %>%
  rename(
    condition = Condition,
    cell_type = Cell.type,
    stat1_index = STAT1.relative.phosphorylation.index,
    stat3_index = STAT3.relative.phosphorylation.index,
    transformed_stat1_index = log2STAT1.relative.phosphorylation.index,
    transformed_stat3_index = log2STAT3.relative.phosphorylation.index
  ) %>%
  mutate(
    condition = trimws(as.character(condition)),
    cell_type = trimws(as.character(cell_type)),
    #convert phosphorylation indices to numeric
    stat1_index = as.numeric(
      gsub(",", ".", trimws(as.character(stat1_index)))
    ),
    stat3_index = as.numeric(
      gsub(",", ".", trimws(as.character(stat3_index)))
    ),
    transformed_stat1_index = as.numeric(
      gsub(",", ".", trimws(as.character(transformed_stat1_index)))
    ),
    transformed_stat3_index = as.numeric(
      gsub(",", ".", trimws(as.character(transformed_stat3_index)))
    ),
    condition = factor(
      condition,
      levels = c("Control", "IFN", "VD", "VD+IFN")
    ),
    cell_type = factor(
      cell_type,
      levels = c("Monocytes", "MDMs")
    )
  ) %>%
  group_by(cell_type, condition) %>%
  mutate(replicate = row_number()) %>%
  ungroup()

#convert to long format
stat_long <- stat_data %>%
  select(
    condition,
    cell_type,
    replicate,
    transformed_stat1_index,
    transformed_stat3_index
  ) %>%
  pivot_longer(
    cols = c(
      transformed_stat1_index,
      transformed_stat3_index
    ),
    names_to = "stat",
    values_to = "index"
  ) %>%
  mutate(
    stat = recode(
      stat,
      transformed_stat1_index = "STAT1",
      transformed_stat3_index = "STAT3"
    )
  )

#plotting function
#colours
mono_colour <- "#B13CAD"
mdm_colour  <- "#00B0F6"

#function
plot_stat <- function(stat_name, cell_name, colour) {
  
  #select relevant data
  plot_data <- stat_long %>%
    filter(
      stat == stat_name,
      cell_type == cell_name
    )
  
  #calculate mean and SD of log2-transformed values
  summary_data <- plot_data %>%
    group_by(condition) %>%
    summarise(
      n = sum(!is.na(index)),
      
      mean = if (sum(!is.na(index)) > 0) {
        mean(index, na.rm = TRUE)
      } else {
        NA_real_
      },
      
      sd = if (sum(!is.na(index)) >= 2) {
        sd(index, na.rm = TRUE)
      } else {
        NA_real_
      },
      
      .groups = "drop"
    )
  
  
  #define x-axis labels
  if (cell_name == "Monocytes") {
    
    x_labels <- c(
      "Control" = "Control",
      "IFN" = "IFN",
      "VD" = "VD",
      "VD+IFN" = "VD+IFN"
    )
    
  } else if (stat_name == "STAT1") {
    
    x_labels <- c(
      "Control" = "Control\nn = 2*",
      "IFN" = "IFN",
      "VD" = "VD\nND (3/3)",
      "VD+IFN" = "VD+IFN"
    )
    
  } else {
    
    x_labels <- c(
      "Control" = "Control\nND (3/3)",
      "IFN" = "IFN",
      "VD" = "VD\nND (3/3)",
      "VD+IFN" = "VD+IFN\nND (1/3)"
    )
  }
  
  
  #generate plot
  p <- ggplot() +
    
    #individual biological replicates
    geom_point(
      data = plot_data %>%
        filter(!is.na(index)),
      aes(
        x = condition,
        y = index
      ),
      position = position_jitter(
        width = 0.07,
        height = 0,
        seed = 123
      ),
      shape = 21,
      size = 2.8,
      fill = "grey40",
      colour = "grey40",
      stroke = 0.4
    ) +
    
    #mean ± SD
    geom_errorbar(
      data = summary_data %>%
        filter(n >= 2),
      aes(
        x = condition,
        ymin = mean - (sd/2),
        ymax = mean + (sd/2)
      ),
      width = 0.15,
      colour = "black",
      linewidth = 0.6
    ) +
    
    #mean
    geom_point(
      data = summary_data %>%
        filter(n >= 1),
      aes(
        x = condition,
        y = mean
      ),
      shape = 23,
      size = 3.2,
      fill = colour,
      colour = "black",
      stroke = 0.7
    ) +
    
    #axes
    scale_x_discrete(
      drop = FALSE,
      labels = x_labels
    ) +
    
    scale_y_continuous(
      expand = expansion(mult = c(0.08, 0.12))
    ) +
    
    labs(
      title = cell_name,
      x = NULL,
      y = paste0(
        "Transformed Activation Index\nlog2(p-",
        stat_name,
        " / ",
        stat_name,
        ")"
      )
    ) +
    
    #theme
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 12,
        hjust = 0.5
      ),
      
      axis.title.y = element_text(
        face = "bold",
        size = 12,
        margin = margin(r = 10)
      ),
      
      axis.text.x = element_text(
        size = 12,
        colour = "black"
      ),
      
      axis.text.y = element_text(
        size = 11,
        colour = "black"
      ),
      
      axis.line = element_line(
        colour = "grey",
        linewidth = 0.5
      ),
      
      plot.margin = margin(10, 10, 10, 10)
    )
  
  return(p)
}

#generate panels
#panel A: STAT1 phosphorylation – Monocytes
pA <- plot_stat("STAT1", "Monocytes", mono_colour)

#panel B: STAT1 phosphorylation – MDMs
pB <- plot_stat("STAT1", "MDMs", mdm_colour)

#panel C: STAT3 phosphorylation – Monocytes
pC <- plot_stat("STAT3", "Monocytes", mono_colour)

#panel D: STAT3 phosphorylation – MDMs
pD <- plot_stat("STAT3", "MDMs", mdm_colour)

#combine panels into one figure
figure_3_12 <- ((pA | pB) / (pC | pD)) +
  plot_annotation(
    title = "Figure 3.12. STAT1 and STAT3 phosphorylation in monocytes and MDMs",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 14,
        hjust = 0.5
      ),
      plot.tag = element_text(
        face = "bold",
        size = 14)))

#display figure
figure_3_12
