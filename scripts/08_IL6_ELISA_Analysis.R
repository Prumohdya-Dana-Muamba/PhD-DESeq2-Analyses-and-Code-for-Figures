#============================================================
#08_IL6_ELISA_Analysis.R
#IL-6 ELISA data plotting.
#The values below are embedded as supplied for this figure.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, then run this script from the
#repository root so that 00_Setup.R can be found.
source("00_Setup.R")

#IL-6 ELISA data plotting

#IL-6 ELISA data
il6_df <- data.frame(
  Sample = c(
    "Control", "Control", "Control",
    "IFN-α", "IFN-α", "IFN-α",
    "VD", "VD", "VD",
    "VD+IFN", "VD+IFN", "VD+IFN"
  ),
  Biological.Replicate = rep(1:3, 4),
  IL6 = c(
    -0.2888, -0.4153, -0.4554,
    2.8431,  1.6114,  0.7406,
    -0.2442, -0.4287, -0.5891,
    6.5731,  4.9037,  1.7602
  )
)

#set the order of experimental conditions
condition_order <- c("Control", "IFN-α", "VD", "VD+IFN")

#ensure conditions are plotted in the correct order
il6_df$Sample <- factor(
  il6_df$Sample,
  levels = condition_order
)

#identify samples with detectable IL-6 concentrations
il6_detectable <- il6_df %>%
  filter(IL6 > 0) %>%
  mutate(
    log10_IL6 = log10(IL6)
  )

#calculate mean and SD using detectable values only
#summary statistics calculated on log10-transformed data
il6_summary <- il6_detectable %>%
  group_by(Sample) %>%
  summarise(
    IL6_mean = mean(log10_IL6),
    IL6_sd = sd(log10_IL6),
    .groups = "drop"
  )

#function to plot IL-6 ELISA data
plot_il6 <- function() {

  p <- ggplot() +

    #reference line at zero
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey60",
      linewidth = 0.5
    ) +

    #individual detectable biological replicates
    geom_point(
      data = il6_detectable,
      aes(x = Sample, y = log10_IL6),
      position = position_jitter(width = 0.08, height = 0),
      size = 4,
      colour = "grey40"
    ) +

    #mean ± SD
    geom_errorbar(
      data = il6_summary,
      aes(
        x = Sample,
        ymin = IL6_mean - (IL6_sd/2),
        ymax = IL6_mean + (IL6_sd/2)
      ),
      width = 0.20,
      linewidth = 0.8
    ) +

    #mean IL-6 concentration
    geom_point(
      data = il6_summary,
      aes(x = Sample, y = IL6_mean),
      shape = 23,
      size = 6,
      fill = "#B13CAD",
      colour = "#B13CAD"
    ) +

    #ND annotations
    annotate(
      "text",
      x = c(1, 3),
      y = c(0.5, 0.5),
      label = c("ND (3/3)", "ND (3/3)"),
      size = 5,
      fontface = "bold"
    ) +

    #labels and formatting
    labs(
      title = "",
      x = NULL,
      y = expression(log[10] * " [IL-6] (pg/mL)")
    ) +

    scale_x_discrete(limits = condition_order) +

    theme_classic() +

    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 12
      ),
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5,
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

#generate IL-6 plot
p_IL6 <- plot_il6()

#display plot
p_IL6
