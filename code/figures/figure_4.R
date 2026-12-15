# CpG Enrichment

my_theme <- theme_classic(base_size = 12) +
  theme(
    # Panel labels (A, B, C) should be slightly larger and bold
    plot.tag = element_text(size = 14, face = "bold"),
    
    # Axis titles (e.g., "Distance (m)")
    axis.title = element_text(size = 12),
    
    # Axis numbers (the 0, 5, 10, 15) - slightly smaller is standard
    axis.text = element_text(size = 10, color = "black"),
    
    # Remove redundant margins to keep the stack tight
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

p1 <-df_sd_errors %>% 
    mutate(Beagle_Switch = (n_other_cpg_beagle / n_het_cpg)/(n_other_beagle / n_hets),
              Eagle_Switch = (n_other_cpg_eagle / n_het_cpg)/(n_other_eagle / n_hets),
              SHAPEIT_Switch = (n_other_cpg_shapeit / n_het_cpg)/(n_other_shapeit / n_hets),
              Beagle_Flip = (n_flip_cpg_beagle / n_het_cpg)/(n_flip_beagle / n_hets),
              Eagle_Flip = (n_flip_cpg_eagle / n_het_cpg)/(n_flip_eagle / n_hets),
              SHAPEIT_Flip = (n_flip_cpg_shapeit / n_het_cpg)/(n_flip_shapeit / n_hets)) %>%
    select(pair_id, pop, Beagle_Switch:SHAPEIT_Flip) %>%
    pivot_longer(cols = Beagle_Switch:SHAPEIT_Flip, names_to = "Metric", values_to = "Enrichment") %>%
    separate(Metric, into = c("Method", "Error_Type"), sep = "_") %>%
    mutate(Error_Type = factor(Error_Type, levels = c("Switch", "Flip"))) %>%
    # recode Switch to Switch Enrichment and Flip to Flip Enrichment
    mutate(Error_Type = recode(Error_Type, "Switch" = "Switches", "Flip" = "Flips")) %>%
    ggplot(aes(x = Method, y = Enrichment, fill = Method)) +
    geom_boxplot(outlier.size = 0.5) +
    facet_grid(cols = vars(Error_Type)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    guides(fill = "none") +
    scale_fill_manual(values = friendly_pal(pal_choice)) +
    ylab("CpG Enrichment") +
    xlab("") + # ensure x axis text is big enough
    guides(fill = "none") + 
    my_theme
# MAF Category Enrichment
p2 <- df_sd_maf_prop %>%
    pivot_wider(id_cols = c(id, SP), names_from = category, values_from = proportion) %>%
    mutate(Beagle_Switch_Rare_Ratio = beagle_switch_rare / het_rare,
           Eagle_Switch_Rare_Ratio = eagle_switch_rare / het_rare,
           Shapeit_Switch_Rare_Ratio = shapeit_switch_rare / het_rare,
           Beagle_Flip_Rare_Ratio = beagle_flip_rare / het_rare,
           Eagle_Flip_Rare_Ratio = eagle_flip_rare / het_rare,
           Shapeit_Flip_Rare_Ratio = shapeit_flip_rare / het_rare) %>%
    select(id, SP, Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio) %>%
    pivot_longer(cols = Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio, 
                 names_to = c("Method", "Error_Type", "Blank", "Ratio"), 
                    names_sep = "_") %>%
    select(-Blank, -Ratio) %>%
    mutate(Error_Type = factor(Error_Type, levels = c("Switch", "Flip"))) %>%
    mutate(Error_Type = recode(Error_Type, "Switch" = "Switches", "Flip" = "Flips")) %>%
    ggplot(aes(x = Method, y = value, fill = Method)) +
    geom_boxplot() +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") + 
    facet_grid(cols = vars(Error_Type)) +
    xlab("") +
    ylab("Enrichment in Rare MAF Category") +
    scale_fill_manual(values = friendly_pal(pal_choice)[1:10]) +
    guides(fill = "none") + 
    my_theme


# RR Plot
p3 <- df_summary_tiles_combined %>%
    select(id, population, starts_with("prop")) %>%
    pivot_longer(cols = starts_with("prop"), names_to = c("Blank", "Error_Type", "Method"), names_sep = "_") %>%
    select(-Blank) %>%
    mutate(Method = factor(Method, levels = c("beagle", "eagle", "shapeit"))) %>%
    mutate(Error_Type = factor(Error_Type, levels = c("switch", "flip"))) %>%
    mutate(value_enrichment = value / 0.1) %>% # recode Method to have first letter capitalized
    mutate(Method = recode(Method, "beagle" = "Beagle", "eagle" = "Eagle", "shapeit" = "SHAPEIT")) %>% # same for Error_Type
    mutate(Error_Type = recode(Error_Type, "switch" = "Switches", "flip" = "Flips")) %>%
    ggplot(aes(x = Method, y = value_enrichment, fill = Method)) +
    geom_boxplot() +
    facet_grid(cols = vars(Error_Type)) +
    xlab("") +
    ylab("Error Enrichment in \nHighest Recombination Decile") +
    scale_fill_manual(values = friendly_pal(pal_choice)[1:10]) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    guides(fill = "none") +
    my_theme


library(patchwork)
combined_plot <- (p1 / p2 / p3) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 24))
combined_plot

ggsave(
  filename = "code/figures/figure_4.pdf",
  plot = combined_plot,
  device = cairo_pdf,
  width = 7.0,      # Full width for double-column
  height = 10,     # Slightly less than 10.5 to leave room for the caption
  units = "in"
)
