source("code/figures/figures_load_data.R")

pal_choice <- "vibrant_seven"

my_theme <- theme_classic(base_size = 11) +
  theme(
    # Panel labels (A, B, C) should be slightly larger and bold
    plot.tag = element_text(size = 14, face = "bold"),
    # Axis titles (e.g., "Distance (m)")
    axis.title = element_text(size = 11),
    # Axis numbers (the 0, 5, 10, 15) - slightly smaller is standard
    axis.text = element_text(size = 9, color = "black"),
    # Remove redundant margins to keep the stack tight
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

pal_choice <- "vibrant_seven"

# FIGURE 1: Violin+bioxplot of switch and flip error rates by method
fig_1 <- df_sd_errors %>%
    mutate(Beagle_Switch = n_other_beagle / n_hets,
              Eagle_Switch = n_other_eagle / n_hets,
              SHAPEIT_Switch = n_other_shapeit / n_hets,
              Beagle_Flip = n_flip_beagle / n_hets,
              Eagle_Flip = n_flip_eagle / n_hets,
              SHAPEIT_Flip = n_flip_shapeit / n_hets) %>%
    select(pair_id, pop, Beagle_Switch:SHAPEIT_Flip) %>% 
    pivot_longer(cols = Beagle_Switch:SHAPEIT_Flip, names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("Method", "Error_Type"), sep = "_") %>% 
    mutate(Error_Type = factor(Error_Type, levels = c("Switch", "Flip"))) %>% 
    # recode Switch to Switch Error Rate and Flip to Flip Error Rate
    mutate(Error_Type = recode(Error_Type, "Switch" = "Switch Error Rate", "Flip" = "Flip Error Rate")) %>%
    ggplot(aes(y = Rate, x = Method , fill = Method)) +
    geom_violin(width = 1) +
    geom_boxplot(width = 0.2, colour = "white", alpha = 0.5) +
    facet_grid(cols = vars(Error_Type)) + # hide legend
    guides(fill = "none") +
    xlab("") +
    ylab("Error Rate") + # ensure x axis text is big enough
    scale_fill_manual(values = friendly_pal(pal_choice)) +
    my_theme

# Example for a high-quality "Intermediate" sized PDF
ggsave(
  plot = fig_1,
  filename = "code/figures/figure_1.pdf",
  device = cairo_pdf,
  width = 5,
  height = 3.75, # (5 * 0.75)
  units = "in",
  dpi = 300
)

## Figure 3: Autosome comparisons
fig_3 <- df_proband_summary %>%
    select(chrom, ends_with("_flip"), ends_with("_switch")) %>%
    pivot_longer(cols = contains("mean"), names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("mean","Method", "Error_Type"), sep = "_") %>%
    select(-mean) %>%
    mutate(Error_Type = factor(Error_Type, levels = c("switch", "flip"))) %>%
    # recode switch to Switch  and flip to Flip 
    mutate(Error_Type = recode(Error_Type, "switch" = "Switch", "flip" = "Flip")) %>%
    mutate(Method = factor(Method, levels = c("beagle", "eagle", "shapeit"))) %>%
    mutate(Method = recode(Method, "beagle" = "Beagle", "eagle" = "Eagle", "shapeit" = "SHAPEIT")) %>%
    mutate(chrom = factor(chrom, levels = c(1:22, 23), labels = c(1:22, "X"))) %>%
    ggplot(aes(x = chrom, y = Rate, color = Method)) +
    geom_point(size = 3) +
    facet_grid(rows = vars(Error_Type)) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    xlab("Chromosome") +
    ylab("Error Rate") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    theme(legend.title = element_blank()) +
    guides(color = guide_legend(override.aes = list(size = 5, 
        shape = 22, 
        linetype = "blank",
        fill = friendly_pal(pal_choice)[1:3]),
        title = "")) +
    my_theme +
    theme(legend.position = "top")

ggsave(plot = fig_3,
       filename = "code/figures/figure_3.pdf",
       device = cairo_pdf,
       width = 5,
       height = 3.75, 
       units = "in",
       dpi = 300
)

# SUPPLEMENTARY FIGURES

## SCATTER PLOTS

scatter_panel <- function(df_summary, pal_choice = "vibrant_seven"){
    p1<- df_summary %>%
        ggplot(aes(x= Beagle, y = SHAPEIT, color = pop)) + 
        geom_point() +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        xlab("Beagle") +
        ylab("SHAPEIT") +
        scale_color_manual(values = friendly_pal(pal_choice)) +
        labs(color = "Population") + # change legend to have squares instead of circles
        guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) +
        my_theme

# Second: Beagle and Eagle, no legend
    p2 <- df_summary %>%
        ggplot(aes(x = Beagle, y = Eagle, color = pop)) +
        geom_point() +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        xlab("Beagle") +
        ylab("Eagle") +
        scale_color_manual(values = friendly_pal(pal_choice)) +
        labs(color = "Population") +
        guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) +
        my_theme 

# Third: Eagle and SHAPEIT, no legend
    p3 <- df_summary %>%
        ggplot(aes(x = SHAPEIT, y = Eagle, color = pop)) +
        geom_point() +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        xlab("Eagle") +
        ylab("SHAPEIT") +
        scale_color_manual(values = friendly_pal(pal_choice)) +
        labs(color = "Population") +
        guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) +
        my_theme 


    combined_plot <- (p1 | p2 | p3) +
      plot_layout(guides = "collect") +
      plot_annotation(tag_levels = 'A') & theme(legend.position = "bottom")
    combined_plot
}

# S1: Total errors
df_summary <- df_sd_errors %>%
    mutate(Beagle = (n_other_beagle + n_flip_beagle) / n_hets,
              Eagle = (n_other_eagle + n_flip_eagle) / n_hets,
              SHAPEIT = (n_other_shapeit + n_flip_shapeit) / n_hets)

fig_s_1 <- scatter_panel(df_summary) & 
  theme(legend.position = "none")
ggsave("code/figures/supplementary_figure_1.pdf", 
       fig_s_1, 
       width = 12, 
       height = 4, 
       device = cairo_pdf)

# S2: Switch errors
df_summary <- df_sd_errors %>%
    mutate(Beagle = n_other_beagle / n_hets,
              Eagle = n_other_eagle / n_hets,
              SHAPEIT = n_other_shapeit / n_hets)
fig_s_2 <- scatter_panel(df_summary) +
  plot_annotation(tag_levels = list(c("D", "E", "F"))) & 
  theme(legend.position = "none") 
ggsave("code/figures/supplementary_figure_2.pdf", 
       fig_s_2, 
       width = 12, 
       height = 4, 
       device = cairo_pdf)

# S3: Flip errors
df_summary <- df_sd_errors %>%
    mutate(Beagle = n_flip_beagle / n_hets,
              Eagle = n_flip_eagle / n_hets,
              SHAPEIT = n_flip_shapeit / n_hets)
fig_s_3 <- scatter_panel(df_summary, pal_choice) +
  plot_annotation(tag_levels = list(c("G", "H", "I")))
ggsave("code/figures/supplementary_figure_3.pdf", 
       fig_s_3, 
       width = 12, 
       height = 4.5, 
       device = cairo_pdf)

# S4: Errors by MB bin

mb_rate_plot <- df_sd_errors_mb %>%
    mutate(Beagle_Switch = beagle_switch / n_het,
              Eagle_Switch = eagle_switch / n_het,
              SHAPEIT_Switch = shapeit_switch / n_het,
              Beagle_Flip = beagle_flip / n_het,
              Eagle_Flip = eagle_flip / n_het,
              SHAPEIT_Flip = shapeit_flip / n_het) %>%
    select(bin, Beagle_Switch:SHAPEIT_Flip) %>%
    group_by(bin) %>%
    summarise(across(Beagle_Switch:SHAPEIT_Flip, mean)) %>%
    pivot_longer(cols = Beagle_Switch:SHAPEIT_Flip, names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("Method", "Error_Type"), sep = "_") %>%
    mutate(Error_Type = factor(Error_Type, levels = c("Switch", "Flip"))) %>%
    # recode Switch to Switch Error Rate and Flip to Flip Error Rate
    mutate(Error_Type = recode(Error_Type, "Switch" = "Switch Error Rate", "Flip" = "Flip Error Rate")) %>%
    ggplot(aes(x = bin, y = Rate, color = Method)) +
    geom_point() +
    geom_line() +
    facet_grid(rows = vars(Error_Type)) + 
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    xlab("MB Bin") +
    ylab("Error Rate") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    my_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    theme(legend.position = "top", legend.box = "horizontal") + # remove legend title
    theme(legend.text = element_text(size = 14)) +
    theme(legend.title = element_blank()) +
    guides(color = guide_legend(override.aes = list(size = 5, 
        shape = 22, 
        linetype = "blank",
        fill = friendly_pal(pal_choice)[1:3]),
        title = "")) # make legend points larger

ggsave("code/figures/supplementary_figure_4.pdf",
       mb_rate_plot,
       width = 9,
       height = 6,
       device = cairo_pdf)

# S5: Ratio of Eagle to Beagle switch error rates by MB bin
## we'll do a combined figure with Eagle to SHAPEIT as well

fig_s_5_1 <- df_sd_errors_mb %>%
    group_by(bin) %>%
    summarise(eagle_switch = sum(eagle_switch), 
              beagle_switch = sum(beagle_switch),
              n_het = sum(n_het)) %>%
    mutate(Eagle_rate = eagle_switch / n_het,
              Beagle_rate = beagle_switch / n_het) %>%
    mutate(Eagle_Beagle = Eagle_rate / Beagle_rate) %>%
    ggplot(aes(x = bin, y = Eagle_Beagle)) +
    geom_point() +
    my_theme +
    xlab("MB Bin") +
    ylab("Eagle/Beagle Switch Ratio") + # larger axis text
    geom_hline(yintercept = 1, linetype = "dashed", color = "black")

fig_s_5_2 <- df_sd_errors_mb %>%
    group_by(bin) %>%
    summarise(eagle_switch = sum(eagle_switch), 
              shapeit_switch = sum(shapeit_switch),
              n_het = sum(n_het)) %>%
    mutate(Eagle_rate = eagle_switch / n_het,
              SHAPEIT_rate = shapeit_switch / n_het) %>%
    mutate(Eagle_SHAPEIT = Eagle_rate / SHAPEIT_rate) %>%
    ggplot(aes(x = bin, y = Eagle_SHAPEIT)) +
    geom_point() +
    my_theme +
    xlab("MB Bin") +
    ylab("Eagle/SHAPEIT Switch Ratio") + # larger axis text
    geom_hline(yintercept = 1, linetype = "dashed", color = "black")

fig_s_5 <- (fig_s_5_1 | fig_s_5_2) + plot_annotation(tag_levels = list(c("A", "B")))

ggsave("code/figures/supplementary_figure_5.pdf",
       fig_s_5,
       width = 10,
       height = 4,
       device = cairo_pdf)

# S6: Ratio of SHAPEIT to Beagle flip error rates by MB bin
## Also will do a combined figure with SHAPEIT to Eagle
fig_s_6_1 <- df_sd_errors_mb %>%
    group_by(bin) %>%
    summarize(SHAPEIT_flip = sum(shapeit_flip), 
              Beagle_flip = sum(beagle_flip),
              n_het = sum(n_het)) %>%
    mutate(SHAPEIT_rate = SHAPEIT_flip / n_het,
              Beagle_rate = Beagle_flip / n_het) %>%
    mutate(SHAPEIT_Beagle = SHAPEIT_rate / Beagle_rate) %>%
    ggplot(aes(x = bin, y = SHAPEIT_Beagle)) +
    geom_point() +
    my_theme +
    xlab("MB Bin") +
    ylab("SHAPEIT/Beagle Flip Ratio") + # larger axis text
    theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black")

fig_s_6_2 <- df_sd_errors_mb %>%
    group_by(bin) %>%
    summarize(SHAPEIT_flip = sum(shapeit_flip), 
              eagle_flip = sum(eagle_flip),
              n_het = sum(n_het)) %>%
    mutate(SHAPEIT_rate = SHAPEIT_flip / n_het,
              Eagle_rate = eagle_flip / n_het) %>%
    mutate(SHAPEIT_Eagle = SHAPEIT_rate / Eagle_rate) %>%
    ggplot(aes(x = bin, y = SHAPEIT_Eagle)) +
    geom_point() +
    my_theme +
    xlab("MB Bin") +
    ylab("SHAPEIT/Eagle Flip Ratio") + # larger axis text
    theme(axis.text = element_text(size = 14), axis.title = element_text(size = 16)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black")

fig_s_6 <- (fig_s_6_1 | fig_s_6_2) + plot_annotation(tag_levels = list(c("A", "B")))
ggsave("code/figures/supplementary_figure_6.pdf",
       fig_s_6,
       width = 10,
       height = 4,
       device = cairo_pdf)

# Supplementary Figure 7: CpG Enrichment by Population
fig_s_7 <- df_sd_errors %>% 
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
    mutate(Error_Type = recode(Error_Type, "Switch" = "Switch Enrichment", "Flip" = "Flip Enrichment")) %>%
    ggplot(aes(x = pop, y = Enrichment, fill = Method)) +
    geom_boxplot(outlier.size = 0.5, position = position_dodge(width = 0.8)) +
    facet_grid(cols = vars(Error_Type)) +
    guides(fill = "none") +
    my_theme +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    ylab("CpG Enrichment") +
    xlab("") + # ensure x axis text is big enough
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_fill_manual(values = friendly_pal(pal_choice)) +
    guides(fill = "none") + # ensure legend text is big enough
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") # add dashed horizontal line at 1

# Save with a 2:1 width:height ratio
ggsave("code/figures/supplementary_figure_7.pdf",
       fig_s_7,
       width = 10,
       height = 5,
       device = cairo_pdf)

# Aside: statistical test: controling for Method, are the enrichments the same between populations?
test_df <- df_sd_errors %>% 
    mutate(Beagle_Switch = (n_other_cpg_beagle / n_het_cpg)/(n_other_beagle / n_hets),
              Eagle_Switch = (n_other_cpg_eagle / n_het_cpg)/(n_other_eagle / n_hets),
              SHAPEIT_Switch = (n_other_cpg_shapeit / n_het_cpg)/(n_other_shapeit / n_hets),
              Beagle_Flip = (n_flip_cpg_beagle / n_het_cpg)/(n_flip_beagle / n_hets),
              Eagle_Flip = (n_flip_cpg_eagle / n_het_cpg)/(n_flip_eagle / n_hets),
              SHAPEIT_Flip = (n_flip_cpg_shapeit / n_het_cpg)/(n_flip_shapeit / n_hets)) %>%
    select(pair_id, pop, Beagle_Switch:SHAPEIT_Flip) %>%
    pivot_longer(cols = Beagle_Switch:SHAPEIT_Flip, names_to = "Metric", values_to = "Enrichment") %>%
    separate(Metric, into = c("Method", "Error_Type"), sep = "_") %>%
    mutate(Error_Type = factor(Error_Type, levels = c("Switch", "Flip")))

test_mod <- lmer(Enrichment ~ pop * Method + (1|pair_id), data = {test_df %>% filter(Error_Type == "Switch")})
anova(test_mod)
with({test_df %>% filter(Error_Type == "Switch")}, interaction.plot(pop, Method, Enrichment))
pairs(emmeans(test_mod, ~ pop | Method), adjust = "tukey")

# flips
test_mod <- lmer(Enrichment ~ pop * Method + (1|pair_id), data = {test_df %>% filter(Error_Type == "Flip")})
anova(test_mod)
with({test_df %>% filter(Error_Type == "Flip")}, interaction.plot(pop, Method, Enrichment))
pairs(emmeans(test_mod, ~ pop | Method), adjust = "tukey")

# Figure S8: Enrichment at rare variants by population
fig_s_8 <- df_sd_maf_prop %>%
    pivot_wider(id_cols = c(id, SP), names_from = category, values_from = proportion) %>%
    mutate(Beagle_Switch_Rare_Ratio = beagle_switch_rare / het_rare,
           Eagle_Switch_Rare_Ratio = eagle_switch_rare / het_rare,
           Shapeit_Switch_Rare_Ratio = shapeit_switch_rare / het_rare,
           Beagle_Flip_Rare_Ratio = beagle_flip_rare / het_rare,
           Eagle_Flip_Rare_Ratio = eagle_flip_rare / het_rare,
           Shapeit_Flip_Rare_Ratio = shapeit_flip_rare / het_rare) %>%
    select(id, SP, Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio) %>%
    pivot_longer(cols = Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio, 
                 names_to = c("Method", "Category", "Blank", "Ratio"), 
                    names_sep = "_") %>% # Reorder Category to be Switch and Flip
    mutate(Category = factor(Category, levels = c("Switch", "Flip"))) %>%
    select(-Blank, -Ratio) %>%
    ggplot(aes(x = SP, y = value, fill = Method)) +
    geom_boxplot() +
    facet_grid(cols = vars(Category)) +
    my_theme +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    xlab("Population") +
    ylab("Enrichment in Rare MAF Category") +
    scale_fill_manual(values = friendly_pal(pal_choice)[1:10]) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
    theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.text = element_text(size = 11)) + # add dashed horizontal line at 1
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    guides(fill = guide_legend(override.aes = list(size = 5, 
        shape = 20, 
        linetype = "blank",
        fill = friendly_pal(pal_choice)[1:3]),
        title = ""))

# save with 2 to 1 width:height ratio
ggsave("code/figures/supplementary_figure_8.pdf",
       fig_s_8,
       width = 10,
       height = 5,
       device = cairo_pdf)

# Statistical test: controlling for method, are the enrichments different between populations?
test_df <- df_sd_maf_prop %>%
    pivot_wider(id_cols = c(id, SP), names_from = category, values_from = proportion) %>%
    mutate(Beagle_Switch_Rare_Ratio = beagle_switch_rare / het_rare,
           Eagle_Switch_Rare_Ratio = eagle_switch_rare / het_rare,
           Shapeit_Switch_Rare_Ratio = shapeit_switch_rare / het_rare,
           Beagle_Flip_Rare_Ratio = beagle_flip_rare / het_rare,
           Eagle_Flip_Rare_Ratio = eagle_flip_rare / het_rare,
           Shapeit_Flip_Rare_Ratio = shapeit_flip_rare / het_rare) %>%
    select(id, SP, Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio) %>%
    pivot_longer(cols = Beagle_Switch_Rare_Ratio:Shapeit_Flip_Rare_Ratio, 
                 names_to = c("Method", "Category", "Blank", "Ratio"), 
                    names_sep = "_") %>% # Reorder Category to be Switch and Flip
    mutate(Category = factor(Category, levels = c("Switch", "Flip")))

test_mod <- lmer(value ~ SP * Method + (1|id), data = {test_df %>% filter(Category == "Switch")})
anova(test_mod)
with({test_df %>% filter(Category == "Switch")}, interaction.plot(SP, Method, value))
pairs(emmeans(test_mod, ~ SP | Method), adjust = "tukey")

test_mod <- lmer(value ~ SP * Method + (1|id), data = {test_df %>% filter(Category == "Flip")})
anova(test_mod)
with({test_df %>% filter(Category == "Flip")}, interaction.plot(SP, Method, value))
pairs(emmeans(test_mod, ~ SP | Method), adjust = "tukey")

# Figure S9: Total error rates by chromosome by population x method
# Total Error Rates by Population and Method
fig_s9 <- df_proband_summary_pop %>%
    select(chrom, SUPER, ends_with("_error")) %>%
    pivot_longer(cols = contains("mean"), names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("mean","Method", "Error_Type"), sep = "_") %>%
    select(-mean) %>%
    mutate(Method = factor(Method, levels = c("beagle", "eagle", "shapeit"))) %>%
    mutate(Method = recode(Method, "beagle" = "Beagle", "eagle" = "Eagle", "shapeit" = "SHAPEIT")) %>%
    mutate(chrom = factor(chrom, levels = c(1:22, 23), labels = c(1:22, "X"))) %>%
    ggplot(aes(x = chrom, y = Rate, shape = Method, color = SUPER)) +
    geom_point(size = 3) +
    xlab("Chromosome") +
    ylab("Error Rate") +
    my_theme +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    theme(legend.title = element_blank()) +
    theme(legend.position = "top", legend.box = "horizontal")

ggsave(plot = fig_s9,
       filename = "code/figures/supplementary_figure_9.pdf",
       device = cairo_pdf,
       width = 6,
       height = 4,
       units = "in",
       dpi = 300)

# Figure S10: Switch errors rates by chromosome by population x method
fig_s10 <- df_proband_summary_pop %>%
    select(chrom, SUPER, ends_with("_switch")) %>%
    pivot_longer(cols = contains("mean"), names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("mean","Method", "Error_Type"), sep = "_") %>%
    select(-mean) %>%
    mutate(Method = factor(Method, levels = c("beagle", "eagle", "shapeit"))) %>%
    mutate(Method = recode(Method, "beagle" = "Beagle", "eagle" = "Eagle", "shapeit" = "SHAPEIT")) %>%
    mutate(chrom = factor(chrom, levels = c(1:22, 23), labels = c(1:22, "X"))) %>%
    ggplot(aes(x = chrom, y = Rate, shape = Method, color = SUPER)) +
    geom_point(size = 3) +
    xlab("Chromosome") +
    ylab("Switch Rate") +
    my_theme +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    theme(legend.position = "top", legend.box = "horizontal") + # remove legend title
    theme(legend.title = element_blank())

ggsave(plot = fig_s10,
       filename = "code/figures/supplementary_figure_10.pdf",
       device = cairo_pdf,
       width = 6,
       height = 4,
       units = "in",
       dpi = 300)

# Figure S11: Flip errors rates by chromosome by population x method
fig_s11 <- df_proband_summary_pop %>%
    select(chrom, SUPER, ends_with("_flip")) %>%
    pivot_longer(cols = contains("mean"), names_to = "Metric", values_to = "Rate") %>%
    separate(Metric, into = c("mean","Method", "Error_Type"), sep = "_") %>%
    select(-mean) %>%
    mutate(Method = factor(Method, levels = c("beagle", "eagle", "shapeit"))) %>%
    mutate(Method = recode(Method, "beagle" = "Beagle", "eagle" = "Eagle", "shapeit" = "SHAPEIT")) %>%
    mutate(chrom = factor(chrom, levels = c(1:22, 23), labels = c(1:22, "X"))) %>%
    ggplot(aes(x = chrom, y = Rate, shape = Method, color = SUPER)) +
    geom_point(size = 3) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    xlab("Chromosome") +
    ylab("Flip Rate") +
    my_theme +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    theme(legend.position = "top", legend.box = "horizontal") + # remove legend title
    theme(legend.title = element_blank())

ggsave(plot = fig_s11,
       filename = "code/figures/supplementary_figure_11.pdf",
       device = cairo_pdf,
       width = 6,
       height = 4,
       units = "in",
       dpi = 300)

# Supplementary Figure 12: flip error rates by rr
df_summary <- vector("list", 5)
# set names. of list elements to population names
names(df_summary) <- c("EUR", "AFR", "AMR", "EAS", "SAS")
df_summary[["EUR"]] <- pop_summary_MB(1:200, het_dir, df_rr_1kgp_x_mb, "EUR")
df_summary[["AFR"]] <- pop_summary_MB(201:400, het_dir, df_rr_1kgp_x_mb, "AFR")
df_summary[["AMR"]] <- pop_summary_MB(401:600, het_dir, df_rr_1kgp_x_mb, "AMR")
df_summary[["EAS"]] <- pop_summary_MB(601:800, het_dir, df_rr_1kgp_x_mb, "EAS")
df_summary[["SAS"]] <- pop_summary_MB(801:1000, het_dir, df_rr_1kgp_x_mb, "SAS")

# Combine all df_summary dataframes for a final comprehensive analysis
df_summary_combined <- bind_rows(df_summary[["EUR"]] %>% mutate(population = "EUR"),
                                 df_summary[["AFR"]] %>% mutate(population = "AFR"),
                                 df_summary[["AMR"]] %>% mutate(population = "AMR"),
                                 df_summary[["EAS"]] %>% mutate(population = "EAS"),
                                 df_summary[["SAS"]] %>% mutate(population = "SAS"))

df_summary_all <- df_summary_combined %>%
    group_by(binMB) %>%
    summarize(total_hets = sum(total_hets),
              cpg_hets = sum(cpg_hets),
              beagle_switches = sum(beagle_switches),
              beagle_flips = sum(beagle_flips),
              eagle_switches = sum(eagle_switches),
              eagle_flips = sum(eagle_flips),
              shapeit_switches = sum(shapeit_switches),
              shapeit_flips = sum(shapeit_flips),
              avg_rr_MB_1kgp = mean(avg_rr_MB_1kgp, na.rm = TRUE)) %>%
    mutate(beagle_switch_rate = beagle_switches / total_hets,
           beagle_flip_rate = beagle_flips / total_hets,
           eagle_switch_rate = eagle_switches / total_hets,
           eagle_flip_rate = eagle_flips / total_hets,
           shapeit_switch_rate = shapeit_switches / total_hets,
           shapeit_flip_rate = shapeit_flips / total_hets,
           cpg_het_rate = cpg_hets / total_hets) %>%
    ungroup() 
cor_beagle_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$beagle_switch_rate, use = "complete.obs")
cor_eagle_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$eagle_switch_rate, use = "complete.obs")
cor_shapeit_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$shapeit_switch_rate, use = "complete.obs")

color_beagle <- friendly_pal(pal_choice)[1]
color_eagle <- friendly_pal(pal_choice)[2]
color_shapeit <- friendly_pal(pal_choice)[3]

fig_s12 <- df_summary_all %>%
    select(binMB,avg_rr_MB_1kgp, contains("switch_rate")) %>%
    pivot_longer(cols = contains("switch_rate"), names_to = "method", values_to = "switch_rate") %>%
    mutate(method = case_when(
        grepl("beagle", method) ~ "Beagle",
        grepl("eagle", method) ~ "Eagle",
        grepl("shapeit", method) ~ "Shapeit"
    )) %>%
    ggplot(aes(x = avg_rr_MB_1kgp, y = switch_rate, color = method)) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE) +
    my_theme +
    labs(x = "Average Recombination Rate (cM/Mb)",
         y = "Switch Rate",
         color = "Phasing Method") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    annotate("text", x = 4, y = 0.007, label = paste0("Beagle cor = ", round(cor_beagle_all, 3)), color = color_beagle) +
    annotate("text", x = 4, y = 0.0065, label = paste0("Eagle cor = ", round(cor_eagle_all, 3)), color = color_eagle) +
    annotate("text", x = 4, y = 0.006, label = paste0("Shapeit cor = ", round(cor_shapeit_all, 3)), color = color_shapeit) +
    guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) + # move legend to interior
    theme(legend.position = "inside",
          legend.position.inside = c(0.8, 0.2))

ggsave("code/figures/supplementary_figure_12.pdf",
       fig_s12,
       width = 6.5,
       height = 6.5 * 0.75,
       device = cairo_pdf)

# Figure S13: Flip error rates by rr
cor_beagle_flip_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$beagle_flip_rate, use = "complete.obs")
cor_eagle_flip_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$eagle_flip_rate, use = "complete.obs")
cor_shapeit_flip_all <- cor(df_summary_all$avg_rr_MB_1kgp, df_summary_all$shapeit_flip_rate, use = "complete.obs")

fig_s13 <- df_summary_all %>%
    select(binMB,avg_rr_MB_1kgp, contains("flip_rate")) %>%
    pivot_longer(cols = contains("flip_rate"), names_to = "method", values_to = "flip_rate") %>%
    mutate(method = case_when(
        grepl("beagle", method) ~ "Beagle",
        grepl("eagle", method) ~ "Eagle",
        grepl("shapeit", method) ~ "Shapeit"
    )) %>%
    ggplot(aes(x = avg_rr_MB_1kgp, y = flip_rate, color = method)) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE) +
    my_theme +
    labs(x = "Average Recombination Rate (cM/Mb)",
         y = "Flip Rate",
         color = "Phasing Method") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    annotate("text", x = 2, y = 0.0075, label = paste0("Beagle cor = ", round(cor_beagle_flip_all, 3)), color = color_beagle) +
    annotate("text", x = 2, y = 0.007, label = paste0("Eagle cor = ", round(cor_eagle_flip_all, 3)), color = color_eagle) +
    annotate("text", x = 2, y = 0.0065, label = paste0("Shapeit cor = ", round(cor_shapeit_flip_all, 3)), color = color_shapeit) + # make text larger
    guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) + # move legend to interior
    theme(legend.position = "inside",
          legend.position.inside = c(0.8, 0.9))

ggsave("code/figures/supplementary_figure_13.pdf",
       fig_s13,
       width = 6.5,
       height = 6.5 * 0.75,
       device = cairo_pdf)

# Figure S14: decile 10 recombination rate enrichment
fig_s14 <- df_enrich_combined %>%
    group_by(rr_decile) %>%
    summarize(beagle_switch = mean(beagle_switch_decile),
              eagle_switch = mean(eagle_switch_decile),
              shapeit_switch = mean(shapeit_switch_decile),
              beagle_flip = mean(beagle_flip_decile),
              eagle_flip = mean(eagle_flip_decile),
              shapeit_flip = mean(shapeit_flip_decile)) %>%
    pivot_longer(cols = -rr_decile, names_to = "metric", values_to = "proportion") %>%
    mutate(type = ifelse(grepl("switch", metric), "Switch", "Flip"),
           method = case_when(
               grepl("beagle", metric) ~ "Beagle",
               grepl("eagle", metric) ~ "Eagle",
               grepl("shapeit", metric) ~ "Shapeit"
           )) %>%
    filter(type == "Switch") %>%
    ggplot(aes(x = factor(rr_decile), y = proportion, color = method, group = method)) +
    geom_point() +
    geom_line() +
    my_theme +
    labs(x = "Recombination Rate Decile",
         y = "Proportion of Switch/Flip Errors",
         color = "Phasing Method") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) + # move legend to interior
    theme(legend.position = "inside",
          legend.position.inside = c(0.15, 0.8))

ggsave("code/figures/supplementary_figure_14.pdf",
       fig_s14,
       width = 6,
       height = 3,
       device = cairo_pdf,
       units = "in",
       dpi = 300)

# Figure S15: decile 10 recombination rate enrichment for flips
fig_s15 <- df_enrich_combined %>%
    group_by(rr_decile) %>%
    summarize(beagle_switch = mean(beagle_switch_decile),
              eagle_switch = mean(eagle_switch_decile),
              shapeit_switch = mean(shapeit_switch_decile),
              beagle_flip = mean(beagle_flip_decile),
              eagle_flip = mean(eagle_flip_decile),
              shapeit_flip = mean(shapeit_flip_decile)) %>%
    pivot_longer(cols = -rr_decile, names_to = "metric", values_to = "proportion") %>%
    mutate(type = ifelse(grepl("switch", metric), "Switch", "Flip"),
           method = case_when(
               grepl("beagle", metric) ~ "Beagle",
               grepl("eagle", metric) ~ "Eagle",
               grepl("shapeit", metric) ~ "Shapeit"
           )) %>%
    filter(type == "Flip") %>%
    ggplot(aes(x = rr_decile, y = proportion, color = method)) +
    geom_point() +
    geom_line() +
    theme_classic() +
    labs(x = "Recombination Rate Decile",
         y = "Proportion of Switch/Flip Errors",
         color = "Phasing Method") +
    scale_color_manual(values = friendly_pal(pal_choice)) +
    guides(color = guide_legend(override.aes = list(size = 5, shape = 15))) + # move legend to interior
    theme(legend.position = "inside",
          legend.position.inside = c(0.15, 0.8))

ggsave("code/figures/supplementary_figure_15.pdf",
       fig_s15,
       width = 6,
       height = 3,
       device = cairo_pdf,
       units = "in",
       dpi = 300)

# Figure S16: Mean number of heterozygous sites by chromosome size

fig_s16 <- df_mean_hets %>%
    mutate(is_X = ifelse(chrom == 23, "X", "Autosome")) %>%
    ggplot(aes(x = size, y = mean_hets, color = is_X)) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    my_theme +
    labs(x = "Chromosome Size (bp)",
         y = "Mean Number of Heterozygous Positions",
         color = "") +
    scale_color_manual(values = c(friendly_pal(pal_choice)[1], friendly_pal(pal_choice)[2])) + # add label next to each point
    geom_text(aes(label = ifelse(chrom == 23, "X", chrom)), vjust = -1, size = 5) + # remove legend
    theme(legend.position = "none")

ggsave("code/figures/supplementary_figure_16.pdf",
       fig_s16,
       width = 6.5,
       height = 6.5 * (2/3),
       device = cairo_pdf,
       units = "in",
       dpi = 300)
