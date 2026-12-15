source("code/figures/load_results.R")
source("code/figures/palettes.R")

library(cowplot)
library(rstatix)

library(conflicted)
library(data.table)
conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")

library(lme4)
library(lmerTest) 
library(emmeans)  

conflict_prefer("lmer", "lmerTest")

# Load switch and flip error counts for synthetic diploids
df_sd_errors <- load_sd_errors()

# Switch/Flip rates by megabase bin
df_sd_errors_mb <- load_sd_errors_mb()

# Load load_sd_maf_prop (rare/uncommon/common proportions for all hets, and each error type by method)
df_sd_maf_prop <- load_sd_maf_prop()

# Recombination rate enrichment
df_rr_1kgp_x <- read_tsv("data/1kgp/chrX_recomb.bed", col_names = c("chrom", "start", "end", "cM_MB"))

# SUMMARY BY TILE
het_dir <- "output/switch_errors/het_loc/annotated/"

load_het_pos <- function(id, base_dir){
    f_name <- paste0(base_dir, "errors_", id, ".csv")
    read_csv(f_name, show_col_types = FALSE)
}

match_het_rr <- function(id, base_dir, df_rr_1kgp_x){
    df_het <- load_het_pos(id, base_dir)
    df_rr <- df_rr_1kgp_x %>%
        mutate(mid = start + (end - start) / 2)
    setDT(df_het)
    setDT(df_rr)
    setkey(df_het, pos)
    setkey(df_rr, mid)
    df_ht_dt <- df_rr[df_het, on = .(start = pos), roll = "nearest"]
    df_het$cM_MB <- df_ht_dt$cM_MB
    
    setDF(df_het)
    df_het %>% tibble()
}

compute_summary_tile <- function(id, base_dir, df_rr_1kgp_x, tiles = 10){
    df_het <- match_het_rr(id, base_dir, df_rr_1kgp_x)
    # Compute percentiles of cM_MB
    cM_MB_tiles <- quantile(df_het$cM_MB, probs = seq(0, 1, length.out = tiles + 1), na.rm = TRUE)
    high_tile <- cM_MB_tiles[tiles]
    # Get proportion of errors in the highest tile
    n_switch_beagle <- sum(df_het$beagle_switch)
    n_switch_eagle <- sum(df_het$eagle_switch)
    n_switch_shapeit <- sum(df_het$shapeit_switch)
    n_flip_beagle <- sum(df_het$beagle_flip)
    n_flip_eagle <- sum(df_het$eagle_flip)
    n_flip_shapeit <- sum(df_het$shapeit_flip)
    n_het <- nrow(df_het)
    prop_switch_beagle_high <- sum(df_het$beagle_switch & df_het$cM_MB >= high_tile) / n_switch_beagle
    prop_switch_eagle_high <- sum(df_het$eagle_switch & df_het$cM_MB >= high_tile) / n_switch_eagle
    prop_switch_shapeit_high <- sum(df_het$shapeit_switch & df_het$cM_MB >= high_tile) / n_switch_shapeit
    prop_flip_beagle_high <- sum(df_het$beagle_flip & df_het$cM_MB >= high_tile) / n_flip_beagle
    prop_flip_eagle_high <- sum(df_het$eagle_flip & df_het$cM_MB >= high_tile) / n_flip_eagle
    prop_flip_shapeit_high <- sum(df_het$shapeit_flip & df_het$cM_MB >= high_tile) / n_flip_shapeit
    data.frame(id = id,
                prop_switch_beagle = prop_switch_beagle_high,
                prop_switch_eagle = prop_switch_eagle_high,
                prop_switch_shapeit = prop_switch_shapeit_high,
                prop_flip_beagle = prop_flip_beagle_high,
                prop_flip_eagle = prop_flip_eagle_high,
                prop_flip_shapeit = prop_flip_shapeit_high,
                n_switch_beagle = n_switch_beagle,
                n_switch_eagle = n_switch_eagle,
                n_switch_shapeit = n_switch_shapeit,
                n_flip_beagle = n_flip_beagle,
                n_flip_eagle = n_flip_eagle,
                n_flip_shapeit = n_flip_shapeit,
                n_het = n_het)
}

all_summary_tiles <- function(ids, base_dir, df_rr_1kgp_x, tiles = 10){
    res_list <- lapply(ids, compute_summary_tile, base_dir = base_dir, df_rr_1kgp_x = df_rr_1kgp_x, tiles = tiles)
    bind_rows(res_list)
}

df_summary_tiles <- vector("list", 5)
df_summary_tiles[["EUR"]] <- all_summary_tiles(1:200, het_dir, df_rr_1kgp_x)
df_summary_tiles[["AFR"]] <- all_summary_tiles(201:400, het_dir, df_rr_1kgp_x)
df_summary_tiles[["AMR"]] <- all_summary_tiles(401:600, het_dir, df_rr_1kgp_x)
df_summary_tiles[["EAS"]] <- all_summary_tiles(601:800, het_dir, df_rr_1kgp_x)
df_summary_tiles[["SAS"]] <- all_summary_tiles(801:1000, het_dir, df_rr_1kgp_x)

df_summary_tiles_combined <- bind_rows(df_summary_tiles[["EUR"]] %>% mutate(population = "EUR"),
                                 df_summary_tiles[["AFR"]] %>% mutate(population = "AFR"),
                                 df_summary_tiles[["AMR"]] %>% mutate(population = "AMR"),
                                 df_summary_tiles[["EAS"]] %>% mutate(population = "EAS"),
                                 df_summary_tiles[["SAS"]] %>% mutate(population = "SAS"))

df_rr_1kgp_x_mb <- df_rr_1kgp_x %>%
    mutate(binMB = floor(start / 1e6), width = end - start) %>%
    group_by(binMB) %>%
    summarize(rr_MB_1kgp = sum(cM_MB * width) / sum(width)) %>%
    ungroup()

compute_summary_mb <- function(id, base_dir, df_rr_1kgp_x_mb){
    df_het <- load_het_pos(id, base_dir) %>%
        mutate(binMB = floor(pos / 1e6)) %>%
        left_join(df_rr_1kgp_x_mb, by = "binMB")
    # Compute switch and flip counts per MB bin
    df_het %>%
        group_by(binMB) %>%
        summarize(total_hets = n(),
                  cpg_hets = sum(cpg),
                  beagle_switches = sum(beagle_switch),
                  beagle_flips = sum(beagle_flip),
                  eagle_switches = sum(eagle_switch),
                  eagle_flips = sum(eagle_flip),
                  shapeit_switches = sum(shapeit_switch),
                  shapeit_flips = sum(shapeit_flip),
                  avg_rr_MB_1kgp = mean(rr_MB_1kgp, na.rm= TRUE)) %>%
        mutate(id = id) %>%
        ungroup()
}
pop_summary_MB <- function(ids, base_dir, df_rr_1kgp_x_mb, pop_name){
    res_list <- lapply(ids, compute_summary_mb, base_dir = base_dir, df_rr_1kgp_x_mb = df_rr_1kgp_x_mb)
    df_summary <- bind_rows(res_list)

    df_summary %>%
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
               shapeit_flip_rate = shapeit_flips / total_hets) %>%
        ungroup() %>%
        mutate(population = pop_name)
}
df_summary_mb <- vector("list", 5)
# set names. of list elements to population names
names(df_summary_mb) <- c("EUR", "AFR", "AMR", "EAS", "SAS")
df_summary_mb[["EUR"]] <- pop_summary_MB(1:200, het_dir, df_rr_1kgp_x_mb, "EUR")
df_summary_mb[["AFR"]] <- pop_summary_MB(201:400, het_dir, df_rr_1kgp_x_mb, "AFR")
df_summary_mb[["AMR"]] <- pop_summary_MB(401:600, het_dir, df_rr_1kgp_x_mb, "AMR")
df_summary_mb[["EAS"]] <- pop_summary_MB(601:800, het_dir, df_rr_1kgp_x_mb, "EAS")
df_summary_mb[["SAS"]] <- pop_summary_MB(801:1000, het_dir, df_rr_1kgp_x_mb, "SAS")

# Combine all df_summary dataframes for a final comprehensive analysis
df_summary_mb_combined <- bind_rows(df_summary_mb[["EUR"]] %>% mutate(population = "EUR"),
                                 df_summary_mb[["AFR"]] %>% mutate(population = "AFR"),
                                 df_summary_mb[["AMR"]] %>% mutate(population = "AMR"),
                                 df_summary_mb[["EAS"]] %>% mutate(population = "EAS"),
                                 df_summary_mb[["SAS"]] %>% mutate(population = "SAS"))

# RR: enrichment in decile 10
compute_enrichment <- function(id, base_dir, df_rr_1kgp_x){
    df_het <- load_het_pos(id, base_dir)
    df_het_rr <- df_het %>%
        left_join(df_rr_1kgp_x %>% select(start, cM_MB), by = join_by(closest(pos >= start))) %>%
        rename(rr_1kgp = cM_MB) %>%
        mutate(rr_1kgp_decile = ntile(rr_1kgp, 10))
    df_enrich <- df_het_rr %>%
        group_by(rr_1kgp_decile) %>%
        summarize(total_hets = n(),
                  beagle_switches = sum(beagle_switch),
                  eagle_switches = sum(eagle_switch),
                  shapeit_switches = sum(shapeit_switch),
                  beagle_flips = sum(beagle_flip),
                  eagle_flips = sum(eagle_flip),
                  shapeit_flips = sum(shapeit_flip)) %>%
        mutate(id = id) %>%
        ungroup()

    beagle_switch <- df_enrich$beagle_switches / sum(df_enrich$beagle_switches)
    eagle_switch <- df_enrich$eagle_switches / sum(df_enrich$eagle_switches)
    shapeit_switch <- df_enrich$shapeit_switches / sum(df_enrich$shapeit_switches)

    beagle_flip <- df_enrich$beagle_flips / sum(df_enrich$beagle_flips)
    eagle_flip <- df_enrich$eagle_flips / sum(df_enrich$eagle_flips)
    shapeit_flip <- df_enrich$shapeit_flips / sum(df_enrich$shapeit_flips)

    data.frame(id = rep(id,10),
               rr_decile = 1:10,
               beagle_switch_decile = beagle_switch,
               eagle_switch_decile = eagle_switch,
               shapeit_switch_decile = shapeit_switch,
               beagle_flip_decile = beagle_flip,
               eagle_flip_decile = eagle_flip,
               shapeit_flip_decile = shapeit_flip)
}

compute_enrichment_tiles <- function(id, base_dir, df_rr_1kgp_x, tiles = 10){
    df_het <- load_het_pos(id, base_dir)
    df_het_rr <- df_het %>%
        left_join(df_rr_1kgp_x %>% select(start, cM_MB), by = join_by(closest(pos >= start))) %>%
        rename(rr_1kgp = cM_MB) %>%
        mutate(rr_1kgp_decile = ntile(rr_1kgp, tiles))
    df_enrich <- df_het_rr %>%
        group_by(rr_1kgp_decile) %>%
        summarize(total_hets = n(),
                  beagle_switches = sum(beagle_switch),
                  eagle_switches = sum(eagle_switch),
                  shapeit_switches = sum(shapeit_switch),
                  beagle_flips = sum(beagle_flip),
                  eagle_flips = sum(eagle_flip),
                  shapeit_flips = sum(shapeit_flip)) %>%
        mutate(id = id) %>%
        ungroup()

    beagle_switch <- df_enrich$beagle_switches / sum(df_enrich$beagle_switches)
    eagle_switch <- df_enrich$eagle_switches / sum(df_enrich$eagle_switches)
    shapeit_switch <- df_enrich$shapeit_switches / sum(df_enrich$shapeit_switches)

    beagle_flip <- df_enrich$beagle_flips / sum(df_enrich$beagle_flips)
    eagle_flip <- df_enrich$eagle_flips / sum(df_enrich$eagle_flips)
    shapeit_flip <- df_enrich$shapeit_flips / sum(df_enrich$shapeit_flips)

    data.frame(id = rep(id,tiles),
               rr_decile = 1:tiles,
               beagle_switch_decile = beagle_switch,
               eagle_switch_decile = eagle_switch,
               shapeit_switch_decile = shapeit_switch,
               beagle_flip_decile = beagle_flip,
               eagle_flip_decile = eagle_flip,
               shapeit_flip_decile = shapeit_flip)
}

pop_enrichment <- function(ids, base_dir, df_rr_1kgp_x, pop_name, tiles = 10){
    res_list <- lapply(ids, compute_enrichment_tiles, base_dir = base_dir, df_rr_1kgp_x = df_rr_1kgp_x, tiles = tiles)
    df_enrich <- bind_rows(res_list) %>%
        mutate(population = pop_name)
    df_enrich
}

df_enrich <- vector("list", 5)
names(df_enrich) <- c("EUR", "AFR", "AMR", "EAS", "SAS")

df_enrich[["EUR"]] <- pop_enrichment(1:200, het_dir, df_rr_1kgp_x, "EUR")
df_enrich[["AFR"]] <- pop_enrichment(201:400, het_dir, df_rr_1kgp_x, "AFR")
df_enrich[["AMR"]] <- pop_enrichment(401:600, het_dir, df_rr_1kgp_x, "AMR")
df_enrich[["EAS"]] <- pop_enrichment(601:800, het_dir, df_rr_1kgp_x, "EAS")
df_enrich[["SAS"]] <- pop_enrichment(801:1000, het_dir, df_rr_1kgp_x, "SAS")

df_enrich_combined <- bind_rows(df_enrich[["EUR"]] %>% mutate(population = "EUR"), 
    df_enrich[["AFR"]] %>% mutate(population = "AFR"),
    df_enrich[["AMR"]] %>% mutate(population = "AMR"),
    df_enrich[["EAS"]] %>% mutate(population = "EAS"),
    df_enrich[["SAS"]] %>% mutate(population = "SAS"))



df_enrich_3 <- vector("list", 5)
names(df_enrich_3) <- c("EUR", "AFR", "AMR", "EAS", "SAS")

df_enrich_3[["EUR"]] <- pop_enrichment(1:200, het_dir, df_rr_1kgp_x, "EUR", tiles = 3)
df_enrich_3[["AFR"]] <- pop_enrichment(201:400, het_dir, df_rr_1kgp_x, "AFR", tiles = 3)
df_enrich_3[["AMR"]] <- pop_enrichment(401:600, het_dir, df_rr_1kgp_x, "AMR", tiles = 3)
df_enrich_3[["EAS"]] <- pop_enrichment(601:800, het_dir, df_rr_1kgp_x, "EAS", tiles = 3)
df_enrich_3[["SAS"]] <- pop_enrichment(801:1000, het_dir, df_rr_1kgp_x, "SAS", tiles = 3)

df_enrich_3_combined <- bind_rows(df_enrich_3[["EUR"]] %>% mutate(population = "EUR"), 
    df_enrich_3[["AFR"]] %>% mutate(population = "AFR"),
    df_enrich_3[["AMR"]] %>% mutate(population = "AMR"),
    df_enrich_3[["EAS"]] %>% mutate(population = "EAS"),
    df_enrich_3[["SAS"]] %>% mutate(population = "SAS"))


## PROBAND RESULTS
df_proband <- load_proband_errors()
df_proband_info <- get_1kgp_proband_info()

df_proband <- df_proband %>%
    left_join(df_proband_info, by = c("sample" = "id2"))

# translate names in df_proband to be easier to use
# n_switch_b -> n_switch_beagle, etc
df_proband <- df_proband %>%
    rename(n_switch_beagle = n_switch_b,
           n_switch_eagle = n_switch_e,
           n_switch_shapeit = n_switch_s,
           n_flip_beagle = n_flip_b,
           n_flip_eagle = n_flip_e,
           n_flip_shapeit = n_flip_s,
           n_switch_cpg_beagle = n_switch_cpg_b,
           n_switch_cpg_eagle = n_switch_cpg_e,
           n_switch_cpg_shapeit = n_switch_cpg_s,
           n_flip_cpg_beagle = n_flip_cpg_b,
           n_flip_cpg_eagle = n_flip_cpg_e,
           n_flip_cpg_shapeit = n_flip_cpg_s)

df_proband_summary <- df_proband %>%
    mutate(beagle_switch_rate = n_switch_beagle / n_het,
           eagle_switch_rate = n_switch_eagle / n_het,
           shapeit_switch_rate = n_switch_shapeit / n_het,
           beagle_flip_rate = n_flip_beagle / n_het,
           eagle_flip_rate = n_flip_eagle / n_het,
           shapeit_flip_rate = n_flip_shapeit / n_het,
           beagle_error_rate = (n_switch_beagle + n_flip_beagle) / n_het,
           eagle_error_rate = (n_switch_eagle + n_flip_eagle) / n_het,
           shapeit_error_rate = (n_switch_shapeit + n_flip_shapeit) / n_het) %>%
    group_by(chrom) %>%
    summarize(mean_beagle_switch = mean(beagle_switch_rate),
              mean_eagle_switch = mean(eagle_switch_rate),
              mean_shapeit_switch = mean(shapeit_switch_rate),
              mean_beagle_flip = mean(beagle_flip_rate),
              mean_eagle_flip = mean(eagle_flip_rate),
              mean_shapeit_flip = mean(shapeit_flip_rate),
              mean_beagle_error = mean(beagle_error_rate),
              mean_eagle_error = mean(eagle_error_rate),
              mean_shapeit_error = mean(shapeit_error_rate)) 

# Get average switch and flip rates from chromosome X
df_proband_summary <- df_sd_errors %>%
    mutate(beagle_switch_rate = n_other_beagle / n_hets,
           eagle_switch_rate = n_other_eagle / n_hets,
           shapeit_switch_rate = n_other_shapeit / n_hets,
           beagle_flip_rate = n_flip_beagle / n_hets,
           eagle_flip_rate = n_flip_eagle / n_hets,
           shapeit_flip_rate = n_flip_shapeit / n_hets,
           beagle_error_rate = (n_other_beagle + n_flip_beagle) / n_hets,
           eagle_error_rate = (n_other_eagle + n_flip_eagle) / n_hets,
           shapeit_error_rate = (n_other_shapeit + n_flip_shapeit) / n_hets) %>%
    summarize(mean_beagle_switch = mean(beagle_switch_rate),
              mean_eagle_switch = mean(eagle_switch_rate),
              mean_shapeit_switch = mean(shapeit_switch_rate),
              mean_beagle_flip = mean(beagle_flip_rate),
              mean_eagle_flip = mean(eagle_flip_rate),
              mean_shapeit_flip = mean(shapeit_flip_rate),
              mean_beagle_error = mean(beagle_error_rate),
              mean_eagle_error = mean(eagle_error_rate),
              mean_shapeit_error = mean(shapeit_error_rate)) %>%
    mutate(chrom = 23) %>%
    select(chrom, everything()) %>%
    bind_rows(df_proband_summary) %>%
    arrange(chrom)

df_proband_summary_pop <- df_proband %>%
    mutate(beagle_switch_rate = n_switch_beagle / n_het,
           eagle_switch_rate = n_switch_eagle / n_het,
           shapeit_switch_rate = n_switch_shapeit / n_het,
           beagle_flip_rate = n_flip_beagle / n_het,
           eagle_flip_rate = n_flip_eagle / n_het,
           shapeit_flip_rate = n_flip_shapeit / n_het,
           beagle_error_rate = (n_switch_beagle + n_flip_beagle) / n_het,
           eagle_error_rate = (n_switch_eagle + n_flip_eagle) / n_het,
           shapeit_error_rate = (n_switch_shapeit + n_flip_shapeit) / n_het) %>%
    group_by(chrom, SUPER) %>%
    summarize(mean_beagle_switch = mean(beagle_switch_rate),
              mean_eagle_switch = mean(eagle_switch_rate),
              mean_shapeit_switch = mean(shapeit_switch_rate),
              mean_beagle_flip = mean(beagle_flip_rate),
              mean_eagle_flip = mean(eagle_flip_rate),
              mean_shapeit_flip = mean(shapeit_flip_rate),
              mean_beagle_error = mean(beagle_error_rate),
              mean_eagle_error = mean(eagle_error_rate),
              mean_shapeit_error = mean(shapeit_error_rate))

# Get average switch and flip rates from chromosome X
df_proband_summary_pop <- df_sd_errors %>%
    mutate(beagle_switch_rate = n_other_beagle / n_hets,
           eagle_switch_rate = n_other_eagle / n_hets,
           shapeit_switch_rate = n_other_shapeit / n_hets,
           beagle_flip_rate = n_flip_beagle / n_hets,
           eagle_flip_rate = n_flip_eagle / n_hets,
           shapeit_flip_rate = n_flip_shapeit / n_hets,
           beagle_error_rate = (n_other_beagle + n_flip_beagle) / n_hets,
           eagle_error_rate = (n_other_eagle + n_flip_eagle) / n_hets,
           shapeit_error_rate = (n_other_shapeit + n_flip_shapeit) / n_hets) %>%
    group_by(pop) %>%
    summarize(mean_beagle_switch = mean(beagle_switch_rate),
              mean_eagle_switch = mean(eagle_switch_rate),
              mean_shapeit_switch = mean(shapeit_switch_rate),
              mean_beagle_flip = mean(beagle_flip_rate),
              mean_eagle_flip = mean(eagle_flip_rate),
              mean_shapeit_flip = mean(shapeit_flip_rate),
              mean_beagle_error = mean(beagle_error_rate),
              mean_eagle_error = mean(eagle_error_rate),
              mean_shapeit_error = mean(shapeit_error_rate)) %>%
    mutate(chrom = 23) %>%
    select(chrom, everything()) %>%
    rename(SUPER = pop) %>%
    bind_rows(df_proband_summary_pop) %>%
    arrange(chrom, SUPER)

df_all <- df_proband %>%
    select(chrom, sample, n_het, n_switch_beagle, n_switch_eagle, n_switch_shapeit, n_flip_beagle, n_flip_eagle, n_flip_shapeit,
           n_het_cpg, n_switch_cpg_beagle, n_switch_cpg_eagle, n_switch_cpg_shapeit, n_flip_cpg_beagle, n_flip_cpg_eagle, n_flip_cpg_shapeit, SUPER) %>%
    rename(pair_id = sample,
           pop = SUPER) %>%
    bind_rows(df_sd_errors %>%
        mutate(chrom = 23) %>%
        select(chrom, pair_id, n_hets, n_other_beagle, n_other_eagle, n_other_shapeit, n_flip_beagle, n_flip_eagle, n_flip_shapeit,
            n_het_cpg, n_other_cpg_beagle, n_other_cpg_eagle, n_other_cpg_shapeit, n_flip_cpg_beagle, n_flip_cpg_eagle, n_flip_cpg_shapeit, pop) %>%
        rename(n_het = n_hets,
               n_switch_beagle = n_other_beagle,
               n_switch_eagle = n_other_eagle,
               n_switch_shapeit = n_other_shapeit,
               n_switch_cpg_beagle = n_other_cpg_beagle,
               n_switch_cpg_eagle = n_other_cpg_eagle,
               n_switch_cpg_shapeit = n_other_cpg_shapeit)) %>%
    arrange(chrom, pair_id)

output_dir <- "output"
df_maf_props <- vector("list", 23)
for (i in 1:23) {
    if(i == 23){
        chr_str <- "X"
    } else {
        chr_str <- as.character(i)
    }

    df_maf_props[[i]] <- read.csv(file.path(output_dir, "autosome_summaries", paste0("het_maf_props_chr", chr_str, ".csv")))
    
    if(i == 23){
        df_maf_props[[i]] <- df_maf_props[[i]] %>%
            rename(SUPER = pop)
    }

    df_maf_props[[i]]$chrom <- i
}

df_maf_props_all <- bind_rows(df_maf_props)

df_maf_props_long <- df_maf_props_all %>%
    pivot_longer(cols = starts_with("prop"), names_to = "maf_category", values_to = "proportion")

df_error_maf_props <- vector("list", 23)
for (i in 1:23) {
    if(i == 23){
        chr_str <- "X"
    } else {
        chr_str <- as.character(i)
    }

    df_error_maf_props[[i]] <- read.csv(file.path(output_dir, "autosome_summaries", paste0("error_maf_props_chr", chr_str, ".csv")))

    if(i == 23){
        df_error_maf_props[[i]] <- df_error_maf_props[[i]] %>%
            rename(SUPER = pop)
    }

    df_error_maf_props[[i]]$chrom <- i
}

df_error_maf_props_all <- bind_rows(df_error_maf_props)

df_tmp <- df_error_maf_props_all %>% select(id, method, SUPER, chrom) %>%
    left_join(df_maf_props_all, by = c("id", "SUPER", "chrom"))
df_tmp$error_type <- "none"
df_tmp %>% select(names(df_error_maf_props_all)) %>% head()

df_error_maf_props_all <- bind_rows(df_error_maf_props_all, {df_tmp %>% select(names(df_error_maf_props_all))})
df_error_maf_props_all <- df_error_maf_props_all %>%
    arrange(chrom, id, method, error_type)

# remove duplicates
df_error_maf_props_all <- df_error_maf_props_all %>%
    distinct() %>%
    arrange(chrom, id, method, error_type)

df_sd_counts <- df_sd_errors %>% 
    select(pair_id, n_hets, n_other_beagle, n_other_eagle, n_other_shapeit, n_flip_beagle, n_flip_eagle, n_flip_shapeit) %>%
    mutate(beagle_total = n_other_beagle + n_flip_beagle,
           eagle_total = n_other_eagle + n_flip_eagle,
           shapeit_total = n_other_shapeit + n_flip_shapeit) %>%
    rename(beagle_switch = n_other_beagle,
           eagle_switch = n_other_eagle,
           shapeit_switch = n_other_shapeit,
           beagle_flip = n_flip_beagle,
           eagle_flip = n_flip_eagle,
           shapeit_flip = n_flip_shapeit) %>%
    mutate(beagle_none = n_hets,
           eagle_none = n_hets,
           shapeit_none = n_hets) %>%
    select(pair_id, beagle_switch, eagle_switch, shapeit_switch, beagle_flip, eagle_flip, shapeit_flip, beagle_none, eagle_none, shapeit_none) %>%
    pivot_longer(cols = -pair_id, names_to = "Metric", values_to = "Count") %>%
    separate(Metric, into = c("method", "error_type"), sep = "_") %>%
    rename(id = pair_id)

df_maf_or <- df_error_maf_props_all %>%
    left_join(df_sd_counts, by = c("id", "method", "error_type")) %>%
    mutate(n_rare = ceiling(Count * prop_rare), n_nonrare = ceiling(Count * (1 - prop_rare))) 

df_maf_or_tab <- df_maf_or %>%
    group_by(chrom, method, error_type) %>%
    summarize(n_rare = sum(n_rare), n_nonrare = sum(n_nonrare))

df_chrom_or <- data.frame(chrom = numeric(), 
                            method = character(), 
                            error_type = character(), 
                            OR = numeric(), 
                            lower_CI = numeric(), 
                            upper_CI = numeric())

for(i in 1:23){
    for(m in c("beagle", "eagle", "shapeit")){
        for(et in c("switch", "flip")){
            df_tmp <- df_maf_or_tab %>% filter(chrom == i, method == m, (error_type == et | error_type =="none"))
            a <- df_tmp[df_tmp$error_type == et,]$n_rare
            c <- df_tmp[df_tmp$error_type == et,]$n_nonrare
            b <- df_tmp[df_tmp$error_type == "none",]$n_rare - a
            d <- df_tmp[df_tmp$error_type == "none",]$n_nonrare - c
            or <- (a * d) / (b * c)
            se <- sqrt(1/a + 1/b + 1/c + 1/d)
            upper_ci <- exp(log(or) + 1.96 * se)
            lower_ci <- exp(log(or) - 1.96 * se)
            
            df_chrom_or <- rbind(df_chrom_or, data.frame(chrom = i, 
                                            method = m, 
                                            error_type = et, 
                                            OR = or, 
                                            lower_CI = lower_ci, 
                                            upper_CI = upper_ci))
        }
    }
}

df_mean_hets <- df_proband %>%
    group_by(chrom) %>%
    summarize(mean_hets = mean(n_het)) %>%
    arrange(chrom) %>% 
    bind_rows(data.frame(chrom = 23, mean_hets = mean(df_sd_errors$n_hets))) %>%
    arrange(chrom)

df_sizes <- data.frame(chrom = 1:23,
                       size = c(248956422, 242193529, 198295559,
                                190214555, 181538259, 170805979,
                                159345973, 145138636, 138394717,
                                133797422, 135086622, 133275309,
                                114364328, 107043718, 101991189,
                                90338345, 83257441, 80373285,
                                58617616, 64444167, 46709983,
                                50818468,156040895))
df_mean_hets <- df_mean_hets %>%
    left_join(df_sizes, by = "chrom") %>%
    mutate(hets_per_mb = mean_hets / (size / 1e6))
