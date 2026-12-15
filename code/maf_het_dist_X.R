library(tidyverse)

load_het_sd <- function(id, base_dir = "/net/snowwhite/home/beckandy/research/phasing_clean/output/switch_errors/het_loc/annotated/"){
    f_name <- paste0(base_dir, "errors_", id, ".csv")
    read_csv(f_name, show_col_types = FALSE)
}
maf_df <- read_tsv(paste0("data/1kgp/chrX_freq.tsv"), col_names = c("chrom", "pos", "maf"))

df_subj <- data.frame(id = 1:1000,
    pop = rep(c("EUR", "AFR", "AMR", "EAS", "SAS"), each = 200))

# lists for results
list_het <- vector(mode = "list", length = 1000)
list_error <- vector(mode = "list", length = 1000)

total_errors <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)
total_switches <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)
total_flips <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)
rare_errors <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)
rare_switches <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)
rare_flips <- list("beagle" = 0, "eagle" = 0, "shapeit" = 0)

for(id in 1:1000){
    print(id)
    df_het <- load_het_sd(id)
    prop_res <- df_het %>%
        select(pos) %>%
        left_join(maf_df, by=c("pos" = "pos")) %>%
        mutate(maf_class = case_when(
            maf < 0.01 ~ "rare",
            maf >= 0.01 & maf < 0.05 ~ "uncommon",
            maf >= 0.05 ~ "common"
        )) %>%
        summarize(prop_rare = mean(maf_class == "rare"),
                prop_uncommon = mean(maf_class == "uncommon"),
                prop_common = mean(maf_class == "common")) %>%
        mutate(id = id) %>% left_join(df_subj %>% select(id, pop), by=c("id" = "id"))

    list_het[[id]] <- prop_res

    prop_error <- df_het %>%
        filter(beagle_switch == 1) %>%
        select(pos) %>%
        left_join(maf_df, by=c("pos" = "pos")) %>%
        mutate(maf_class = case_when(
            maf < 0.01 ~ "rare",
            maf >= 0.01 & maf < 0.05 ~ "uncommon",
            maf >= 0.05 ~ "common"
        )) %>%
        summarize(prop_rare = mean(maf_class == "rare"),
                prop_uncommon = mean(maf_class == "uncommon"),
                prop_common = mean(maf_class == "common")) %>%
        mutate(id = id) %>%
        mutate(method = "beagle", error_type = "switch")
    prop_error <- bind_rows(prop_error,
                            df_het %>%
                                filter(eagle_switch == 1) %>%
                                select(pos) %>%
                                left_join(maf_df, by=c("pos" = "pos")) %>%
                                mutate(maf_class = case_when(
                                    maf < 0.01 ~ "rare",
                                    maf >= 0.01 & maf < 0.05 ~ "uncommon",
                                    maf >= 0.05 ~ "common"
                                )) %>%
                                summarize(prop_rare = mean(maf_class == "rare"),
                                        prop_uncommon = mean(maf_class == "uncommon"),
                                        prop_common = mean(maf_class == "common")) %>%
                                mutate(id = id) %>%
                                mutate(method = "eagle", error_type = "switch"))
    prop_error <- bind_rows(prop_error,
                            df_het %>%
                                filter(shapeit_switch == 1) %>%
                                select(pos) %>%
                                left_join(maf_df, by=c("pos" = "pos")) %>%
                                mutate(maf_class = case_when(
                                    maf < 0.01 ~ "rare",
                                    maf >= 0.01 & maf < 0.05 ~ "uncommon",
                                    maf >= 0.05 ~ "common"
                                )) %>%
                                summarize(prop_rare = mean(maf_class == "rare"),
                                        prop_uncommon = mean(maf_class == "uncommon"),
                                        prop_common = mean(maf_class == "common")) %>%
                                mutate(id = id) %>%
                                mutate(method = "shapeit", error_type = "switch"))
    # flips
    prop_error <- bind_rows(prop_error,
                            df_het %>%
                                filter(beagle_flip == 1) %>%
                                select(pos) %>%
                                left_join(maf_df, by=c("pos" = "pos")) %>%
                                mutate(maf_class = case_when(
                                    maf < 0.01 ~ "rare",
                                    maf >= 0.01 & maf < 0.05 ~ "uncommon",
                                    maf >= 0.05 ~ "common"  
                                )) %>%
                                summarize(prop_rare = mean(maf_class == "rare"),
                                        prop_uncommon = mean(maf_class == "uncommon"),
                                        prop_common = mean(maf_class == "common")) %>%
                                mutate(id = id) %>%
                                mutate(method = "beagle", error_type = "flip"))
    prop_error <- bind_rows(prop_error,
                            df_het %>%
                                filter(eagle_flip == 1) %>%
                                select(pos) %>%
                                left_join(maf_df, by=c("pos" = "pos")) %>%
                                mutate(maf_class = case_when(
                                    maf < 0.01 ~ "rare",
                                    maf >= 0.01 & maf < 0.05 ~ "uncommon",
                                    maf >= 0.05 ~ "common"
                                )) %>%
                                summarize(prop_rare = mean(maf_class == "rare"),
                                        prop_uncommon = mean(maf_class == "uncommon"),
                                        prop_common = mean(maf_class == "common")) %>%
                                mutate(id = id) %>%
                                mutate(method = "eagle", error_type = "flip"))
    prop_error <- bind_rows(prop_error,
                            df_het %>%
                                filter(shapeit_flip == 1) %>%
                                select(pos) %>%
                                left_join(maf_df, by=c("pos" = "pos")) %>%
                                mutate(maf_class = case_when(
                                    maf < 0.01 ~ "rare",
                                    maf >= 0.01 & maf < 0.05 ~ "uncommon",
                                    maf >= 0.05 ~ "common"
                                )) %>%
                                summarize(prop_rare = mean(maf_class == "rare"),
                                        prop_uncommon = mean(maf_class == "uncommon"),
                                        prop_common = mean(maf_class == "common")) %>%
                                mutate(id = id) %>%
                                mutate(method = "shapeit", error_type = "flip"))
    prop_error <- left_join(prop_error, df_subj %>% select(id, pop), by=c("id" = "id"))

    df_het <- df_het %>%
        left_join(maf_df, by=c("pos" = "pos")) %>%
        mutate(maf_class = case_when(
            maf < 0.01 ~ "rare",
            maf >= 0.01 & maf < 0.05 ~ "uncommon",
            maf >= 0.05 ~ "common"
        ))

    total_errors["beagle"] <- total_errors[["beagle"]] + sum(df_het$beagle_switch) + sum(df_het$beagle_flip)
    total_errors["eagle"] <- total_errors[["eagle"]] + sum(df_het$eagle_switch) + sum(df_het$eagle_flip)
    total_errors["shapeit"] <- total_errors[["shapeit"]] + sum(df_het$shapeit_switch) + sum(df_het$shapeit_flip)
    total_switches["beagle"] <- total_switches[["beagle"]] + sum(df_het$beagle_switch)
    total_switches["eagle"] <- total_switches[["eagle"]] + sum(df_het$eagle_switch)
    total_switches["shapeit"] <- total_switches[["shapeit"]] + sum(df_het$shapeit_switch)
    total_flips["beagle"] <- total_flips[["beagle"]] + sum(df_het$beagle_flip)
    total_flips["eagle"] <- total_flips[["eagle"]] + sum(df_het$eagle_flip)
    total_flips["shapeit"] <- total_flips[["shapeit"]] + sum(df_het$shapeit_flip)
    rare_errors["beagle"] <- rare_errors[["beagle"]] + sum(df_het$beagle_switch[df_het$maf < 0.01]) + sum(df_het$beagle_flip[df_het$maf < 0.01])
    rare_errors["eagle"] <- rare_errors[["eagle"]] + sum(df_het$eagle_switch[df_het$maf < 0.01]) + sum(df_het$eagle_flip[df_het$maf < 0.01])
    rare_errors["shapeit"] <- rare_errors[["shapeit"]] + sum(df_het$shapeit_switch[df_het$maf < 0.01]) + sum(df_het$shapeit_flip[df_het$maf < 0.01])
    rare_switches["beagle"] <- rare_switches[["beagle"]] + sum(df_het$beagle_switch[df_het$maf < 0.01])
    rare_switches["eagle"] <- rare_switches[["eagle"]] + sum(df_het$eagle_switch[df_het$maf < 0.01])
    rare_switches["shapeit"] <- rare_switches[["shapeit"]] + sum(df_het$shapeit_switch[df_het$maf < 0.01])
    rare_flips["beagle"] <- rare_flips[["beagle"]] + sum(df_het$beagle_flip[df_het$maf < 0.01])
    rare_flips["eagle"] <- rare_flips[["eagle"]] + sum(df_het$eagle_flip[df_het$maf < 0.01])
    rare_flips["shapeit"] <- rare_flips[["shapeit"]] + sum(df_het$shapeit_flip[df_het$maf < 0.01])
 
    list_error[[id]] <- prop_error
}

df_het_res <- bind_rows(list_het)
df_error_res <- bind_rows(list_error)
write_csv(df_het_res, "output/autosome_summaries/het_maf_props_chrX.csv")
write_csv(df_error_res, "output/autosome_summaries/error_maf_props_chrX.csv")
