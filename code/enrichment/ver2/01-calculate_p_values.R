library(tidyverse)
library(infer)

# Setup ====

setwd("~/MyDrive/Projects/hemisphere_fingerprinting/code/enrichment/ver2")
select <- dplyr::select

source("../00-enrichment_functions.R")

networks0 <- read_csv(file = paste0("../../../data/ColeAnticevicNetPartition/",
                                    "all_parcels_to_networks.csv"),
                      show_col_types = FALSE)

nets <- networks0 %>%
  mutate(
    # Use LH network assignment, and combine Visual networks 1 and 2
    network = if_else(L == "Visual2", "Visual", L),
    net_short = recode_values(
      network,
      "Auditory" ~ "AudN",
      "CinguloOpercular" ~ "CON",
      "Default" ~ "DMN",
      "DorsalAttention" ~ "DAN",
      "Frontoparietal" ~ "FPN",
      "Language" ~ "LN",
      "OrbitoAffective" ~ "OAN",
      "PosteriorMultimodal" ~ "pMN",
      "Somatomotor" ~ "SMN",
      "VentralMultimodal" ~ "vMN",
      "Visual" ~ "VisN"
    )
  ) %>%
  rename(
    roi = label2
  ) %>%
  select(roi, network, net_short)

nets_ordered <- nets %>%
  arrange(net_short, roi) %>%
  mutate(
    order = row_number(),
  ) %>%
  group_by(network) %>%
  mutate(
    order_in_net = row_number()
  )

write_rds(nets_ordered, "nets_ordered.rds")

# For plotting
nets_squares <- nets_ordered %>%
  filter(
    order_in_net == 1 | order_in_net == max(order_in_net)
  ) %>%
  mutate(
    startend = if_else(order_in_net == 1, "start", "end")
  ) %>%
  pivot_wider(id_cols = c(network, net_short), names_from = startend,
              values_from = roi) %>%
  mutate(
    # Replace 1 with 0 so it doesn't overlap the first ROI
    start_order = match(start, nets_ordered$roi),
    end_order = match(end, nets_ordered$roi)
  )

write_rds(nets_squares, "nets_squares.rds")


## Read in bootstrapping ====

n <- 10000
bs_rds <- str_glue("bs_n-{n}.rds")

if (!file.exists(bs_rds)) {

  # Load the data from the ZIP file, which is not optimally compressed and 
  # move it to an R compressed file, which is more compressed and faster for
  # R to read.

  bs_file <- str_glue("../../modeling_new/07-bootstrapping/bs_results/",
                      "data-hc.null_shuffle-hemi_n-{n}_bsscalings.zip")

  bs <- read_csv(bs_file, show_col_types = FALSE) %>%
    select(feature, bs, scaling)

  qs2::qs_save(bs, bs_rds, compress_level = 9)
    
} else {

  bs <- qs2::qs_read(bs_rds, nthreads = 10)

}

# Results ====

true_model <- read_csv(str_glue("../../modeling_new/04-dim_reduce/all_in/",
                                "data-hemiconnectome_k-16110_clf-lda_outcome-hemi_scalings.csv"),
                       show_col_types = FALSE) %>%
  rename(
    scaling1 = LD1
  ) %>%
  mutate(
    feature = bs$feature[1:nrow(.)]
  )


## 1-class =====

test_1class <- bs %>%
  group_by(feature) %>%
  nest() %>%
  left_join(true_model, join_by(feature)) %>%
  mutate(

    p = map2_dbl(data, scaling1,
                  ~get_p_value(tibble(scaling1 = .x$scaling), .y,
                               direction = "two_sided")[[1]],
                 .progress = TRUE),

  )

table(test_1class$p == 0)

test_1class_ps <- test_1class %>%
  mutate(
    log_p = log10(p) %>%
      replace(., is.infinite(.), -log10(n))
  ) %>%
  select(-data)

ggplot(test_1class_ps, aes(x = -log_p)) +
  geom_histogram()

write_rds(test_1class_ps, "hemisphere_model_ps.rds")
  