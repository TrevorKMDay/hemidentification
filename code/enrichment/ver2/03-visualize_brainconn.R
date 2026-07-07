library(tidyverse)
library(brainconn)

setwd("~/MyDrive/Projects/hemisphere_fingerprinting/code/enrichment/ver2/")

networks0 <- read_csv(file = paste0("~/MyDrive/Projects/",
                                    "hemisphere_fingerprinting/data/",
                                    "ColeAnticevicNetPartition/",
                                    "all_parcels_to_networks.csv"),
                      show_col_types = FALSE)

networks_LR <- bind_rows(networks0, networks0) %>%
  mutate(
    index = row_number(),
    label = if_else(index < 180, str_glue("L_{label2}"), str_glue("R_{label2}"))
  ) %>%
  rename(
    L_network = L,
    R_network = R
  )

# Centers of gravity for all 180 
cogs1 <- read_table(paste0("~/Projects/glasser/mmp1.0_mniprojections/",
                            "MMP_in_MNI_corr/coords_vox.txt"),
                    col_names = c("index", "X", "Y", "Z", "foo"),
                    show_col_types = FALSE) %>%
  select(-foo) %>%
  mutate(
    index = as.numeric(index)
  ) %>%
  left_join(networks_LR, by = join_by(index)) %>%
  mutate(
    network = if_else(index <= 180, L_network, R_network)
  ) %>%
  select(-ends_with("_network"))

# For some reason, R_V8 is broken
for (i in c("X", "Y", "Z")) {
  cogs1[cogs1$label == "R_V8", i] <- cogs1[cogs1$label == "L_V8", i]
}

cogs1$X[cogs1$label == "R_V8"] <- -1 * cogs1$X[cogs1$label == "R_V8"]

glasser360 <- cogs1 %>%
  mutate(
    across(c(X, Y, Z), as.integer)
  ) %>%
  rename(
    ROI.Name = label,
    x.mni = X,
    y.mni = Y,
    z.mni = Z 
  ) %>%
  select(index, ROI.Name, everything())

glasser360_v2 <- glasser360 %>%
  mutate(
    network = replace_values(network, 
      "Visual2" ~ "Visual"
    )
  )

check_atlas(glasser360)

# Included connections =====


kept <- read_tsv("enrichment_nodes_to_keep.tsv", show_col_types = FALSE) %>%
  mutate(
    node = str_glue("L_{node}")
  ) %>%
  left_join(
    networks_LR, 
    by = join_by(node == label)
  ) 

edges <- read_tsv("enrichment_result.edge", col_names = kept$node,
                  show_col_types = FALSE) %>%
  add_column(ROI1 = kept$node, .before = 1) %>%
  pivot_longer(-ROI1, names_to = "ROI2") %>%
  mutate(
    index1 = map_int(ROI1, ~networks_LR$index[networks_LR$label == .x]),
    index2 = map_int(ROI2, ~networks_LR$index[networks_LR$label == .x])
  )

create_full_matrix <- expand_grid(index1 = 1:360, index2 = 1:360) %>%
  left_join(edges)

full_matrix <- create_full_matrix %>%
  select(-starts_with("ROI")) %>% 
  mutate(
    value = abs(replace_na(value, 0)) %>%
      if_else(. < .10, 0, .)
  ) %>%
  pivot_wider(names_from = index2) %>%
  column_to_rownames("index1") %>%
  as.matrix()

brainconn(atlas = glasser360_v2, conmat = full_matrix,
          node.color = "network", view = "ortho", 
          edge.color.weighted = TRUE,
          labels = TRUE) 

# Both hemis ====

strengths <- read_csv("connection_strengths.csv", show_col_types = FALSE) %>%
  select(ROI1, ROI2, stronger_hemi) %>%
  bind_rows(
    rename(., ROI1 = ROI2, ROI2 = ROI1)
  )

edges_LR <- read_tsv("enrichment_result.edge", col_names = kept$node,
                     show_col_types = FALSE) %>%
  add_column(ROI1 = kept$node, .before = 1) %>%
  pivot_longer(-ROI1, names_to = "ROI2") %>%
  mutate(
    across(c(ROI1, ROI2), ~str_remove(.x, "L_"))
  ) %>%
  left_join(strengths, by = join_by(ROI1, ROI2)) %>%
  mutate(

    stronger_hemi = replace_na(stronger_hemi, "LH"),
    ROI1 = if_else(stronger_hemi == "LH", str_glue("L_{ROI1}"), 
                    str_glue("R_{ROI1}")),
    ROI2 = if_else(stronger_hemi == "LH", str_glue("L_{ROI2}"), 
                    str_glue("R_{ROI2}"))

  ) %>%
  mutate(
    index1 = map_int(ROI1, ~networks_LR$index[networks_LR$label == .x]),
    index2 = map_int(ROI2, ~networks_LR$index[networks_LR$label == .x])
  )

edges_LR_full <- expand_grid(index1 = 1:360, index2 = 1:360) %>%
  left_join(edges_LR)

edges_LR_fullmat <- edges_LR_full %>%
  select(-starts_with("ROI"), -stronger_hemi) %>% 
  mutate(
    value = abs(replace_na(value, 0)) %>%
      if_else(. < .10, 0, .)
  ) %>%
  pivot_wider(names_from = index2) %>%
  column_to_rownames("index1") %>%
  as.matrix()

brainconn(atlas = glasser360_v2, conmat = edges_LR_fullmat,
          node.color = "network", view = "ortho", 
          edge.width = 2, edge.color.weighted = TRUE,
          labels = TRUE) 
