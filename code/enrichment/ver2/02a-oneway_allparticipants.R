library(tidyverse)
library(patchwork)
library(viridis)

# Setup ====

setwd("~/MyDrive/Projects/hemisphere_fingerprinting/code/enrichment/ver2")

# Load necessary functions
source("../00-enrichment_functions.R")

# Load the previously calculated p-values
# This takes awhile, so only re-run script 01 when needed to update this
test_1class_ps <- read_rds("hemisphere_model_ps.rds") %>%
  mutate(
    feature = str_remove(feature, "cx_")
  ) 

# Read in network information, also from script 01
nets_ordered <- read_rds("nets_ordered.rds")

nets_squares <- read_rds("nets_squares.rds") %>%
  mutate(
    start_order = start_order - 0.5,
    end_order = end_order + 0.5
  )

nets_order <- select(nets_ordered, roi, order)

## Features p < .001 ====

# Get the most important features with p values < .001 and < .01 for info/
# exploratory purposes

high_value_p001 <- test_1class_ps %>%
  filter(
    p < .001
  ) %>%
  separate_wider_delim(feature, "_", names = c("ROI1", "ROI2"))

high_value_nodes_p001 <- tibble(rois = c(high_value_p001$ROI1,
                                         high_value_p001$ROI2)) %>%
  group_by(rois) %>%
  summarize(
    n = n()
  ) %>%
  arrange(desc(n))

length(unique(high_value_nodes_p001$rois))

## Features p < .01 ====

high_value_p01 <- test_1class_ps %>%
  filter(
    p <= .01
  ) %>%
  separate_wider_delim(feature, "_", names = c("ROI1", "ROI2"))

n_hv_nodes_p01 <- length(unique(high_value_nodes_p001$rois))

high_value_nodes_p01 <- tibble(rois = c(high_value_p01$ROI1,
                                        high_value_p01$ROI2)) %>%
  group_by(rois) %>%
  summarize(
    n = n()
  ) %>%
  mutate(
    p = round(n / n_hv_nodes_p01, 3)
  ) %>%
  arrange(desc(n))

# Visualize the distriution of p values (there should be 16,110)
ggplot(test_1class_ps, aes(x = -1 * log_p)) +
  geom_histogram(binwidth = 0.1, boundary = 0) +
  geom_vline(xintercept = -1 * log(c(0.05, 0.01))) +
  theme_bw()

lt_p05 <- sum(test_1class_ps$p < .05)
lt_p01 <- sum(test_1class_ps$p < .01)
lt_p001 <- sum(test_1class_ps$p < .001)

# Visualizations ====

# raw p-value ====

g_input <- test_1class_ps %>%
  select(feature, scaling1, p) %>%
  separate_wider_delim(feature, "_", names = c("ROI1", "ROI2")) %>%
  mutate(
    across(c(ROI1, ROI2), ~factor(.x, levels = nets_ordered$roi))
  ) %>%
  arrange(ROI1, ROI2)

g1 <- graph_to_tibble(g_input, "scaling1") %>%
  mutate(
    ROI1_order = map_int(ROI1, ~ nets_order$order[nets_order$roi == .x]),
    ROI2_order = map_int(ROI2, ~ nets_order$order[nets_order$roi == .x])
  )

# pepper plot ====

p_input <- g_input %>%
  mutate(
    sig = p < .01
  )

pepper <- graph_to_tibble(p_input, "sig") %>%
  mutate(
    ROI1_order = map_int(ROI1, ~ nets_order$order[nets_order$roi == .x]),
    ROI2_order = map_int(ROI2, ~ nets_order$order[nets_order$roi == .x])
  ) %>%
  rename(
    sig = value
  ) %>%
  mutate(
    sig = as.logical(sig)
  )

## Colored plot ====

labels <- c("", nets_squares$net_short[1:6], "", nets_squares$net_short[7:8],
            "", "")

ld1_plot <- ggplot(NULL) +
  geom_tile(
    data = g1,
    aes(x = ROI1_order, y = ROI2_order, fill = value),
    linewidth = 0.2
  ) +
  scale_x_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL) +
  scale_y_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL,
                     trans = "reverse") +
  scale_fill_gradient2(na.value = NA, limits = c(-0.3, 0.3)) +
  geom_rect(
    data = nets_squares,
    aes(xmin = start_order, xmax = end_order,
        ymin = start_order, ymax = end_order,
        color = net_short),
    fill = NA
  ) +
  coord_equal() +
  theme_bw() +
  theme(axis.ticks = NULL, axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  labs(x = "ROI 1", y = "ROI 2", color = "Network", fill = "Scaling",
       title = "(A)") +
  guides(color = guide_legend(ncol = 2))

## Pepper plot =====

pepper_plot <- ggplot(NULL) +
  geom_tile(
    data = pepper,
    aes(x = ROI1_order, y = ROI2_order, fill = sig, alpha = sig),
    linewidth = 0.2
  ) +
  scale_x_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL) +
  scale_y_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL,
                     trans = "reverse") +
  scale_fill_manual(values = c("white", "black"), guide = "none",
                    na.value = "white") +
  geom_rect(
    data = nets_squares,
    aes(xmin = start_order, xmax = end_order,
        ymin = start_order, ymax = end_order,
        color = net_short),
    fill = NA
  ) +
  coord_equal() +
  theme_bw() +
  theme(axis.ticks = NULL, axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "ROI 1", y = NULL, color = "Network", fill = "Sig.",
       alpha = "Sig.",
       title = "(B)")+
  guides(color = guide_legend(ncol = 2), alpha = "none")

ld1_plot + pepper_plot + plot_layout(axis_titles = "collect")

# Which connections matter ====

sa_rank <- read_csv(paste0("https://raw.githubusercontent.com/PennLINC/",
                           "S-A_ArchetypalAxis/refs/heads/main/Glasser360_MMP/",
                           "Sensorimotor_Association_Axis_AverageRanks.csv"),
                    show_col_types = FALSE) %>%
  select(-brains.average.rank)

hc <- qs2::qs_read("../../modeling_new/inputs/hemiconnectome.rds")

# Calculate mean connections strengths to understand which important connections
# are greater in RH or LH
connection_strengths <- hc %>%
  select(sub, hemi, starts_with("cx_")) %>%
  pivot_longer(-c(sub, hemi)) %>%
  pivot_wider(names_from = hemi) %>%
  group_by(name) %>%
  summarize(
    mean_RH = mean(RH),
    mean_LH = mean(LH),
    mean_diff_LHgtRH = mean(LH - RH),
    mean_pct = mean(LH / RH)
  ) %>%
  mutate(
    name = str_remove(name, "^cx_"),
    stronger_hemi = if_else(mean_diff_LHgtRH > 0, "LH", "RH")
  ) %>%
  separate_wider_delim(name, delim = "_", names = c("ROI1", "ROI2"))

write_csv(connection_strengths, "connection_strengths.csv")

important_connections <- pepper %>%
  filter(
    sig
  ) %>%
  left_join(nets_order, by = join_by(ROI1 == roi)) %>%
  left_join(nets_order, by = join_by(ROI2 == roi), suffix = c("1", "2")) %>%
  select(-contains("order")) %>%
  left_join(connection_strengths) %>%
  filter(
    !is.na(mean_diff_LHgtRH)
  ) %>%
  mutate(
    conn = paste(ROI1, ROI2, sep = "_"),
  ) %>%
  left_join(sa_rank, by = join_by(ROI1 == region)) %>%
  left_join(sa_rank, by = join_by(ROI2 == region), suffix = c("1", "2"))

ggplot(important_connections, 
        aes(x = final.rank1, y = mean_diff_LHgtRH, color = stronger_hemi)) +
  geom_point() +
  scale_x_continuous(breaks = important_connections$final.rank1,
                     labels = important_connections$ROI1) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

important_connections2 <- important_connections %>%
  filter(
    network1 %in% c("Default", "Frontoparietal", "Language") &
      network2 %in% c("Default", "Frontoparietal", "Language")
  )

table(c(important_connections2$ROI1, important_connections2$ROI2)) %>%
  sort()

ggplot(important_connections2, aes(y = conn, x = mean_diff_LHgtRH)) +
  geom_point() +
  geom_vline(xintercept = 0, color = "red") +
  facet_grid(rows = vars(network1), cols = vars(network2),
             scales = "free_y") +
  theme_bw()

ggplot(important_connections2, aes(y = conn, x = mean_pct)) +
  geom_point() +
  geom_vline(xintercept = 0, color = "red") +
  facet_grid(rows = vars(network1), cols = vars(network2),
             scales = "free_y") +
  theme_bw()

ggplot(important_connections2, aes(y = conn)) +
  geom_point(aes(x = mean_LH), color = "blue") +
  geom_point(aes(x = mean_RH), color = "red") +
  geom_vline(xintercept = 0, color = "red") +
  facet_grid(rows = vars(network1), cols = vars(network2),
             scales = "free_y") +
  theme_bw()

all_rois <- unique(c(important_connections2$ROI1,
                     important_connections2$ROI2))

ggplot(important_connections2, aes(x = ROI1, y = ROI2,
                                   color = mean_diff_LHgtRH)) +
  geom_point() +
  scale_color_gradient2() +
  scale_y_discrete(limits = rev) +
  facet_grid(rows = vars(network1), cols = vars(network2),
             scales = "free") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Brain Net Viewer ====

## Edges ====

g_input_pLT001 <- g_input %>%
  filter(
    p < .001
  )

bnv1 <- g_input_pLT001 %>%
  select(-p) %>%
  graph_from_data_frame(directed = FALSE)

# Add weights
E(bnv1)$weights <- g_input_pLT001$scaling1

bnv2 <- as_adjacency_matrix(bnv1, attr = "weights", type = "both",
                            sparse = FALSE) %>%
  round(3)

nodes <- tibble(
    node = names(V(bnv1)),
    degree = unname(degree(bnv1))
  )

# edge_names <- tibble(node = names(V(bnv1)))
write_tsv(nodes, "enrichment_nodes_to_keep.tsv")

write_tsv(as_tibble(bnv2), "enrichment_result.edge", col_names = FALSE)

write_tsv(as_tibble(abs(bnv2)), "enrichment_abs_result.edge",
          col_names = FALSE)

# Bootstrap models ====

true_nets <- summarize_tibble_by_net(pepper, nets_ordered) %>%
  mutate(
    prop = replace(prop, prop == 0, NA)
  ) %>%
  remove_tri()

bootstrapped <- bootstrap_pmatrix(pepper, nets_ordered)

bootstrapped1 <- remove_tri(bootstrapped) %>%
  mutate(

    sig = replace(sig, sig == 0, NA),

    prop = replace(prop, prop == 0, NA),

    sig_label = case_when(
      pvalue < .001 ~ "***",
      pvalue < .01 ~ "**",
      pvalue < .05 ~ "*",
      TRUE ~ ""
    ),

    pvalue = replace(pvalue, pvalue == 0, 0.0003)

  )

bootstrapped1$p_fdr <- p.adjust(bootstrapped1$pvalue, method = "fdr")

bootstrapped1 %>%
  filter(
    pvalue < .05
  )

net_plot <- ggplot(bootstrapped1, aes(x = net1, y = net2, fill = prop)) +
  geom_tile() +
  geom_text(aes(label = sig_label)) +
  viridis::scale_fill_viridis(limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, title = "(C)")

# Create publication plot

connection_strengths2 <- connection_strengths %>%
  bind_rows(
    # Reverse names and rebind
    rename(connection_strengths, ROI1 = ROI2, ROI2 = ROI1)
  )

pepper2 <- pepper %>%
  left_join(
    select(connection_strengths2, ROI1, ROI2, stronger_hemi),
    by = join_by(ROI1, ROI2)
  ) %>%
  mutate(
    stronger_hemi = if_else(sig, stronger_hemi, NA)
  )


pepper_plot2 <- ggplot(NULL) +
  geom_tile(
    data = pepper2,
    aes(x = ROI1_order, y = ROI2_order, fill = stronger_hemi),
    linewidth = 0.2
  ) +
  scale_x_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL) +
  scale_y_continuous(labels = labels,
                     breaks = c(1, nets_squares$end_order),
                     minor_breaks = NULL,
                     trans = "reverse") +
  scale_fill_manual(values = c("LH" = "black", "RH" = "red"), 
                    na.value = "transparent") +
  geom_rect(
    data = nets_squares,
    aes(xmin = start_order, xmax = end_order,
        ymin = start_order, ymax = end_order,
        color = net_short),
    fill = NA
  ) +
  coord_equal() +
  theme_bw() +
  theme(axis.ticks = NULL, axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "ROI 1", y = NULL, color = "Network", fill = "Hemi.", title = "(B)")+
  guides(color = guide_legend(ncol = 2), alpha = "none")

pepper_plot2

(ld1_plot + pepper_plot2) + plot_layout(axes = "collect")

net_plot

networks0 <- read_csv(file = paste0("../../../data/ColeAnticevicNetPartition/",
                                    "all_parcels_to_networks.csv"),
                      show_col_types = FALSE) %>%
  select(label2, L) %>%
  rename(
    ROI = label2,
    network = L
  )

connection_ratio <- pepper2 %>%
  mutate(
    net1 = map_chr(ROI1, ~nets_ordered$net_short[nets_ordered$roi == .x]),
    net2 = map_chr(ROI2, ~nets_ordered$net_short[nets_ordered$roi == .x])
  ) %>%
  group_by(net1, net2) %>%
  summarize(
    total_sig = sum(sig, na.rm = TRUE),
    total_LH = sum(stronger_hemi == "LH", na.rm = TRUE),
    total_RH = sum(stronger_hemi == "RH", na.rm = TRUE),
  ) %>%
  mutate(

    pct_LH = total_LH / total_sig,
    pct_LH = replace_values(pct_LH, from = NaN, to = NA),
    pct_LH = if_else(total_sig <= 4, NA, pct_LH),

    pct = if_else(pct_LH >= 0.5, pct_LH, 1 - pct_LH),

    label = if_else(!is.na(pct_LH), 
                    paste0(round(100 * pct), "%\n", 
                           if_else(pct_LH> 0.5, "LH", "RH")), 
                    NA),

    label2 = if_else(
      !is.na(pct_LH),
      if_else(
        total_LH > total_RH,
        str_glue("{total_LH}/{total_sig}\nLH"),
        str_glue("{total_RH}/{total_sig}\nRH")),
      NA_character_
    )

  ) %>%
  filter_out(
    net1 %in% c("OAN", "pMN", "vMN") | net2 %in% c("OAN", "pMN", "vMN")
  )

nets_ordered_kept <- str_subset(nets_squares$net_short, "OAN|[pv]MN", 
                                negate = TRUE)

ggplot(connection_ratio, aes(x = net1, y = net2)) +
  geom_tile(aes(fill = pct_LH)) +
  geom_text(aes(label = label)) +
  scale_x_discrete(limits = nets_ordered_kept) +
  scale_y_discrete(limits = rev(nets_ordered_kept)) +
  scale_fill_gradient2(midpoint = 0.5, mid = "gold",
                       na.value = "transparent") +
  coord_equal() +
  theme_bw()

ggplot(connection_ratio, aes(x = net1, y = net2)) +
  geom_tile(aes(fill = pct_LH)) +
  geom_text(aes(label = label2)) +
  scale_x_discrete(limits = nets_ordered_kept) +
  scale_y_discrete(limits = rev(nets_ordered_kept)) +
  scale_fill_gradient2(midpoint = 0.5, mid = "gold",
                       na.value = "transparent") +
  coord_equal() +
  theme_bw()


# Sensitivity analysis ====

## Excluded networks ====

sens1 <- pepper %>%
  summarize_tibble_by_net(networks = nets_ordered, drop = FALSE) %>%
  mutate(
    prop = replace(prop, prop == 0, NA)
  ) %>%
  remove_tri()

sens1_bs <- bootstrap_pmatrix(pepper, nets = nets_ordered, drop = FALSE) %>%
  remove_tri() %>%
  mutate(

    sig = replace(sig, sig == 0, NA),

    sig_label = case_when(
      pvalue < .001 ~ "***",
      pvalue < .01 ~ "**",
      pvalue < .05 ~ "*",
      TRUE ~ ""
    ),

    pvalue = replace(pvalue, pvalue == 0, 0.0003)
  )

sens1_bs$p_fdr <- p.adjust(sens1_bs$pvalue, method = "fdr")

sens1_bs %>%
  filter(
    pvalue < .05
  )

ggplot(sens1_bs, aes(x = net1, y = net2, fill = sig)) +
  geom_tile() +
  geom_text(aes(label = sig_label)) +
  scale_fill_viridis(limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Sensitivity: All networks")

## Flip-flopped ROIs ====

networks0 <- read_csv(file = paste0("../../../data/ColeAnticevicNetPartition/",
                                    "all_parcels_to_networks.csv"),
                      show_col_types = FALSE)

mismatched_parcels <- networks0 %>%
  filter(
    L != R
  )

sens2 <- pepper %>%
  filter(
    !(ROI1 %in% mismatched_parcels$label2),
    !(ROI2 %in% mismatched_parcels$label2)
  )

sens2_bs <- bootstrap_pmatrix(sens2, nets = nets_ordered) %>%
  remove_tri()

sens2_bs1 <- sens2_bs %>%
  mutate(

    sig = replace(sig, sig == 0, NA),
    prop = replace(prop, prop == 0, NA),
    sig_label = case_when(
      pvalue < .001 ~ "***",
      pvalue < .01 ~ "**",
      pvalue < .05 ~ "*",
      TRUE ~ ""
    ),

    pvalue = replace(pvalue, pvalue == 0, 0.0003)

  )

sens2_bs1$p_fdr <- p.adjust(sens2_bs1$pvalue, method = "fdr")

sens2_bs1 %>%
  filter(
    pvalue < .05
  )

ggplot(sens2_bs1, aes(x = net1, y = net2, fill = prop)) +
  geom_tile() +
  geom_text(aes(label = sig_label)) +
  viridis::scale_fill_viridis() +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Sensitivity: Mismatched ROIs removed")

# Compare edge to diff ====

important_connections3 <- important_connections %>%
  left_join(g_input) %>%
  mutate(
    scaling1_pos = scaling1 > 0
  )

ggplot(important_connections3, aes(x = scaling1, y = mean_diff_LHgtRH,
                                   color = scaling1_pos)) +
  geom_hline(yintercept = 0, color = "red") +
  geom_vline(xintercept = 0, color = "red", linetype = "dotted") +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm") +
  scale_y_continuous(limits = c(-0.5, 0.5),
                     sec.axis = sec_axis(transform = ~.,
                                         breaks = c(-0.5, 0, 0.5),
                                         labels = c("LH < RH", "LH = RH",
                                                    "LH > RH"))) +
  theme_bw() +
  labs(y = "LH - RH") +
  theme(legend.position = "none")

dir.create("plots/", showWarnings = FALSE)
ggsave("plots/LD1_v_diff.png", width = 5, height = 3)
