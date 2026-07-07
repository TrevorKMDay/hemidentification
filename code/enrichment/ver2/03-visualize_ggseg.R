## GG seg

# install.packages("ggsegGlasser", repos = "https://ggsegverse.r-universe.dev")
library(ggseg)
library(ggsegGlasser)

kept2 <- kept %>%
  mutate(
    # region = str_remove(node, "^[LR]_"),
    # hemi = if_else(str_detect(region, "^L_"), "left", "right"),
    label = if_else(str_detect(node, "^L_"), "lh", "rh") %>%
      paste0(., "_", node, "_ROI")
  ) %>%
  filter(
    # degree > 1
  )


ggplot() +
  geom_brain(atlas = glasser(),
              data = kept2, 
              hemi = "left", view = c("lateral", "medial"),
              aes(fill = degree),
              show.legend = TRUE,
             position = position_brain(hemi ~ view)) +
  scale_fill_viridis(limits = c(1, NA)) +
  theme_void()

ggplot() +
  geom_brain(atlas = glasser(),
              data = kept2, 
              aes(fill = degree),
              show.legend = TRUE,
             position = position_brain(hemi ~ view)) +
  scale_fill_viridis(limits = c(1, NA)) +
  theme_void()
