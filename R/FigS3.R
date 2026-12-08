################################################################################
## FigS3.R  -  Fig. S3: each uninoculated control beside the three inoculated apples of its cell
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. S3; paired comparison tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/FigS3.R")
## Run time: about 1 min
################################################################################

if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

PM <- c(Total = "Total richness", Rare = "Rare richness (Apple-only)", RareGlobal = "Rare richness (Global)", Shannon = "Shannon")
cm <- W |> group_by(cell) |> summarise(across(all_of(names(PM)), mean)) |> arrange(cell)
cc <- C |> arrange(cell)
stopifnot(identical(as.character(cm$cell), as.character(cc$cell)))
signs <- as.matrix(expand.grid(rep(list(c(1, -1)), 12)))        # all 4,096 sign patterns
paired <- map_dfr(names(PM), function(m) {
  dd <- cm[[m]] - cc[[m]]
  tibble(test = PM[[m]], mean_inoculated = mean(cm[[m]]), mean_control = mean(cc[[m]]),
         mean_difference = mean(dd), cells_inoculated_lower = sum(dd < 0),
         P_paired_t = t.test(cm[[m]], cc[[m]], paired = TRUE)$p.value,
         P_sign_flip_exact = mean(abs(signs %*% dd / 12) >= abs(mean(dd)) - 1e-12),
         P_wilcoxon = suppressWarnings(wilcox.test(cm[[m]], cc[[m]], paired = TRUE)$p.value))
})
## PERMANOVA: treatment after cell; rows permuted within cells (blocks), so cell SS is fixed
A  <- bind_rows(W, C) |> arrange(ES_Number, Collection_day, Treatment, Pot_Replicate)
DB <- vegdist(rel_ab(A$SampleID), "bray"); DJ <- vegdist((t(cnt[, A$SampleID]) > 0) * 1, "jaccard", binary = TRUE)
set.seed(11)
pm <- map_dfr(list(`Bray-Curtis` = DB, Jaccard = DJ), .id = "dist", function(D) {
  a <- adonis2(D ~ cell + Treatment, data = A, by = "terms",
               permutations = how(blocks = A$cell, nperm = 9999))
  tibble(F = a["Treatment", "F"], R2 = a["Treatment", "R2"], P_perm = a["Treatment", "Pr(>F)"])
}) |> mutate(test = paste0("PERMANOVA ", dist, ": cell + treatment (perm. within cells)")) |> select(-dist)
tab <- bind_rows(paired, pm)
print(tab, width = Inf)
write_csv(tab, file.path(tab_out, "R1major1_R2major3_paired_vs_control.csv"))
write_csv(bind_rows(W |> mutate(type = "inoculated"), C |> mutate(type = "control", worm = NA)) |>
            select(SampleID, cell, type, worm, Shannon, Total, Rare, RareGlobal),
          file.path(tab_out, "R1major1_R2major3_values_per_apple.csv"))
## Expected: total 178.1 vs 180.8 (t P 0.887, sign-flip 0.890, Wilcoxon 0.970);
##   rare Apple-only 55.4 vs 54.3 (0.929 / 0.931 / 0.233); rare Global 40.0 vs 39.2 (0.940 / 0.955 / 0.224);
##   Shannon 3.28 vs 3.24 (0.783 / 0.780 / 0.850);
##   PERMANOVA Bray R2 0.013, P ~0.50; Jaccard R2 0.016, P ~0.72.

## Fig. S7
long <- bind_rows(W |> mutate(type = "inoculated"), C |> mutate(type = "control")) |>
  select(cell, ES_Number, type, worm, Total, Rare, Shannon) |>
  pivot_longer(c(Total, Rare, Shannon), names_to = "metric") |>
  mutate(metric = factor(metric, c("Total", "Rare", "Shannon"),
                         c("Total richness\n(ASVs)", "Rare richness\n(ASVs)", "Shannon\ndiversity")),
         xpos = as.numeric(cell))
inoc <- long |> filter(type == "inoculated") |> group_by(metric, cell) |> arrange(worm, .by_group = TRUE) |>
  mutate(xj = xpos + c(-0.18, 0, 0.18)) |> ungroup()
ctrl <- long |> filter(type == "control")
mn   <- inoc |> group_by(metric, cell, xpos, ES_Number) |> summarise(value = mean(value), .groups = "drop")
## statistics beside each panel (right of ES3 21D), as in the manuscript version
lab  <- paired |> filter(test %in% c("Total richness", "Rare richness (Apple-only)", "Shannon")) |>
  mutate(metric = factor(levels(long$metric), levels(long$metric)),
         d = c(1, 1, 2),   # decimals: richness 1, Shannon 2
         txt = sprintf("inoculated mean %.*f\ncontrol %.*f\n\npaired across 12 cells\nt test P = %.2f\nsign-flip P = %.2f\nWilcoxon P = %.2f",
                       d, mean_inoculated, d, mean_control, P_paired_t, P_sign_flip_exact, P_wilcoxon))
lab  <- lab |> left_join(long |> group_by(metric) |> summarise(ymid = mean(range(value))), by = "metric")
## legend entries (one key each, in this order): control line, inoculated apple, mean of the inoculated apples
K_CTRL <- "matched control (never inoculated)"
K_APPL <- "inoculated apple (size = log nematodes)"
K_MEAN <- "mean of the three inoculated apples"
pS7 <- ggplot() +
  geom_vline(xintercept = c(4.5, 8.5), colour = "grey85", linewidth = 0.3) +
  geom_segment(data = ctrl, aes(x = xpos - 0.32, xend = xpos + 0.32, y = value, yend = value, linetype = K_CTRL),
               linewidth = 0.8) +
  geom_segment(data = mn, aes(x = xpos - 0.2, xend = xpos + 0.2, y = value, yend = value, colour = ES_Number, alpha = K_MEAN),
               linetype = "22", linewidth = 0.4) +
  geom_point(data = inoc, aes(xj, value, colour = ES_Number, size = log10(worm + 1), shape = K_APPL)) +
  geom_text(data = lab, aes(x = 12.75, y = ymid, label = txt), hjust = 0, vjust = 0.5, size = 2.1,
            lineheight = 0.95, colour = "grey25") +
  facet_wrap(~ metric, ncol = 1, scales = "free_y", strip.position = "left") +
  coord_cartesian(xlim = c(0.6, 12.4), clip = "off") +   # statistics are drawn in the right margin
  scale_x_continuous(breaks = 1:12, labels = sub("_", " ", levels(W$cell))) +
  scale_colour_manual(values = ES_COL, guide = "none") + scale_size_continuous(range = c(0.8, 3.5), guide = "none") +
  scale_linetype_manual(values = setNames("solid", K_CTRL), name = NULL,
                        guide = guide_legend(order = 1, override.aes = list(linewidth = 0.8))) +
  scale_shape_manual(values = setNames(16, K_APPL), name = NULL,
                     guide = guide_legend(order = 2, override.aes = list(size = 2.6, colour = "grey40"))) +
  scale_alpha_manual(values = setNames(1, K_MEAN), name = NULL,
                     guide = guide_legend(order = 3, override.aes = list(colour = "grey35", linetype = "22", linewidth = 0.5))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.06))) +
  labs(x = NULL, y = NULL,   # no title (Fig. S3 in the revision)
       caption = sprintf("PERMANOVA, treatment after cell, labels permuted within cells: Bray-Curtis R² = %.3f, P = %.2f; Jaccard R² = %.3f, P = %.2f",
                         pm$R2[1], pm$P_perm[1], pm$R2[2], pm$P_perm[2])) +
  theme_am(8) + theme(strip.placement = "outside",
                      strip.text.y.left = element_text(face = "plain", angle = 90, hjust = 0.5, vjust = 0.5),   # centred, not bottom-aligned
                      axis.text.x = element_text(angle = 35, hjust = 1),
                      legend.position = "top", legend.justification = "left", legend.box = "horizontal",
                      legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
                      legend.key.width = unit(6, "mm"), legend.spacing.x = unit(1, "mm"),
                      plot.caption = element_text(hjust = 0, size = 6), plot.caption.position = "plot",
                      plot.margin = margin(4, 30, 4, 4, unit = "mm"))   # right margin holds the statistics
save_fig(pS7, "FigS7_controls_vs_matched_apples", 180, 170)
## Manuscript version (Fig. S3; 170 mm, Fig. S6 text sizes) -> output/manuscript_figures
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## rare vs non-rare is in Table S1A, not in this figure
ms_save(pS7, "FigS3", height = 152, keep_caption = TRUE)
