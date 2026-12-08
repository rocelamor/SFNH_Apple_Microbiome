################################################################################
## FigS4.R  -  Fig. S4: tests for convergence toward a common bacterial composition
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. S4 A-D and their tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_abundance_class.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/FigS4.R")
## Run time: about 10 min (random-vector null, permutations)
################################################################################

## ============================================================================
## Part 1. Distance of each inoculated apple to its cell's own control: tests (Fig. S4A, B)
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

ctrl_of <- C$SampleID[match(W$cell, C$cell)]
RA <- rel_ab(c(W$SampleID, C$SampleID)); PA <- (t(cnt[, c(W$SampleID, C$SampleID)]) > 0) * 1
bc <- function(a, b) sum(abs(a - b)) / sum(a + b)
jc <- function(a, b) 1 - sum(a & b) / sum(a | b)
vals <- tibble(SampleID = W$SampleID, cell = W$cell, worm = W$worm,
               Bray_to_control    = map2_dbl(W$SampleID, ctrl_of, ~ bc(RA[.x, ], RA[.y, ])),
               Jaccard_to_control = map2_dbl(W$SampleID, ctrl_of, ~ jc(PA[.x, ], PA[.y, ])))
res <- map_dfr(c(`Bray-Curtis` = "Bray_to_control", Jaccard = "Jaccard_to_control"), .id = "distance", function(v) {
  a <- partial_spearman_df(vals[[v]], W$x, ~ ES_Number + Collection_day, W)
  b <- partial_spearman_within_perm(vals[[v]], W$x, W$cell, nperm = 9999, seed = 17)
  tibble(rho_setup_day = a[["rho"]], P_setup_day = a[["P"]], rho_within = b[["rho"]], P_within_perm = b[["P_perm"]])
}) |> mutate(q_setup_day = p.adjust(P_setup_day, "BH"), q_within_perm = p.adjust(P_within_perm, "BH"))
print(res, width = Inf)
write_csv(res, file.path(tab_out, "R1major9_distance_to_control.csv")); write_csv(vals, file.path(tab_out, "R1major9_distance_values.csv"))
## Expected: Bray rho -0.272 (P 0.139), within -0.373 (P ~0.13); Jaccard rho -0.186 (P 0.316), within -0.235 (P ~0.30).
## Neither metric increases with nematodes; the presence/absence metric does not either.
invisible(NULL)
})

## ============================================================================
## Part 2. Distance to own control: plotting function for panels A, B (also writes earlier dispersion checks)
## ============================================================================
S4AB <- local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "AM_helpers.R"), local = TRUE)
suppressPackageStartupMessages({ library(patchwork); library(permute) })

d  <- load_am_data()
W  <- d$W; C <- d$C; AP <- d$apple
wid <- W$SampleID

rel_ap <- t(sweep(d$cnt[, AP$SampleID], 2, colSums(d$cnt[, AP$SampleID]), "/"))
D_bc <- as.matrix(vegdist(rel_ap, "bray"))
D_j  <- as.matrix(vegdist((rel_ap > 0) * 1, "jaccard", binary = TRUE))
set.seed(11)
## Raup-Crick: 48 apple samples as species pool, occurrence-weighted null ("r1").
## vegan returns a 0-1 scale; ranks agree.
D_rc <- as.matrix(raupcrick((rel_ap > 0) * 1, null = "r1", nsimul = 999))

mean_pair <- function(D) sapply(seq_len(nrow(W)), function(i) {
  mates <- wid[W$cell == W$cell[i] & wid != wid[i]]
  mean(D[wid[i], mates])
})
ctrl_id <- C$SampleID[match(W$cell, C$cell)]
pot <- W |>
  select(SampleID, ES_Number, Collection_day, cell, worm, x) |>
  mutate(Bray_to_centroid    = betadisper(as.dist(D_bc[wid, wid]), W$cell, type = "centroid")$distances,
         Jaccard_to_centroid = betadisper(as.dist(D_j[wid, wid]),  W$cell, type = "centroid")$distances,
         RaupCrick_mean_pair = mean_pair(D_rc),
         Bray_mean_pair      = mean_pair(D_bc),
         Jaccard_mean_pair   = mean_pair(D_j),
         Bray_to_control     = D_bc[cbind(wid, ctrl_id)],
         Jaccard_to_control  = D_j[cbind(wid, ctrl_id)])
write_csv(pot, file.path(tables_dir, "Fig4_table_pot_level_dispersion.csv"))

## ---- within-cell tests (rank-centred, nematodes permuted within cells) -------
within_test <- function(v) {
  pr <- perm_within_p(center_within(pot[[v]], pot$cell), pot$x, pot$cell, nperm = 9999, seed = 17,
                      stat = function(yy, xx) cor(yy, center_within(xx, pot$cell)))
  a <- partial_spearman_df(pot[[v]], pot$x, ~ ES_Number + Collection_day, pot)
  tibble(response = v, r_within = pr[["r"]], P_within_perm = pr[["P"]],
         rho_ES_day = a[["rho"]], P_ES_day = a[["P"]])
}
pot_tests <- map_dfr(c("Bray_to_centroid", "Jaccard_to_centroid", "RaupCrick_mean_pair",
                       "Bray_mean_pair", "Jaccard_mean_pair", "Bray_to_control", "Jaccard_to_control"), within_test)
print(pot_tests, width = Inf)
## Expected: Bray_to_centroid r +0.50 (P ~0.009); Jaccard_to_centroid -0.21 (P ~0.35);
##   RaupCrick ~+0.1 (n.s.); Bray_to_control rho_ES_day -0.27 (P 0.139); Jaccard_to_control -0.19 (P 0.32)
write_csv(pot_tests, file.path(tables_dir, "Fig4_table_within_cell_tests.csv"))

## ---- between-cell tests (cell means vs median nematodes) ---------------------
cellD <- pot |> group_by(cell, ES_Number, Collection_day) |>
  summarise(median_worms = median(worm), Bray = mean(Bray_to_centroid), Jaccard = mean(Jaccard_to_centroid),
            RaupCrick = mean(RaupCrick_mean_pair), .groups = "drop")
between <- map_dfr(c("Bray", "Jaccard", "RaupCrick"), function(v) {
  s <- cor.test(cellD$median_worms, cellD[[v]], method = "spearman", exact = FALSE)
  loo <- sapply(seq_len(nrow(cellD)), function(i)
    cor.test(cellD$median_worms[-i], cellD[[v]][-i], method = "spearman", exact = FALSE)$p.value)
  tibble(metric = v, rho = unname(s$estimate), P = s$p.value, LOO_P_max = max(loo))
})
print(between)
## Expected: Bray +0.78 (P 0.003; LOO max P 0.014); Jaccard +0.22 (P 0.50); RaupCrick ~+0.1 (n.s.)
write_csv(between, file.path(tables_dir, "Fig4_table_between_cell_tests.csv"))

## ---- Leave-one-pot-out (Reviewer 2 #3, para 3: influential pots) ---------------
## Distance to centroid from a distance matrix (same quantity as betadisper for
## Euclidean-embeddable distances): sqrt(rowMeans(D^2) - sum(D^2) / (2 n^2)).
dctr <- function(D, g) {
  out <- numeric(length(g))
  for (gg in unique(g)) {
    i <- which(g == gg); d2 <- D[i, i, drop = FALSE]^2; n <- length(i)
    out[i] <- sqrt(pmax(rowMeans(d2) - sum(d2) / (2 * n^2), 0))
  }
  out
}
DL <- list("Bray-Curtis" = D_bc[wid, wid], "Jaccard" = D_j[wid, wid], "RaupCrick" = D_rc[wid, wid])
lopo_one <- function(metric, keep) {
  D <- DL[[metric]][keep, keep]; g <- W$cell[keep]; xk <- W$x[keep]
  y <- if (metric == "RaupCrick") sapply(seq_along(g), function(i) mean(D[i, g == g[i] & seq_along(g) != i])) else dctr(D, g)
  cd <- tibble(cell = g, y = y, worm = W$worm[keep]) |> group_by(cell) |>
    summarise(disp = mean(y), med = median(worm), .groups = "drop")
  s <- cor.test(cd$med, cd$disp, method = "spearman", exact = FALSE)
  list(between_rho = unname(s$estimate), between_P = s$p.value,
       within_r = cor(center_within(y, g), center_within(xk, g)), y = y, g = g, xk = xk)
}
set.seed(17)
lopo <- list()
for (metric in names(DL)) for (j in 0:nrow(W)) {
  keep <- rep(TRUE, nrow(W)); if (j > 0) keep[j] <- FALSE
  r <- lopo_one(metric, keep)
  Pw <- NA
  if (metric == "Bray-Curtis" && j > 0) {
    yc <- center_within(r$y, r$g)
    Pw <- perm_within_p(yc, r$xk, r$g, nperm = 1999, seed = 17 + j,
                        stat = function(yy, xx) cor(yy, center_within(xx, r$g)))[["P"]]
  }
  lopo[[length(lopo) + 1]] <- tibble(metric = metric, dropped = if (j == 0) "none" else wid[j],
                                     dropped_cell = if (j == 0) NA_character_ else as.character(W$cell[j]),
                                     between_rho = r$between_rho, between_P = r$between_P,
                                     within_r = r$within_r, within_P_perm = Pw)
}
lopo <- bind_rows(lopo)
print(lopo |> filter(dropped != "none") |> group_by(metric) |>
        summarise(rho_min = min(between_rho), rho_max = max(between_rho), P_max = max(between_P),
                  n_between_sig = sum(between_P < 0.05), r_within_min = min(within_r), r_within_max = max(within_r),
                  n_within_sig = sum(within_P_perm < 0.05, na.rm = TRUE)))
## Expected (Bray-Curtis): between rho 0.43-0.82, significant in 33/36 refits (dropping L4_As -> P 0.16,
##   J4_As -> P 0.066, M2_As -> P 0.054); within r 0.39-0.59, significant in 36/36. Jaccard and Raup-Crick: 0/36.
write_csv(lopo, file.path(tables_dir, "FigS16_table_leave_one_pot_out.csv"))
n_lopo_sig <- sum(lopo$metric == "Bray-Curtis" & lopo$dropped != "none" & lopo$between_P < 0.05)

## ---- PERMDISP and design-based PERMANOVA -------------------------------------
terc  <- cut(rank(W$x, ties.method = "first"), 3, labels = c("low", "mid", "high"))
wrank <- factor(ave(W$x, W$cell, FUN = function(z) rank(z, ties.method = "first")),
                labels = c("lowest", "middle", "highest"))
set.seed(2)
pd_list <- list(); pd_points <- list()
for (dn in c("Bray", "Jaccard")) {
  Dw <- as.dist((if (dn == "Bray") D_bc else D_j)[wid, wid])
  for (gn in c("abundance tertile", "rank within cell")) {
    g  <- if (gn == "abundance tertile") terc else wrank
    bd <- betadisper(Dw, g, type = "centroid")
    pt <- permutest(bd, permutations = 9999)
    pd_list[[length(pd_list) + 1]] <- tibble(distance = dn, grouping = gn, F = pt$tab$F[1], P = pt$tab$`Pr(>F)`[1])
    pd_points[[length(pd_points) + 1]] <- tibble(distance = dn, grouping = gn, group = g, dist = bd$distances)
  }
}
permdisp <- bind_rows(pd_list); print(permdisp)
## Expected: Bray tertile P ~0.15, rank P ~0.48; Jaccard tertile P ~0.12, rank P ~0.12
write_csv(permdisp, file.path(tables_dir, "FigS14_table_PERMDISP.csv"))

set.seed(1)
pm <- list(
  "Bray ~ ES + day + nematodes (free permutations; = submitted Fig S2B)" =
    adonis2(as.dist(D_bc[wid, wid]) ~ ES_Number + Collection_day + x, data = W, by = "margin", permutations = 9999),
  "Bray ~ cell + nematodes (permutations within cell)" =
    adonis2(as.dist(D_bc[wid, wid]) ~ cell + x, data = W, by = "margin", permutations = how(blocks = W$cell, nperm = 9999)),
  "Jaccard ~ cell + nematodes (permutations within cell)" =
    adonis2(as.dist(D_j[wid, wid]) ~ cell + x, data = W, by = "margin", permutations = how(blocks = W$cell, nperm = 9999)),
  "Bray ~ cell + Treatment (all 48 apples; permutations within cell)" =
    adonis2(as.dist(D_bc[AP$SampleID, AP$SampleID]) ~ cell + Treatment, data = AP, by = "margin",
            permutations = how(blocks = AP$cell, nperm = 9999)))
pm_tab <- imap_dfr(pm, function(a, nm) as.data.frame(a) |> rownames_to_column("term") |> mutate(model = nm))
print(pm_tab)
## Expected: nematodes | ES + day R2 0.044 P ~0.007-0.02; | cell: Bray R2 0.024 P ~0.08, Jaccard R2 0.025 P ~0.04;
##   Treatment | cell P ~0.50
write_csv(pm_tab, file.path(tables_dir, "Fig4_table_PERMANOVA_design_based.csv"))

## =============================================================================
## Figures
## =============================================================================
slide_title <- function(label, title, sub)
  plot_annotation(title = paste0(label, "  ", title), subtitle = sub,
                  theme = theme(plot.title = element_text(face = "bold", size = 13),
                                plot.subtitle = element_text(colour = "grey35", size = 10)))
## BH family: 3 dissimilarity metrics x (within, between) = 6 tests (same family as main Fig 4E)
famq <- bind_rows(
  pot_tests |> filter(response %in% c("Bray_to_centroid", "Jaccard_to_centroid", "RaupCrick_mean_pair")) |>
    transmute(key = c(Bray_to_centroid = "Bray", Jaccard_to_centroid = "Jaccard", RaupCrick_mean_pair = "RaupCrick")[response],
              level = "within", P = P_within_perm),
  between |> transmute(key = metric, level = "between", P)) |> mutate(q = p.adjust(P, "BH"))
qof <- function(k, l) famq$q[famq$key == k & famq$level == l]
bc <- pot_tests |> filter(response == "Bray_to_centroid")
bb <- between |> filter(metric == "Bray")

## ---- Fig 4A --------------------------------------------------------------------
pA <- ggplot(pot, aes(worm + 1, Bray_to_centroid)) +
  geom_line(aes(group = cell), colour = "grey82") +
  geom_point(aes(colour = ES_Number), size = 2.8) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_colour_manual(values = ES_COL) +
  labs(x = "Nematodes in apple (+1, log scale)", y = "Bray-Curtis distance of pot\nto its cell centroid",
       title = "A  Each pot (grey lines join the 3 pots of a cell)",
       subtitle = sprintf("within cells: r = %+.2f, restricted permutation P %s, BH %s", bc$r_within, format_p(bc$P_within_perm), format_q(qof("Bray", "within")))) +
  theme_am(11) + theme(legend.position = c(0.08, 0.9))
pB <- ggplot(cellD, aes(median_worms + 1, Bray)) +
  geom_point(aes(colour = ES_Number), size = 3.4) +
  geom_text(aes(label = Collection_day), nudge_x = 0.12, nudge_y = 0.006, size = 3, colour = "grey40") +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_colour_manual(values = ES_COL, guide = "none") +
  labs(x = "Median nematodes per cell (+1)", y = "Mean distance to centroid (cell)",
       title = "B  Between cells (n = 12)",
       subtitle = sprintf("rho = %+.2f, P %s, BH %s\nleave-one-cell-out max P = %.3f; leave-one-pot-out P < 0.05 in %d/36",
                          bb$rho, format_p(bb$P), format_q(qof("Bray", "between")), bb$LOO_P_max, n_lopo_sig)) +
  theme_am(11)
p4A <- (pA | pB) + plot_layout(widths = c(1.35, 1)) +
  slide_title("Fig. 4A", "Community dispersion of individual pots around their cell centroid (Bray-Curtis)",
              "Distance to centroid = multivariate spread of each pot (as in PERMDISP). Within-cell test: ranks centred within cell, nematodes permuted within cells (9,999). Reviewer 1 #8.")
ggsave(file.path(figures_dir, "Fig4A_pot_dispersion_to_centroid.png"), p4A, width = 330, height = 145, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "Fig4A_pot_dispersion_to_centroid.pdf"), p4A, width = 330, height = 145, units = "mm")

## ---- Fig 4C --------------------------------------------------------------------
mlab <- c(Bray = "Bray-Curtis\n(abundance-weighted)", Jaccard = "Jaccard\n(presence/absence)",
          RaupCrick = "Raup-Crick\n(null-model, presence/absence)")
cdat <- bind_rows(
  pot_tests |> filter(response %in% c("Bray_to_centroid", "Jaccard_to_centroid", "RaupCrick_mean_pair")) |>
    transmute(metric = c(Bray_to_centroid = "Bray", Jaccard_to_centroid = "Jaccard", RaupCrick_mean_pair = "RaupCrick")[response],
              panel = "Within cells (pots, n = 36)", value = r_within, P = P_within_perm),
  between |> transmute(metric, panel = "Between cells (n = 12)", value = rho, P)) |>
  mutate(q = p.adjust(P, "BH"),
         metric = factor(mlab[metric], levels = rev(mlab)), sig = q < 0.05,
         lab = sprintf("%+.2f\n%s", value, format_q(q)),
         panel = factor(panel, levels = c("Within cells (pots, n = 36)", "Between cells (n = 12)")))
p4C <- ggplot(cdat, aes(value, metric, fill = sig)) +
  geom_col(width = 0.55) + geom_vline(xintercept = 0, colour = "grey40") +
  geom_text(aes(label = lab, hjust = if_else(value >= 0, -0.1, 1.1)), size = 3.3, lineheight = 0.9) +
  facet_wrap(~ panel) +
  scale_fill_manual(values = c(`TRUE` = "#264653", `FALSE` = "grey60"), guide = "none") +
  coord_cartesian(xlim = c(-0.6, 1.15)) +
  labs(x = "Correlation with nematode abundance", y = NULL) +
  fig_labs("Fig. 4C", "Dispersion depends on the dissimilarity metric",
           "Within cells: rank-centred r, nematodes permuted within cells. Between cells: Spearman rho of cell dispersion vs median nematodes. Dark = BH q < 0.05 across the 6 tests. Reviewer 1 #8, #9.") +
  theme_slide(11)
ggsave(file.path(figures_dir, "Fig4C_dispersion_by_metric.png"), p4C, width = 330, height = 120, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "Fig4C_dispersion_by_metric.pdf"), p4C, width = 330, height = 120, units = "mm")

## ---- Fig S12 (Fig. S4 in the revision) -----------------------------------------
s12 <- pot |> pivot_longer(c(Bray_to_control, Jaccard_to_control), names_to = "response", values_to = "dist") |>
  left_join(pot_tests |> filter(response %in% c("Bray_to_control", "Jaccard_to_control")) |>
              ## BH across the 4 tests shown (2 metrics x ES + day / within cells)
              mutate(q_ES_day = p.adjust(c(P_ES_day, P_within_perm), "BH")[1:2],
                     q_within = p.adjust(c(P_ES_day, P_within_perm), "BH")[3:4]), by = "response") |>
  mutate(metric = if_else(response == "Bray_to_control", "Bray-Curtis", "Jaccard"),
         stat = sprintf("setup + day adjusted rho = %+.2f, %s\nwithin cells r = %+.2f, %s",
                        rho_ES_day, format_q(q_ES_day), r_within, format_q(q_within)))
## no panel titles; statistics inside each panel (top left), one panel per metric
mk12 <- function(m, legend = FALSE) {
  d <- filter(s12, metric == m)
  ggplot(d, aes(worm + 1, dist, colour = ES_Number)) +
    geom_point(size = 1.3) +
    annotate("text", x = 1, y = Inf, hjust = 0, vjust = 1.2, label = d$stat[1], size = 6.5 / .pt, colour = "grey25", lineheight = 0.95) +
    scale_x_log10(labels = scales::label_math(10^.x, format = log10)) + scale_colour_manual(values = ES_COL, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = "Nematodes in apple (+1)", y = paste(m, "distance to the cell's control")) +
    theme_classic(8) + theme(legend.position = if (legend) c(0.92, 0.85) else "none")
}
pS12 <- (mk12("Bray-Curtis") | mk12("Jaccard", legend = TRUE)) + plot_annotation(tag_levels = "A")
ggsave(file.path(figures_dir, "FigS12_distance_to_matched_control.png"), pS12, width = 170, height = 74, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "FigS12_distance_to_matched_control.pdf"), pS12, width = 170, height = 74, units = "mm")
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## panels A and B of the merged Fig. S4; Part 5 assembles the manuscript figure

## ---- Fig S14 -------------------------------------------------------------------
s14 <- bind_rows(pd_points) |> left_join(permdisp |> mutate(q = p.adjust(P, "BH")), by = c("distance", "grouping")) |>
  mutate(panel = sprintf("%s: %s\nPERMDISP F = %.2f, %s", if_else(distance == "Bray", "Bray-Curtis", "Jaccard"),
                         grouping, F, format_q(q)))
pS14 <- ggplot(s14, aes(group, dist)) +
  geom_jitter(width = 0.08, height = 0, colour = "grey45", size = 2) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "#264653", linewidth = 0.4) +
  facet_wrap(~ panel, nrow = 1, scales = "free") +
  labs(x = NULL, y = "Distance to group centroid") +
  fig_labs("Fig. S14", "Formal dispersion test (PERMDISP) by nematode-abundance group",
           "Bars = group means; 9,999 permutations. Reviewer 1 #8.") +
  theme_slide(10)
ggsave(file.path(figures_dir, "FigS14_PERMDISP_abundance_groups.png"), pS14, width = 380, height = 125, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "FigS14_PERMDISP_abundance_groups.pdf"), pS14, width = 380, height = 125, units = "mm")

## ---- Fig S16: leave-one-pot-out ---------------------------------------------------
s16 <- lopo |> filter(dropped != "none") |>
  mutate(sig_between = between_P < 0.05, sig_within = !is.na(within_P_perm) & within_P_perm < 0.05) |>
  pivot_longer(c(between_rho, within_r), names_to = "test", values_to = "value") |>
  mutate(sig = if_else(test == "between_rho", sig_between, sig_within),
         test = recode(test, between_rho = "A  Between cells: Spearman rho (12 cells)",
                       within_r = "B  Within cells: rank-centred r (35 pots)"),
         metric = factor(metric, levels = names(DL)))
full16 <- lopo |> filter(dropped == "none") |>
  pivot_longer(c(between_rho, within_r), names_to = "test", values_to = "value") |>
  mutate(test = recode(test, between_rho = "A  Between cells: Spearman rho (12 cells)",
                       within_r = "B  Within cells: rank-centred r (35 pots)"),
         metric = factor(metric, levels = names(DL)))
pS16 <- ggplot(s16, aes(metric, value)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_jitter(aes(colour = sig), width = 0.12, height = 0, size = 1.9, alpha = 0.85) +
  geom_crossbar(data = full16, aes(ymin = value, ymax = value), width = 0.6, colour = "#e76f51", linewidth = 0.5) +
  facet_wrap(~ test, scales = "free_y") +
  scale_colour_manual(values = c(`TRUE` = "#264653", `FALSE` = "grey65"), labels = c(`TRUE` = "P < 0.05", `FALSE` = "P >= 0.05")) +
  labs(x = NULL, y = "Correlation with nematode abundance") +
  fig_labs("Fig. S16", "Leave-one-pot-out sensitivity of community dispersion (36 refits per metric)",
           "Each point = one pot removed; dispersion recomputed for its cell; orange bar = all 36 pots. Within-cell P from 1,999 restricted permutations (Bray-Curtis). Reviewer 2 #3.") +
  theme_slide(11) + theme(legend.position = "top")
ggsave(file.path(figures_dir, "FigS16_leave_one_pot_out_dispersion.png"), pS16, width = 330, height = 135, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "FigS16_leave_one_pot_out_dispersion.pdf"), pS16, width = 330, height = 135, units = "mm")

writeLines(capture.output(sessionInfo()), file.path(tables_dir, "Fig4A_4C_S12_S14_sessionInfo.txt"))
environment()
})

## ============================================================================
## Part 3. Direction (cosine similarity, C) and destination (fewest vs most nematodes, D)
## ============================================================================
S4CD <- local({
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(patchwork)
})


# ==============================================================================
# 1. PATHS
# ==============================================================================

## Run this script with the working directory set to the repository root
## (open the repo as an RStudio project, or run `Rscript scripts/<name>.R`
## from the repo root). Place the data files in ./data ; outputs are
## written to ./output/Figures and ./output/Tables.
if (!file.exists(file.path("data", "metadata.csv"))) stop("Set the working directory to the repository folder (the one that contains data/ and R/).")
input_dir <- "data"

output_dir <- "output"

figures_dir <- file.path(
  output_dir,
  "Figures"
)

tables_dir <- file.path(
  output_dir,
  "Tables"
)

dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  tables_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 2. READ DATA
# ==============================================================================

meta <- read.csv(
  file.path(
    input_dir,
    "metadata.csv"
  ),
  stringsAsFactors = FALSE
)

cnt <- read.csv(
  file.path(
    input_dir,
    "bac_counts_rarefied14000.csv"
  ),
  row.names = 1,
  check.names = FALSE
) |>
  as.matrix()

storage.mode(cnt) <- "numeric"


# ==============================================================================
# 3. FORMAT METADATA
# ==============================================================================

meta$ES_Number <- factor(
  meta$ES_Number,
  levels = c(
    "ES1",
    "ES2",
    "ES3"
  )
)

meta$Collection_day <- factor(
  meta$Collection_day,
  levels = c(
    "12D",
    "15D",
    "18D",
    "21D"
  )
)

meta$Treatment <- factor(
  meta$Treatment,
  levels = c(
    "Control",
    "Worm"
  )
)


# ==============================================================================
# 4. PREPARE APPLE BACTERIAL DATA
# ==============================================================================

apple_meta <- meta %>%
  filter(
    Compartment == "As",
    SampleID %in% colnames(cnt)
  ) %>%
  arrange(
    match(
      SampleID,
      colnames(cnt)
    )
  )

apple_ids <- apple_meta$SampleID

cnt_apple <- cnt[
  ,
  apple_ids,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(cnt_apple),
    apple_meta$SampleID
  )
)

# Relative abundance (%)
rel_apple <- sweep(
  cnt_apple,
  2,
  colSums(cnt_apple),
  "/"
) * 100

# Bray-Curtis among all 48 apple samples:
# 36 Worm + 12 Control
D_all <- as.matrix(
  vegdist(
    t(rel_apple),
    method = "bray"
  )
)


# ==============================================================================
# 5. WORM AND CONTROL METADATA
# ==============================================================================

W <- apple_meta %>%
  filter(
    Treatment == "Worm"
  ) %>%
  mutate(
    apple_worms = worm,
    worm_log1p = log1p(worm),
    cell = interaction(
      ES_Number,
      Collection_day,
      drop = TRUE
    )
  )

C <- apple_meta %>%
  filter(
    Treatment == "Control"
  ) %>%
  mutate(
    cell = interaction(
      ES_Number,
      Collection_day,
      drop = TRUE
    )
  )

cat(
  "\nApple/Worm samples:",
  nrow(W),
  "\n"
)

cat(
  "Apple/Control samples:",
  nrow(C),
  "\n"
)

cat(
  "ES x collection-day cells:",
  n_distinct(W$cell),
  "\n\n"
)

stopifnot(
  nrow(W) == 36,
  nrow(C) == 12,
  n_distinct(W$cell) == 12
)


# ==============================================================================
# 6. SHARED HELPERS
# ==============================================================================

format_p <- function(p) {
  
  if (p < 0.001) {
    
    "< 0.001"
    
  } else {
    
    paste0(
      "= ",
      sprintf(
        "%.3f",
        p
      )
    )
  }
}


# ==============================================================================
# 7. PUBLICATION THEME
# ==============================================================================

theme_sfnh <- function(
    base_size = 9        # same as Fig. 3: axis titles 9 pt, axis numbers 8 pt
) {
  
  theme_classic(
    base_size = base_size,
    base_family = "sans"
  ) +
    
    theme(
      
      axis.line = element_line(
        colour = "black",
        linewidth = 0.3
      ),
      
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.3
      ),
      
      axis.text = element_text(
        colour = "black",
        size = 8
      ),
      
      legend.position = "none",
      
      plot.title = element_blank(),
      
      plot.subtitle = element_blank(),
      
      plot.margin = margin(
        4,
        6,
        4,
        6
      )
    )
}


################################################################################
################################################################################
#
# AM_FigS5A
# DIRECTIONAL ALIGNMENT OF COMMUNITY DISPLACEMENT
#
################################################################################
################################################################################


# ==============================================================================
# 8. SIX-AXIS PCoA
# ==============================================================================

# Same dimensionality used in the original analysis
K <- 6

pc <- cmdscale(
  as.dist(
    D_all
  ),
  k = K,
  eig = TRUE
)$points


# ==============================================================================
# 9. BUILD CONTROL -> HIGHEST-NEMATODE DISPLACEMENT VECTOR FOR EACH CELL
# ==============================================================================

cells <- W %>%
  distinct(
    ES_Number,
    Collection_day
  )

vecs <- list()

high_pots <- character()

low_pots <- character()

cell_ids <- character()


for (
  i in seq_len(
    nrow(
      cells
    )
  )
) {
  
  es <- cells$ES_Number[i]
  
  day <- cells$Collection_day[i]
  
  
  ctrl <- C$SampleID[
    C$ES_Number == es &
      C$Collection_day == day
  ]
  
  
  cell_worms <- W %>%
    filter(
      ES_Number == es,
      Collection_day == day
    )
  
  
  stopifnot(
    length(ctrl) == 1,
    nrow(cell_worms) == 3
  )
  
  
  high <- cell_worms$SampleID[
    which.max(
      cell_worms$apple_worms
    )
  ]
  
  
  low <- cell_worms$SampleID[
    which.min(
      cell_worms$apple_worms
    )
  ]
  
  
  v <- pc[
    high,
    ,
    drop = TRUE
  ] -
    pc[
      ctrl,
      ,
      drop = TRUE
    ]
  
  
  vector_length <- sqrt(
    sum(
      v^2
    )
  )
  
  stopifnot(
    is.finite(vector_length),
    vector_length > 0
  )
  
  
  v <- v / vector_length
  
  
  this_cell <- paste(
    es,
    day,
    sep = "_"
  )
  
  
  vecs[[this_cell]] <- v
  
  high_pots <- c(
    high_pots,
    high
  )
  
  low_pots <- c(
    low_pots,
    low
  )
  
  cell_ids <- c(
    cell_ids,
    this_cell
  )
}


V <- do.call(
  rbind,
  vecs
)

stopifnot(
  nrow(V) == 12,
  ncol(V) == K
)


# ==============================================================================
# 10. OBSERVED COSINE SIMILARITY
# ==============================================================================

cosmat <- V %*% t(V)

cos_vals <- cosmat[
  upper.tri(
    cosmat
  )
]

obs_mean_cos <- mean(
  cos_vals
)

stopifnot(
  length(cos_vals) == 66
)


# ==============================================================================
# 11. RANDOM-ORIENTATION NULL MODEL
# ==============================================================================

set.seed(1)

null_means <- replicate(
  5000,
  {
    
    rv <- matrix(
      rnorm(
        nrow(V) * K
      ),
      nrow = nrow(V),
      ncol = K
    )
    
    rv <- rv /
      sqrt(
        rowSums(
          rv^2
        )
      )
    
    rc <- rv %*% t(rv)
    
    mean(
      rc[
        upper.tri(
          rc
        )
      ]
    )
  }
)


# 95% interval of the simulated null distribution of mean cosine similarity
null_ci <- quantile(
  null_means,
  probs = c(
    0.025,
    0.975
  ),
  names = FALSE
)

ci_lo <- null_ci[1]

ci_hi <- null_ci[2]


# Two-sided simulation-based P value
P_A <- 2 * min(
  mean(
    null_means <= obs_mean_cos
  ),
  mean(
    null_means >= obs_mean_cos
  )
)

P_A <- min(
  P_A,
  1
)


cat(
  "\n============================================================\n",
  "AM_FigS5A - DIRECTIONAL ALIGNMENT\n",
  "============================================================\n"
)

cat(
  sprintf(
    "Mean cosine similarity = %+.6f\n",
    obs_mean_cos
  )
)

cat(
  sprintf(
    "95%% null interval      = [%+.6f, %+.6f]\n",
    ci_lo,
    ci_hi
  )
)

cat(
  sprintf(
    "Two-sided simulated P  = %.6f\n\n",
    P_A
  )
)


# ==============================================================================
# 12. PANEL A PLOT
# ==============================================================================

cos_df <- tibble(
  cosine = cos_vals
)

label_A <- paste0(          # three short lines so the text stays left of the dashed line
  "Mean cosine = ",
  sprintf("%+.3f", obs_mean_cos),
  "\nP ",
  format_p(P_A),
  "\n95% null CI [",
  sprintf("%.3f", ci_lo),
  ", ",
  sprintf("%.3f", ci_hi),
  "]"
)


AM_FigS5A <- ggplot(
  cos_df,
  aes(
    x = cosine
  )
) +
  
  annotate(
    "rect",
    xmin = ci_lo,
    xmax = ci_hi,
    ymin = -Inf,
    ymax = Inf,
    fill = "lightblue",
    alpha = 0.30
  ) +
  
  geom_histogram(
    bins = 15,
    fill = "grey70",
    colour = "black",
    linewidth = 0.2
  ) +
  
  geom_vline(
    xintercept = obs_mean_cos,
    colour = "red",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  
  annotate(
    "text",
    x = -Inf,                # top-left, clear of the bars and the null-interval band
    y = Inf,
    label = label_A,
    hjust = -0.03,
    vjust = 1.10,
    family = "sans",
    size = 2.0,              # a little smaller, clear of the null band and the dashed line
    colour = "grey25",
    lineheight = 0.95
  ) +
  
  scale_x_continuous(
    limits = c(
      -1,
      1
    ),
    breaks = c(
      -1,
      -0.5,
      0,
      0.5,
      1
    )
  ) +
  
  scale_y_continuous(
    breaks = function(l) seq(0, floor(l[2]), by = 2),   # whole numbers for counts
    expand = expansion(
      mult = c(
        0,
        0.38
      )
    )
  ) +
  
  labs(
    x = "Cosine similarity between displacement vectors",
    y = "Number of cell pairs"
  ) +
  
  theme_sfnh()


AM_FigS5A


################################################################################
################################################################################
#
# AM_FigS5B
# CONVERGENCE OF HIGHEST- VS LOWEST-NEMATODE COMMUNITIES
#
################################################################################
################################################################################


# ==============================================================================
# 13. SELECT HIGHEST AND LOWEST NEMATODE POT WITHIN EACH CELL
# ==============================================================================

W <- W %>%
  mutate(
    rank_in_cell = ave(
      apple_worms,
      cell,
      FUN = function(z) {
        rank(
          z,
          ties.method = "first"
        )
      }
    )
  )


panel_B_selection <- W %>%
  select(
    SampleID,
    ES_Number,
    Collection_day,
    apple_worms,
    cell,
    rank_in_cell
  ) %>%
  filter(
    rank_in_cell %in% c(
      1,
      3
    )
  ) %>%
  mutate(
    Panel_group = if_else(
      rank_in_cell == 3,
      "High",
      "Low"
    )
  ) %>%
  arrange(
    cell,
    Panel_group
  )


panel_B_pairs <- panel_B_selection %>%
  select(
    cell,
    Panel_group,
    SampleID
  ) %>%
  tidyr::pivot_wider(
    names_from = Panel_group,
    values_from = SampleID
  ) %>%
  arrange(
    cell
  )


stopifnot(
  nrow(panel_B_pairs) == 12,
  !any(
    is.na(
      panel_B_pairs$High
    )
  ),
  !any(
    is.na(
      panel_B_pairs$Low
    )
  )
)


hi <- panel_B_pairs$High

lo <- panel_B_pairs$Low


# ==============================================================================
# 14. PAIRWISE BRAY-CURTIS DISTANCES AMONG SELECTED COMMUNITIES
# ==============================================================================

get_pairwise_distances <- function(ids) {
  
  d <- D_all[
    ids,
    ids,
    drop = FALSE
  ]
  
  d[
    upper.tri(
      d
    )
  ]
}


high_dist <- get_pairwise_distances(
  hi
)

low_dist <- get_pairwise_distances(
  lo
)


stopifnot(
  length(hi) == 12,
  length(lo) == 12,
  length(high_dist) == 66,
  length(low_dist) == 66
)


mean_high <- mean(
  high_dist
)

mean_low <- mean(
  low_dist
)

# Negative = highest-nematode communities are more similar
# Positive = highest-nematode communities are more dissimilar
delta_obs <- mean_high - mean_low


# ==============================================================================
# 15. EXACT WITHIN-CELL PERMUTATION TEST
#
# Each of the 12 cells contributes one matched High/Low pair.
# All 2^12 = 4096 possible within-cell label assignments are evaluated.
# ==============================================================================

n_cells <- nrow(
  panel_B_pairs
)

n_exact <- 2^n_cells


swap_matrix <- sapply(
  0:(n_exact - 1),
  function(z) {
    as.logical(
      intToBits(z)[
        seq_len(
          n_cells
        )
      ]
    )
  }
)


perm_delta <- vapply(
  seq_len(
    ncol(
      swap_matrix
    )
  ),
  function(k) {
    
    swap <- swap_matrix[
      ,
      k
    ]
    
    
    perm_hi <- ifelse(
      swap,
      panel_B_pairs$Low,
      panel_B_pairs$High
    )
    
    
    perm_lo <- ifelse(
      swap,
      panel_B_pairs$High,
      panel_B_pairs$Low
    )
    
    
    mean(
      get_pairwise_distances(
        perm_hi
      )
    ) -
      mean(
        get_pairwise_distances(
          perm_lo
        )
      )
  },
  numeric(1)
)


P_B <- mean(
  abs(
    perm_delta
  ) >=
    abs(
      delta_obs
    )
)


cat(
  "\n============================================================\n",
  "AM_FigS5B - EXACT WITHIN-CELL PERMUTATION TEST\n",
  "============================================================\n"
)

cat(
  sprintf(
    "Mean Bray-Curtis, highest-nematode pots = %.6f\n",
    mean_high
  )
)

cat(
  sprintf(
    "Mean Bray-Curtis, lowest-nematode pots  = %.6f\n",
    mean_low
  )
)

cat(
  sprintf(
    "Observed difference (High - Low)       = %+.6f\n",
    delta_obs
  )
)

cat(
  sprintf(
    "Exact permutations                     = %d\n",
    n_exact
  )
)

cat(
  sprintf(
    "Two-sided exact permutation P          = %.6f\n\n",
    P_B
  )
)


# ==============================================================================
# 16. PANEL B PLOT
# ==============================================================================

conv_df <- bind_rows(
  
  tibble(
    group = "High worm",
    distance = high_dist
  ),
  
  tibble(
    group = "Low worm",
    distance = low_dist
  )
) %>%
  
  mutate(
    group = factor(
      group,
      levels = c(
        "Low worm",
        "High worm"
      )
    )
  )


label_B <- paste0(
  "High mean = ",
  sprintf(
    "%.3f",
    mean_high
  ),
  "\nLow mean = ",
  sprintf(
    "%.3f",
    mean_low
  ),
  "\nPermutation P ",
  format_p(
    P_B
  )
)

y_label_B <- max(conv_df$distance, na.rm = TRUE) -
  0.70 * diff(range(conv_df$distance, na.rm = TRUE))

AM_FigS5B <- ggplot(
  conv_df,
  aes(
    x = group,
    y = distance,
    fill = group
  )
) +
  
  geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.35
  ) +
  
  geom_jitter(
    width = 0.10,
    alpha = 0.45,
    size = 0.8
  ) +
  
  scale_fill_manual(
    values = c(
      "Low worm" = "grey80",
      "High worm" = "grey35"
    ),
    guide = "none"
  ) +
  
  annotate(
    "text",
    x = 1.5,                 # above the boxes, clear of the points
    y = Inf,
    label = label_B,
    hjust = 0.5,
    vjust = 1.1,
    family = "sans",
    size = 2.2,
    colour = "grey25",
    lineheight = 0.95
  ) +
  
  scale_x_discrete(
    labels = c(
      "Low worm" = "Apple with fewest\nnematodes per cell",   # abundance wording, apples not pots
      "High worm" = "Apple with most\nnematodes per cell"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.05,
        0.30
      )
    )
  ) +
  
  labs(
    x = NULL,
    y = "Between-cell Bray-Curtis distance"
  ) +
  
  theme_sfnh()


AM_FigS5B


################################################################################
################################################################################
#
# 17. SAVE INDIVIDUAL PANELS FIRST
#
################################################################################
################################################################################


# AM_FigS5A

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5A_Directional_Alignment.pdf"
  ),
  plot = AM_FigS5A,
  width = 150,
  height = 120,
  units = "mm"
)

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5A_Directional_Alignment.png"
  ),
  plot = AM_FigS5A,
  width = 150,
  height = 120,
  units = "mm",
  dpi = 600,
  bg = "white"
)


# AM_FigS5B

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5B_High_vs_Low_Convergence.pdf"
  ),
  plot = AM_FigS5B,
  width = 150,
  height = 120,
  units = "mm"
)

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5B_High_vs_Low_Convergence.png"
  ),
  plot = AM_FigS5B,
  width = 150,
  height = 120,
  units = "mm",
  dpi = 600,
  bg = "white"
)


################################################################################
################################################################################
#
# 18. SAVE TABLES
#
################################################################################
################################################################################


write.csv(
  tibble(
    cosine_similarity = cos_vals
  ),
  file.path(
    tables_dir,
    "AM_FigS5A_Observed_Cosine_Similarities.csv"
  ),
  row.names = FALSE
)

write.csv(
  tibble(
    null_mean_cosine = null_means
  ),
  file.path(
    tables_dir,
    "AM_FigS5A_Random_Vector_Null_Distribution.csv"
  ),
  row.names = FALSE
)

write.csv(
  panel_B_selection,
  file.path(
    tables_dir,
    "AM_FigS5B_Selected_High_Low_Pots.csv"
  ),
  row.names = FALSE
)

write.csv(
  tibble(
    permuted_difference = perm_delta
  ),
  file.path(
    tables_dir,
    "AM_FigS5B_Exact_Within_Cell_Permutation.csv"
  ),
  row.names = FALSE
)


################################################################################
################################################################################
#
# 19. COMBINE AM_FigS5
#
################################################################################
################################################################################


AM_FigS5 <- (
  AM_FigS5A |
    AM_FigS5B
) +
  
  plot_layout(
    widths = c(
      1,
      1
    )
  ) +
  
  plot_annotation(
    tag_levels = "A"
  ) &
  
  theme(
    plot.tag = element_text(
      family = "sans",
      face = "bold",
      size = 11
    )
  )


AM_FigS5


################################################################################
################################################################################
#
# 20. SAVE COMBINED FIGURE
#
################################################################################
################################################################################


ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5.pdf"
  ),
  plot = AM_FigS5,
  width = 170,         # BMC full page width
  height = 80,
  units = "mm"
)

# manuscript files (same size): PDF and 600 dpi TIFF, named by the revision numbering
ggsave(file.path(figures_dir, "FigS4CD_convergence.pdf"), plot = AM_FigS5, width = 170, height = 80, units = "mm")
ggsave(file.path(figures_dir, "FigS4CD_convergence.tiff"), plot = AM_FigS5, width = 170, height = 80, units = "mm",
       dpi = 600, compression = "lzw", bg = "white")

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS5.png"
  ),
  plot = AM_FigS5,
  width = 170,
  height = 80,
  units = "mm",
  dpi = 600,
  bg = "white"
)


################################################################################
################################################################################
#
# 21. SESSION INFORMATION
#
################################################################################
################################################################################


capture.output(
  sessionInfo(),
  file = file.path(
    tables_dir,
    "AM_FigS5_sessionInfo.txt"
  )
)


cat(
  "\n============================================================\n",
  "AM_FigS5 COMPLETE\n",
  "============================================================\n\n"
)

cat(
  "Saved individual panels and combined figure to:\n",
  figures_dir,
  "\n\n"
)

cat(
  "Combined files:\n",
  file.path(
    figures_dir,
    "AM_FigS5.pdf"
  ),
  "\n",
  file.path(
    figures_dir,
    "AM_FigS5.png"
  ),
  "\n"
)
environment()
})

## ============================================================================
## Part 4. ES1 day 18 (no nematodes in any apple): all choices of apples and the cell left out (Fig. S4D legend)
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

DB <- as.matrix(vegdist(rel_ab(W$SampleID), "bray")); DJ <- as.matrix(vegdist((t(cnt[, W$SampleID]) > 0) * 1, "jaccard", binary = TRUE))
cells <- levels(W$cell)
base <- t(sapply(cells, function(cc) {     # as submitted: rank(worm, ties.method = "first")
  g <- W[W$cell == cc, ]; r <- rank(g$worm, ties.method = "first"); c(hi = g$SampleID[r == 3], lo = g$SampleID[r == 1])
}))
s5b <- function(hi, lo, D) {
  md <- function(ids) { d <- D[ids, ids]; mean(d[upper.tri(d)]) }
  obs <- md(hi) - md(lo); n <- length(hi)
  sw <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), n)))
  perm <- apply(sw, 1, function(s) md(ifelse(s, lo, hi)) - md(ifelse(s, hi, lo)))
  c(mean_highest = md(hi), mean_lowest = md(lo), P_exact = mean(abs(perm) >= abs(obs) - 1e-12))
}
g18 <- W$SampleID[W$cell == "ES1_18D"]; z <- which(cells == "ES1_18D")
ch <- expand.grid(hi = g18, lo = g18, stringsAsFactors = FALSE) |> filter(hi != lo)
res <- map_dfr(seq_len(nrow(ch)), function(i) {
  sel <- base; sel[z, ] <- c(ch$hi[i], ch$lo[i])
  sub <- identical(unname(sel[z, ]), unname(base[z, ]))
  map_dfr(list(`Bray-Curtis` = DB, Jaccard = DJ), .id = "distance", function(D)
    as_tibble_row(s5b(sel[, "hi"], sel[, "lo"], D))) |>
    mutate(choice = paste0("ES1 day 18 highest = ", ch$hi[i], ", lowest = ", ch$lo[i], if (sub) "  (submitted figure)" else ""), cells = 12)
})
res <- bind_rows(res, map_dfr(list(`Bray-Curtis` = DB, Jaccard = DJ), .id = "distance", function(D)
  as_tibble_row(s5b(base[-z, "hi"], base[-z, "lo"], D))) |>
    mutate(choice = "ES1 day 18 left out (all three apples had 0 nematodes)", cells = 11))
print(res |> select(choice, distance, cells, mean_highest, mean_lowest, P_exact), n = Inf, width = Inf)
write_csv(res, file.path(tab_out, "R1major11_FigS5B_check.csv"))
## Expected: submitted choice (highest D4, lowest D2): Bray 0.7662 vs 0.7817, P = 0.6099 (= figure).
##   Other choices: Bray 0.760-0.766 vs 0.778-0.784, P 0.44-0.69. Without ES1 day 18: 0.7597 vs 0.7807, P 0.559.
##   The manuscript text (0.762 vs 0.782, P = 0.359) matches none and came from an earlier run.
invisible(NULL)
})

## ============================================================================
## Part 5. Assemble Fig. S4 (A-D)
## ============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
mk12      <- S4AB$mk12        # panels A, B (Part 2)
AM_FigS5A <- S4CD$AM_FigS5A   # panel C (Part 3)
AM_FigS5B <- S4CD$AM_FigS5B   # panel D (Part 3)
source(file.path("R", "helpers", "ms_theme.R"))
figS4 <- (mk12("Bray-Curtis") | mk12("Jaccard", legend = TRUE)) /
         (AM_FigS5A | AM_FigS5B) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11))
ms_save(figS4, "FigS4", height = 150)
