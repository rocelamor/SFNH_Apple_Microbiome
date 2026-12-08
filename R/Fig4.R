################################################################################
## Fig4.R  -  Fig. 4: community dispersion and nematode abundance
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. 4 A-E; dispersion tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/Fig4.R")
## Run time: 5-10 min (Raup-Crick null model, permutations)
################################################################################

if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)

d   <- load_am_data()
W   <- d$W; AP <- d$apple
wid <- W$SampleID

## =============================================================================
## 1. Distances among the 48 apple samples
## =============================================================================
rel_ap <- t(sweep(d$cnt[, AP$SampleID], 2, colSums(d$cnt[, AP$SampleID]), "/"))
D_bc <- as.matrix(vegdist(rel_ap, "bray"))
D_j  <- as.matrix(vegdist((rel_ap > 0) * 1, "jaccard", binary = TRUE))
## Raup-Crick (Chase et al. 2011): species pool = the 48 apple samples, occurrence-weighted
## null model ("r1"), 999 simulations. vegan returns 0-1 (0.5 = as similar as chance).
set.seed(11)
D_rc <- as.matrix(raupcrick((rel_ap > 0) * 1, null = "r1", nsimul = 999))

## Mean distance to the other two apples of the same cell (used for Raup-Crick, for which
## a centroid is not defined)
mean_pair <- function(D) sapply(seq_len(nrow(W)), function(i)
  mean(D[wid[i], wid[W$cell == W$cell[i] & wid != wid[i]]]))
pot <- W |>
  select(SampleID, ES_Number, Collection_day, cell, worm, x) |>
  mutate(Bray_to_centroid    = betadisper(as.dist(D_bc[wid, wid]), W$cell, type = "centroid")$distances,
         Jaccard_to_centroid = betadisper(as.dist(D_j[wid, wid]),  W$cell, type = "centroid")$distances,
         RaupCrick_mean_pair = mean_pair(D_rc))
write_csv(pot, file.path(tab_out, "Fig4_pot_level_dispersion.csv"))
RESP <- c("Bray-Curtis" = "Bray_to_centroid", "Jaccard" = "Jaccard_to_centroid", "Raup-Crick" = "RaupCrick_mean_pair")

## =============================================================================
## 2. Within cells (A, E): ranks centred within cell, nematodes permuted within cells
## =============================================================================
within_tab <- map_dfr(names(RESP), function(m) {
  v  <- pot[[RESP[[m]]]]
  pr <- perm_within_p(center_within(v, pot$cell), pot$x, pot$cell, nperm = 9999, seed = 17,
                      stat = function(yy, xx) cor(yy, center_within(xx, pot$cell)))
  tibble(level = "within", metric = m, r = pr[["r"]], P = pr[["P"]])
})

## =============================================================================
## 3. Between cells (B, E): cell mean dispersion vs cell median nematodes (n = 12)
## =============================================================================
cellD <- pot |> group_by(cell, ES_Number, Collection_day) |>
  summarise(med = median(worm), across(all_of(unname(RESP)), mean), .groups = "drop")
between_tab <- map_dfr(names(RESP), function(m) {
  s <- cor.test(cellD$med, cellD[[RESP[[m]]]], method = "spearman", exact = FALSE)
  tibble(level = "between", metric = m, r = unname(s$estimate), P = s$p.value)
})
famE <- bind_rows(within_tab, between_tab) |> mutate(q_BH = p.adjust(P, "BH"))
print(famE)
## Expected: Bray-Curtis within r +0.50 (P ~0.009, q ~0.026), between rho +0.78 (P 0.003, q ~0.017);
##           Jaccard and Raup-Crick: all q > 0.6
write_csv(famE, file.path(tab_out, "Fig4E_dispersion_tests_BH.csv"))
bW <- filter(famE, level == "within",  metric == "Bray-Curtis")
bB <- filter(famE, level == "between", metric == "Bray-Curtis")

## Between cells, adjusted for setup + day (df 12 - 2 - 5 = 5)
adjB <- partial_spearman_df(cellD$Bray_to_centroid, cellD$med, ~ ES_Number + Collection_day, cellD)
## Expected: rho +0.95, P ~0.001

## =============================================================================
## 4. Mundlak LMM for the 3 dispersion metrics (BH across metrics, per component)
## not shown in Fig. 4 or reported in the paper (no reviewer asked for it); kept only as a table for reference
## =============================================================================
potM <- pot |> group_by(cell) |> mutate(x_between = mean(x), x_within = x - x_between) |> ungroup()
lmm <- map_dfr(names(RESP), function(m) {
  potM$y <- potM[[RESP[[m]]]]
  ## REML with Satterthwaite df (lmerTest): about 10 df between cells, 23 within
  co <- summary(lmerTest::lmer(y ~ x_between + x_within + (1 | cell), data = potM, REML = TRUE))$coefficients
  tibble(metric = m,
         between_per10x = co["x_between", "Estimate"] * log(10), between_df = co["x_between", "df"], between_P = co["x_between", "Pr(>|t|)"],
         within_per10x  = co["x_within", "Estimate"] * log(10),  within_df  = co["x_within", "df"],  within_P  = co["x_within", "Pr(>|t|)"])
}) |> mutate(between_q = p.adjust(between_P, "BH"), within_q = p.adjust(within_P, "BH"))
print(lmm, width = Inf)
## Expected (Bray-Curtis; Satterthwaite df): between +0.071 per 10-fold (P 0.002, q 0.006); within +0.034 (P 0.031, q 0.094)
write_csv(lmm, file.path(tab_out, "Fig4_Mundlak_LMM_dispersion.csv"))
lb <- filter(lmm, metric == "Bray-Curtis")

## =============================================================================
## 5. Leave-one-out (C)
## =============================================================================
## Leave one cell out (between-cell Spearman)
loc <- map_dfr(seq_len(nrow(cellD)), function(i) {
  s <- cor.test(cellD$med[-i], cellD$Bray_to_centroid[-i], method = "spearman", exact = FALSE)
  tibble(dropped = as.character(cellD$cell[i]), rho = unname(s$estimate), P = s$p.value)
})
## Leave one apple out: dispersion recomputed without that apple
dctr <- function(D, g) {          # distance to group centroid from a distance matrix (= betadisper)
  out <- numeric(length(g))
  for (gg in unique(g)) {
    i <- which(g == gg); d2 <- D[i, i, drop = FALSE]^2; n <- length(i)
    out[i] <- sqrt(pmax(rowMeans(d2) - sum(d2) / (2 * n^2), 0))
  }
  out
}
Dw <- D_bc[wid, wid]
lopo <- map_dfr(seq_len(nrow(W)), function(j) {
  keep <- seq_len(nrow(W)) != j
  g <- droplevels(W$cell[keep]); xk <- W$x[keep]
  y <- dctr(Dw[keep, keep], g)
  cd <- tibble(cell = g, y = y, worm = W$worm[keep]) |> group_by(cell) |>
    summarise(disp = mean(y), med = median(worm), .groups = "drop")
  s  <- cor.test(cd$med, cd$disp, method = "spearman", exact = FALSE)
  pw <- perm_within_p(center_within(y, g), xk, g, nperm = 1999, seed = 17 + j,
                      stat = function(yy, xx) cor(yy, center_within(xx, g)))
  tibble(dropped = wid[j], between_rho = unname(s$estimate), between_P = s$p.value,
         within_r = pw[["r"]], within_P = pw[["P"]])
})
cat(sprintf("Leave one cell out: %d/12 P < 0.05 | leave one apple out: between %d/36, within %d/36\n",
            sum(loc$P < 0.05), sum(lopo$between_P < 0.05), sum(lopo$within_P < 0.05)))
## Expected: 12/12; between 33/36 (dropping L4, J4 or M2 weakens it); within 36/36
write_csv(loc,  file.path(tab_out, "Fig4C_leave_one_cell_out.csv"))
write_csv(lopo, file.path(tab_out, "Fig4C_leave_one_apple_out.csv"))

## =============================================================================
## 6. Residual dispersion (D)
##   PCoA of the 36 inoculated apples; the first k axes are regressed on setup + day +
##   nematodes; dispersion is recomputed from the residuals (mean distance to cell-mates).
##   This removes a shift of the whole community that goes with nematode abundance, so what
##   remains is scatter. The permutation shuffles nematodes within cells and repeats the
##   residualisation each time.
## =============================================================================
pc   <- cmdscale(as.dist(Dw), k = 15, eig = TRUE)
pos  <- pc$eig[pc$eig > 0]
Xcov <- model.matrix(~ ES_Number + Collection_day, W)
resid_disp <- function(S, xvec) {
  Dr <- as.matrix(dist(qr.resid(qr(cbind(Xcov, xvec)), S)))
  sapply(seq_len(nrow(W)), function(i) mean(Dr[i, W$cell == W$cell[i] & seq_len(nrow(W)) != i]))
}
stat_r <- function(S, xvec) cor(center_within(resid_disp(S, xvec), W$cell), center_within(xvec, W$cell))
set.seed(17)
sens <- map_dfr(c(2, 3, 4, 5, 6, 8, 10, 15), function(k) {
  S <- pc$points[, 1:k, drop = FALSE]; r <- stat_r(S, W$x)
  NP <- if (k == 6) 9999 else 4999   # main analysis (6 axes): 9,999 permutations as in the Methods; other axis numbers 4,999 (Table S1C)
  pb <- replicate(NP, stat_r(S, shuffle_within(W$x, W$cell)))
  tibble(n_axes = k, cum_var_pct = 100 * sum(pc$eig[1:k]) / sum(pos), r = r,
         P = (sum(abs(pb) >= abs(r) - 1e-12) + 1) / (NP + 1))
})
print(sens)
## Expected: 6 axes (77% of variation) r = +0.58, P ~0.004; P < 0.01 with 5-15 axes, > 0.05 with 2-4
write_csv(sens, file.path(tab_out, "Fig4D_residual_dispersion_axes.csv"))
s6   <- filter(sens, n_axes == 6)
okax <- sens$n_axes[sens$P < 0.01]
resD <- tibble(ES_Number = W$ES_Number, xc = center_within(W$x, W$cell),
               yc = center_within(resid_disp(pc$points[, 1:6], W$x), W$cell))

## =============================================================================
## Figure
## =============================================================================
th <- th_main + theme(legend.position = "none")
lx <- scale_x_log10(labels = scales::label_math(10^.x, format = log10))
## 5 Dec 2026: no panel titles; statistics sit inside each panel, top-left, with headroom so they clear the data
stat_txt <- function(lab) annotate("text", x = -Inf, y = Inf, hjust = -0.03, vjust = 1.15, label = lab,
                                   size = 1.9, colour = "grey25", lineheight = 0.95)
headroom <- scale_y_continuous(expand = expansion(mult = c(0.05, 0.28)))
## log-scale panels (A, B): x = -Inf is lost on a log10 axis, so the note starts at the first tick (10^0)
stat_txt_log <- function(lab) annotate("text", x = 1, y = Inf, hjust = 0, vjust = 1.15, label = lab,
                                       size = 1.9, colour = "grey25", lineheight = 0.95)

pA <- ggplot(pot, aes(worm + 1, Bray_to_centroid)) +
  geom_line(aes(group = cell), colour = "grey82", linewidth = 0.3, data = arrange(pot, cell, worm)) +
  geom_point(aes(colour = ES_Number), size = 1.4) + scale_colour_manual(values = ES_COL) + lx + th +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.36))) +   # a little more headroom for the three-line note
  stat_txt_log(sprintf("rank r = %+.2f\npermutation %s\n%s",   # three short lines: one long line was cut at the panel edge   # LMM values removed from the panel
                   bW$r, fp(bW$P), fq(bW$q_BH))) +
  labs(x = "Nematodes in apple (+1)", y = "Distance to cell centroid")

pB <- ggplot(cellD, aes(med + 1, Bray_to_centroid)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2, colour = "black", linewidth = 0.35) +
  geom_point(aes(colour = ES_Number), size = 2.2) + scale_colour_manual(values = ES_COL, name = NULL) + lx + th +
  theme(legend.position = c(0.14, 0.6), legend.key.size = grid::unit(3, "mm"), legend.text = element_text(size = 6),
        legend.background = element_blank()) +   # left side: at the bottom right it hid the ES2 day-18 cell
  headroom +
  ## setup + day adjusted rho (df 5) removed (5 Dec 2026); still computed and saved in the table
  stat_txt_log(sprintf("\u03c1 = %+.2f, %s\n%s",   # LMM values removed from the panel
                   bB$r, fp(bB$P), fq(bB$q_BH))) +
  labs(x = "Median nematodes per cell (+1)", y = "Mean distance to centroid")

sensC <- bind_rows(tibble(grp = "Cells,\ndrop cell",   v = loc$rho,          P = loc$P,           full = bB$r),
                   tibble(grp = "Cells,\ndrop apple",  v = lopo$between_rho, P = lopo$between_P, full = bB$r),
                   tibble(grp = "Apples,\ndrop apple", v = lopo$within_r,   P = lopo$within_P,  full = bW$r)) |>   # labels as in the manuscript version
  mutate(grp = factor(grp, levels = unique(grp)), sig = P < 0.05)
cntC <- sensC |> group_by(grp) |> summarise(lab = paste0(sum(sig), "/", n()), full = first(full))
pC <- ggplot(sensC, aes(grp, v)) +
  geom_point(aes(colour = sig), size = 0.9, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_errorbar(data = cntC, aes(y = full, ymin = full, ymax = full), width = 0.6, colour = "#e76f51", linewidth = 0.8) +
  geom_text(data = cntC, aes(y = 0.06, label = lab), size = 2.2, colour = "grey30") +
  scale_colour_manual(values = c(`TRUE` = "#264653", `FALSE` = "#b0b0b0")) +
  scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.2)) + th +
  annotate("text", x = 2, y = 1.13, vjust = 1, size = 1.9, colour = "grey25", lineheight = 0.95,
           label = "orange bar: all data; dark: refit P < 0.05\nnumbers: refits with P < 0.05") +
  labs(x = NULL, y = "Correlation with nematodes\n(leave-one-out refits)") +
  theme(axis.text.x = element_text(size = 6.5, lineheight = 0.9))   # smaller than the other tick labels, so the three labels do not touch

pD <- ggplot(resD, aes(xc, yc)) +
  geom_hline(yintercept = 0, colour = "grey90") + geom_vline(xintercept = 0, colour = "grey90") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2, colour = "black", linewidth = 0.35) +
  geom_point(aes(colour = ES_Number), size = 1.4, position = position_jitter(width = 0.04, height = 0, seed = 1)) +
  scale_colour_manual(values = ES_COL) + headroom + th +
  stat_txt(sprintf("r = %+.2f, permutation %s (6 PCoA axes, %.0f%%)\nP < 0.01 with %d-%d axes",
                   s6$r, fp(s6$P), s6$cum_var_pct, min(okax), max(okax))) +
  labs(x = "Nematode abundance (rank, centred within cell)", y = "Residual dispersion\n(rank, centred within cell)")

datE <- famE |> mutate(metric = factor(metric, levels = rev(names(RESP))),
                       level  = factor(level, levels = c("between", "within"),
                                       labels = c("between cells (rho)", "within cells (rank r)")),
                       fillc  = factor(ifelse(q_BH < 0.05, as.character(level), "ns"),
                                       levels = c("within cells (rank r)", "between cells (rho)", "ns")))
pE <- ggplot(datE, aes(r, metric, group = level)) +
  geom_col(aes(fill = fillc, colour = level), position = position_dodge(0.75), width = 0.7, linewidth = 0.4) +
  geom_text(aes(label = fq(q_BH), hjust = ifelse(r >= 0, -0.15, 1.15)), position = position_dodge(0.75), size = 2) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  ## legend as in the manuscript version: filled within, filled between, and an open key for q >= 0.05
  scale_fill_manual(values = c(`within cells (rank r)` = "#e76f51", `between cells (rho)` = "#264653", ns = "white"),
                    breaks = c("within cells (rank r)", "between cells (rho)", "ns"),
                    labels = c("within cells (rank r)", "between cells (\u03c1)", "open: q \u2265 0.05"), name = NULL, drop = FALSE,
                    guide = guide_legend(override.aes = list(colour = c("#e76f51", "#264653", "grey30")))) +
  scale_colour_manual(values = c(`between cells (rho)` = "#264653", `within cells (rank r)` = "#e76f51"), guide = "none") +
  scale_x_continuous(limits = c(-0.55, 1.2)) + th +
  theme(legend.position = c(0.78, 0.12), legend.key.size = grid::unit(3, "mm"), legend.text = element_text(size = 6)) +
  theme(legend.title = element_text(size = 6)) +
  labs(x = "Correlation with nematode abundance", y = NULL)

fig4 <- ((pA | pB | pC) + plot_layout(widths = c(1, 1, 1.2))) / (pD | pE) + plot_annotation(tag_levels = "A")   # C wider: its y-axis title takes room
save_fig(fig4, "Fig4_MAIN_paper_180mm", 180, 137)

## Manuscript version (Fig4; 170 mm, Fig. S6 text sizes) -> output/manuscript_figures
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
ms_save(fig4, "Fig4", height = 163)
writeLines(capture.output(sessionInfo()), file.path(tab_out, "Fig4_sessionInfo.txt"))
