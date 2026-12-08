################################################################################
## Fig5.R  -  Fig. 5: taxa (inoculum composition, genera, families)
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. 5 A-D; genus and family tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/Fig5.R")
## Run time: several minutes (permutations)
################################################################################

if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)

d   <- load_am_data(); W <- d$W; C <- d$C; cnt <- d$cnt
cls <- get_classes(d)

## ---- taxonomy: genus label (falls back to family / order), family label ---------
tax <- read.csv(file.path(input_dir, "bac_taxonomy.csv"), stringsAsFactors = FALSE)
rank_of <- function(s, p) {
  v <- sub(paste0("^.*", p, "__([^;]*).*$"), "\\1", s)
  v[!grepl(paste0(p, "__"), s)] <- ""
  trimws(v)
}
tx <- tibble(ASV_ID = rownames(cnt)) |> left_join(tax, by = "ASV_ID") |>
  mutate(Taxon = coalesce(Taxon, ""),
         o = rank_of(Taxon, "o"), f = rank_of(Taxon, "f"), g = rank_of(Taxon, "g"),
         okf = f != "" & f != "uncultured", okg = g != "" & g != "uncultured",
         genus  = case_when(okg ~ g, okf ~ paste0("f:", f), o != "" & o != "uncultured" ~ paste0("o:", o), TRUE ~ "Unassigned"),
         family = case_when(okf ~ f, o != "" & o != "uncultured" ~ paste0("o:", o), TRUE ~ "Unassigned"))
stopifnot(identical(tx$ASV_ID, rownames(cnt)))

Wm  <- cnt[, W$SampleID]
rel <- sweep(Wm, 2, colSums(Wm), "/") * 100

## ---- B, C: genus tests ------------------------------------------------------------
gcnt <- rowsum(Wm, tx$genus)
gen  <- sweep(gcnt, 2, colSums(Wm), "/") * 100      # from summed counts, so equal counts tie exactly
keep <- rowSums(gen > 0) >= 9 & rownames(gen) != "Unassigned"
gen  <- gen[keep, ]; gcnt <- gcnt[keep, ]
lg   <- log(gcnt + 0.5); clr <- sweep(lg, 2, colMeans(lg))          # CLR sensitivity
gtest <- map_dfr(rownames(gen), function(gn) {
  y  <- gen[gn, ]
  a  <- partial_spearman_df(y, W$x, ~ ES_Number + Collection_day, W)
  w  <- partial_spearman_within_perm(y, W$x, W$cell, nperm = 4999, seed = 17)   # within cells
  cc <- partial_spearman_df(clr[gn, ], W$x, ~ ES_Number + Collection_day, W)
  pe <- sapply(ES_LEVELS, function(e) {
    s <- W$ES_Number == e
    partial_spearman_df(y[s], W$x[s], ~ Collection_day, droplevels(W[s, ]))[["rho"]]
  })
  tibble(genus = gn, prevalence = sum(gcnt[gn, ] > 0), mean_rel_pct = mean(y),
         rho = a[["rho"]], P = a[["P"]], rho_within = w[["rho"]], P_within = w[["P_perm"]],
         rho_clr = cc[["rho"]], P_clr = cc[["P"]],
         rho_ES1 = pe[["ES1"]], rho_ES2 = pe[["ES2"]], rho_ES3 = pe[["ES3"]])
}) |> mutate(q = p.adjust(P, "BH"), q_within = p.adjust(P_within, "BH"), q_clr = p.adjust(P_clr, "BH")) |>
  arrange(rho)
write_csv(gtest, file.path(tab_out, "Fig5B_genus_tests.csv"))
message(sprintf("Genera tested: %d; q < 0.05: %d; within cells q < 0.05: %d; CLR q < 0.05: %d",
                nrow(gtest), sum(gtest$q < 0.05), sum(gtest$q_within < 0.05), sum(gtest$q_clr < 0.05)))
## Expected: 64 genera; 8 with q < 0.05 (Bradyrhizobium, Alicyclobacillus, Ralstonia,
##   Escherichia-Shigella, Pullulanibacillus, Tumebacillus, Rhodococcus, Bacillus);
##   none within cells (permutation; lowest q ~0.12); none after CLR

show <- gtest |> filter(q < 0.05 | mean_rel_pct >= 3) |> arrange(desc(rho)) |>
  mutate(lab = sprintf("%s  (%.1f%%)", recode(genus, "Burkholderia-Caballeronia-Paraburkholderia" = "Burkholderia s.l.",
                                             "o:Enterobacterales" = "Enterobact. unclass."), mean_rel_pct),
         lab = factor(lab, levels = lab))
ci <- function(r, k) tanh(atanh(r) + c(-1.96, 1.96) / sqrt(36 - 3 - k))
bdat <- bind_rows(
  show |> transmute(lab, est = rho, q, type = "setup + day adjusted", k = 5),
  show |> transmute(lab, est = rho_within, q = q_within, type = "within cells (permutation)", k = 11),
  show |> transmute(lab, est = rho_clr, q = q_clr, type = "CLR (compositional check)", k = 5)) |>
  mutate(type = factor(type, levels = c("setup + day adjusted", "within cells (permutation)", "CLR (compositional check)"))) |>
  rowwise() |> mutate(lo = ci(est, k)[1], hi = ci(est, k)[2]) |> ungroup() |>
  mutate(fillc = if_else(q < 0.05, type, "open"))
th <- theme_am(8) + theme(plot.title = element_text(size = 7, face = "plain", hjust = 0),
                          plot.title.position = "panel", plot.tag = element_text(face = "bold", size = 10))
TYPE_COL <- c("setup + day adjusted" = "#264653", "within cells (permutation)" = "#e76f51", "CLR (compositional check)" = "#7b6d8d")
pB <- ggplot(bdat, aes(est, lab, colour = type, shape = type)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(0.6), linewidth = 0.4) +
  geom_point(aes(fill = fillc), position = position_dodge(0.6), size = 1.6, stroke = 0.6) +
  scale_colour_manual(values = TYPE_COL, name = NULL) + scale_shape_manual(values = c(21, 24, 23), name = NULL) +
  scale_fill_manual(values = c(TYPE_COL, open = "white"), guide = "none") +
  coord_cartesian(xlim = c(-1, 0.8)) +
  ## no title; note inside the panel, right of the confidence intervals; "(%) = mean relative abundance" goes in the legend text
  annotate("text", x = 0.78, y = 8.6, hjust = 1, vjust = 1, size = 6.5 / .pt, colour = "grey30", lineheight = 0.95,
           label = sprintf("filled: q < 0.05 (BH, %d genera)\nno genus passes BH\nwithin cells or after CLR", nrow(gtest))) +
  labs(x = "Partial Spearman \u03c1 with nematodes (95% CI)", y = NULL) +
  th + theme(legend.position = c(0.8, 0.95), legend.text = element_text(size = 6), legend.key.size = grid::unit(3, "mm"))

cdat <- show |> select(lab, rho_ES1, rho_ES2, rho_ES3) |>
  pivot_longer(-lab, names_to = "setup", values_to = "rho") |> mutate(setup = sub("rho_", "", setup))
pC <- ggplot(cdat, aes(setup, lab, fill = rho)) + geom_tile(colour = "white") +
  geom_text(aes(label = if_else(abs(rho) < 0.05, "0.0", sprintf("%+.1f", rho)), colour = abs(rho) > 0.55), size = 1.9, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_distiller(palette = "RdBu", limits = c(-1, 1), guide = "none") +
  scale_x_discrete(labels = c(ES1 = "1", ES2 = "2", ES3 = "3")) +
  labs(x = "\u03c1 within each\nsetup (ES1-ES3)", y = NULL) + th +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())

## ---- D: rare-ASV richness by family (Apple-only classes) ---------------------------
fam_rare <- function(cl, samples) {     # family x sample: number of rare ASVs detected
  rareA <- intersect(names(cl)[cl == "Rare"], rownames(cnt))
  rowsum((cnt[rareA, samples] > 0) * 1, tx$family[match(rareA, tx$ASV_ID)])
}
cellv <- as.character(W$cell); cells <- sort(unique(cellv))
medx  <- sapply(cells, function(c) median(W$worm[cellv == c]))
fam <- fam_rare(cls$apple, W$SampleID); fam <- fam[rowSums(fam) >= 20, , drop = FALSE]   # >= 20 detections
## per family, within cells: partial Spearman adjusted for cell, restricted-permutation P
famD <- map_dfr(rownames(fam), function(f) {
  a <- partial_spearman_within_perm(fam[f, ], W$x, W$cell, nperm = 4999, seed = 17)
  tibble(family = f, rho_within = a[["rho"]], P_within_perm = a[["P_perm"]])
}) |> mutate(q_within_perm = p.adjust(P_within_perm, "BH"))
## number of families with a negative within-cell correlation, tested by permutation
Xc <- model.matrix(~ cell, W); Mr <- diag(nrow(W)) - Xc %*% solve(crossprod(Xc), t(Xc))
RY <- t(apply(fam, 1, function(v) drop(Mr %*% rank(v)))); rk <- rank(W$x)
nneg_w <- function(xr) { rx <- drop(Mr %*% xr); sum(apply(RY, 1, function(ry) cor(ry, rx)) < 0, na.rm = TRUE) }
set.seed(2)
obs_w <- nneg_w(rk); null_w <- replicate(19999, nneg_w(shuffle_within(rk, cellv)))
## between cells: family cell means vs cell median nematodes; nematode levels permuted among cells
CM <- sapply(cells, function(c) rowMeans(fam[, cellv == c, drop = FALSE]))
nneg_b <- function(m) sum(apply(CM, 1, function(v) cor(m, v, method = "spearman")) < 0, na.rm = TRUE)
obs_b <- nneg_b(medx); null_b <- replicate(19999, nneg_b(sample(medx)))
message("null quantiles (50/99/99.9%): within ", paste(quantile(null_w, c(.5, .99, .999)), collapse = "/"),
        "; between ", paste(quantile(null_b, c(.5, .99, .999)), collapse = "/"))
## check file: family cell means and cell median nematodes used by the between-cell test
write.csv(rbind(median_nematodes = medx, CM), file.path(tab_out, "Fig5D_check_cell_means.csv"))
## controls (never inoculated) vs the median nematodes of their cell
FC <- fam_rare(cls$apple, C$SampleID)[rownames(fam), , drop = FALSE]
mc <- medx[as.character(C$cell)]
ctrl_neg <- sum(apply(FC, 1, function(v) suppressWarnings(cor(mc, v, method = "spearman"))) < 0, na.rm = TRUE)
famCount <- tibble(n_families = nrow(fam),
                   within_negative = obs_w, within_P = (sum(null_w >= obs_w) + 1) / 20000,
                   between_negative = obs_b, between_P = (sum(null_b >= obs_b) + 1) / 20000,
                   controls_negative = ctrl_neg)
print(famCount)
## Expected: 26 families; within 22/26 (P ~0.048, borderline); between 24/26 (P < 0.001); controls 21/26
write_csv(famD, file.path(tab_out, "Fig5D_rare_richness_by_family_within.csv"))
write_csv(famCount, file.path(tab_out, "Fig5D_family_counts_permutation.csv"))
edat <- famD |> arrange(rho_within) |>
  mutate(family = factor(recode(family, "o:Enterobacterales" = "Enterobacterales",
                                "Acidobacteriaceae_(Subgroup_1)" = "Acidobacteriaceae (Sg 1)"),
                         levels = unique(recode(family, "o:Enterobacterales" = "Enterobacterales",
                                                "Acidobacteriaceae_(Subgroup_1)" = "Acidobacteriaceae (Sg 1)"))),
         lo = tanh(atanh(rho_within) - 1.96 / sqrt(36 - 3 - 11)), hi = tanh(atanh(rho_within) + 1.96 / sqrt(36 - 3 - 11)),
         fillc = if_else(q_within_perm < 0.05, "q < 0.05", "q >= 0.05"))
pD <- ggplot(edat, aes(family, rho_within)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = SCHEME_COL[["apple"]], linewidth = 0.4) +
  geom_point(aes(fill = fillc), shape = 22, colour = SCHEME_COL[["apple"]], size = 1.6, stroke = 0.6) +
  scale_fill_manual(values = c("q < 0.05" = SCHEME_COL[["apple"]], "q >= 0.05" = "white"), guide = "none") +   # open = q >= 0.05 (legend text)
  coord_cartesian(ylim = c(-1, 0.85), clip = "off") +
  ## no title; statistics inside the panel, bottom right (below the intervals)
  annotate("text", x = 0.6, y = -0.98, hjust = 0, vjust = 0, size = 6.5 / .pt, colour = "grey30", lineheight = 0.95,
           label = sprintf("within cells: lower in %d of %d families, permutation P = %.3f; none passes BH\nbetween cells: %d of %d, %s; uninoculated controls show the same (%d of %d)",
                           obs_w, nrow(fam), famCount$within_P, obs_b, nrow(fam), fp(famCount$between_P), ctrl_neg, nrow(fam))) +
  labs(x = NULL, y = "Within-cell \u03c1 (95% CI)\nrare-ASV richness") +   # short so it fits the panel height; the legend says it is vs nematodes
  th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6))

## ---- A: family composition ------------------------------------------------------------
famrel <- function(M) rowsum(sweep(M, 2, colSums(M), "/") * 100, tx$family)
FW <- famrel(Wm); FW <- sapply(levels(W$cell), function(c) rowMeans(FW[, W$cell == c, drop = FALSE]))
FC <- famrel(cnt[, C$SampleID]); colnames(FC) <- as.character(C$cell)
FM <- rowMeans(famrel(cnt[, c("MS1", "MS2")]))
topf <- names(sort(apply(cbind(rowMeans(FW), rowMeans(FC), FM), 1, max), decreasing = TRUE))[1:10]
long <- bind_rows(
  tibble(bar = "Inoculum", setup = "", day = "", grp = "Inoculum", family = names(FM), pct = FM),
  as_tibble(FC, rownames = "family") |> pivot_longer(-family, names_to = "cell", values_to = "pct") |> mutate(grp = "C"),
  as_tibble(FW, rownames = "family") |> pivot_longer(-family, names_to = "cell", values_to = "pct") |> mutate(grp = "N")) |>
  mutate(cell = coalesce(cell, "Inoculum"),
         family = if_else(family %in% topf, family, "Other"),
         family = factor(recode(family, "o:Enterobacterales" = "Enterobacterales (uncl.)",
                                "Acidobacteriaceae_(Subgroup_1)" = "Acidobacteriaceae (Sg 1)"),
                         levels = c(recode(topf, "o:Enterobacterales" = "Enterobacterales (uncl.)",
                                           "Acidobacteriaceae_(Subgroup_1)" = "Acidobacteriaceae (Sg 1)"), "Other")),
         bar = if_else(cell == "Inoculum", "Inoculum", paste(cell, grp))) |>
  group_by(bar, cell, grp, family) |> summarise(pct = sum(pct), .groups = "drop")
bars <- c("Inoculum", as.vector(t(outer(levels(W$cell), c("C", "N"), paste))))
long <- long |> mutate(bar = factor(bar, levels = bars))
FAM_COL <- setNames(c("#264653", "#2a9d8f", "#e9c46a", "#f4a261", "#e76f51", "#8ab17d", "#6d597a", "#b56576", "#4d908e", "#577590", "#d9d9d9"),
                    levels(long$family))
pA <- ggplot(long, aes(bar, pct, fill = family)) + geom_col(width = 0.85, colour = "white", linewidth = 0.1) +
  scale_fill_manual(values = FAM_COL, name = NULL) +
  scale_x_discrete(labels = function(b) if_else(b == "Inoculum", "Inoc.", sub("^ES._(..)D ", "\\1\n", b))) +
  labs(x = "Inoculum, then setup ES1-ES3 x day (C = control, N = mean of 3 nematode pots)", y = "Relative abundance (%)") +
  th + theme(axis.text.x = element_text(size = 5), legend.text = element_text(size = 6), legend.key.size = grid::unit(3, "mm"))
write_csv(long, file.path(tab_out, "Fig5A_family_composition.csv"))

## ---- assemble -----------------------------------------------------------------------------
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## A and D are wrapped as whole plots so that patchwork does not pull their y-axes away from the
## panels to line them up with B (long genus names); they get the manuscript style here because
## ms_save() cannot reach inside wrapped plots
fig5_style <- function(p, x_size = NULL) {
  p <- fix_text(p) + th_ms
  if (!is.null(x_size)) p <- p + theme(axis.text.x = element_text(size = x_size, angle = if (x_size < 6) 0 else 40,
                                                                  hjust = if (x_size < 6) 0.5 else 1))
  p
}
fig5 <- wrap_elements(full = fig5_style(pA, 5)) / (pB + pC + plot_layout(widths = c(3.4, 1))) /
        wrap_elements(full = fig5_style(pD, 6)) +
  plot_layout(heights = c(1, 1.1, 1.15)) + plot_annotation(tag_levels = "A")
save_fig(fig5, "Fig5_MAIN_paper_180mm", 180, 190)
## Manuscript version (170 mm, Fig. S6 text sizes) -> output/manuscript_figures
ms_save(fig5, "Fig5", height = 206)
writeLines(capture.output(sessionInfo()), file.path(tab_out, "Fig5_sessionInfo.txt"))
