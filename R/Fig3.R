################################################################################
## Fig3.R  -  Fig. 3: bacterial richness and nematode abundance (Apple-only abundance classes)
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. 3 A-D; partial Spearman, Mundlak and control tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/Fig3.R")
## Run time: a few minutes (permutations, mixed models)
################################################################################

if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)

d   <- load_am_data()
W   <- d$W
cls <- get_classes(d)

## =============================================================================
## A. Abundance classes
## =============================================================================
Am <- d$cnt[, d$apple$SampleID]; Am <- Am[rowSums(Am) > 0, ]
class_summary <- function(M, cl, scheme, n_samples) {
  reads <- rowSums(M); cl <- cl[rownames(M)]
  tibble(scheme = scheme, n_samples = n_samples, n_ASVs_total = nrow(M), class = CLASS_ORDER,
         n_ASVs    = sapply(CLASS_ORDER, function(k) sum(cl == k)),
         pct_ASVs  = 100 * n_ASVs / nrow(M),
         pct_reads = sapply(CLASS_ORDER, function(k) 100 * sum(reads[cl == k]) / sum(reads)))
}
tabA <- class_summary(Am, cls$apple, "apple", ncol(Am))
print(tabA)
## Expected: Global 6,505 ASVs, 144 samples (Rare 4,948 = 76.1% of ASVs, 1.6% of reads)
##           Apple  2,218 ASVs, 48 samples  (Rare 1,666 = 75.1% of ASVs, 1.5% of reads)
write_csv(tabA, file.path(tab_out, "Fig3_appleonly_A_abundance_classes.csv"))

## =============================================================================
## B. Partial Spearman, setup + day adjusted (df 29)
## =============================================================================
metr <- list(apple = add_metrics(W, d, cls$apple))
tabB <- map_dfr("apple", function(sc) map_dfr(names(METRICS5), function(m) {
  ps <- partial_spearman_df(metr[[sc]][[m]], W$x, ~ ES_Number + Collection_day, W)
  ci <- fisher_ci(ps[["rho"]], nrow(W), ps[["k"]])
  tibble(scheme = sc, key = m, rho = ps[["rho"]], df = ps[["df"]], P = ps[["P"]], lo = ci[1], hi = ci[2])
})) |> group_by(scheme) |> mutate(q = p.adjust(P, "BH")) |> ungroup()
print(tabB, n = Inf)
## Expected (Global): Shannon -0.354 (q 0.051); Total -0.584; CRA -0.573; Moderate -0.457 (q 0.012); Rare -0.649
##          (Apple):  CRA -0.615; Rare -0.624; all richness q <= 0.012
write_csv(tabB, file.path(tab_out, "Fig3_appleonly_B_partial_spearman.csv"))

## =============================================================================
## C. Mundlak models: x_between = cell mean of x; x_within = x - cell mean
## =============================================================================
rowsC <- list()
for (sc in "apple") {
  Wk <- metr[[sc]] |> group_by(cell) |> mutate(x_between = mean(x), x_within = x - x_between) |> ungroup()
  for (m in names(METRICS5)) {
    Wk$y <- Wk[[m]]
    gauss <- m == "Shannon"                     # Shannon is continuous: Gaussian LMM
    fitter <- if (gauss) "lmerTest (REML)" else "glmer.nb"
    fit <- if (gauss) lmerTest::lmer(y ~ x_between + x_within + (1 | cell), data = Wk, REML = TRUE) else
           tryCatch(glmer.nb(y ~ x_between + x_within + (1 | cell), data = Wk), error = function(e) NULL)
    if (is.null(fit)) {   # glmer.nb did not converge: retry with another optimiser
      fitter <- "glmer.nb (bobyqa)"
      fit <- tryCatch(glmer.nb(y ~ x_between + x_within + (1 | cell), data = Wk,
                               control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))),
                      error = function(e) NULL)
    }
    if (is.null(fit)) {   # still not converged: the same NB2 model fitted with glmmTMB
      fitter <- "glmmTMB (nbinom2)"
      fit <- glmmTMB::glmmTMB(y ~ x_between + x_within + (1 | cell), data = Wk, family = glmmTMB::nbinom2)
    }
    isTMB <- inherits(fit, "glmmTMB")
    co  <- if (isTMB) summary(fit)$coefficients$cond else summary(fit)$coefficients
    eff <- function(b) if (gauss) b * log(10) else pct_per_10x(b)   # per 10-fold more nematodes
    out <- tibble(scheme = sc, key = m, model = if (gauss) "Gaussian LMM" else "NB GLMM", fitter = fitter)
    for (tm in c("x_between", "x_within")) {
      b <- co[tm, "Estimate"]; se <- co[tm, "Std. Error"]; comp <- sub("x_", "", tm)
      df <- if (gauss) unname(co[tm, "df"]) else mundlak_df(NULL, tm, Wk, FALSE)            # small-sample df (12 cells)
      out[[paste0(comp, "_effect")]] <- eff(b)
      out[[paste0(comp, "_lo")]]     <- eff(b - qt(0.975, df) * se)
      out[[paste0(comp, "_hi")]]     <- eff(b + qt(0.975, df) * se)
      out[[paste0(comp, "_P")]]      <- 2 * pt(-abs(b / se), df)
      out[[paste0(comp, "_df")]]     <- df
    }
    rowsC[[length(rowsC) + 1]] <- out
  }
}
tabC <- bind_rows(rowsC) |> group_by(scheme) |>
  mutate(between_q = p.adjust(between_P, "BH"), within_q = p.adjust(within_P, "BH")) |> ungroup()
print(tabC, width = Inf)
## Expected (small-sample df: between 10, within 23):
##   Shannon between -0.29 per 10-fold (q 0.058), within -0.02 (q 0.88)
##   Between cells: Total -21.9% (q 0.042); CRA q 0.016 (Global) / 0.006 (Apple);
##     Moderate q 0.071 / 0.073 (not significant); Rare -34.1% (q 0.042) / -31.1% (q 0.041)
##   Within cells: none q < 0.05 (Rare, Global -17.0%, q 0.22)
write_csv(tabC, file.path(tab_out, "Fig3_appleonly_C_Mundlak.csv"))

## =============================================================================
## D. Rare vs non-rare richness
## =============================================================================
tabD <- map_dfr("apple", function(sc) {
  Wm <- metr[[sc]] |> mutate(nonrare = Total - Rare)
  stopifnot(all(Wm$Rare > 0), all(Wm$nonrare > 0))   # the logs below need positive counts
  Wm <- Wm |> mutate(lr = log(Rare / nonrare))
  pct_fit <- function(v) {
    f  <- lm(log(Wm[[v]]) ~ ES_Number + Collection_day + x, data = Wm)
    ci <- confint(f)["x", ]
    c(pct = pct_per_10x(coef(f)[["x"]]), lo = pct_per_10x(ci[[1]]), hi = pct_per_10x(ci[[2]]))
  }
  pr <- pct_fit("Rare"); pn <- pct_fit("nonrare")
  f_b <- lm(lr ~ ES_Number + Collection_day + x, data = Wm)     # difference, setup + day adjusted
  pw  <- perm_within_p(Wm$lr, Wm$x, Wm$cell, nperm = 9999, seed = 4,
                       stat = function(yy, xx) coef(lm(yy ~ Wm$cell + xx))[["xx"]])   # within cells
  tibble(scheme = sc,
         pct_rare = pr[["pct"]], pct_rare_lo = pr[["lo"]], pct_rare_hi = pr[["hi"]],
         pct_nonrare = pn[["pct"]], pct_nonrare_lo = pn[["lo"]], pct_nonrare_hi = pn[["hi"]],
         P_difference = summary(f_b)$coefficients["x", "Pr(>|t|)"],
         P_difference_within_perm = pw[["P"]])
})
print(tabD, width = Inf)
## Expected: Global rare -20.7% vs non-rare -11.8%, difference P 0.050, within cells P ~0.10
##           Apple  rare -21.6% vs non-rare -10.3%, difference P 0.019, within cells P ~0.20
write_csv(tabD, file.path(tab_out, "Fig3_appleonly_D_rare_vs_nonrare.csv"))
## rare vs non-rare richness is reported in Table S1A (R/TableS1.R writes TableS1A_rare_vs_nonrare.csv)

## =============================================================================
## E. Uninoculated controls: richness vs nematodes grown in the same cell
## =============================================================================
Cm   <- add_metrics(d$C, d, cls$apple)
tabE <- Cm |> left_join(W |> group_by(cell) |> summarise(med = median(worm), .groups = "drop"), by = "cell")
spE  <- function(v) { s <- cor.test(tabE$med, tabE[[v]], method = "spearman", exact = FALSE)
                      c(rho = unname(s$estimate), P = s$p.value) }
eTot <- spE("Total"); eRare <- spE("Rare")
print(rbind(total = eTot, rare = eRare))
## Expected: total richness rho = -0.71, P = 0.010; rare (Apple-only) rho = -0.65, P = 0.023
write_csv(tabE |> select(SampleID, cell, ES_Number, Collection_day, Total, Rare, med),
          file.path(tab_out, "Fig3_appleonly_E_controls.csv"))

## =============================================================================
## Figure
## =============================================================================
AC  <- "#005A9C"  # dark blue, colourblind-safe (Okabe-Ito blue darkened; was #c55a11)
th  <- th_main + theme(axis.ticks.y = element_blank())
KEY <- c(Shannon = "Shannon", Total = "Total richness", CRA = "Cond. rare/\nabundant", Moderate = "Moderate", Rare = "Rare")
forest <- function(dat, xlab, xlim, qx) {
  dat <- dat |> mutate(lab = factor(KEY[key], levels = rev(KEY[intersect(names(KEY), key)])))
  ggplot(dat, aes(est, lab)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.5, colour = AC) +
    geom_point(aes(fill = q < 0.05), shape = 22, size = 1.8, stroke = 0.6, colour = AC) +
    geom_text(aes(x = qx, label = fq(q)), hjust = 1, size = 2, colour = "grey30") +
    scale_fill_manual(values = c(`TRUE` = AC, `FALSE` = "white"), guide = "none") +
    coord_cartesian(xlim = xlim) + labs(x = xlab, y = NULL) + th
}

## A
datA <- tabA |>
  mutate(class = factor(class, levels = rev(CLASS_ORDER),
                        labels = rev(c("Rare", "Moderate", "Cond. rare/\nabundant", "Abundant")))) |>
  pivot_longer(c(pct_ASVs, pct_reads), names_to = "what", values_to = "pct") |>
  mutate(what = factor(what, levels = c("pct_reads", "pct_ASVs"), labels = c("reads", "ASVs (number)")),
         lab  = ifelse(what == "reads", sprintf("%.1f%%", pct), prettyNum(n_ASVs, big.mark = ",")))
pA <- ggplot(datA, aes(pct, class, alpha = what)) +
  geom_col(position = position_dodge(0.8), width = 0.75, fill = AC) +
  # labels placed at the centre of their own bar (bars are dodged by 0.2 either side of the class line)
  geom_text(aes(y = as.numeric(class) + ifelse(what == "reads", -0.2, 0.2), label = lab, colour = what),
            hjust = -0.15, size = 1.9, alpha = 1, show.legend = FALSE) +
  scale_colour_manual(values = c(`reads` = "grey40", `ASVs (number)` = "black"), guide = "none") +
  scale_alpha_manual(values = c(`reads` = 0.35, `ASVs (number)` = 1), breaks = c("ASVs (number)", "reads"), name = NULL) +
  scale_x_continuous(limits = c(0, 125), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.02))) +   # bars start at the axis
  labs(x = "% of total", y = NULL) + th +   # no panel title (ASV and sample counts go in the legend text)
  theme(legend.position = c(0.78, 0.12), legend.key.size = grid::unit(2.5, "mm"), legend.text = element_text(size = 6))

## B
pB <- forest(tabB |> transmute(key, est = rho, lo, hi, q),
             "Partial Spearman \u03c1 with nematodes\n(setup + day adjusted, 95% CI)", c(-1, 0.62), 0.6)

## C
longC <- function(comp) tabC |> transmute(key, est = .data[[paste0(comp, "_effect")]], lo = .data[[paste0(comp, "_lo")]],
                                          hi = .data[[paste0(comp, "_hi")]], q = .data[[paste0(comp, "_q")]])
xl <- "% change in richness\nper 10-fold more nematodes"
# Shannon (not plotted in C) is reported in the legend text: between -0.29, q = 0.058; within -0.02, q = 0.881
datC <- bind_rows(mutate(longC("between"), comp = "Between cells"), mutate(longC("within"), comp = "Within cells")) |>
  filter(key != "Shannon") |> mutate(comp = factor(comp, levels = c("Between cells", "Within cells")))
pC <- forest(datC, "% change in richness per 10-fold more nematodes (95% CI)", c(-58, 46), 45) +
  facet_wrap(~ comp, nrow = 1) +
  scale_x_continuous(breaks = c(-50, -25, 0, 25)) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8), strip.placement = "outside",
        panel.spacing = grid::unit(4, "mm"))

## D
datD <- tibble(grp = factor(c("Rare", "Non-rare"), levels = c("Rare", "Non-rare")),
               est = c(tabD$pct_rare, tabD$pct_nonrare), lo = c(tabD$pct_rare_lo, tabD$pct_nonrare_lo),
               hi = c(tabD$pct_rare_hi, tabD$pct_nonrare_hi))
pD <- ggplot(datD, aes(grp, est)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), shape = 15, size = 0.3, colour = AC) +
  annotate("segment", x = c(1, 1, 2), xend = c(1, 2, 2), y = c(3.5, 5, 5), yend = c(5, 5, 3.5), colour = "grey25", linewidth = 0.3) +
  annotate("text", x = 1.5, y = 6, vjust = 0, size = 1.9, lineheight = 0.9, colour = "grey25",
           label = sprintf("difference %s\nwithin cells %s", fp(tabD$P_difference), fp(tabD$P_difference_within_perm))) +
  coord_cartesian(ylim = c(-45, 19)) +
  labs(x = NULL, y = "% change in richness per 10-fold\nmore nematodes (adjusted, 95% CI)") + th

## E
# labels of two points that would collide go on the left
tabE <- tabE |> mutate(key_ = paste(ES_Number, Collection_day),
                       lab_h = ifelse(key_ %in% c("ES3 21D", "ES2 15D", "ES3 12D"), 1.25, -0.25),
                       lab_v = dplyr::case_when(key_ == "ES3 18D" ~ 1.3, key_ == "ES2 21D" ~ -0.9,
                                                key_ == "ES3 12D" ~ 0.5, TRUE ~ -0.3))
pE <- ggplot(tabE, aes(med + 1, Total, colour = ES_Number)) +
  geom_point(size = 1.4) +
  geom_text(aes(label = Collection_day, hjust = lab_h, vjust = lab_v), size = 1.6, colour = "grey40") +
  annotate("text", x = 1, y = 440, hjust = 0, vjust = 1, size = 1.9, lineheight = 0.95, colour = "grey25",
           label = sprintf("total \u03c1 = %+.2f, %s\nrare \u03c1 = %+.2f, %s",
                           eTot[["rho"]], fp(eTot[["P"]]), eRare[["rho"]], fp(eRare[["P"]]))) +
  scale_x_log10() + scale_colour_manual(values = ES_COL, name = NULL) +
  coord_cartesian(xlim = c(0.8, 4500), ylim = c(75, 445)) +
  labs(x = "Median nematodes\nin the cell (+1)", y = "Uninoculated control\nrichness (ASVs)") + th_main +
  theme(legend.position = c(0.2, 0.17), legend.key.size = grid::unit(2.5, "mm"), legend.text = element_text(size = 6),
        legend.background = element_blank(), legend.key = element_blank())   # no white box over the axis line

## panels placed in reading order (A B / C / D E)
## four panels (A B / C D); rare vs non-rare (pD above) now Table S1A; controls (pE) are panel D
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## A and D are wrapped as whole plots so that patchwork does not pull their axes away from the
## panels to line them up with C; they get the manuscript style here because ms_save() cannot reach inside
fig3_style <- function(p) fix_text(p) + th_ms +
  theme(axis.title = element_text(size = 9), axis.text = element_text(size = 8), legend.text = element_text(size = 8))
fig3 <- (wrap_elements(full = fig3_style(pA)) + pB + plot_layout(widths = c(1, 1.25))) /
        (pC + wrap_elements(full = fig3_style(pE)) + plot_layout(widths = c(2, 1.15))) +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A")
save_fig(fig3, "Fig3_appleonly_paper_180mm", 180, 150)

## Manuscript version (Fig3; 170 mm, Fig. S6 text sizes) -> output/manuscript_figures
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## Fig. 3 axis titles, tick numbers and legend a little larger than the S6 scale
fig3 <- fig3 & theme(axis.title = element_text(size = 9), axis.text = element_text(size = 8),
                     legend.text = element_text(size = 8))
## Key strip under panels C and D: open square = q >= 0.05 (only Apple-only classes are used, so no class key).
## It is a separate row without a panel letter.
key3 <- ggplot() +
  annotate("point", x = 0.46, y = 0, shape = 22, size = 2.6, colour = AC, fill = "white", stroke = 0.8) +
  annotate("text", x = 0.48, y = 0, hjust = 0, size = 8 / .pt, label = "open: q \u2265 0.05") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(-1, 1)) +
  theme_void()
fig3_ms <- (wrap_elements(full = fig3_style(pA)) + pB + plot_layout(widths = c(1, 1.25))) /
           (pC + wrap_elements(full = fig3_style(pE)) + plot_layout(widths = c(2, 1.15))) /
           wrap_elements(full = key3) +   # wrapped, so the manuscript theme does not add axis numbers to the key
  plot_layout(heights = c(1, 1.05, 0.07)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", ""))) &   # no letter on the key strip
  theme(axis.title = element_text(size = 9), axis.text = element_text(size = 8), legend.text = element_text(size = 8))
ms_save(fig3_ms, "Fig3", height = 140)
writeLines(capture.output(sessionInfo()), file.path(tab_out, "Fig3_appleonly_sessionInfo.txt"))
