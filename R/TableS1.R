################################################################################
## TableS1.R  -  Table S1: sensitivity analyses
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Table S1A (rare vs non-rare richness), Table S1B (all sensitivity checks), Table S1C (number of PCoA axes)
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_abundance_class.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/TableS1.R")
## Run time: 10-20 min (permutations)
################################################################################

## ============================================================================
## Table S1A. Rare vs non-rare richness (setup + day adjusted; within cells by restricted permutation)
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)

d   <- load_am_data()
W   <- d$W
cls <- get_classes(d)
metr <- list(apple = add_metrics(W, d, cls$apple))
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
write_csv(tabD, file.path(tab_out, "TableS1A_rare_vs_nonrare.csv"))
invisible(NULL)
})

## ============================================================================
## Table S1B, part 1. Zero-nematode apples excluded or zeros replaced (half the detection limit, the detection limit, random values)
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

scenarios <- c("All data (n = 36; zeros = 0)", "Zero-nematode apples excluded (n = 28)",
               "Zeros set to half the detection limit (16.7)", "Zeros set to the detection limit (33.3)")
scen_x <- function(s) {
  w <- W$worm; keep <- rep(TRUE, 36)
  if (s == scenarios[2]) keep <- w > 0
  if (s == scenarios[3]) w[w == 0] <- DL / 2
  if (s == scenarios[4]) w[w == 0] <- DL
  w <- round(w, 6)   # one counted nematode = 33.333333; zeros set to the limit tie with it (no floating-point order)
  list(x = log1p(w), keep = keep)
}
res <- map_dfr(scenarios, function(s) {
  sx <- scen_x(s); Wk <- W[sx$keep, ] |> droplevels(); xk <- sx$x[sx$keep]
  map_dfr(names(METS), function(m) {
    y  <- Wk[[m]]
    a  <- partial_spearman_df(y, xk, ~ ES_Number + Collection_day, Wk)
    ok <- Wk$cell %in% names(which(table(Wk$cell) >= 2))          # within cells needs >= 2 apples
    b  <- partial_spearman_within_perm(y[ok], xk[ok], droplevels(Wk$cell[ok]), nperm = 9999, seed = 17)
    mm <- fit_mundlak(y, xk, Wk$cell, gaussian = (m == "Shannon"))
    tibble(analysis = s, n = nrow(Wk), metric = METS[[m]], rho_setup_day = a[["rho"]], P_setup_day = a[["P"]],
           rho_within = b[["rho"]], P_within_perm = b[["P_perm"]], n_within = sum(ok)) |> bind_cols(mm)
  })
}) |> group_by(analysis) |>
  mutate(q_setup_day = p.adjust(P_setup_day, "BH"), q_within_perm = p.adjust(P_within_perm, "BH"),
         q_between = p.adjust(between_P, "BH"), q_within = p.adjust(within_P, "BH")) |> ungroup()
print(res |> select(analysis, metric, rho_setup_day, P_setup_day, rho_within, P_within_perm,
                    between_effect, between_P, within_effect, within_P), n = Inf, width = Inf)
write_csv(res, file.path(tab_out, "R1minor10_R2major1_zeros_detection_limit.csv"))
## Expected: rare richness, zeros excluded: rho -0.395, P 0.062; within cells rho -0.18, P ~0.51;
##   between -57.6 % (P 0.013), within -16.6 % (P 0.42).
##   Zeros at 33.3 (tied with the apple with one counted nematode): Spearman rare -0.628, Shannon -0.371, total -0.595.
##   Half the limit (16.7): Spearman identical to zeros = 0 (same ranks).

## Zeros replaced by random values below the detection limit, 1,000 draws (rank-based test only)
set.seed(2024)
draws <- map_dfr(1:1000, function(k) {
  w <- W$worm; z <- w == 0; w[z] <- runif(sum(z), 0, DL); x <- log1p(round(w, 6))
  map_dfr(names(METS), function(m) {
    a <- partial_spearman_df(W[[m]], x, ~ ES_Number + Collection_day, W)
    tibble(metric = METS[[m]], rho = a[["rho"]], P = a[["P"]])
  })
})
dr <- draws |> group_by(metric) |>
  summarise(rho_median = median(rho), rho_lo = quantile(rho, .025), rho_hi = quantile(rho, .975),
            P_median = median(P), share_P_lt_05 = mean(P < 0.05))
print(dr, width = Inf)
write_csv(dr, file.path(tab_out, "R1minor10_R2major1_uniform_draws.csv"))
## Expected: rare rho median -0.62 (95% of draws -0.645 to -0.596), P < 0.05 in 100% of draws;
##   Shannon P < 0.05 in about 40% of draws.
invisible(NULL)
})

## ============================================================================
## Table S1B, part 2. ASVs counted only above a minimum number of reads
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

rareA <- rownames(cnt) %in% names(cls$apple)[cls$apple == "Rare"]
M <- cnt[, W$SampleID]
res <- map_dfr(c(1, 2, 3, 5), function(k) {
  map_dfr(list(`Rare (Apple-only)` = M[rareA, ], Total = M), .id = "metric", function(S) {
    y <- colSums(S >= k)
    a <- partial_spearman_df(y, W$x, ~ ES_Number + Collection_day, W)
    b <- partial_spearman_within_perm(y, W$x, W$cell, nperm = 9999, seed = 17)
    tibble(min_reads = k, mean_richness = mean(y), rho_setup_day = a[["rho"]], P = a[["P"]],
           rho_within = b[["rho"]], P_within_perm = b[["P_perm"]])
  })
})
print(res, width = Inf)
write_csv(res, file.path(tab_out, "R1major10_R2major1_min_read_threshold.csv"))
## Expected: rare rho -0.624 (>= 1 read), -0.603 (>= 2), -0.553 (>= 3), -0.444 (>= 5, P 0.012);
##   total -0.584, -0.615, -0.641, -0.600. Mean rare richness 55.4, 42.1, 30.0, 16.9.
invisible(NULL)
})

## ============================================================================
## Table S1B, part 3. One setup or one collection day left out
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

subsets <- c(list(`All data` = rep(TRUE, 36)),
             setNames(lapply(ES_LEVELS,  function(e) W$ES_Number != e),      paste("Omit", ES_LEVELS)),
             setNames(lapply(DAY_LEVELS, function(e) W$Collection_day != e), paste("Omit", DAY_LEVELS)))
RM <- METS[c("Total", "Rare", "NonRare")]
res <- map_dfr(names(subsets), function(s) {
  Wk <- W[subsets[[s]], ] |> droplevels()
  map_dfr(names(RM), function(m) {
    y <- Wk[[m]]
    a <- partial_spearman_df(y, Wk$x, ~ ES_Number + Collection_day, Wk)
    b <- partial_spearman_within_perm(y, Wk$x, Wk$cell, nperm = 9999, seed = 17)
    tibble(subset = s, n = nrow(Wk), metric = RM[[m]], rho_setup_day = a[["rho"]], P_setup_day = a[["P"]],
           rho_within = b[["rho"]], P_within_perm = b[["P_perm"]]) |>
      bind_cols(fit_mundlak(y, Wk$x, Wk$cell, gaussian = FALSE))
  })
})
print(res |> select(subset, metric, rho_setup_day, P_setup_day, P_within_perm, between_effect, between_P,
                    within_effect, within_P), n = Inf, width = Inf)
write_csv(res, file.path(tab_out, "R2major3_leave_one_setup_day_out.csv"))
## Expected: setup + day rho stays negative in every subset (total -0.45 to -0.62, all P < 0.05;
##   rare -0.47 to -0.69, all P < 0.03). Mundlak between, rare: omit ES1 -30 % (P 0.16), omit ES3 -15 % (P 0.32),
##   omit 18D -33 % (P 0.10), omit 15D (P 0.054); other subsets P < 0.04. Within-cell permutation P for rare
##   < 0.05 when ES3 (0.024) or 18D (0.018) is left out; Mundlak within: no subset P < 0.05.
invisible(NULL)
})

## ============================================================================
## Table S1B. Combine parts 1-3 into one table
## ============================================================================
local({
suppressPackageStartupMessages({ library(dplyr); library(readr); library(purrr) })
tab_dir <- file.path("output", "Tables")
out_dir <- file.path("output", "Tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

z <- read_csv(file.path(tab_dir, "R1minor10_R2major1_zeros_detection_limit.csv"), show_col_types = FALSE)
r <- read_csv(file.path(tab_dir, "R1major10_R2major1_min_read_threshold.csv"), show_col_types = FALSE)
l <- read_csv(file.path(tab_dir, "R2major3_leave_one_setup_day_out.csv"), show_col_types = FALSE)

MET <- c("Shannon" = "Shannon", "Total richness" = "Total richness", "Total" = "Total richness",
         "Rare richness (Apple-only)" = "Rare richness", "Rare (Apple-only)" = "Rare richness",
         "Non-rare richness (Apple-only)" = "Non-rare richness")
cols <- c("section", "data", "n", "metric", "rho_setup_day", "P_setup_day", "rho_within", "P_within_perm",
          "between_effect", "between_P", "within_effect", "within_P")

a <- z |> mutate(section = if_else(startsWith(analysis, "All data"), "All data", "Zero-nematode apples"),
                 data = case_when(startsWith(analysis, "All data") ~ "All data",
                                  startsWith(analysis, "Zero-nematode") ~ "Zero-nematode apples excluded",
                                  TRUE ~ analysis),
                 metric = unname(MET[metric])) |> select(all_of(cols))
b <- r |> filter(min_reads > 1) |>
  mutate(section = "Minimum reads per detection", data = sprintf("ASV counted at >= %d reads", min_reads), n = 36,
         metric = unname(MET[metric]), P_setup_day = P,
         between_effect = NA_real_, between_P = NA_real_, within_effect = NA_real_, within_P = NA_real_) |> select(all_of(cols))
c_ <- l |> filter(subset != "All data") |>
  mutate(section = "One setup or day left out", data = subset, metric = unname(MET[metric])) |> select(all_of(cols))
tab <- bind_rows(a, b, c_)
write_csv(tab, file.path(out_dir, "TableS1B_sensitivity.csv"))

f <- function(rho, p) ifelse(is.na(rho), "", sprintf("%+.2f (%s)", rho, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))))
g <- function(e, p, met) ifelse(is.na(e), "-",
       ifelse(met == "Shannon", sprintf("%+.2f (%s)", e, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))),
                                sprintf("%+.0f%% (%s)", e, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))))
pretty <- tab |> transmute(Section = section, Data = data, n, Metric = metric,
                           `rho, setup + day (P)` = f(rho_setup_day, P_setup_day),
                           `rho, within cells (permutation P)` = f(rho_within, P_within_perm),
                           `Between cells, per 10-fold (P)` = g(between_effect, between_P, metric),
                           `Within cells, per 10-fold (P)` = g(within_effect, within_P, metric))
write_csv(pretty, file.path(out_dir, "TableS1B_sensitivity_formatted.csv"))
print(pretty, n = Inf, width = Inf)
## Expected (42 rows): All data rare -0.62 (< 0.001); zero apples excluded rare -0.39 (0.062);
## >= 5 reads rare -0.44 (0.012); omit ES3 non-rare -0.41 (0.072). Permutation P values can differ
## slightly between runs on different systems (random permutations).
invisible(NULL)
})

## ============================================================================
## Table S1C. Residual within-cell dispersion with 2 to 15 PCoA axes
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "AM_helpers.R"), local = TRUE)
d <- load_am_data()
W <- d$W
wid <- W$SampleID

rel <- t(sweep(d$cnt[, d$apple$SampleID], 2, colSums(d$cnt[, d$apple$SampleID]), "/"))
D_worm <- as.dist(as.matrix(vegdist(rel, "bray"))[wid, wid])
pc <- cmdscale(D_worm, k = 15, eig = TRUE)
pos <- pc$eig[pc$eig > 0]
var_tab <- tibble(axis = 1:15, pct_var = 100 * pc$eig[1:15] / sum(pos),
                  cum_pct = cumsum(pct_var))
print(var_tab)
## Expected: 6 axes = 76.9% of positive-eigenvalue variance
write_csv(var_tab, file.path(tables_dir, "TableS1C_PCoA_variance.csv"))

Xcov <- model.matrix(~ ES_Number + Collection_day, W)

resid_dispersion <- function(S, xvec) {
  X <- cbind(Xcov, xvec)
  R <- qr.resid(qr(X), S)   # same as resid(lm(axis ~ ES + day + x)) for each axis, faster
  Dr <- as.matrix(dist(R))
  sapply(seq_len(nrow(W)), function(i) mean(Dr[i, W$cell == W$cell[i] & seq_len(nrow(W)) != i]))
}
stat_r <- function(S, xvec) {
  disp <- resid_dispersion(S, xvec)
  cor(center_within(disp, W$cell), center_within(xvec, W$cell))
}
shuffle_within <- function(x, g) {
  for (gg in unique(g)) { i <- which(g == gg); x[i] <- x[i][sample.int(length(i))] }
  x
}

NP <- 4999
set.seed(17)
out <- map_dfr(c(2, 3, 4, 5, 6, 8, 10, 15), function(k) {
  S  <- pc$points[, 1:k, drop = FALSE]
  r  <- stat_r(S, W$x)
  yc <- center_within(resid_dispersion(S, W$x), W$cell)
  pa <- numeric(NP); pb <- numeric(NP)
  for (b in seq_len(NP)) {
    xp <- shuffle_within(W$x, W$cell)
    pa[b] <- cor(yc, center_within(xp, W$cell))   # original: residuals fixed
    pb[b] <- stat_r(S, xp)                        # residualisation repeated
  }
  tibble(n_axes = k, cum_var_pct = sum(pc$eig[1:k]) / sum(pos) * 100, r = r,
         P_original_perm = (sum(abs(pa) >= abs(r) - 1e-12) + 1) / (NP + 1),
         P_full_perm     = (sum(abs(pb) >= abs(r) - 1e-12) + 1) / (NP + 1))
})
print(out)
## Expected: P > 0.05 for 2-4 axes; P < 0.01 for 5-15 axes (6 axes: r = +0.577, P ~0.004)
write_csv(out, file.path(tables_dir, "TableS1C_axes_sensitivity.csv"))

p <- ggplot(out, aes(n_axes, P_full_perm)) +
  geom_hline(yintercept = 0.05, linetype = 2, colour = "grey60") +
  geom_line(colour = "#264653", linewidth = 0.9) +
  geom_point(colour = "#264653", size = 2.6) +
  geom_text(aes(label = sprintf("%.0f%%", cum_var_pct)), vjust = -1, size = 3, colour = "grey35") +
  scale_y_log10() +
  labs(x = "PCoA axes retained", y = "Permutation P (residualisation repeated)",
       title = "Fig. 4C residual dispersion: sensitivity to number of axes",
       subtitle = "Labels: cumulative variance of positive eigenvalues") +
  theme_am(10)

ggsave(file.path(figures_dir, "TableS1C_axes_sensitivity.pdf"), p, width = 140, height = 100, units = "mm")
ggsave(file.path(figures_dir, "TableS1C_axes_sensitivity.png"), p, width = 140, height = 100, units = "mm",
       dpi = 600, bg = "white")

writeLines(capture.output(sessionInfo()),
           file.path(tables_dir, "AM_rev_Fig4C_sessionInfo.txt"))
invisible(NULL)
})
