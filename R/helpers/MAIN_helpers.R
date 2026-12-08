################################################################################
## MAIN_helpers.R
## Shared code for the three main-figure scripts (Fig3_MAIN.R, Fig4_MAIN.R, Fig5_MAIN.R):
## data loading, abundance classes, statistics and plot style.
##
## Each figure script sets `project_dir` and then sources this file.
## Folder layout expected under project_dir:
##   data/                         input CSVs (see 00_README.txt)
##   R/                            these scripts
##   output/Figures, output/Tables written by the scripts
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tidyr, ggplot2, readr, purrr, tibble
  library(vegan)       # vegdist, betadisper, raupcrick, diversity
  library(lme4)        # glmer.nb
  library(lmerTest)    # lmer with Satterthwaite df
  library(patchwork)   # panel layout
})

if (!exists("project_dir")) project_dir <- getwd()
project_dir <- normalizePath(path.expand(project_dir), mustWork = TRUE)
input_dir   <- file.path(project_dir, "data")
out_dir     <- file.path(project_dir, "output")
fig_out     <- file.path(out_dir, "Figures")
tab_out     <- file.path(out_dir, "Tables")
dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_out, recursive = TRUE, showWarnings = FALSE)

needed  <- c("metadata.csv", "bac_counts_rarefied14000.csv", "bac_taxonomy.csv")
missing <- needed[!file.exists(file.path(input_dir, needed))]
if (length(missing) > 0)
  stop("Input file(s) not found in ", input_dir, ": ", paste(missing, collapse = ", "),
       "\nSet the working directory to the repository folder (the one that contains data/ and R/).")
message("Input:  ", input_dir, "\nOutput: ", out_dir)

ES_LEVELS   <- c("ES1", "ES2", "ES3")
DAY_LEVELS  <- c("12D", "15D", "18D", "21D")
CLASS_ORDER <- c("Rare", "Moderate", "Conditionally rare/abundant", "Abundant")
ES_COL      <- c(ES1 = "#264653", ES2 = "#2a9d8f", ES3 = "#e76f51")
SCHEMES     <- c(global = "Global (apple + soil)", apple = "Apple only")
SCHEME_COL  <- c(global = "#1f4e79", apple = "#005A9C")  # dark blue, colourblind-safe (Okabe-Ito blue darkened; was #c55a11)
METRICS5    <- c(Shannon = "Shannon", Total = "Total richness", CRA = "Cond. rare/abundant richness",
                 Moderate = "Moderate richness", Rare = "Rare richness")

theme_am <- function(base_size = 11) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black"),
          axis.line = element_line(colour = "black", linewidth = 0.5),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          legend.title = element_blank(), legend.key = element_blank(),
          strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0))
}
## Small-panel theme used in all three main figures (180 mm wide)
th_main <- theme_am(8) + theme(plot.title = element_text(size = 7, face = "plain", hjust = 0),
                               plot.title.position = "panel",
                               plot.tag = element_text(face = "bold", size = 10))

fp <- function(p) ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))
fq <- function(q) ifelse(q < 0.001, "q < 0.001", sprintf("q = %.3f", q))

## -----------------------------------------------------------------------------
## Data
##   48 apple samples (Compartment "As"): 36 inoculated with nematodes (Treatment "Worm",
##   3 per setup x day cell) and 12 controls (1 per cell). x = log(nematodes + 1).
## -----------------------------------------------------------------------------
load_am_data <- function(dir = input_dir) {
  meta <- read.csv(file.path(dir, "metadata.csv"), stringsAsFactors = FALSE)
  cnt  <- as.matrix(read.csv(file.path(dir, "bac_counts_rarefied14000.csv"),
                             row.names = 1, check.names = FALSE))
  storage.mode(cnt) <- "numeric"
  meta <- meta |>
    mutate(ES_Number      = factor(ES_Number, levels = ES_LEVELS),
           Collection_day = factor(Collection_day, levels = DAY_LEVELS),
           cell           = factor(paste(ES_Number, Collection_day, sep = "_"),
                                   levels = paste(rep(ES_LEVELS, each = 4), rep(DAY_LEVELS, 3), sep = "_")))
  apple <- meta |> filter(Compartment == "As", SampleID %in% colnames(cnt))
  W <- apple |> filter(Treatment == "Worm") |>
    arrange(ES_Number, Collection_day, Pot_Replicate) |> mutate(x = log1p(worm))
  C <- apple |> filter(Treatment == "Control") |> arrange(ES_Number, Collection_day)
  stopifnot(nrow(W) == 36, nrow(C) == 12)
  list(meta = meta, cnt = cnt, apple = apple, W = W, C = C)
}

## -----------------------------------------------------------------------------
## Abundance classes (definitions as in the Methods)
##   Rare:     never > 0.1% relative abundance in any sample
##   CRA:      < 0.1% in some samples where detected and >= 1% in others
##   Abundant: >= 1% in every sample where detected
##   Moderate: all others
## Global classes: all 144 apple + soil samples. Apple-only classes: the 48 apple samples.
## -----------------------------------------------------------------------------
classify_asv <- function(M) {
  M   <- M[rowSums(M) > 0, , drop = FALSE]
  rel <- sweep(M, 2, colSums(M), "/")
  mx  <- apply(rel, 1, max)
  mn  <- apply(ifelse(M > 0, rel, NA), 1, min, na.rm = TRUE)
  cls <- rep("Moderate", nrow(M))
  cls[mx < 0.001] <- "Rare"
  cls[mn < 0.001 & mx >= 0.01] <- "Conditionally rare/abundant"
  cls[mn >= 0.01] <- "Abundant"
  setNames(cls, rownames(M))
}
get_classes <- function(d) {
  s144 <- intersect(d$meta$SampleID, colnames(d$cnt))
  list(global = classify_asv(d$cnt[, s144]), apple = classify_asv(d$cnt[, d$apple$SampleID]))
}
richness_by_class <- function(cnt, ids, cls) {
  P <- cnt[, ids, drop = FALSE] > 0
  in_cls <- function(k) rownames(P) %in% names(cls)[cls == k]
  tibble(SampleID = ids,
         Shannon  = vegan::diversity(t(cnt[, ids, drop = FALSE]), "shannon"),
         Total    = colSums(P),
         CRA      = colSums(P[in_cls("Conditionally rare/abundant"), , drop = FALSE]),
         Moderate = colSums(P[in_cls("Moderate"), , drop = FALSE]),
         Rare     = colSums(P[in_cls("Rare"), , drop = FALSE]))
}
add_metrics <- function(tab, d, cls_scheme) {
  m <- richness_by_class(d$cnt, tab$SampleID, cls_scheme)
  for (k in names(METRICS5)) tab[[k]] <- m[[k]]
  tab
}

## -----------------------------------------------------------------------------
## Partial Spearman correlation
## Ranks of y and x are residualised on the covariates; df = n - 2 - k, where k is the
## number of covariate parameters excluding the intercept:
##   ~ ES_Number + Collection_day  -> k = 5, df = 29   ("setup + day adjusted")
##   ~ cell                        -> k = 11, df = 23  ("within cells")
## -----------------------------------------------------------------------------
partial_spearman_df <- function(y, x, covform, data) {
  X  <- model.matrix(covform, data)
  ry <- resid(lm(rank(y) ~ X - 1))
  rx <- resid(lm(rank(x) ~ X - 1))
  ## a response that is constant after adjustment (e.g. a genus absent from every apple
  ## of one setup) has no ranks to correlate: report rho = 0, P = 1
  r  <- if (sd(ry) < 1e-8 || sd(rx) < 1e-8) 0 else cor(ry, rx)
  k  <- qr(X)$rank - 1
  df <- length(y) - 2 - k
  t  <- r * sqrt(df / (1 - r^2))
  c(rho = r, df = df, k = k, P = 2 * pt(-abs(t), df))
}
fisher_ci <- function(r, n, k) tanh(atanh(r) + c(-1.96, 1.96) / sqrt(n - 3 - k))

## Shuffle x within groups (restricted permutation: nematode counts permuted among the
## three apples of the same setup x day cell)
shuffle_within <- function(x, g) {
  for (gg in unique(g)) { i <- which(g == gg); x[i] <- x[i][sample.int(length(i))] }
  x
}
## Generic restricted permutation test, two-sided on |statistic|
perm_within_p <- function(y, x, strata, nperm = 9999, seed = 17,
                          stat = function(yy, xx) cor(yy, xx)) {
  set.seed(seed)
  obs  <- stat(y, x)
  perm <- replicate(nperm, stat(y, shuffle_within(x, strata)))
  c(r = obs, P = (sum(abs(perm) >= abs(obs) - 1e-12) + 1) / (nperm + 1))
}
## Within-cell partial Spearman (adjusted for cell) with restricted-permutation P.
## Fast version: the residual-maker matrix is computed once.
partial_spearman_within_perm <- function(y, x, cell, nperm = 4999, seed = 17) {
  X  <- model.matrix(~ cell)
  Mr <- diag(length(y)) - X %*% solve(crossprod(X), t(X))
  ry <- drop(Mr %*% rank(y)); rkx <- rank(x)
  obs <- cor(ry, drop(Mr %*% rkx))
  set.seed(seed)
  perm <- replicate(nperm, cor(ry, drop(Mr %*% shuffle_within(rkx, cell))))
  c(rho = obs, P_perm = (sum(abs(perm) >= abs(obs) - 1e-12) + 1) / (nperm + 1))
}

## Rank-centre within groups
center_within <- function(v, g) {
  r <- rank(v, na.last = "keep")
  r - ave(r, g, FUN = function(z) mean(z, na.rm = TRUE))
}

## Percentage change per 10-fold increase in (nematodes + 1) from a log-link slope
pct_per_10x <- function(beta) (exp(beta * log(10)) - 1) * 100

## PDF that keeps Greek letters such as rho. On macOS the built-in Quartz PDF device is used (it needs no
## extra software); elsewhere cairo_pdf; the standard pdf device is the last fallback. The file is written to a
## temporary location first and then copied.
save_pdf <- function(file, p, width, height) {
  ## width and height in mm. The device is opened directly with the size in inches, so the PDF has the
  ## figure's own size (through ggsave the Quartz device fell back to its default 7 x 7 in square).
  ## macOS: Quartz PDF (keeps Greek letters, needs no extra software); elsewhere cairo_pdf; then pdf.
  tmp <- tempfile(fileext = ".pdf"); w_in <- width / 25.4; h_in <- height / 25.4
  open_dev <- list()
  if (capabilities("aqua"))  open_dev$quartz <- function() grDevices::quartz(type = "pdf", file = tmp, width = w_in, height = h_in)
  if (capabilities("cairo")) open_dev$cairo  <- function() grDevices::cairo_pdf(tmp, width = w_in, height = h_in)
  open_dev$pdf <- function() grDevices::pdf(tmp, width = w_in, height = h_in, useDingbats = FALSE)
  for (nm in names(open_dev)) {
    ok <- tryCatch({
      open_dev[[nm]](); print(p); grDevices::dev.off()
      file.exists(tmp) && file.size(tmp) > 0
    }, error = function(e) { if (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE); FALSE })
    if (ok) break
  }
  if (nm == "pdf") message("Saved with the standard pdf device; Greek letters may not print in the PDF")
  stopifnot(file.copy(tmp, file, overwrite = TRUE))
  invisible(file)
}

save_fig <- function(p, name, width, height) {
  save_pdf(file.path(fig_out, paste0(name, ".pdf")), p, width, height)
  ggsave(file.path(fig_out, paste0(name, ".png")), p, width = width, height = height, units = "mm",
         dpi = 600, bg = "white")
  message("Saved ", name, " to ", fig_out)
}

## Degrees of freedom for Mundlak model terms (only 12 cells; normal approximation too lenient):
##   Gaussian LMM (lmerTest, REML): Satterthwaite df
##   NB GLMM: Wald z referred to t with containment df (between: cells - 2; within: n - cells - 1)
mundlak_df <- function(fit, term, data, gaussian) {
  if (gaussian) return(unname(summary(fit)$coefficients[term, "df"]))
  nc <- nlevels(droplevels(factor(data$cell)))
  if (term == "x_between") nc - 2 else nrow(data) - nc - 1
}
