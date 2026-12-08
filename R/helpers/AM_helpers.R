################################################################################
## AM_helpers.R
## Shared data loading, abundance classification, statistics and plot style
## for the revised AM figures. Sourced by every AM_rev_*.R script.
##
## Each AM_rev_*.R script sets project_dir, then sources this file.
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})

## Folder layout (set project_dir in the calling script BEFORE sourcing this file):
##   <project_dir>/data/       input CSVs (metadata.csv, bac_counts_rarefied14000.csv,
##                             bac_abundance_class.csv, ...)
##   <project_dir>/R/          these scripts
##   <project_dir>/output/   Figures/ and Tables/ written here
if (!exists("project_dir")) project_dir <- getwd()
project_dir <- normalizePath(path.expand(project_dir), mustWork = TRUE)
input_dir   <- file.path(project_dir, "data")
output_dir  <- file.path(project_dir, "output")
figures_dir <- file.path(output_dir, "Figures")
tables_dir  <- file.path(output_dir, "Tables")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)

needed <- c("metadata.csv", "bac_counts_rarefied14000.csv", "bac_abundance_class.csv")
missing <- needed[!file.exists(file.path(input_dir, needed))]
if (length(missing) > 0)
  stop("Input file(s) not found in ", input_dir, ": ", paste(missing, collapse = ", "),
       "\nSet the working directory to the repository folder (the one that contains data/ and R/).")
message("Input:  ", input_dir, "\nOutput: ", output_dir)

ES_LEVELS  <- c("ES1", "ES2", "ES3")
DAY_LEVELS <- c("12D", "15D", "18D", "21D")
CLASS_ORDER <- c("Rare", "Moderate", "Conditionally rare/abundant", "Abundant")

## One ES palette for every figure in the paper (Reviewer 1, minor 15)
ES_COL <- c(ES1 = "#264653", ES2 = "#2a9d8f", ES3 = "#e76f51")

theme_am <- function(base_size = 11) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text             = element_text(colour = "black"),
      axis.text        = element_text(colour = "black"),
      axis.line        = element_line(colour = "black", linewidth = 0.5),
      axis.ticks       = element_line(colour = "black", linewidth = 0.4),
      legend.title     = element_blank(),
      legend.key       = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", hjust = 0)
    )
}

## -----------------------------------------------------------------------------
## Data
## -----------------------------------------------------------------------------
load_am_data <- function(dir = input_dir) {
  meta <- read.csv(file.path(dir, "metadata.csv"), stringsAsFactors = FALSE)
  cnt  <- as.matrix(read.csv(file.path(dir, "bac_counts_rarefied14000.csv"),
                             row.names = 1, check.names = FALSE))
  storage.mode(cnt) <- "numeric"
  abcl <- read.csv(file.path(dir, "bac_abundance_class.csv"), stringsAsFactors = FALSE)

  meta <- meta |>
    mutate(
      ES_Number      = factor(ES_Number, levels = ES_LEVELS),
      Collection_day = factor(Collection_day, levels = DAY_LEVELS),
      cell           = factor(paste(ES_Number, Collection_day, sep = "_"),
                              levels = paste(rep(ES_LEVELS, each = 4), rep(DAY_LEVELS, 3), sep = "_"))
    )
  apple <- meta |> filter(Compartment == "As", SampleID %in% colnames(cnt))
  W <- apple |> filter(Treatment == "Worm") |>
    arrange(ES_Number, Collection_day, Pot_Replicate) |>
    mutate(x = log1p(worm))
  C <- apple |> filter(Treatment == "Control") |> arrange(ES_Number, Collection_day)
  stopifnot(nrow(W) == 36, nrow(C) == 12)
  list(meta = meta, cnt = cnt, abcl = abcl, apple = apple, W = W, C = C)
}

## -----------------------------------------------------------------------------
## Abundance classes (definitions as in the Methods)
##   Rare:     never > 0.1% relative abundance in any sample
##   CRA:      < 0.1% in some samples where detected and >= 1% in others
##   Abundant: >= 1% in every sample where detected
##   Moderate: all others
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

## Global classes = all 144 apple + soil samples (= the deposited table);
## apple-only classes = the 48 apple samples.
get_classes <- function(d) {
  s144 <- intersect(d$meta$SampleID, colnames(d$cnt))
  list(
    global = classify_asv(d$cnt[, s144]),
    apple  = classify_asv(d$cnt[, d$apple$SampleID])
  )
}

richness_by_class <- function(cnt, ids, cls) {
  P <- cnt[, ids, drop = FALSE] > 0
  in_cls <- function(k) rownames(P) %in% names(cls)[cls == k]
  tibble(
    SampleID       = ids,
    Shannon        = vegan::diversity(t(cnt[, ids, drop = FALSE]), "shannon"),
    Total          = colSums(P),
    CRA            = colSums(P[in_cls("Conditionally rare/abundant"), , drop = FALSE]),
    Moderate       = colSums(P[in_cls("Moderate"), , drop = FALSE]),
    Rare           = colSums(P[in_cls("Rare"), , drop = FALSE])
  )
}

## -----------------------------------------------------------------------------
## Partial Spearman with the CORRECT degrees of freedom (Reviewer 1 #5)
## Ranks of y and x are residualised on the covariate design matrix; df =
## n - 2 - (number of covariate parameters excluding the intercept).
## covform: ~ ES_Number + Collection_day  (df 29) or ~ cell (df 23)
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

## Fisher-z 95% CI for a partial correlation with k covariates
fisher_ci <- function(r, n, k) {
  se <- 1 / sqrt(n - 3 - k)
  tanh(atanh(r) + c(-1.96, 1.96) * se)
}

## Rank-centre within groups (as in the original AM_Fig4 script)
center_within <- function(v, g) {
  r <- rank(v, na.last = "keep")
  r - ave(r, g, FUN = function(z) mean(z, na.rm = TRUE))
}

## Restricted permutation: shuffle x within strata, |r| two-sided
perm_within_p <- function(y, x, strata, nperm = 9999, seed = 17,
                          stat = function(yy, xx) cor(yy, xx)) {
  set.seed(seed)
  obs <- stat(y, x)
  perm <- replicate(nperm, {
    xp <- x
    for (g in unique(strata)) {
      i <- which(strata == g)
      xp[i] <- x[i][sample.int(length(i))]
    }
    stat(y, xp)
  })
  c(r = obs, P = (sum(abs(perm) >= abs(obs) - 1e-12) + 1) / (nperm + 1))
}

## Percentage change per 10-fold increase in (nematodes + 1) from a log-link slope
pct_per_10x <- function(beta) (exp(beta * log(10)) - 1) * 100

format_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
## BH-adjusted P (q) as "q = 0.012" / "q < 0.001"
format_q <- function(q) ifelse(q < 0.001, "q < 0.001", sprintf("q = %.3f", q))

## -----------------------------------------------------------------------------
## Both classifications, always (Phase 1 revision)
## -----------------------------------------------------------------------------
SCHEMES <- c(global = "Global (apple + soil)", apple = "Apple only")
SCHEME_COL <- c(global = "#1f4e79", apple = "#005A9C")  # dark blue, colourblind-safe (Okabe-Ito blue darkened; was #c55a11)
METRICS5 <- c(Shannon = "Shannon", Total = "Total richness", CRA = "Cond. rare/abundant richness",
              Moderate = "Moderate richness", Rare = "Rare richness")

## Adds Shannon, Total, CRA, Moderate, Rare for one scheme to a sample table
add_metrics <- function(tab, d, cls_scheme) {
  m <- richness_by_class(d$cnt, tab$SampleID, cls_scheme)
  for (k in names(METRICS5)) tab[[k]] <- m[[k]]
  tab
}

## Figure title helper: label + title + grey subtitle (slide-ready)
fig_labs <- function(label, title, subtitle = NULL)
  labs(title = paste0(label, "  ", title), subtitle = subtitle)
theme_slide <- function(base_size = 12)
  theme_am(base_size) + theme(plot.title = element_text(face = "bold", size = base_size + 2),
                              plot.subtitle = element_text(colour = "grey35", size = base_size - 1),
                              plot.title.position = "plot")

## Degrees of freedom for Mundlak model terms (only 12 cells; normal approximation too lenient):
##   Gaussian LMM (lmerTest, REML): Satterthwaite df
##   NB GLMM: Wald z referred to t with containment df (between: cells - 2; within: n - cells - 1)
mundlak_df <- function(fit, term, data, gaussian) {
  if (gaussian) return(unname(summary(fit)$coefficients[term, "df"]))
  nc <- nlevels(droplevels(factor(data$cell)))
  if (term == "x_between") nc - 2 else nrow(data) - nc - 1
}
