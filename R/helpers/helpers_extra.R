################################################################################
## helpers_extra.R  -  shared code for the additional checks of 2 December 2026
## Sources MAIN_helpers.R (data loading, classes, partial Spearman, permutation),
## then adds per-apple metrics, a Mundlak model fitter and a PERMANOVA helper.
################################################################################
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)
suppressPackageStartupMessages(library(permute))

d   <- load_am_data(); W <- d$W; C <- d$C; cnt <- d$cnt
cls <- get_classes(d)
DL  <- 100 / 3     # one nematode in the counted subsample = 33.3 per apple (detection limit)

## Shannon, total, rare and non-rare richness (Apple-only classes) and rare richness (Global classes)
apple_metrics <- function(ids) {
  P <- cnt[, ids, drop = FALSE] > 0
  rA <- rownames(P) %in% names(cls$apple)[cls$apple == "Rare"]
  rG <- rownames(P) %in% names(cls$global)[cls$global == "Rare"]
  tibble(SampleID = ids,
         Shannon  = vegan::diversity(t(cnt[, ids, drop = FALSE]), "shannon"),
         Total    = colSums(P),
         Rare     = colSums(P[rA, , drop = FALSE]),
         NonRare  = colSums(P) - colSums(P[rA, , drop = FALSE]),
         RareGlobal = colSums(P[rG, , drop = FALSE]))
}
W <- W |> left_join(apple_metrics(W$SampleID), by = "SampleID")
C <- C |> left_join(apple_metrics(C$SampleID), by = "SampleID")
METS <- c(Shannon = "Shannon", Total = "Total richness", Rare = "Rare richness (Apple-only)",
          NonRare = "Non-rare richness (Apple-only)")

## Mundlak model: y ~ x_between (cell mean) + x_within (deviation) + (1 | cell)
##   Shannon: Gaussian LMM. Balanced data: REML with Satterthwaite df.
##            Unbalanced data (zero apples removed): ML with containment df.
##   Richness: negative binomial GLMM (glmer.nb; bobyqa and glmmTMB as fall-backs),
##            Wald z referred to t with containment df (between = cells - 2; within = n - cells - 1).
##   Effects per 10-fold more (nematodes + 1): Shannon units, or % change for richness.
fit_mundlak <- function(y, x, cell, gaussian) {
  cell <- droplevels(factor(cell)); xb <- ave(x, cell)
  .mk_dat <<- data.frame(y = y, x_between = xb, x_within = x - xb, cell = cell)
  nc <- nlevels(cell); n <- length(y); balanced <- length(unique(table(cell))) == 1
  dfc <- c(x_between = nc - 2, x_within = n - nc - 1)
  if (gaussian) {
    fit <- lmerTest::lmer(y ~ x_between + x_within + (1 | cell), data = .mk_dat, REML = balanced)
    co  <- summary(fit)$coefficients
    df  <- if (balanced) co[c("x_between", "x_within"), "df"] else dfc
  } else {
    fit <- tryCatch(glmer.nb(y ~ x_between + x_within + (1 | cell), data = .mk_dat), error = function(e) NULL)
    if (is.null(fit)) fit <- tryCatch(glmer.nb(y ~ x_between + x_within + (1 | cell), data = .mk_dat,
                         control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))), error = function(e) NULL)
    if (is.null(fit)) fit <- glmmTMB::glmmTMB(y ~ x_between + x_within + (1 | cell), data = .mk_dat, family = glmmTMB::nbinom2)
    co <- if (inherits(fit, "glmmTMB")) summary(fit)$coefficients$cond else summary(fit)$coefficients
    df <- dfc
  }
  out <- list()
  for (tm in c("x_between", "x_within")) {
    b <- co[tm, "Estimate"]; se <- co[tm, "Std. Error"]; lab <- sub("x_", "", tm)
    out[[paste0(lab, "_effect")]] <- if (gaussian) b * log(10) else pct_per_10x(b)
    out[[paste0(lab, "_P")]]      <- 2 * pt(-abs(b / se), df[[tm]])
    out[[paste0(lab, "_df")]]     <- unname(df[[tm]])
  }
  as_tibble(out)
}

## PERMANOVA pseudo-F for adding the columns of Xadd to Xbase (Gower-centred distances)
gower_centre <- function(D) { A <- -0.5 * as.matrix(D)^2; n <- nrow(A); J <- diag(n) - 1 / n; J %*% A %*% J }
pseudoF <- function(G, Xbase, Xfull) {
  H <- function(X) X %*% MASS::ginv(X)
  tot <- sum(diag(G)); ssf <- sum(diag(H(Xfull) %*% G)); ssr <- sum(diag(H(Xbase) %*% G))
  dft <- qr(Xfull)$rank - qr(Xbase)$rank; dfe <- nrow(G) - qr(Xfull)$rank
  c(F = ((ssf - ssr) / dft) / ((tot - ssf) / dfe), R2 = (ssf - ssr) / tot)
}
rel_ab <- function(ids) { M <- t(cnt[, ids, drop = FALSE]); M / rowSums(M) }
