################################################################################
## TableS2.R  -  Table S2: genera behind the higher dispersion of nematode-rich apples
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Table S2 (top genera per cell for the apple with the most nematodes, with a fewest-nematodes comparison)
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/TableS2.R")
## Run time: about 1 min
################################################################################
if (!file.exists(file.path("data", "metadata.csv"))) stop("Set the working directory to the repository folder (the one that contains data/ and R/).")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(purrr) })

data_dir <- "data"
out_dir  <- file.path("output", "Tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta <- read_csv(file.path(data_dir, "metadata.csv"), show_col_types = FALSE)
cnt  <- read.csv(file.path(data_dir, "bac_counts_rarefied14000.csv"), row.names = 1, check.names = FALSE)
tax  <- read_csv(file.path(data_dir, "bac_taxonomy.csv"), show_col_types = FALSE)

genus_label <- function(t) {
  parts <- trimws(strsplit(t, ";")[[1]]); parts <- parts[grepl("__", parts)]
  key <- sub("__.*", "", parts); val <- trimws(sub("^[a-z]__", "", parts))
  get <- function(k) { v <- val[key == k]; if (length(v)) v[1] else "" }
  ok  <- function(v) nzchar(v) && !(tolower(v) %in% c("uncultured", "unknown"))
  g <- get("g"); f <- get("f"); o <- get("o")
  if (ok(g)) return(g)
  if (ok(f)) return(paste0(f, " (unclass.)"))
  paste0(ifelse(nzchar(o), o, "Unassigned"), " (unclass.)")
}
genus <- setNames(vapply(tax$Taxon, genus_label, ""), tax$ASV_ID)[rownames(cnt)]
genus[is.na(genus)] <- "Unassigned (unclass.)"

W <- meta |> filter(Compartment == "As", Treatment == "Worm") |>
  arrange(ES_Number, Collection_day, Pot_Replicate) |>
  mutate(cell = paste(ES_Number, Collection_day, sep = "_"))
X <- t(as.matrix(cnt[, W$SampleID]))
stopifnot(all(abs(rowSums(X) - rowSums(X)[1]) < 1e-9))     # equal depth
P <- X / rowSums(X)
G <- unique(genus); gidx <- match(genus, G)
gsum <- function(v) as.numeric(tapply(v, factor(gidx, levels = seq_along(G)), sum, default = 0))

n <- nrow(W)
contrib <- matrix(0, n, length(G)); signed <- matrix(0, n, length(G)); meanBC <- numeric(n)
Gsh <- t(apply(P, 1, gsum))
for (cl in unique(W$cell)) {
  idx <- which(W$cell == cl)
  for (i in idx) {
    mates <- setdiff(idx, i)
    part <- Reduce(`+`, lapply(mates, function(j) abs(P[i, ] - P[j, ]))) / length(mates) / 2
    contrib[i, ] <- gsum(part); meanBC[i] <- sum(part)
    signed[i, ] <- Gsh[i, ] - colMeans(Gsh[mates, , drop = FALSE])
  }
}

## distance to the cell centroid (as in Fig. 4A), for comparison
Dm <- as.matrix(dist(P, method = "manhattan")) / 2
cent <- numeric(n)
for (cl in unique(W$cell)) {
  idx <- which(W$cell == cl); d2 <- Dm[idx, idx]^2; k <- length(idx)
  cent[idx] <- sqrt(pmax(rowMeans(d2) - sum(d2) / (2 * k * k), 0))
}
r_cent <- cor(meanBC, cent, method = "spearman")

pick_apple <- function(which) {
  map_dfr(unique(W$cell), function(cl) {
    idx <- which(W$cell == cl); w <- W$worm[idx]
    target <- if (which == "most") max(w) else min(w)
    if (sum(w == target) > 1) return(NULL)
    i <- idx[which(w == target)]
    ord <- order(contrib[i, ], decreasing = TRUE)[1:3]
    mates <- setdiff(idx, i)
    dom_mates <- G[which.max(colMeans(Gsh[mates, , drop = FALSE]))]
    tibble(cell = cl, apple_type = which, apple = W$SampleID[i], nematodes = W$worm[i],
           mean_distance_to_cellmates = meanBC[i], rank = 1:3, genus = G[ord],
           share_of_distance = contrib[i, ord] / meanBC[i],
           direction = ifelse(signed[i, ord] > 0, "higher", "lower"),
           difference_in_share = signed[i, ord],
           top_is_cellmates_dominant = G[ord[1]] == dom_mates)
  })
}
top <- bind_rows(pick_apple("most"), pick_apple("fewest"))
MAIN <- c("Burkholderia-Caballeronia-Paraburkholderia", "Pantoea", "Enterobacterales (unclass.)")
main_share <- map_dbl(seq_len(n), function(i) sum(contrib[i, match(MAIN, G)]) / meanBC[i])
comp <- top |> filter(rank == 1) |>
  mutate(share_from_3_main_genera = main_share[match(apple, W$SampleID)]) |>
  group_by(apple_type) |>
  summarise(n = n(), mean_distance = mean(mean_distance_to_cellmates), median_top_share = median(share_of_distance),
            median_share_3_main = median(share_from_3_main_genera), top_lower = sum(direction == "lower"),
            top_is_dominant = sum(top_is_cellmates_dominant), .groups = "drop")
recur <- top |> filter(apple_type == "most") |> group_by(genus) |>
  summarise(cells_in_top3 = n_distinct(cell), higher = sum(direction == "higher"), lower = sum(direction == "lower")) |>
  arrange(desc(cells_in_top3))

## dominance vs nematodes within cells
dom <- apply(Gsh, 1, max); x <- log1p(W$worm)
wrank <- function(v, g) { r <- ave(v, g, FUN = rank); r - ave(r, g) }
rd <- wrank(dom, W$cell); r_obs <- cor(wrank(x, W$cell), rd)
set.seed(1)
null <- replicate(9999, { v <- x; for (cl in unique(W$cell)) { ii <- which(W$cell == cl); v[ii] <- v[ii][sample.int(length(ii))] }
                          cor(wrank(v, W$cell), rd) })
P_dom <- (sum(abs(null) >= abs(r_obs) - 1e-12) + 1) / 10000

summary_tab <- tibble(
  item = c("Spearman: mean distance to cell-mates vs distance to centroid",
           "within-cell rank r, nematodes vs dominance", "P (9,999 permutations within cells)"),
  value = c(r_cent, r_obs, P_dom))
write_csv(top, file.path(out_dir, "TableS2_top3_genera_most_and_fewest.csv"))
write_csv(comp, file.path(out_dir, "TableS2_most_vs_fewest_summary.csv"))
write_csv(recur, file.path(out_dir, "TableS2_genera_recurrence.csv"))
write_csv(summary_tab, file.path(out_dir, "TableS2_summary.csv"))
print(comp, width = Inf); print(recur, n = 15); print(summary_tab)
## Expected: most vs fewest: mean distance 0.630 vs 0.556; median top-genus share 0.413 vs 0.428;
## median share from the 3 main genera 0.668 vs 0.607; top genus lower in 8 vs 6 of 11 cells.
## Burkholderia-Caballeronia-Paraburkholderia and Pantoea each in the top 3 in 9 of 11 cells.
## Dominance: r = +0.044, P ~0.92. Mean distance to cell-mates vs distance to centroid: rho = 0.94.
