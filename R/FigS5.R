################################################################################
## FigS5.R  -  Fig. S5: fungi in the apple and bacteria in the soil
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. S5 A-D; ITS retention, fungi vs bacteria and soil tables
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv, its_counts_rarefied14000_apple.csv, its_metadata_apple.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/FigS5.R")
## Run time: about 1 min
################################################################################

if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "MAIN_helpers.R"), local = TRUE)
theme_slide <- function(base_size = 10) theme_am(base_size) +
  theme(plot.title = element_text(size = base_size, hjust = 0), plot.title.position = "plot")
for (f in c("its_counts_rarefied14000_apple.csv", "its_metadata_apple.csv"))
  if (!file.exists(file.path(input_dir, f))) stop(f, " not found in ", input_dir)
shannon <- function(M) { p <- sweep(M, 2, colSums(M), "/"); -colSums(ifelse(p > 0, p * log(p), 0)) }

d <- load_am_data(); W <- d$W; C <- d$C; cnt <- d$cnt; cls <- get_classes(d)
rareG <- names(cls$global)[cls$global == "Rare"]   # Global classes: used for soil (C)
rareA <- names(cls$apple)[cls$apple == "Rare"]     # Apple-only classes: used for apple samples (B, D)
its  <- as.matrix(read.csv(file.path(input_dir, "its_counts_rarefied14000_apple.csv"), row.names = 1, check.names = FALSE))
itsm <- read.csv(file.path(input_dir, "its_metadata_apple.csv"), stringsAsFactors = FALSE) |>
  mutate(bac_id = sub("_ITS_apple", "_As", SampleID))

## ---- A: retention -----------------------------------------------------------------
ret <- d$apple |> select(SampleID, ES_Number, Collection_day, Treatment, worm) |>
  mutate(ITS_retained = SampleID %in% itsm$bac_id)
write_csv(ret, file.path(tab_out, "FigS17A_ITS_retention.csv"))
wr <- filter(ret, Treatment == "Worm")
mw <- wilcox.test(worm ~ ITS_retained, data = wr, exact = FALSE)
message(sprintf("ITS kept: %d/36 pots, %d/12 controls; min depth of kept samples %d; nematodes missing vs kept P = %.3f",
                sum(wr$ITS_retained), sum(ret$ITS_retained & ret$Treatment == "Control"), min(itsm$depth), mw$p.value))
## Expected: 28/36 pots, 9/12 controls; min depth 14,757; P ~0.12
pA <- ret |> group_by(ES_Number, Collection_day) |>
  mutate(slot = if_else(Treatment == "Control", 0, as.numeric(cumsum(Treatment == "Worm")))) |> ungroup() |>
  mutate(xpos = as.numeric(Collection_day) * 5 + slot * 0.7) |>   # control and three apples closer together within a day
  ggplot(aes(xpos, fct_rev(ES_Number))) +
  geom_point(aes(shape = Treatment,
                 fill = case_when(!ITS_retained ~ "missing", Treatment == "Control" ~ "control", TRUE ~ as.character(ES_Number)),
                 colour = if_else(Treatment == "Control", "control", as.character(ES_Number))),
             size = 1.8, stroke = 0.6) +   # controls: dark grey squares; open = no ITS data
  geom_text(aes(label = if_else(Treatment == "Worm", if_else(worm >= 1000, sprintf("%.1fk", worm / 1000), sprintf("%.0f", worm)), "")),
            nudge_y = -0.14, angle = 90, hjust = 1, size = 1.8, colour = "grey35") +   # counts written vertically so they do not collide
  annotate("text", x = 4.3, y = 4.2, hjust = 0, vjust = 1, size = 6.5 / .pt, colour = "grey25", lineheight = 0.95,
           label = sprintf("kept: %d of 36 inoculated (circles),\n%d of 12 controls (squares); open = missing.\nMissing vs kept, median %.0f vs %.0f\nnematodes, %s",
                           sum(wr$ITS_retained), sum(ret$ITS_retained & ret$Treatment == "Control"),
                           median(wr$worm[!wr$ITS_retained]), median(wr$worm[wr$ITS_retained]), fp(mw$p.value))) +
  scale_y_discrete(expand = expansion(add = c(0.7, 1.25))) +   # room above ES1 for the note, without a large gap
  scale_shape_manual(values = c(Control = 22, Worm = 21)) +
  scale_fill_manual(values = c(ES_COL, control = "grey25", missing = "white"), guide = "none") +
  scale_colour_manual(values = c(ES_COL, control = "grey25"), guide = "none") +
  scale_x_continuous(breaks = (1:4) * 5 + 1.05, labels = paste("Day", sub("D", "", DAY_LEVELS))) +   # centred under each day's four symbols
  labs(x = NULL, y = NULL, shape = NULL) +   # no title; statistics inside the panel
  theme_slide(10) + theme(legend.position = "none",
                          axis.line = element_blank(), axis.ticks = element_blank())   # a sample map, not a graph: no axis lines or ticks

## ---- B: bacteria vs fungi in the same pots -------------------------------------------
Wk <- W |> filter(SampleID %in% itsm$bac_id) |> droplevels()
Fk <- its[, sub("_As", "_ITS_apple", Wk$SampleID)]
B  <- cnt[, Wk$SampleID]
Y <- list("Bacterial Shannon" = shannon(B), "Bacterial richness" = colSums(B > 0),
          "Bacterial rare richness (Apple-only classes)" = colSums(B[intersect(rareA, rownames(B)), ] > 0),
          "Fungal Shannon" = shannon(Fk), "Fungal richness" = colSums(Fk > 0))
X  <- model.matrix(~ ES_Number + Collection_day, Wk); k <- qr(X)$rank - 1
rr <- function(v) resid(lm(rank(v) ~ X - 1))
fb <- imap_dfr(Y, function(v, n) { a <- partial_spearman_df(v, Wk$x, ~ ES_Number + Collection_day, Wk)
  ci <- fisher_ci(a[["rho"]], nrow(Wk), k); tibble(metric = n, rho = a[["rho"]], P = a[["P"]], lo = ci[1], hi = ci[2]) }) |>
  mutate(q = p.adjust(P, "BH"))
meng <- function(r1, r2, r12, n) { rm2 <- (r1^2 + r2^2) / 2; f <- min((1 - r12) / (2 * (1 - rm2)), 1); h <- (1 - f * rm2) / (1 - rm2)
  z <- (atanh(r1) - atanh(r2)) * sqrt((n - 3) / (2 * (1 - r12) * h)); 2 * pnorm(-abs(z)) }
rx <- rr(Wk$x)
cmp <- tibble(comparison = c("richness", "Shannon", "rare richness vs fungal richness"),
              b = c("Bacterial richness", "Bacterial Shannon", "Bacterial rare richness (Apple-only classes)"),
              f = c("Fungal richness", "Fungal Shannon", "Fungal richness")) |>
  rowwise() |> mutate(P = meng(cor(rr(Y[[b]]), rx), cor(rr(Y[[f]]), rx), cor(rr(Y[[b]]), rr(Y[[f]])), nrow(Wk) - k)) |>
  ungroup() |> mutate(q = p.adjust(P, "BH"))
print(fb); print(cmp)
## Expected: bacterial richness -0.62 (q 0.004), rare (Apple-only) -0.68 (q 0.002), Shannon -0.29 (n.s.);
##   fungal Shannon -0.15, richness +0.16 (n.s.); bacteria vs fungi richness q ~0.015, Shannon q ~0.61
write_csv(fb, file.path(tab_out, "FigS17B_fungi_bacteria_same_pots.csv")); write_csv(cmp, file.path(tab_out, "FigS17B_difference_tests.csv"))
## colours as in every figure (apple bacteria dark blue, fungi purple, soil brown); no title, note inside at the bottom
GRP_COL <- c(Bacteria = "#005A9C", Fungi = "#6A3D9A", Surface = "#8C5A2B", Deep = "#8C5A2B")
forest <- function(dd, note, xlab) ggplot(dd, aes(rho, fct_rev(factor(metric, levels = metric)), colour = grp)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.5) +
  geom_point(aes(fill = if_else(q < 0.05, grp, "open")), shape = 21, size = 1.6, stroke = 0.7) +
  geom_text(aes(x = 1.08, label = fq(q)), hjust = 0, size = 6.5 / .pt, colour = "grey30") +   # q right of the panel, clear of the CIs
  scale_fill_manual(values = c(GRP_COL, open = "white"), guide = "none") +
  scale_colour_manual(values = GRP_COL, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6)),
                   labels = function(x) sub(" (Apple-only classes)", "\n(Apple-only classes)", x, fixed = TRUE)) +
  coord_cartesian(xlim = c(-1, 1), clip = "off") + labs(x = xlab, y = NULL, subtitle = note) + theme_slide(10) +   # note above the panel
  theme(plot.margin = margin(4, 13, 4, 4, unit = "mm"))   # right margin holds the q values
pB <- forest(fb |> mutate(grp = if_else(grepl("^Fungal", metric), "Fungi", "Bacteria")),
             sprintf("28 apples with both data sets.\nBacteria vs fungi: richness differ, %s;\nShannon do not differ, %s",
                     fq(cmp$q[cmp$comparison == "richness"]), fq(cmp$q[cmp$comparison == "Shannon"])),
             "Partial Spearman \u03c1 with nematodes\n(setup + day, df 21; 95% CI)")

## ---- C: soil layers -----------------------------------------------------------------------
soil <- map_dfr(c("Ss", "Sd"), function(comp) {
  S <- d$meta |> filter(Compartment == comp, Treatment == "Worm", SampleID %in% colnames(cnt)) |> mutate(x = log1p(worm))
  M <- cnt[, S$SampleID]; lab <- c(Ss = "Surface", Sd = "Deep")[[comp]]
  vals <- list(Shannon = shannon(M), "Total richness" = colSums(M > 0), "rare (Global)" = colSums(M[intersect(rareG, rownames(M)), ] > 0))
  imap_dfr(vals, function(v, n) { a <- partial_spearman_df(v, S$x, ~ ES_Number + Collection_day, S); ci <- fisher_ci(a[["rho"]], nrow(S), 5)
    tibble(grp = lab, metric = paste0(lab, ": ", n), rho = a[["rho"]], P = a[["P"]], lo = ci[1], hi = ci[2]) }) |>
    mutate(q = p.adjust(P, "BH"))
})
print(soil)
## Expected: all |rho| <= 0.20, all q >= 0.46
write_csv(soil, file.path(tab_out, "FigS17C_soil.csv"))
soil <- soil |> mutate(metric = sub("Total richness", "total richness", metric))
pC <- forest(soil, "36 pots; 61% of nematodes were in soil;\nBH per layer; rare = Global classes\n(Apple-only classes do not cover soil ASVs)",
             "Partial Spearman \u03c1 with nematodes\nin the same soil (setup + day, df 29; 95% CI)")

## ---- D: fungal richness vs nematodes in the same apples (content of former Fig. S4) -----
fr <- fb |> filter(metric == "Fungal richness"); fsh <- fb |> filter(metric == "Fungal Shannon")
fd <- tibble(SampleID = Wk$SampleID, ES = Wk$ES_Number, worm = Wk$worm, fungal_richness = colSums(Fk > 0))
write_csv(fd, file.path(tab_out, "FigS5D_fungal_richness.csv"))
pD <- ggplot(fd, aes(worm + 1, fungal_richness, colour = ES)) + geom_point(size = 1.3) +
  annotate("text", x = 1, y = Inf, hjust = 0, vjust = 1.15, size = 6.5 / .pt, colour = "grey25", lineheight = 0.95,
           label = sprintf("setup + day adjusted:\nfungal richness \u03c1 = %+.2f, %s\nfungal Shannon \u03c1 = %+.2f, %s", fr$rho, fq(fr$q), fsh$rho, fq(fsh$q))) +
  scale_x_log10(labels = scales::label_math(10^.x, format = log10)) + scale_colour_manual(values = ES_COL, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = "Nematodes in apple (+1)", y = "Fungal ASV richness") +   # no title
  theme_slide(10) + theme(legend.position = c(0.93, 0.86), legend.background = element_blank(),
                          legend.key.size = unit(3, "mm"), legend.spacing.y = unit(0.5, "mm"),
                          legend.margin = margin(0, 0, 0, 0),   # compact legend
                          plot.margin = margin(5, 4, 4, 4, unit = "mm"))   # space below the panel letter
## Expected: fungal richness rho = +0.16, q = 0.504; fungal Shannon rho = -0.15, q = 0.504

pS5 <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A")   # no figure title
ggsave(file.path(fig_out, "FigS5_fungi_soil.png"), pS5, width = 380, height = 250, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(fig_out, "FigS5_fungi_soil.pdf"), pS5, width = 380, height = 250, units = "mm")
message("Saved FigS17 to ", fig_out)
## Manuscript version (170 mm, Fig. S6 text sizes) -> output/manuscript_figures
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
## each panel placed as a whole, so the long labels of B and C do not squeeze A and D;
## the manuscript style is applied here because ms_save() cannot reach inside wrapped panels
s5_style <- function(p) fix_text(p) + th_ms
## B and C: the statistics note sits above the panel (as a subtitle), with room above it for the panel letter
s5_style_top <- function(p) s5_style(p) +
  theme(plot.subtitle = element_text(size = 6.5, colour = "grey25", hjust = 0, lineheight = 0.95,
                                     margin = margin(b = 3, l = 6, unit = "mm")),   # starts to the right of the panel letter
        plot.title.position = "plot", plot.margin = margin(1.5, 13, 4, 4, unit = "mm"))   # top line level with the letter, as in A
pS5_ms <- (wrap_elements(full = s5_style(pA)) | wrap_elements(full = s5_style_top(pB))) +
  plot_layout(widths = c(1, 1))
pS5_ms <- pS5_ms / ((wrap_elements(full = s5_style_top(pC)) | wrap_elements(full = s5_style(pD))) +
  plot_layout(widths = c(1.1, 0.9))) + plot_annotation(tag_levels = "A")
ms_save(pS5_ms, "FigS5", height = 125)   # shorter than before, so the panels are wider than tall
