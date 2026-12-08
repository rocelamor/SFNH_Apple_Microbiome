################################################################################
## FigS2.R  -  Fig. S2: community composition (PCoA) and design-based PERMANOVA
## Manuscript: "Bacterial richness and community dispersion covary with
##   Caenorhabditis elegans abundance in a decomposing apple microbiome"
##
## Produces: Fig. S2 A, B; PERMANOVA tables (incl. the within- and between-cell tests in the legend)
## Input:    data/ (metadata.csv, bac_counts_rarefied14000.csv, bac_taxonomy.csv)
## Output:   output/Tables, output/Figures and output/manuscript_figures
## Run with the working directory set to the repository folder (the folder that
## contains data/ and R/), e.g. open SFNH_Apple_Microbiome.Rproj, then
##   source("R/FigS2.R")
## Run time: a few minutes
################################################################################

## ============================================================================
## Part 1. PCoA of apple and soil communities; PERMANOVA (Fig. S2A, B)
## ============================================================================
local({
library(tidyverse)
library(vegan)
library(ggplot2)
library(patchwork)
library(scales)
library(ggtext)


## =============================================================================
## PATHS
## =============================================================================

## Run this script with the working directory set to the repository root
## (open the repo as an RStudio project, or run `Rscript scripts/<name>.R`
## from the repo root). Place the data files in ./data ; outputs are
## written to ./output/Figures and ./output/Tables.
if (!file.exists(file.path("data", "metadata.csv"))) stop("Set the working directory to the repository folder (the one that contains data/ and R/).")
input_dir <- "data"

output_dir <- "output"

figures_dir <- file.path(output_dir, "Figures")
tables_dir  <- file.path(output_dir, "Tables")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)


## =============================================================================
## 3. INPUT FILES
## =============================================================================

metadata_file <- file.path(
  input_dir,
  "metadata.csv"
)

bacteria_file <- file.path(
  input_dir,
  "bac_counts_rarefied14000.csv"
)


## =============================================================================
## 4. READ DATA
## =============================================================================

metadata <- read_csv(
  metadata_file,
  show_col_types = FALSE
)

bacteria <- read_csv(
  bacteria_file,
  show_col_types = FALSE
)


## =============================================================================
## 5. FORMAT METADATA
## =============================================================================

metadata <- metadata %>%
  mutate(
    
    ES_Number = factor(
      ES_Number,
      levels = c(
        "ES1",
        "ES2",
        "ES3"
      )
    ),
    
    day_num = as.numeric(
      stringr::str_extract(
        as.character(Collection_day),
        "\\d+"
      )
    ),
    
    Collection_day = factor(
      day_num,
      levels = c(
        12,
        15,
        18,
        21
      ),
      labels = c(
        "12D",
        "15D",
        "18D",
        "21D"
      )
    ),
    
    Compartment = factor(
      Compartment,
      levels = c(
        "As",
        "Ss",
        "Sd"
      )
    ),
    
    Treatment = factor(
      Treatment,
      levels = c(
        "Control",
        "Worm"
      )
    )
  )


## =============================================================================
## 6. COLOURS
## =============================================================================

ES_COL <- c(
  "ES1" = "#264653",
  "ES2" = "#2a9d8f",
  "ES3" = "#e76f51"
)

REGION_COL <- c(
  "Apple" = "#005A9C",   # apple = dark blue, soil = brown, in every figure
  "Soil" = "#8C5A2B"
)


## =============================================================================
## 7. PUBLICATION THEME
## =============================================================================

theme_sfnh <- function(
    base_size = 14
) {
  
  theme_classic(
    base_size = base_size,
    base_family = "sans"
  ) +
    
    theme(
      
      text = element_text(
        family = "sans",
        colour = "black"
      ),
      
      axis.title = element_text(
        size = base_size + 1,
        colour = "black"
      ),
      
      axis.text = element_text(
        size = base_size,
        colour = "black"
      ),
      
      axis.line = element_line(
        linewidth = 0.6,
        colour = "black"
      ),
      
      axis.ticks = element_line(
        linewidth = 0.6,
        colour = "black"
      ),
      
      legend.title = element_blank(),
      
      legend.text = element_text(
        size = base_size - 1
      ),
      
      legend.position = "top",
      
      strip.background = element_rect(
        fill = "white",
        colour = "black",
        linewidth = 0.5
      ),
      
      strip.text = element_text(
        size = base_size + 1,
        face = "bold"
      ),
      
      plot.margin = margin(
        8,
        10,
        8,
        10
      )
    )
}


## =============================================================================
## 8. PREPARE BACTERIAL COUNT MATRIX
## =============================================================================

## First column contains ASV IDs

asv_id_col <- colnames(
  bacteria
)[1]


## ASVs = rows, samples = columns

bac_matrix <- bacteria %>%
  column_to_rownames(
    var = asv_id_col
  ) %>%
  as.matrix()


storage.mode(
  bac_matrix
) <- "numeric"


## Transpose:
## samples = rows
## ASVs = columns

bac_samples <- t(
  bac_matrix
)


cat(
  "\nRaw bacterial matrix:\n"
)

print(
  dim(
    bac_samples
  )
)


## =============================================================================
## 9. MATCH COUNT TABLE TO METADATA
## =============================================================================

common_samples <- intersect(
  rownames(
    bac_samples
  ),
  metadata$SampleID
)


cat(
  "\nSamples shared between bacterial table and metadata:",
  length(
    common_samples
  ),
  "\n"
)


bac_samples <- bac_samples[
  common_samples,
  ,
  drop = FALSE
]


metadata_bac <- metadata %>%
  
  filter(
    SampleID %in%
      common_samples
  ) %>%
  
  arrange(
    match(
      SampleID,
      rownames(
        bac_samples
      )
    )
  )


stopifnot(
  identical(
    metadata_bac$SampleID,
    rownames(
      bac_samples
    )
  )
)


cat(
  "Final bacterial samples:",
  nrow(
    bac_samples
  ),
  "\n"
)

cat(
  "Final ASVs:",
  ncol(
    bac_samples
  ),
  "\n"
)


################################################################################
################################################################################
##
## AM_FigS2A
##
## OVERALL BACTERIAL COMMUNITY STRUCTURE
##
## IMPORTANT:
## Soil surface (Ss) and deep soil (Sd) are NOT summed into synthetic samples.
## They remain independent bacterial-community samples and are assigned
## the same plotting/statistical region label: Soil.
##
################################################################################
################################################################################


## =============================================================================
## 10. BRAY-CURTIS DISTANCE
## =============================================================================

bray_all <- vegdist(
  bac_samples,
  method = "bray"
)


## =============================================================================
## 11. PCoA
## =============================================================================

pcoa_all <- cmdscale(
  bray_all,
  k = 2,
  eig = TRUE
)


## =============================================================================
## 12. VARIANCE REPRESENTED BY PCoA AXES
## =============================================================================

eig_all <- pcoa_all$eig


var_all <- eig_all[
  eig_all > 0
] /
  
  sum(
    eig_all[
      eig_all > 0
    ]
  ) *
  
  100


PC1_all <- round(
  var_all[
    1
  ],
  1
)


PC2_all <- round(
  var_all[
    2
  ],
  1
)


## =============================================================================
## 13. PCoA DATAFRAME
## =============================================================================

pcoa_all_df <- as.data.frame(
  pcoa_all$points
)


colnames(
  pcoa_all_df
) <- c(
  "PCoA1",
  "PCoA2"
)


pcoa_all_df$SampleID <- rownames(
  pcoa_all_df
)


pcoa_all_df <- pcoa_all_df %>%
  
  left_join(
    metadata_bac,
    by = "SampleID"
  ) %>%
  
  mutate(
    
    Region = case_when(
      as.character(Compartment) == "As" ~ "Apple",
      as.character(Compartment) %in% c("Ss", "Sd") ~ "Soil",
      TRUE ~ NA_character_
    ),
    
    Region = factor(
      Region,
      levels = c(
        "Apple",
        "Soil"
      )
    )
  )


## =============================================================================
## 14. MARGINAL PERMANOVA — PANEL A
##
## Question:
##
## Does region (Apple vs Soil) explain bacterial community composition
## after accounting for:
##
##   ES_Number
##   Collection_day
##   Treatment
##
## by = "margin" means each term is evaluated while the other terms
## remain in the model.
##
## =============================================================================

perm_data_A <- metadata_bac %>%
  mutate(
    
    Region = case_when(
      as.character(Compartment) == "As" ~ "Apple",
      as.character(Compartment) %in% c("Ss", "Sd") ~ "Soil",
      TRUE ~ NA_character_
    ),
    
    Region = factor(
      Region,
      levels = c(
        "Apple",
        "Soil"
      )
    )
  )


stopifnot(
  !any(is.na(perm_data_A$Region)),
  identical(
    perm_data_A$SampleID,
    labels(
      bray_all
    )
  )
)

cat(
  "\nAM_FigS2A region counts:\n"
)

print(
  table(
    perm_data_A$Region
  )
)


set.seed(
  1
)


perm_A <- adonis2(
  bray_all ~
    ES_Number +
    Collection_day +
    Treatment +
    Region,
  data = perm_data_A,
  permutations = 9999,
  by = "margin"
)


cat(
  "\n============================================================\n",
  "AM_FigS2A — MARGINAL PERMANOVA\n",
  "============================================================\n"
)


print(
  perm_A
)


## Extract Apple-vs-Soil region result

R2_A <- perm_A[
  "Region",
  "R2"
]


P_A <- perm_A[
  "Region",
  "Pr(>F)"
]


cat(
  sprintf(
    "\nRegion (Apple vs Soil): R2 = %.3f, P = %.6f\n",
    R2_A,
    P_A
  )
)


## Save full PERMANOVA table

perm_A_table <- as.data.frame(
  perm_A
) %>%
  rownames_to_column(
    "term"
  )


write_csv(
  perm_A_table,
  file.path(
    tables_dir,
    "AM_FigS2A_PERMANOVA.csv"
  )
)


## =============================================================================
## 15. PANEL A STATISTIC LABEL
## =============================================================================

perm_label_A <- paste0(   # two lines, bottom left, clear of the points (one line was cut off at the panel edge)
  "PERMANOVA, apple vs soil<br>R<sup>2</sup> = ", sprintf("%.3f", R2_A), ", ",
  "<i>P</i> ",
  ifelse(
    P_A < 0.001,
    "&lt; 0.001",
    paste0("= ", sprintf("%.3f", P_A))
  )
)

## =============================================================================
## 16. AM_FigS2A
## =============================================================================

p2a <- ggplot(
  pcoa_all_df,
  aes(
    x = PCoA1,
    y = PCoA2,
    colour = Region
  )
) +
  
  geom_point(
    size = 1.2,
    alpha = 0.75
  ) +
  
  ggtext::geom_richtext(
    data = data.frame(
      x = -Inf,
      y = -Inf,
      label = perm_label_A
    ),
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    show.legend = FALSE,
    hjust = -0.03,
    vjust = -0.4,
    family = "sans",
    size = 6.5 / .pt,
    colour = "grey25",
    fill = NA,
    label.colour = NA,
    label.padding = unit(0, "lines"),
    lineheight = 1.15
  ) +
  
  scale_colour_manual(
    values = REGION_COL,
    name = NULL
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.08,
        0.08
      )
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.30,   # room for the two-line PERMANOVA note
        0.08
      )
    )
  ) +
  
  labs(
    x = paste0(
      "PCoA1 (",
      PC1_all,
      "%)"
    ),
    
    y = paste0(
      "PCoA2 (",
      PC2_all,
      "%)"
    )
  ) +
  
  theme_sfnh(
    base_size = 14
  ) +
  
  guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  theme(
    legend.position = "top",
    ## compact legend, so the panels are not pushed down and shrunk
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1, "mm"),
    legend.key.size = unit(3, "mm"),
    legend.spacing.x = unit(1, "mm")
  )


p2a


################################################################################
################################################################################
##
## AM_FigS2B
##
## APPLE BACTERIAL COMMUNITY STRUCTURE
##
## nematode-inoculated pots only
##
################################################################################
################################################################################


## =============================================================================
## 17. APPLE / NEMATODE-INOCULATED SAMPLES
##
## We use only nematode-inoculated pots here because local apple nematode abundance is
## the biological predictor.
##
## n should be 36.
## =============================================================================

apple_worm_meta <- metadata_bac %>%
  
  filter(
    Compartment == "As",
    Treatment == "Worm"
  ) %>%
  
  arrange(
    match(
      SampleID,
      rownames(
        bac_samples
      )
    )
  ) %>%
  
  mutate(
    apple_worms = worm,
    
    worm_log1p = log1p(
      worm
    )
  )


apple_worm_ids <- apple_worm_meta$SampleID


bac_apple_worm <- bac_samples[
  apple_worm_ids,
  ,
  drop = FALSE
]


stopifnot(
  identical(
    apple_worm_meta$SampleID,
    rownames(
      bac_apple_worm
    )
  )
)


cat(
  "\nApple/nematode-inoculated samples for AM_FigS2B:",
  nrow(
    apple_worm_meta
  ),
  "\n"
)


## =============================================================================
## 18. BRAY-CURTIS — APPLE/WORM
## =============================================================================

bray_apple_worm <- vegdist(
  bac_apple_worm,
  method = "bray"
)


## =============================================================================
## 19. PCoA — APPLE/WORM
## =============================================================================

pcoa_apple_worm <- cmdscale(
  bray_apple_worm,
  k = 2,
  eig = TRUE
)


## =============================================================================
## 20. VARIANCE REPRESENTED BY PCoA AXES
## =============================================================================

eig_apple <- pcoa_apple_worm$eig


var_apple <- eig_apple[
  eig_apple > 0
] /
  
  sum(
    eig_apple[
      eig_apple > 0
    ]
  ) *
  
  100


PC1_apple <- round(
  var_apple[
    1
  ],
  1
)


PC2_apple <- round(
  var_apple[
    2
  ],
  1
)


## =============================================================================
## 21. APPLE PCoA DATAFRAME
## =============================================================================

pcoa_apple_df <- as.data.frame(
  pcoa_apple_worm$points
)


colnames(
  pcoa_apple_df
) <- c(
  "PCoA1",
  "PCoA2"
)


pcoa_apple_df$SampleID <- rownames(
  pcoa_apple_df
)


pcoa_apple_df <- pcoa_apple_df %>%
  
  left_join(
    apple_worm_meta,
    by = "SampleID"
  )


## =============================================================================
## 22. PERMANOVA — PANEL B (design-based; R1 minor 11, changed 4 Dec 2026)
##
## Nematode abundance in the apple (worm_log1p) is tested with permutations that
## follow the design (12 setup x day cells, 3 inoculated apples each):
##   Within cells : bray ~ cell + worm_log1p; apples permuted only within their cell
##   Between cells: the 12 cell-mean abundances permuted among the cells, with each
##                  apple's deviation from its cell mean kept in the model
## The submitted test (ES + day + worm_log1p, free permutation; R2 0.044, P 0.019)
## is still computed and saved for reference, but it is not plotted.
## =============================================================================

stopifnot(identical(apple_worm_meta$SampleID, labels(bray_apple_worm)))

apple_worm_meta <- apple_worm_meta %>%
  mutate(
    cell         = factor(paste(ES_Number, Collection_day, sep = "_")),
    worm_between = ave(worm_log1p, cell),
    worm_within  = worm_log1p - worm_between
  )

## Same sample order (setup, day, pot) and seeds as R1minor11_PERMANOVA_design.R,
## so the values below equal that script's output (Table S4).
ord_B      <- order(apple_worm_meta$ES_Number, apple_worm_meta$Collection_day, apple_worm_meta$Pot_Replicate)
perm_meta  <- apple_worm_meta[ord_B, ]
bray_perm  <- as.dist(as.matrix(bray_apple_worm)[ord_B, ord_B])

## (a) As submitted, for reference only (not plotted)
set.seed(1)
perm_B_free <- adonis2(
  bray_perm ~ ES_Number + Collection_day + worm_log1p,
  data = perm_meta, permutations = 9999, by = "margin"
)

## (b) Within cells: permutation restricted to apples of the same cell
set.seed(1)
perm_B_within <- adonis2(
  bray_perm ~ cell + worm_log1p,
  data = perm_meta, by = "terms",
  permutations = permute::how(blocks = perm_meta$cell, nperm = 9999)
)

## (c) Between cells: pseudo-F for the cell-mean term given the within-cell term;
##     the 12 cell means are permuted among the cells
gower_centre <- function(D) {
  A <- -0.5 * as.matrix(D)^2
  J <- diag(nrow(A)) - 1 / nrow(A)
  J %*% A %*% J
}
pseudoF <- function(G, Xbase, Xfull) {
  H   <- function(X) X %*% MASS::ginv(X)
  tot <- sum(diag(G))
  ssf <- sum(diag(H(Xfull) %*% G))
  ssr <- sum(diag(H(Xbase) %*% G))
  dft <- qr(Xfull)$rank - qr(Xbase)$rank
  dfe <- nrow(G) - qr(Xfull)$rank
  c(F = ((ssf - ssr) / dft) / ((tot - ssf) / dfe), R2 = (ssf - ssr) / tot)
}
G_B         <- gower_centre(bray_perm)
X_base      <- model.matrix(~ worm_within, perm_meta)
F_between   <- function(xb) pseudoF(G_B, X_base, cbind(X_base, xb))
obs_between <- F_between(perm_meta$worm_between)
cell_means  <- tapply(perm_meta$worm_log1p, perm_meta$cell, mean)
set.seed(3)
null_between <- replicate(
  9999,
  F_between(unname(sample(cell_means)[as.integer(perm_meta$cell)]))["F"]
)

R2_B_within  <- perm_B_within["worm_log1p", "R2"]
P_B_within   <- perm_B_within["worm_log1p", "Pr(>F)"]
R2_B_between <- obs_between[["R2"]]
P_B_between  <- (sum(null_between >= obs_between[["F"]] - 1e-12) + 1) / (9999 + 1)

perm_B_table <- tibble(
  test = c("As submitted: ES + day + nematodes, free permutation (not plotted)",
           "Within cells: cell + nematodes, permuted within cells",
           "Between cells: cell-mean nematodes | within-cell deviation, cell means permuted"),
  F  = c(perm_B_free["worm_log1p", "F"], perm_B_within["worm_log1p", "F"], obs_between[["F"]]),
  R2 = c(perm_B_free["worm_log1p", "R2"], R2_B_within, R2_B_between),
  P  = c(perm_B_free["worm_log1p", "Pr(>F)"], P_B_within, P_B_between)
)

cat(
  "\n============================================================\n",
  "AM_FigS2B — DESIGN-BASED PERMANOVA\n",
  "============================================================\n"
)
print(perm_B_table, width = Inf)
## Expected: within cells R2 0.024, P ~0.084; between cells R2 0.092, P ~0.12;
##           as submitted R2 0.044, P ~0.017-0.019 (permutation noise)

write_csv(
  perm_B_table,
  file.path(tables_dir, "AM_FigS2B_PERMANOVA.csv")
)


## =============================================================================
## 23. PANEL B STATISTIC LABEL
## =============================================================================
## Permutation P values are shown to two decimals: they vary by about +/-0.003 between
## runs (9999 permutations), so the figure stays consistent with Table S4 (P 0.084, 0.12).
fmtP <- function(p) ifelse(p < 0.001, "&lt; 0.001", paste0("= ", sprintf("%.2f", p)))

perm_label_B <- paste0(
  "PERMANOVA, nematodes in apple<br>",
  "Within cells: R<sup>2</sup> = ", sprintf("%.3f", R2_B_within),
  ", <i>P</i> ", fmtP(P_B_within), "<br>",
  "Between cells: R<sup>2</sup> = ", sprintf("%.3f", R2_B_between),
  ", <i>P</i> ", fmtP(P_B_between)
)


## =============================================================================
## 24. AM_FigS2B
## =============================================================================

p2b <- ggplot(
  pcoa_apple_df,
  aes(
    x = PCoA1,
    y = PCoA2,
    colour = ES_Number,
    shape = Collection_day
  )
) +
  
  geom_point(
    size = 1.5,
    alpha = 0.85,
    stroke = 0.5
  ) +
  ggtext::geom_richtext(
    data = data.frame(
      x = Inf,
      y = Inf,
      label = perm_label_B
    ),
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    show.legend = FALSE,
    hjust = 1.05,
    vjust = 1.15,
    family = "sans",
    size = 6.5 / .pt,
    colour = "grey25",
    fill = NA,
    label.colour = NA,
    label.padding = unit(0, "lines"),
    lineheight = 1.15
  ) +
  
  scale_colour_manual(
    values = ES_COL,
    name = "Ecological setup"
  ) +
  
  scale_shape_manual(
    values = c(
      "12D" = 16,
      "15D" = 17,
      "18D" = 15,
      "21D" = 18
    ),
    name = "Collection day"
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.08,
        0.08
      )
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.08,
        0.20
      )
    )
  ) +
  
  labs(
    x = paste0(
      "PCoA1 (",
      PC1_apple,
      "%)"
    ),
    
    y = paste0(
      "PCoA2 (",
      PC2_apple,
      "%)"
    )
  ) +
  
  theme_sfnh(
    base_size = 14
  ) +
  
  theme(
    legend.position = "right",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.box = "vertical",
    ## compact legends (as in the manuscript version), so the panel keeps its width
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1.5, "mm"),
    legend.key.size = unit(3.2, "mm"),
    legend.spacing.y = unit(2.5, "mm")
  )


p2b


################################################################################
################################################################################
##
## 25. COMBINE FIGURE S2
##
################################################################################
################################################################################

fig2 <- (
  p2a |
    p2b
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
      size = 18
    )
  )


fig2

## Manuscript version (Fig. S2; 170 mm, Fig. S6 text sizes) -> output/manuscript_figures
source(file.path("R", "helpers", "ms_theme.R"), local = TRUE)
ms_save(fig2, "FigS2", height = 84)


################################################################################
################################################################################
##
## 26. SAVE INDIVIDUAL PANELS
##
################################################################################
################################################################################

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2A_Overall_Bacterial_PCoA.pdf"
  ),
  plot = p2a,
  width = 140,
  height = 115,
  units = "mm"
)


ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2A_Overall_Bacterial_PCoA.png"
  ),
  plot = p2a,
  width = 140,
  height = 115,
  units = "mm",
  dpi = 600,
  bg = "white"
)


ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2B_Apple_Bacterial_PCoA.pdf"
  ),
  plot = p2b,
  width = 140,
  height = 115,
  units = "mm"
)


ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2B_Apple_Bacterial_PCoA.png"
  ),
  plot = p2b,
  width = 140,
  height = 115,
  units = "mm",
  dpi = 600,
  bg = "white"
)


################################################################################
################################################################################
##
## 27. SAVE FINAL COMBINED FIGURE
##
################################################################################
################################################################################

ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2_Bacterial_Community_Structure.pdf"
  ),
  plot = fig2,
  width = 330,
  height = 130,
  units = "mm"
)


ggsave(
  filename = file.path(
    figures_dir,
    "AM_FigS2_Bacterial_Community_Structure.png"
  ),
  plot = fig2,
  width = 300,
  height = 125,
  units = "mm",
  dpi = 600,
  bg = "white"
)


################################################################################
################################################################################
##
## 28. SAVE SESSION INFORMATION
##
################################################################################
################################################################################

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    output_dir,
    "AM_FigS2_sessionInfo.txt"
  )
)


cat(
  "\n============================================================\n",
  "FIGURE S2 COMPLETE\n",
  "============================================================\n\n"
)


cat(
  "Panel A:\n",
  sprintf(
    "Region (Apple vs Soil) | ES + day + treatment: R2 = %.3f, P = %.6f\n\n",
    R2_A,
    P_A
  )
)


cat(
  "Panel B:\n",
  sprintf(
    "Nematodes in apple | within cells: R2 = %.3f, P = %.4f; between cells: R2 = %.3f, P = %.4f\n\n",
    R2_B_within,
    P_B_within,
    R2_B_between,
    P_B_between
  )
)


cat(
  "Saved to:\n",
  figures_dir,
  "\n"
)
invisible(NULL)
})

## ============================================================================
## Part 2. Design-based PERMANOVA within and between setup x day cells (Fig. S2 legend)
## ============================================================================
local({
if (!exists("project_dir")) project_dir <- "."
source(file.path(project_dir, "R", "helpers", "helpers_extra.R"), local = TRUE)

Wp <- W |> mutate(x_between = ave(x, cell), x_within = x - x_between)
DL_ <- list(`Bray-Curtis` = vegdist(rel_ab(Wp$SampleID), "bray"),
            Jaccard = vegdist((t(cnt[, Wp$SampleID]) > 0) * 1, "jaccard", binary = TRUE))
res <- map_dfr(names(DL_), function(nm) {
  D <- DL_[[nm]]
  set.seed(1)
  a1 <- adonis2(D ~ ES_Number + Collection_day + x, data = Wp, by = "terms", permutations = 9999)
  set.seed(1)
  a2 <- adonis2(D ~ cell + x, data = Wp, by = "terms", permutations = how(blocks = Wp$cell, nperm = 9999))
  ## between cells: pseudo-F for x_between given x_within; cell means permuted among the 12 cells
  G  <- gower_centre(D); Xr <- model.matrix(~ x_within, Wp)
  Fb <- function(xb) pseudoF(G, Xr, cbind(Xr, xb))
  obs <- Fb(Wp$x_between); cmeans <- tapply(Wp$x, Wp$cell, mean)
  set.seed(3)
  nullF <- replicate(9999, Fb(unname(sample(cmeans)[as.integer(Wp$cell)]))["F"])
  tibble(distance = nm,
         model = c("setup + day + nematodes", "cell + nematodes", "cell-mean nematodes | within-cell deviation"),
         permutation = c("free, samples permuted (as submitted)", "within cells (restricted)", "cell means permuted among the 12 cells"),
         F  = c(a1["x", "F"], a2["x", "F"], obs[["F"]]),
         R2 = c(a1["x", "R2"], a2["x", "R2"], obs[["R2"]]),
         P  = c(a1["x", "Pr(>F)"], a2["x", "Pr(>F)"], (sum(nullF >= obs[["F"]] - 1e-12) + 1) / 10000))
})
print(res, width = Inf)
write_csv(res, file.path(tab_out, "R1minor11_PERMANOVA_design.csv"))
## Expected: Bray  F 2.449 R2 0.044 P ~0.017 (submitted 0.019) | F 1.493 R2 0.024 P ~0.084 | F 3.430 R2 0.092 P ~0.12
##                    Jacc. F 1.337 R2 0.031 P ~0.073 | F 1.153 R2 0.025 P ~0.043 | F 1.983 R2 0.055 P ~0.17
invisible(NULL)
})
