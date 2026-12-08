################################################################################
## ms_theme.R  -  one look for every manuscript figure (6 Dec 2026)
##
## Text sizes copy Fig. S6 (the reference the professors approved):
##   axis titles 8 pt, axis numbers 6.5 pt, legends and in-panel statistics 6.5 pt,
##   dense labels 6 pt, panel letters 11 pt bold. No panel or figure titles.
## Size: 170 mm wide (BMC full page width), height per figure (max 225 mm).
## Output: PDF + 600 dpi TIFF (LZW) + PNG preview in
##         output/manuscript_figures/
##
## Use at the end of a figure script:
##   source(file.path("R", "helpers", "ms_theme.R"))
##   ms_save(fig, "Fig4", height = 163)
################################################################################
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

FS_LABEL  <- 9    # same as Fig. 3
FS_TICK   <- 8    # same as Fig. 3
FS_LEGEND <- 8
FS_NOTE   <- 6.5
FS_MIN    <- 6
FS_LETTER <- 11
COL_APPLE <- "#005A9C"   # dark blue (Okabe-Ito blue darkened), colourblind-safe
COL_SOIL  <- "#8C5A2B"   # brown
COL_FUNGI <- "#6A3D9A"   # purple
MS_W      <- 170         # mm
MS_DIR    <- file.path("output", "manuscript_figures")
dir.create(MS_DIR, showWarnings = FALSE, recursive = TRUE)

## size for annotate()/geom_text() in mm, from points
note_mm <- FS_NOTE / .pt
min_mm  <- FS_MIN / .pt

th_ms <- theme(
  text          = element_text(size = FS_LABEL),
  axis.title    = element_text(size = FS_LABEL),
  axis.text     = element_text(size = FS_TICK, colour = "black"),
  legend.text   = element_text(size = FS_NOTE),
  legend.title  = element_text(size = FS_NOTE),
  strip.text    = element_text(size = FS_LABEL, face = "bold"),
  strip.background = element_blank(),                 # no boxes around ES1-ES3
  plot.tag      = element_text(size = FS_LETTER, face = "bold"),
  plot.title    = element_blank(),
  plot.subtitle = element_blank(),
  plot.caption  = element_text(size = FS_NOTE, hjust = 0, colour = "grey25")
)

## text layers (geom_text / annotate("text")) to the note size, never below FS_MIN
fix_text <- function(p) {
  if (inherits(p, "patchwork") && length(p$patches$plots))
    p$patches$plots <- lapply(p$patches$plots, fix_text)
  if (inherits(p, "ggplot"))
    for (i in seq_along(p$layers)) {
      g <- p$layers[[i]]$geom
      if (inherits(g, "GeomText") || inherits(g, "GeomLabel")) {
        s <- p$layers[[i]]$aes_params$size
        p$layers[[i]]$aes_params$size <- if (!is.null(s) && s * .pt < FS_NOTE - 0.3) min_mm else note_mm
      }
    }
  p
}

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

ms_save <- function(p, name, height, keep_caption = FALSE) {
  p <- fix_text(p)
  if (inherits(p, "patchwork")) {                     # drop any figure title / subtitle / caption
    for (k in c("title", "subtitle", if (!keep_caption) "caption")) p$patches$annotation[k] <- list(NULL)
    p <- p & th_ms
  } else {
    p <- p + th_ms
    if (!keep_caption) p <- p + labs(caption = NULL)
  }
  save_pdf(file.path(MS_DIR, paste0(name, ".pdf")), p, MS_W, height)
  ggsave(file.path(MS_DIR, paste0(name, ".tiff")), p, width = MS_W, height = height, units = "mm",
         dpi = 600, compression = "lzw", bg = "white")
  ggsave(file.path(MS_DIR, paste0(name, ".png")),  p, width = MS_W, height = height, units = "mm",
         dpi = 300, bg = "white")
  message(sprintf("saved %s: %d x %d mm  ->  %s", name, MS_W, height, MS_DIR))
  invisible(p)
}
