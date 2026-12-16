# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Shared palette and figure specification (JTM: 180 mm double column, 8 pt body)
suppressPackageStartupMessages({library(ggplot2)})

## semantic colours (Okabe-Ito, colour-blind safe)
PAL <- c(
  disease   = "#D55E00",   # PSC / CCA
  control   = "#0072B2",   # normal liver / surrounding
  hepatocyte= "#009E73",
  hsc       = "#CC79A7",
  cholangio = "#E69F00",
  immune    = "#56B4E9",
  macrophage= "#56B4E9",
  neutral   = "#7F8C8D",
  light     = "#D5D8DC",
  dark      = "#2C3E50"
)
PAL_GROUP <- c(PSC = PAL[["disease"]], Normal = PAL[["control"]])
PAL_CELL  <- c(Hepatocyte = PAL[["hepatocyte"]], HSC = PAL[["hsc"]],
               Cholangiocyte = PAL[["cholangio"]], Macrophage = PAL[["macrophage"]])

## base theme
theme_fig <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title   = element_text(size = base_size, face = "bold", hjust = 0),
      plot.subtitle= element_text(size = base_size - 1.2, colour = "grey35"),
      axis.title   = element_text(size = base_size),
      axis.text    = element_text(size = base_size - 1.3, colour = "grey15"),
      legend.title = element_text(size = base_size - 1),
      legend.text  = element_text(size = base_size - 1.3),
      legend.key.size = unit(0.28, "cm"),
      strip.text   = element_text(size = base_size - 1.2),
      panel.grid   = element_blank(),
      axis.line    = element_line(linewidth = 0.28),
      axis.ticks   = element_line(linewidth = 0.25),
      plot.margin  = margin(2, 2, 2, 2)
    )
}

## save helper: 180 mm double column (or 85 mm single), vector PDF + 300 dpi PNG
save_fig <- function(plot, name, width_mm = 180, height_mm = 120, dir) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = w, height = h, dpi = 300)
  invisible(list(pdf = file.path(dir, paste0(name, ".pdf")),
                 png = file.path(dir, paste0(name, ".png"))))
}

## save one panel as a standalone PDF (vector) with its letter, for manual assembly
save_panel <- function(p, name, w_mm, h_mm, tag, dir) {
  if (!is.null(tag)) p <- p + labs(tag = tag) &
    theme(plot.tag = element_text(size = 9, face = "bold"))
  ggsave(file.path(dir, paste0(name, ".pdf")), p,
         width = w_mm / 25.4, height = h_mm / 25.4, device = cairo_pdf)
  invisible(NULL)
}
