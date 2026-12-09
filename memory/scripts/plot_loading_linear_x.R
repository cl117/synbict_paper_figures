#!/usr/bin/env Rscript
# Library loading time and memory vs library size, with a LINEAR x axis
# (plot_memory_row.py draws the same data log-log).
#
# Default: y is linear too. A relationship linear in N is then a straight line,
# but both SYNBICT 2 series sit on the x axis next to SYNBICT 1.
# --log-y: log y axis. A straight line would then be exponential growth, so
# linear relationships show as curves that flatten.
#
# usage, from memory/:
#   Rscript scripts/plot_loading_linear_x.R [--log-y] [real.json] [synth.json] [out_prefix]

suppressPackageStartupMessages({
  library(ggplot2)
  library(jsonlite)
  library(cowplot)
  library(scales)
})

args   <- commandArgs(trailingOnly = TRUE)
log_y  <- "--log-y" %in% args
args   <- setdiff(args, "--log-y")
real   <- if (length(args) >= 1) args[1] else "data/loading_real.json"
synth  <- if (length(args) >= 2) args[2] else "data/loading.json"
prefix <- if (length(args) >= 3) args[3] else if (log_y) "figure_loading_linear_x" else "figure_loading_linear"

STAGES <- c(
  v1       = "SYNBICT 1: load library\n+ build trie (every process)",
  v2_build = "SYNBICT 2: build store\n(-bi, once per library)",
  v2_open  = "SYNBICT 2: open store (every process)"
)
COLOURS   <- setNames(c("#9E9E9E", "#56B4E9", "#0072B2"), STAGES)
LINETYPES <- setNames(c("solid", "dashed", "solid"), STAGES)
SHAPES    <- setNames(c(21, 22, 21), STAGES)

read_rows <- function(path, series) {
  rows <- fromJSON(path, simplifyVector = FALSE)
  do.call(rbind, lapply(rows, function(r) {
    do.call(rbind, lapply(names(STAGES), function(stage) {
      v <- r[[stage]]
      if (is.null(v$seconds) || is.null(v$peak_mb)) return(NULL)
      data.frame(parts = r$parts, stage = STAGES[[stage]], series = series,
                 seconds = v$seconds, peak_mb = v$peak_mb)
    }))
  }))
}

real_rows  <- read_rows(real, "real")
synth_rows <- read_rows(synth, "replicated")
d <- rbind(real_rows, synth_rows)
d$stage <- factor(d$stage, levels = STAGES)
d <- d[order(d$parts), ]
real_max <- max(real_rows$parts)

SERIES <- c(real       = sprintf("real jet parts (to %s)", comma(real_max)),
            replicated = "replicated library")
d$series <- factor(SERIES[d$series], levels = SERIES)

if (log_y) {
  y_scale <- list(
    scale_y_log10(labels = label_log(), breaks = 10^(-4:5)),
    annotation_logticks(sides = "l", colour = "#888888", linewidth = 0.3,
                        short = unit(1, "mm"), mid = unit(1.5, "mm"), long = unit(2, "mm")))
  legend_just <- c(1, 0.5)
  legend_pos  <- list(stage = c(1, 0.42), series = c(1, 0.66))
} else {
  y_scale <- list(scale_y_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.05))))
  legend_just <- c(0, 1)
  legend_pos  <- list(stage = c(0.03, 1), series = c(0.03, 1))
}

panel <- function(field, ylab, title, legend) {
  d$y <- d[[field]]
  rep_d  <- d[d$series == SERIES[["replicated"]], ]
  real_d <- d[d$series == SERIES[["real"]], ]
  p <- ggplot(mapping = aes(parts, y, colour = stage, linetype = stage, shape = stage)) +
    geom_vline(xintercept = real_max, colour = "#BBBBBB", linewidth = 0.4, linetype = "dotted") +
    geom_line(data = rep_d, linewidth = 0.6, alpha = 0.85) +
    geom_point(data = rep_d, aes(alpha = series), fill = "white", size = 2.4, stroke = 0.9) +
    geom_line(data = real_d, linewidth = 1.1) +
    geom_point(data = real_d, aes(fill = stage, alpha = series), size = 2.6, stroke = 0.9) +
    scale_colour_manual(values = COLOURS, name = NULL) +
    scale_fill_manual(values = COLOURS, guide = "none") +
    scale_linetype_manual(values = LINETYPES, name = NULL) +
    scale_shape_manual(values = SHAPES, name = NULL) +
    # alpha is constant; the scale exists only to carry the series legend
    scale_alpha_manual(values = setNames(c(1, 1), SERIES), breaks = unname(SERIES),
                       name = "Library series",
                       guide = guide_legend(override.aes = list(
                         shape = 21, colour = "#555555", linetype = 0,
                         fill = c("#555555", "white")))) +
    scale_x_continuous(labels = comma, breaks = seq(0, 30000, 5000),
                       expand = expansion(mult = c(0.02, 0.04))) +
    y_scale +
    labs(x = "Library size (parts)", y = ylab, title = title) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0),
          panel.grid.major.y = element_line(colour = "#CCCCCC", linewidth = 0.35, linetype = "dashed"),
          legend.position = "inside", legend.justification = legend_just,
          legend.position.inside = legend_pos[[legend]],
          legend.background = element_blank(), legend.key = element_blank(),
          legend.text = element_text(size = 7.5), legend.title = element_text(size = 7.5),
          legend.key.height = unit(6.5, "mm"), legend.key.width = unit(9, "mm"),
          plot.margin = margin(8, 10, 4, 6))
  if (legend == "stage") p + guides(alpha = "none")
  else p + guides(colour = "none", linetype = "none", shape = "none") +
        theme(legend.key.height = unit(4, "mm"))
}

fig <- plot_grid(
  panel("seconds", "Time (s)", "Library Loading Time", "stage"),
  panel("peak_mb", "Peak memory (MB)", "Library Loading Memory", "series"),
  nrow = 1, labels = c("a", "b"), label_size = 16)

ggsave(paste0(prefix, ".pdf"), fig, width = 9, height = 3.8)
ggsave(paste0(prefix, ".png"), fig, width = 9, height = 3.8, dpi = 300)
cat("wrote", paste0(prefix, c(".pdf", ".png")), "\n")
