#!/usr/bin/env Rscript
# Combined Figure 2: the original 2x3 boxplots PLUS a per-plasmid dominance row
# PLUS the loading/memory row.
# Row 1  tool comparison (BLASTN fast & accurate)          a b c
# Row 2  per-plasmid dominance (what equal medians hide)   d e
# Row 3  BLASTN vs BLASTN (exact / similar / +Prokka)      f g h
# Row 4  library loading and annotation memory             i j k   (composited PNG)
# Boxplot logic copied from plot_figure_2_synbict_sample.R; dominance from
# plot_dominance.R. BLASTN data read from addgene_summary_seed11.csv (word_size 11).
# The original plot_figure_2_synbict_sample.R is left unchanged.
suppressMessages({
  library(dplyr); library(ggplot2); library(tidyr)
  library(cowplot)
})
set.seed(1)

# ── data ─────────────────────────────────────────────────────────────────────
# Optional args: Rscript plot_figure_2_combined.R <synbict_summary.csv> <all_tools.csv> [out.png] [blast_prokka.csv]
# blast_prokka.csv (addgene_summary.csv format, method blast_similar_prokka_all) replaces the
# blast_similar_prokka_all rows of addgene_summary.csv for the plasmids it covers.
args       <- commandArgs(trailingOnly = TRUE)
synbict_csv   <- if (length(args) >= 1) args[1] else "synbict_summary.csv"
all_tools_csv <- if (length(args) >= 2) args[2] else "all_tools_results_part_store_k11.csv"
synbict    <- read.csv(synbict_csv,                  stringsAsFactors = FALSE)
all_tools  <- read.csv(all_tools_csv,                stringsAsFactors = FALSE)
df_addgene <- read.csv("addgene_summary.csv", stringsAsFactors = FALSE)  # original (megablast)
if (length(args) >= 4) {
  blast_prokka <- read.csv(args[4], stringsAsFactors = FALSE)
  df_addgene <- bind_rows(df_addgene[df_addgene$method != "blast_similar_prokka_all", ], blast_prokka)
}

synbict_ids <- unique(synbict$display_id)
counts <- table(df_addgene$display_id)
df_addgene <- df_addgene[!(df_addgene$display_id %in% names(counts[counts != 3])), ]
keep_ids <- intersect(unique(df_addgene$display_id), synbict_ids)
df_sampled <- df_addgene[df_addgene$display_id %in% keep_ids, ]

all_tools_no_blast <- all_tools[!grepl("^blast", all_tools$method), ]
addgene_blast <- df_sampled %>%
  filter(method %in% c("blast_ex", "blast_similar")) %>%
  mutate(method = recode(method, blast_ex = "blast_exact"))

raw_combined <- bind_rows(synbict, all_tools_no_blast, addgene_blast) %>%
  mutate(
    tool = case_when(grepl("^synbict", method) ~ "synbict",
                     grepl("^minimap2", method) ~ "minimap2",
                     grepl("^bwa", method) ~ "bwa",
                     grepl("^blast", method) ~ "blast", TRUE ~ method),
    match_type = case_when(grepl("exact$", method) ~ "exact",
                           grepl("similar$", method) ~ "similar", TRUE ~ "exact"),
    time_s = time_ms / 1000, coverage_pct = coverage * 100)
raw_combined$tool <- factor(raw_combined$tool, levels = c("synbict","minimap2","bwa","blast"))
raw_combined$match_type <- factor(raw_combined$match_type, levels = c("exact","similar"))

blast_row_data <- df_sampled %>%
  mutate(time_s = time_ms / 1000, coverage_pct = coverage * 100,
         method_label = recode(method,
           blast_ex = "BLASTN Exact", blast_similar = "BLASTN Similar",
           blast_similar_prokka_all = "BLASTN+Prokka")) %>%
  filter(method_label %in% c("BLASTN Exact","BLASTN Similar","BLASTN+Prokka"))
blast_row_data$method_label <- factor(blast_row_data$method_label,
  levels = c("BLASTN Exact","BLASTN Similar","BLASTN+Prokka"))

# ── boxplot panel builders (from plot_figure_2_synbict_sample.R) ──────────────
plot_metric <- function(raw_data, y_raw, ylabel, title, log_y = FALSE, show_legend = FALSE) {
  rp <- raw_data; rp$value <- rp[[y_raw]]; rp <- rp[!is.na(rp$value), ]
  if (log_y) rp <- rp[rp$value > 0, ]
  p <- ggplot(rp, aes(tool, value, color = match_type)) +
    geom_boxplot(position = position_dodge(width = 0.8, preserve = "single"),
                 width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.6) +
    scale_color_manual(values = c(exact = "#E69F00", similar = "#0072B2"),
                       name = "Match type") +
    scale_x_discrete(labels = c(synbict="FlashText", minimap2="Minimap2",
                                bwa="BWA", blast="BLASTN")) +
    labs(title = title, y = ylabel, x = NULL) +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 13),
          axis.text.x = element_text(angle = 20, hjust = 1, size = 10),
          legend.position = if (show_legend) "bottom" else "none",
          legend.title = element_text(size = 11), legend.text = element_text(size = 11),
          panel.grid.major.y = element_line(color = "grey80", linetype = "dashed"))
  vmax <- max(rp$value, na.rm = TRUE)
  if (log_y) p <- p + scale_y_log10(limits = c(min(rp$value, na.rm=TRUE)*0.5, vmax*1.6),
                labels = function(x) format(x, scientific=FALSE, big.mark=",", trim=TRUE))
  else { cy <- as.numeric(quantile(rp$value, 0.99, na.rm=TRUE))*1.1
         p <- p + scale_y_continuous(limits=c(0,cy)) + coord_cartesian(ylim=c(0,cy), clip="off") }
  p
}
plot_metric_blast_row <- function(raw_data, y_raw, ylabel, title, log_y = FALSE) {
  rp <- raw_data; rp$value <- rp[[y_raw]]; rp <- rp[!is.na(rp$value), ]
  if (log_y) rp <- rp[rp$value > 0, ]
  p <- ggplot(rp, aes(method_label, value, color = method_label)) +
    geom_boxplot(width = 0.3, outlier.shape = NA, fill = NA, linewidth = 0.6) +
    scale_color_manual(values = c("BLASTN Exact"="#E69F00","BLASTN Similar"="#0072B2",
                                  "BLASTN+Prokka"="#CC79A7")) +
    labs(title = title, y = ylabel, x = NULL) +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 13),
          axis.text.x = element_text(angle = 20, hjust = 1, size = 10),
          legend.position = "none",
          panel.grid.major.y = element_line(color = "grey80", linetype = "dashed"))
  vmax <- max(rp$value, na.rm = TRUE)
  if (log_y) p <- p + scale_y_log10(limits = c(min(rp$value, na.rm=TRUE)*0.5, vmax*1.6),
                labels = function(x) format(x, scientific=FALSE, big.mark=",", trim=TRUE))
  else { cy <- as.numeric(quantile(rp$value, 0.99, na.rm=TRUE))*1.1
         p <- p + scale_y_continuous(limits=c(0,cy)) + coord_cartesian(ylim=c(0,cy), clip="off") }
  p
}

p1 <- plot_metric(raw_combined, "time_s", "Time (s)", "Annotation Time", log_y = TRUE)
p2 <- plot_metric(raw_combined, "num_annotations", "# Annotations", "Annotations")
p3 <- plot_metric(raw_combined, "coverage_pct", "Coverage (%)", "Sequence Coverage")
p4 <- plot_metric_blast_row(blast_row_data, "time_s", "Time (s)", "Annotation Time", log_y = TRUE)
p5 <- plot_metric_blast_row(blast_row_data, "num_annotations", "# Annotations", "Annotations")
p6 <- plot_metric_blast_row(blast_row_data, "coverage_pct", "Coverage (%)", "Sequence Coverage")

# ── dominance panels (computed from the same CSVs) ───────────────────────────
val_of <- function(df, m) df %>% filter(method == m) %>% select(display_id, val = num_annotations)
ft <- val_of(synbict, "synbict_exact"); bex <- val_of(df_sampled, "blast_ex")
bsim <- val_of(df_sampled, "blast_similar")
bws <- val_of(all_tools, "bwa_similar"); mms <- val_of(all_tools, "minimap2_similar")

wtl <- function(a, b, label) {
  m <- inner_join(a, b, by = "display_id", suffix = c(".a", ".b"))
  data.frame(comparison = label,
             outcome = c("more","equal","fewer"),
             count = c(sum(m$val.a > m$val.b), sum(m$val.a == m$val.b), sum(m$val.a < m$val.b)),
             n = nrow(m))
}
lvl <- c("BLASTN exact vs FlashText","BLASTN similar vs FlashText",
         "BLASTN similar vs BWA","BLASTN similar vs Minimap2")
wtl_df <- bind_rows(wtl(bex,ft,lvl[1]), wtl(bsim,ft,lvl[2]),
                    wtl(bsim,bws,lvl[3]), wtl(bsim,mms,lvl[4])) %>%
  mutate(pct = 100*count/n)
wtl_df$comparison <- factor(wtl_df$comparison, levels = rev(lvl))
wtl_df$outcome <- factor(wtl_df$outcome, levels = c("more","equal","fewer"))
pal <- c(more="#0072B2", equal="#BEBEBE", fewer="#D55E00")

pA <- ggplot(wtl_df, aes(pct, comparison, fill = outcome)) +
  geom_col(width = 0.68, colour = "white", position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(outcome=="fewer" | pct < 3, "", sprintf("%.0f%%", pct)),
                colour = outcome),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            fontface = "bold", size = 3.4, show.legend = FALSE) +
  scale_fill_manual(values = pal, limits = c("more","equal"), labels = c("BLASTN more","equal"), name = NULL) +
  scale_colour_manual(values = c(more="white", equal="grey35", fewer="white")) +
  scale_x_continuous(expand = expansion(mult = c(0,0.01)), limits = c(0,100)) +
  labs(title = "Per-plasmid: does BLASTN annotate more?",
       x = "% of plasmids (n = 1,166)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face="bold", size=13),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom",
        panel.grid.major.x = element_line(colour="grey85", linetype="dashed"))

ceil <- data.frame(tool = factor(c("FlashText","Minimap2","BWA","BLASTN"),
                                 levels = c("FlashText","Minimap2","BWA","BLASTN")),
                   mx = c(max(ft$val), max(mms$val), max(bws$val), max(bsim$val)),
                   is_b = c(0,0,0,1))
pB <- ggplot(ceil, aes(tool, mx, fill = factor(is_b))) +
  geom_col(width = 0.5, colour = "white") +
  geom_text(aes(label = mx), vjust = -0.4, fontface = "bold", size = 3.6) +
  scale_fill_manual(values = c("0"="#BEBEBE","1"="#0072B2"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0,0.15))) +
  labs(title = "Ceiling (best plasmid)",
       subtitle = "similarity mode (FlashText: exact only)",
       x = NULL, y = "max # annotations") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face="bold", size=13),
        plot.subtitle = element_text(size=10, colour="grey35"),
        axis.text.x = element_text(angle = 18, hjust = 1, size = 10))

# ── output size ────────────────────────────────────────────────────
FIG_W    <- 16                    # inches; rows 1-3 occupy FIG_H of height
FIG_H    <- 14
BASE_RH  <- c(1, 0.92, 1)         # relative heights of rows 1-3

# ── row 4: the memory panels, composited from a rendered PNG ───────────
# MEMORY_ROW=<path> (default figure_memory_row.png; "none" leaves the row out).
# The PNG comes from SYNBICT_experiment_and_analysis/figure2_memory
# (scripts/run_plot.sh) and already carries its own i/j/k panel letters, so it
# is dropped in as-is rather than redrawn here. It is 4,250 px wide and lands
# in 3,200 px, so it is downscaled, not stretched; at that scale its 20 pt
# panel letters read as 18.8 pt against this figure's 18 pt, and its 13/10 pt
# titles and axis labels as 12.2/9.4 pt. Close enough to pass as one figure.
#
# A missing file or a missing raster package is a warning, not an error: the
# figure is then built from rows 1-3 alone, as it was before.
MEMORY_ROW <- Sys.getenv("MEMORY_ROW", "figure_memory_row.png")
mem_row <- NULL
mem_in  <- 0            # the row's height in inches, once it is full width
if (!MEMORY_ROW %in% c("", "none")) {
  have_png    <- requireNamespace("png",    quietly = TRUE)
  have_magick <- requireNamespace("magick", quietly = TRUE)
  if (!file.exists(MEMORY_ROW)) {
    warning("MEMORY_ROW not found: ", MEMORY_ROW, " -- building without row 4")
  } else if (!have_png && !have_magick) {
    warning("neither the 'png' nor the 'magick' package is installed",
            " -- building without row 4")
  } else {
    if (have_png) {
      img <- png::readPNG(MEMORY_ROW)
      wh  <- c(dim(img)[2], dim(img)[1])          # readPNG is (rows, cols, ch)
    } else {
      img <- magick::image_read(MEMORY_ROW)
      inf <- magick::image_info(img)
      wh  <- c(inf$width, inf$height)
    }
    mem_row <- ggdraw() + draw_grob(grid::rasterGrob(img, interpolate = TRUE))
    mem_in  <- FIG_W * wh[2] / wh[1]              # keep the PNG's aspect ratio
  }
}

# ── assemble: 3 titled rows ──────────────────────────────────────────────────
LB <- 18  # panel-letter size (Nature/Cell style)
# NO_SECTION_TITLES=1 -> journal version (letters + caption only, no in-figure section text)
SHOW_TITLES <- Sys.getenv("NO_SECTION_TITLES", "0") != "1"
titled <- function(p, txt) {
  if (!SHOW_TITLES) return(p)
  plot_grid(ggdraw() + draw_label(txt, fontface = "plain", size = 11,
                                  colour = "grey30", x = 0.045, hjust = 0),
            p, ncol = 1, rel_heights = c(0.06, 1))
}

leg <- get_legend(
  plot_metric(raw_combined, "num_annotations", "# Annotations", "Annotations",
              show_legend = TRUE))
row1 <- titled(
  plot_grid(plot_grid(p1, p2, p3, nrow = 1, labels = c("a", "b", "c"),
                      label_fontface = "bold", label_size = LB),
            leg, ncol = 1, rel_heights = c(1, 0.09)),
  "Tool comparison: BLASTN is the most accurate, with competitive speed")
row2 <- titled(
  plot_grid(pA, pB, nrow = 1, rel_widths = c(3, 1), labels = c("d", "e"),
            label_fontface = "bold", label_size = LB),
  "Per-plasmid dominance: what the boxplots' equal medians hide")
row3 <- titled(
  plot_grid(p4, p5, p6, nrow = 1, labels = c("f", "g", "h"),
            label_fontface = "bold", label_size = LB),
  "BLASTN vs BLASTN: exact, similar, and +Prokka")

rows <- list(row1, row2, row3)
rel  <- BASE_RH
if (!is.null(mem_row)) {
  # rel_heights are a shared scale: FIG_H inches span sum(BASE_RH), so the
  # memory row's share is its own height measured in those same units.
  rows <- c(rows, list(mem_row))
  rel  <- c(rel, mem_in * sum(BASE_RH) / FIG_H)
}
fig <- plot_grid(plotlist = rows, ncol = 1, rel_heights = rel)
OUT <- if (length(args) >= 3) args[3] else
  if (SHOW_TITLES) "figure_2_combined.png" else "figure_2_combined_journal.png"
ggsave(OUT, fig, width = FIG_W, height = FIG_H + mem_in, dpi = 200, bg = "white")
cat("wrote", OUT, " (", FIG_W, "x", FIG_H + mem_in, "in",
    if (is.null(mem_row)) ", rows a-h" else ", rows a-k", ")\n", sep = "")
