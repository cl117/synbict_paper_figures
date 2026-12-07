#!/usr/bin/env Rscript
# Combined Figure 2: the original 2x3 boxplots PLUS a per-plasmid dominance row
# PLUS the loading/memory row.
# Row 1  tool comparison (BLASTN fast & accurate)          a b c
# Row 2  per-plasmid dominance (what equal medians hide)   d e
# Row 3  BLASTN vs BLASTN (exact / similar / +Prokka)      f g h
# Row 4  library loading and annotation memory             i j k
# Boxplot logic copied from plot_figure_2_synbict_sample.R; dominance from
# plot_dominance.R. BLASTN data read from addgene_summary_seed11.csv (word_size 11).
# The original plot_figure_2_synbict_sample.R is left unchanged.
suppressMessages({
  library(dplyr); library(ggplot2); library(tidyr)
  library(cowplot); library(jsonlite)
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

# ── output size ──────────────────────────────────────────────────────────────
FIG_W   <- 16                     # inches
FIG_H   <- 14                     # inches taken by rows 1-3
BASE_RH <- c(1, 0.92, 1)          # relative heights of rows 1-3
MEM_H   <- 4.9                    # inches taken by row 4

# ── row 4 data: library loading and annotation memory (panels i j k) ─────────
# Drawn here from memory/data/*.json, not composited from a rendered PNG, so
# the whole of Figure 2 comes out of one script with one set of fonts, scales
# and themes. memory/scripts/plot_memory_row.py reads the same JSON and draws
# the row on its own; this is the version that goes into the figure.
MEM_DIR    <- Sys.getenv("MEM_DIR",    "memory/data")
MEM_REAL   <- Sys.getenv("MEM_REAL",   file.path(MEM_DIR, "loading_real.json"))
MEM_SYNTH  <- Sys.getenv("MEM_SYNTH",  file.path(MEM_DIR, "loading.json"))
MEM_PANELK <- Sys.getenv("MEM_PANELK", file.path(MEM_DIR, "panel_k"))
# DRAW_MEMORY=0 (or the older MEMORY_ROW=none) builds rows a-h alone.
DRAW_MEMORY <- Sys.getenv("DRAW_MEMORY", "1") != "0" &&
               Sys.getenv("MEMORY_ROW", "") != "none"

V1C <- "#9E9E9E"   # SYNBICT 1
V2C <- "#0072B2"   # SYNBICT 2, per-process
V2BC <- "#56B4E9"  # SYNBICT 2, one-time -bi build

# Line style says which stage: solid is paid by every process, dashed is the
# one-time build. Marker fill says which library series: filled for real jet
# parts, open for the replicated library that carries the trend past the real
# library's 4,889-part ceiling.
STAGE_LAB <- c(v1       = "SYNBICT 1: load library\n+ build trie (every process)",
               v2_build = "SYNBICT 2: build store\n(-bi, once per library)",
               v2_open  = "SYNBICT 2: open store (every process)")
STAGE_COL <- c(v1 = V1C, v2_build = V2BC, v2_open = V2C)
STAGE_LTY <- c(v1 = "solid", v2_build = "dashed", v2_open = "solid")
# stage x series -> plotting character. Filled for real, hollow for replicated.
STAGE_SHP <- c(v1.real = 16, v2_build.real = 15, v2_open.real = 16,
               v1.replicated = 1, v2_build.replicated = 0, v2_open.replicated = 1)

read_loading <- function(path, series) {
  if (!file.exists(path)) return(NULL)
  d <- jsonlite::fromJSON(path)
  bind_rows(lapply(names(STAGE_LAB), function(st) {
    # A stage that errored or timed out carries {error, wall} and no seconds.
    if (is.null(d[[st]]) || is.null(d[[st]]$seconds)) return(NULL)
    data.frame(parts = d$parts, stage = st, series = series,
               seconds = d[[st]]$seconds, peak_mb = d[[st]]$peak_mb)
  })) %>% filter(!is.na(seconds), seconds > 0, peak_mb > 0)
}

mem_load <- bind_rows(read_loading(MEM_REAL, "real"),
                      read_loading(MEM_SYNTH, "replicated"))
if (DRAW_MEMORY && nrow(mem_load) == 0) {
  warning("no loading JSON under ", MEM_DIR, " -- building rows a-h only")
  DRAW_MEMORY <- FALSE
}

# ── row 4 panels ─────────────────────────────────────────────────────────────
if (DRAW_MEMORY) {
  mem_load$stage  <- factor(mem_load$stage, levels = names(STAGE_LAB))
  mem_load$series <- factor(mem_load$series, levels = c("real", "replicated"))
  mem_load$key    <- paste(mem_load$stage, mem_load$series, sep = ".")
  real_max <- max(mem_load$parts[mem_load$series == "real"])

  # One tick per decade, labelled 10^n, as the matplotlib version had.
  log_lab <- function(x) parse(text = paste0("10^", log10(x)))
  decades <- function(x) 10^seq(floor(log10(min(x))), ceiling(log10(max(x))))

  plot_loading <- function(yvar, ylabel, title) {
    ggplot(mem_load, aes(parts, .data[[yvar]])) +
      # The real library ends at 4,889 parts; say so rather than leaving the
      # reader to wonder why the filled markers stop.
      geom_vline(xintercept = real_max, colour = "grey70",
                 linetype = "dotted", linewidth = 0.4) +
      geom_line(aes(colour = stage, linetype = stage, group = key,
                    linewidth = series, alpha = series)) +
      geom_point(aes(colour = stage, shape = key, size = series,
                     alpha = series)) +
      scale_colour_manual(values = STAGE_COL, labels = STAGE_LAB, name = NULL) +
      scale_linetype_manual(values = STAGE_LTY, labels = STAGE_LAB, name = NULL) +
      scale_shape_manual(values = STAGE_SHP, guide = "none") +
      scale_linewidth_manual(values = c(real = 1.0, replicated = 0.5),
                             guide = "none") +
      scale_size_manual(values = c(real = 2.3, replicated = 2.0),
                        guide = "none") +
      scale_alpha_manual(values = c(real = 1, replicated = 0.85),
                         guide = "none") +
      scale_x_log10(breaks = decades, labels = log_lab) +
      scale_y_log10(breaks = decades, labels = log_lab) +
      labs(title = title, x = "Library size (parts)", y = ylabel) +
      theme_classic() +
      theme(plot.title = element_text(face = "bold", size = 13),
            axis.text = element_text(size = 10),
            panel.grid.major.y = element_line(color = "grey80",
                                              linetype = "dashed"))
  }

  pI <- plot_loading("seconds", "Time (s)", "Library Loading Time") +
    theme(legend.position = "inside", legend.position.inside = c(0, 1),
          legend.justification = c(0, 1), legend.text = element_text(size = 8),
          legend.key.height = unit(1.15, "lines"),
          legend.background = element_blank(), legend.key = element_blank())

  # Panel j would only repeat panel i's stage legend, so it carries the series
  # legend instead; neither then sits on top of the flat open-store line.
  leg_series <- get_legend(
    ggplot(data.frame(x = 1:2, y = 1:2,
                      s = factor(c(sprintf("real jet parts (to %s)",
                                           format(real_max, big.mark = ",")),
                                   "replicated library"),
                                 levels = c(sprintf("real jet parts (to %s)",
                                                    format(real_max, big.mark = ",")),
                                            "replicated library"))),
           aes(x, y, shape = s)) +
      geom_point(size = 2.3, colour = "#555555") +
      scale_shape_manual(values = c(16, 1), name = "Library series") +
      theme_classic() +
      theme(legend.text = element_text(size = 8),
            legend.title = element_text(size = 8),
            legend.key = element_blank()))

  pJ <- ggdraw(plot_loading("peak_mb", "Peak memory (MB)",
                            "Library Loading Memory") +
                 theme(legend.position = "none")) +
    draw_grob(leg_series, x = 0.12, y = 0.52, width = 0.45, height = 0.40)

  # Panel k. Peak RSS is parent + exec'd children (mem_profile_peak.py), not
  # /usr/bin/time's largest single process: %M reported the Python process in
  # every case and never the aligner, which made all the tools look identical.
  # Prokka is left out -- its peak is dominated by the pipeline of tools Prokka
  # itself runs, so it is not comparable with a single aligner call.
  K_ORDER <- c(flashtext = "FlashText", bwa_exact = "BWA",
               minimap2_exact = "Minimap2", blast_exact = "BLASTN")
  k_files <- if (dir.exists(MEM_PANELK))
    list.files(MEM_PANELK, "\\.json$", full.names = TRUE) else character(0)
  kd <- bind_rows(lapply(k_files, function(f) {
    j <- jsonlite::fromJSON(f)
    data.frame(config = j$config, target = basename(j$target),
               peak = j$global_peak_mb)
  }))
  kd <- kd %>% filter(config %in% names(K_ORDER)) %>%
    mutate(tool = factor(K_ORDER[config], levels = unname(K_ORDER)),
           version = ifelse(config == "flashtext", "SYNBICT 1", "SYNBICT 2"))
  n_targets <- length(unique(kd$target))
  ks <- kd %>% group_by(tool, version) %>%
    summarise(mean_mb = mean(peak), .groups = "drop")

  pK <- ggplot(ks, aes(tool, mean_mb, fill = version)) +
    geom_col(width = 0.52, colour = "white") +
    geom_point(data = kd, aes(tool, peak), inherit.aes = FALSE,
               position = position_jitter(width = 0.10, height = 0, seed = 1),
               shape = 21, fill = "white", colour = "grey25",
               size = 1.3, stroke = 0.45) +
    geom_text(aes(label = format(round(mean_mb), big.mark = ",", trim = TRUE)),
              vjust = -0.7, size = 3.4) +
    scale_fill_manual(values = c("SYNBICT 1" = V1C, "SYNBICT 2" = "#E69F00"),
                      name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                       labels = function(x) format(x, big.mark = ",",
                                                   scientific = FALSE, trim = TRUE)) +
    labs(title = "Annotation Peak Memory", x = NULL, y = "Peak memory (MB)") +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 13),
          axis.text = element_text(size = 10),
          legend.position = "inside", legend.position.inside = c(1, 1),
          legend.justification = c(1, 1), legend.text = element_text(size = 9),
          legend.background = element_blank(), legend.key = element_blank(),
          panel.grid.major.y = element_line(color = "grey80",
                                            linetype = "dashed"))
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
mem_in <- 0
if (DRAW_MEMORY) {
  cap <- function(txt) ggdraw() +
    draw_label(txt, size = 8.5, colour = "grey40", x = 0.035, hjust = 0)
  row4 <- titled(
    plot_grid(
      plot_grid(pI, pJ, pK, nrow = 1, rel_widths = c(1, 1, 1.6),
                labels = c("i", "j", "k"),
                label_fontface = "bold", label_size = LB),
      plot_grid(
        cap(sprintf(paste("i, j  Filled markers: subsets of the jet libraries",
                          "(real parts, to %s). Open markers: the 133 CIDAR parts",
                          "replicated to %s, which carry the trend past the real",
                          "library. Dotted rule marks the real library's size."),
                    format(real_max, big.mark = ","),
                    format(max(mem_load$parts), big.mark = ","))),
        cap(sprintf(paste("k  Exact mode, %d plasmids, same library. Bar = mean,",
                          "dots = each plasmid. Peak = the whole process tree, so",
                          "the aligner's own memory is included. Prokka omitted:",
                          "its peak is its internal tool pipeline."), n_targets)),
        ncol = 1),
      ncol = 1, rel_heights = c(1, 0.13)),
    paste("Loading and memory: SYNBICT 1 rebuilds the library in every process;",
          "SYNBICT 2 builds it once and opens it from disk"))
  # rel_heights are a shared scale: FIG_H inches span sum(BASE_RH), so row 4's
  # share is its own height measured in those same units.
  rows   <- c(rows, list(row4))
  mem_in <- MEM_H
  rel    <- c(rel, MEM_H * sum(BASE_RH) / FIG_H)
}
fig <- plot_grid(plotlist = rows, ncol = 1, rel_heights = rel)
OUT <- if (length(args) >= 3) args[3] else
  if (SHOW_TITLES) "figure_2_combined.png" else "figure_2_combined_journal.png"
ggsave(OUT, fig, width = FIG_W, height = FIG_H + mem_in, dpi = 200, bg = "white")
cat("wrote ", OUT, " (", FIG_W, " x ", FIG_H + mem_in, " in, rows a-",
    if (DRAW_MEMORY) "k" else "h", ")\n", sep = "")
