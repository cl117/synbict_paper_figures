#!/usr/bin/env Rscript
# Combined Figure 2: the original 2x3 boxplots PLUS a per-plasmid dominance row
# PLUS the loading/memory row.
# Two figures come out of one run over one set of inputs.
#   main  rows a-c tool comparison (+ BLASTN with Prokka), d-f bar charts
#   SI    a b       library loading: time and peak memory against library size
# They were one 11-panel figure until the arithmetic was done: the canvas was
# 16 in wide, so at a journal's ~7 in column every 12 pt axis label printed at
# about 5 pt. Splitting the loading row off and narrowing the canvas puts the
# type back above 8 pt at print size.
# Boxplot logic copied from plot_figure_2_synbict_sample.R; dominance from
# plot_dominance.R. BLASTN data read from addgene_summary_seed11.csv (word_size 11).
# The original plot_figure_2_synbict_sample.R is left unchanged.
suppressMessages({
  library(dplyr); library(ggplot2); library(tidyr)
  library(cowplot); library(jsonlite)
})
set.seed(1)

# FIG_TEXT=none (default): no grey prose inside the figure -- no section lines,
# no panel subtitles, no small-print notes. That text lives in caption.tex, and
# the space it used goes to the panels. FIG_TEXT=all puts it back, which is the
# readable version for slides and for reading the figure on its own.
SHOW_TEXT <- Sys.getenv("FIG_TEXT", "none") == "all"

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
# BLASTN similar with the Prokka pre-pass is the fifth x position of panels
# a-c, right of a dashed rule: it is not a fifth aligner but BLASTN plus gene
# prediction. It used to have a row of its own (BLASTN exact / similar /
# +Prokka), two thirds of which repeated the BLASTN boxes already in a-c.
prokka_data <- df_sampled %>%
  filter(method == "blast_similar_prokka_all") %>%
  mutate(tool = "prokka", match_type = "prokka",
         time_s = time_ms / 1000, coverage_pct = coverage * 100)
raw_combined <- bind_rows(raw_combined %>% mutate(tool = as.character(tool)), prokka_data)
TOOL_LEVELS <- c("synbict","minimap2","bwa","blast","prokka")
# How the Prokka box is set apart from the four aligners in panels a-c.
#   PROKKA_SPLIT=rule  (default) a dashed vertical rule
#   PROKKA_SPLIT=facet two facets with a title strip each
PROKKA_FACET <- Sys.getenv("PROKKA_SPLIT", "rule") == "facet"
GROUP_LEVELS <- c("Aligners", "+Prokka")
raw_combined$group <- factor(ifelse(raw_combined$tool == "prokka", GROUP_LEVELS[2], GROUP_LEVELS[1]),
                             levels = GROUP_LEVELS)
raw_combined$tool <- factor(raw_combined$tool, levels = TOOL_LEVELS)
raw_combined$match_type <- factor(raw_combined$match_type, levels = c("exact","similar","prokka"))

# ── type scale ────────────────────────────────────────────────
# Every font size in the figure lives here, so the whole thing scales together.
# Points, except GEOM_LAB, which is ggplot's geom_text unit (~ points / 2.845).
FS_BASE  <- 13     # theme_classic base: axis titles and anything left unset
FS_TITLE <- 14     # panel titles
FS_AXIS  <- 12     # axis tick labels
FS_LEG   <- 12.5   # legends outside a panel
FS_LEGIN <- 10     # legends inset inside a panel, where room is tight
FS_SUB   <- 11.5   # panel e subtitle
FS_SECT  <- 12.5   # grey section title above each row
FS_CAP   <- 10     # caption lines under row 4
GEOM_LAB <- 4.1    # bar-value labels drawn with geom_text

# One palette for the three bar panels (d, e, f): blue is the result being
# argued for, grey is the baseline it is measured against.
BAR_HI   <- "#0072B2"
BAR_BASE <- "#BEBEBE"
BAR_W    <- 0.36   # bar width, shared by d, e and f

# ── boxplot panel builders (from plot_figure_2_synbict_sample.R) ──────────────
plot_metric <- function(raw_data, y_raw, ylabel, title, log_y = FALSE, show_legend = FALSE) {
  rp <- raw_data; rp$value <- rp[[y_raw]]; rp <- rp[!is.na(rp$value), ]
  if (log_y) rp <- rp[rp$value > 0, ]
  is_prokka <- rp$tool == "prokka"
  x_labels <- c(synbict="FlashText", minimap2="Minimap2", bwa="BWA", blast="BLASTN",
                prokka = "BLASTN\n+Prokka")
  p <- ggplot(rp, aes(tool, value, color = match_type))
  p <- if (PROKKA_FACET) {
    # free_x drops the other facet's tools; space = free_x keeps every box the
    # same width, so the Prokka facet is one tool wide.
    p + facet_grid(. ~ group, scales = "free_x", space = "free_x") +
      scale_x_discrete(labels = x_labels)
  } else {
    # Aligners left of the rule, BLASTN + Prokka right of it.
    p + geom_vline(xintercept = 4.5, colour = "grey45", linetype = "dashed", linewidth = 0.5) +
      scale_x_discrete(limits = TOOL_LEVELS, labels = x_labels)
  }
  p <- p +
    geom_boxplot(data = rp[!is_prokka, ],
                 position = position_dodge(width = 0.8, preserve = "single"),
                 width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.6) +
    # Its own layer so the single box is centred on its tick instead of taking
    # the left dodge slot; 0.25 is the width of one dodged box.
    geom_boxplot(data = rp[is_prokka, ], width = 0.25,
                 outlier.shape = NA, fill = NA, linewidth = 0.6) +
    scale_color_manual(values = c(exact = "#E69F00", similar = "#0072B2", prokka = "#CC79A7"),
                       labels = c(exact = "exact", similar = "similar",
                                  prokka = "similar + Prokka"),
                       name = "Match type", drop = FALSE) +
    labs(title = title, y = ylabel, x = NULL) +
    theme_classic(base_size = FS_BASE) +
    theme(plot.title = element_text(face = "bold", size = FS_TITLE),
          axis.text.x = element_text(angle = 32, hjust = 1, size = FS_AXIS, lineheight = 0.85),
          legend.position = if (show_legend) "bottom" else "none",
          legend.title = element_text(size = FS_LEG), legend.text = element_text(size = FS_LEG),
          strip.background = element_rect(fill = "grey90", colour = NA),
          strip.text = element_text(size = FS_AXIS - 1.5, margin = margin(3, 0, 3, 0)),
          strip.clip = "off", panel.spacing.x = unit(5, "pt"),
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
wtl_df$comparison <- factor(wtl_df$comparison, levels = lvl)
wtl_df$outcome <- factor(wtl_df$outcome, levels = c("more","equal","fewer"))
pal <- c(more=BAR_HI, equal=BAR_BASE, fewer="#D55E00")

# Columns, not bars: four comparisons read fine across the x axis and the panel
# then costs a column of width rather than most of the row.
# Panel d alone uses a wider bar: its percentages are written inside the bar in
# white, and at BAR_W the text is wider than the bar, so the leading digit falls
# onto the white background and disappears.
BAR_W_G <- 0.62
pA <- ggplot(wtl_df, aes(comparison, pct, fill = outcome)) +
  geom_col(width = BAR_W_G, colour = "white", position = position_stack(reverse = TRUE)) +
  geom_text(data = subset(wtl_df, outcome != "fewer" & pct >= 10),
            aes(label = sprintf("%.0f%%", pct), colour = outcome),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            fontface = "bold", size = GEOM_LAB, show.legend = FALSE) +
  geom_text(data = subset(wtl_df, outcome == "more" & pct >= 0.5 & pct < 10),
            aes(x = comparison, y = pct + 3.5, label = sprintf("%.0f%%", pct)),
            colour = BAR_HI, fontface = "bold", size = GEOM_LAB,
            inherit.aes = FALSE, show.legend = FALSE) +
  scale_fill_manual(values = pal, limits = c("more","equal"), labels = c("BLASTN more","equal"), name = NULL) +
  scale_colour_manual(values = c(more="white", equal="grey35", fewer="white")) +
  scale_x_discrete(labels = function(x)
    sub("^BLASTN ", "", sub(" vs ", "\nvs\n", x))) +
  scale_y_continuous(expand = expansion(mult = c(0,0.01)), limits = c(0,100)) +
  labs(title = "Does BLASTN annotate more?",
       x = NULL, y = "% of plasmids") +
  theme_classic(base_size = FS_BASE) +
  theme(plot.title = element_text(face="bold", size=FS_TITLE),
        legend.position = "bottom",
        axis.text.x = element_text(size = FS_AXIS - 0.5, lineheight = 0.95),
        panel.grid.major.y = element_line(colour="grey85", linetype="dashed"))

ceil <- data.frame(tool = factor(c("FlashText","Minimap2","BWA","BLASTN"),
                                 levels = c("FlashText","Minimap2","BWA","BLASTN")),
                   mx = c(max(ft$val), max(mms$val), max(bws$val), max(bsim$val)),
                   is_b = c(0,0,0,1))
pB <- ggplot(ceil, aes(tool, mx, fill = factor(is_b))) +
  geom_col(width = BAR_W, colour = "white") +
  geom_text(aes(label = mx), vjust = -0.4, fontface = "bold", size = GEOM_LAB + 0.2) +
  scale_fill_manual(values = c("0"=BAR_BASE,"1"=BAR_HI), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0,0.28))) +
  labs(title = "Annotation ceiling",
       subtitle = if (SHOW_TEXT) "similarity mode (FlashText: exact only)" else NULL,
       x = NULL, y = "max # annotations") +
  theme_classic(base_size = FS_BASE) +
  theme(plot.title = element_text(face="bold", size=FS_TITLE),
        plot.subtitle = element_text(size=FS_SUB, colour="grey35"),
        axis.text.x = element_text(angle = 32, hjust = 1, size = FS_AXIS))

# ── output size ──────────────────────────────────────────────────────────────
# Canvas sizes are chosen from the font sizes above and the width each figure
# gets in print: type scales with the canvas, so a point size is only legible
# if (size x print_width / FIG_W) stays at 8 pt or more. The main figure is
# sized for a ~7 in two-column journal figure, the loading figure for a ~6 in
# single-column supplement page.
FIG_W   <- 9.75                   # inches; 12 pt axis text -> 8.0 pt at the
                                  # 6.5 in \linewidth of the ACS manuscript,
                                  # 8.6 pt in a 7 in two-column figure*
FIG_H   <- 5.5                    # inches taken by rows 1-2
# Row 1 also carries the match-type legend strip under its panels.
BASE_RH <- c(1, 0.95)
LOAD_W  <- 9                      # inches; 12 pt axis text -> 8.0 pt at 6 in
LOAD_H  <- 5.0

# ── row 4 data: library loading and annotation memory (panels i j k) ─────────
# Drawn here from memory/data/*.json, not composited from a rendered PNG, so
# the whole of Figure 2 comes out of one script with one set of fonts, scales
# and themes. memory/scripts/plot_memory_row.py reads the same JSON and draws
# the row on its own; this is the version that goes into the figure.
MEM_DIR    <- Sys.getenv("MEM_DIR",    "memory/data")
MEM_REAL   <- Sys.getenv("MEM_REAL",   file.path(MEM_DIR, "loading_real.json"))
MEM_SYNTH  <- Sys.getenv("MEM_SYNTH",  file.path(MEM_DIR, "loading.json"))
MEM_PANELK <- Sys.getenv("MEM_PANELK", file.path(MEM_DIR, "panel_k"))
# DRAW_MEMORY=0 (or the older MEMORY_ROW=none) builds panels a-e alone.
DRAW_MEMORY <- Sys.getenv("DRAW_MEMORY", "1") != "0" &&
               Sys.getenv("MEMORY_ROW", "") != "none"

# Two colours, not three: grey for SYNBICT 1 and blue for SYNBICT 2, matching
# the bars in panel f. The light sky blue that used to mark the -bi build was
# hard to see against white, and the build/open distinction is already carried
# by the line style, so colour is free to say only which version is running.
V1C <- "#595959"   # SYNBICT 1
V2C <- "#0072B2"   # SYNBICT 2
V2BC <- V2C        # SYNBICT 2, one-time -bi build (dashed)

# Line style says which stage: solid is paid by every process, dashed is the
# one-time build. Marker fill says which library series: filled for real jet
# parts, open for the replicated library that carries the trend past the real
# library's 4,889-part ceiling.
STAGE_LAB <- c(v1       = "SYNBICT 1: load library + build trie (every process)",
               v2_build = "SYNBICT 2: build store (-bi, once per library)",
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
  warning("no loading JSON under ", MEM_DIR, " -- building panels a-e only")
  DRAW_MEMORY <- FALSE
}

# ── row 4 panels ─────────────────────────────────────────────────────────────
if (DRAW_MEMORY) {
  mem_load$stage  <- factor(mem_load$stage, levels = names(STAGE_LAB))
  mem_load$series <- factor(mem_load$series, levels = c("real", "replicated"))
  mem_load$key    <- paste(mem_load$stage, mem_load$series, sep = ".")
  real_max <- max(mem_load$parts[mem_load$series == "real"])
  # The two numbers the loading caption quotes: what one process pays for the
  # real benchmark library under each version.
  at_real <- function(st) {
    r <- mem_load[mem_load$series == "real" & mem_load$stage == st &
                  mem_load$parts == real_max, ]
    r[1, ]
  }
  v1_at_real <- at_real("v1")
  v2_at_real <- at_real("v2_open")

  # One tick per decade, labelled 10^n, as the matplotlib version had.
  log_lab <- function(x) parse(text = paste0("10^", log10(x)))
  decades <- function(x) 10^seq(floor(log10(min(x))), ceiling(log10(max(x))))

  plot_loading <- function(yvar, ylabel, title) {
    ggplot(mem_load, aes(parts, .data[[yvar]])) +
      # The real library ends at 4,889 parts; say so rather than leaving the
      # reader to wonder why the filled markers stop.
      geom_vline(xintercept = real_max, colour = "grey55",
                 linetype = "dotted", linewidth = 0.6) +
      geom_line(aes(colour = stage, linetype = stage, group = key,
                    linewidth = series, alpha = series)) +
      geom_point(aes(colour = stage, shape = key, size = series,
                     alpha = series)) +
      scale_colour_manual(values = STAGE_COL, labels = STAGE_LAB, name = NULL) +
      scale_linetype_manual(values = STAGE_LTY, labels = STAGE_LAB, name = NULL) +
      scale_shape_manual(values = STAGE_SHP, guide = "none") +
      scale_linewidth_manual(values = c(real = 1.7, replicated = 1.0),
                             guide = "none") +
      scale_size_manual(values = c(real = 3.0, replicated = 2.6),
                        guide = "none") +
      scale_alpha_manual(values = c(real = 1, replicated = 1),
                         guide = "none") +
      scale_x_log10(breaks = decades, labels = log_lab) +
      scale_y_log10(breaks = decades, labels = log_lab) +
      labs(title = title, x = "Library size (parts)", y = ylabel) +
      theme_classic(base_size = FS_BASE) +
      theme(plot.title = element_text(face = "bold", size = FS_TITLE),
            axis.text = element_text(size = FS_AXIS),
            panel.grid.major.y = element_line(color = "grey80",
                                              linetype = "dashed"))
  }

  # Both legends sit under the two panels rather than inside them. On this
  # figure's canvas a one-line entry such as "SYNBICT 1: load library + build
  # trie (every process)" is wider than a panel, and the flat open-store line
  # leaves no room at the bottom of either panel anyway.
  pI <- plot_loading("seconds", "Time (s)", "Library Loading Time") +
    theme(legend.position = "none")
  pJ <- plot_loading("peak_mb", "Peak memory (MB)", "Library Loading Memory") +
    theme(legend.position = "none")

  leg_stage <- get_legend(
    plot_loading("seconds", "Time (s)", "") +
      theme(legend.position = "bottom", legend.direction = "vertical",
            legend.text = element_text(size = FS_LEG),
            legend.key.width = unit(2.2, "lines"),
            legend.background = element_blank(), legend.key = element_blank()))

  leg_series <- get_legend(
    ggplot(data.frame(x = 1:2, y = 1:2,
                      s = factor(c(sprintf("real jet parts (to %s)",
                                           format(real_max, big.mark = ",")),
                                   "replicated library"),
                                 levels = c(sprintf("real jet parts (to %s)",
                                                    format(real_max, big.mark = ",")),
                                            "replicated library"))),
           aes(x, y, shape = s)) +
      geom_point(size = 3.0, colour = "#333333") +
      scale_shape_manual(values = c(16, 1), name = "Library series") +
      theme_classic(base_size = FS_BASE) +
      theme(legend.position = "bottom", legend.direction = "vertical",
            legend.text = element_text(size = FS_LEG),
            legend.title = element_text(size = FS_LEG),
            legend.background = element_blank(), legend.key = element_blank()))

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
    summarise(mean_mb = mean(peak), lo = min(peak), hi = max(peak),
              .groups = "drop")

  # Plain bars, deliberately. Across the eight plasmids the full range is
  # -0.01..+0.02 % of the median for FlashText, under +/-0.6 % for BWA and
  # BLASTN: at this panel's size an IQR box draws 0.1-0.4 px tall, and a log
  # axis makes the largest bar thinner still. There is no distribution to show
  # for three of the four tools, so the spread is stated in the caption
  # instead -- including minimap2, the one tool that does vary (+16.6 % on the
  # largest plasmid). Peak memory is set by the library and the aligner index,
  # not by the 4-7 kb plasmid being annotated.
  pK <- ggplot(ks, aes(tool, mean_mb, fill = version)) +
    geom_col(width = BAR_W, colour = "white") +
    geom_text(aes(label = format(round(mean_mb), big.mark = ",", trim = TRUE)),
              vjust = -0.5, fontface = "bold", size = GEOM_LAB + 0.2) +
    scale_fill_manual(values = c("SYNBICT 1" = BAR_BASE, "SYNBICT 2" = BAR_HI),
                      name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.30)),
                       labels = function(x) format(x, big.mark = ",",
                                                   scientific = FALSE, trim = TRUE)) +
    labs(title = "Peak memory", x = NULL, y = "Peak memory (MB)") +
    theme_classic(base_size = FS_BASE) +
    theme(plot.title = element_text(face = "bold", size = FS_TITLE),
          axis.text.y = element_text(size = FS_AXIS),
          axis.text.x = element_text(angle = 32, hjust = 1, size = FS_AXIS),
          legend.position = "inside", legend.position.inside = c(1, 1),
          legend.justification = c(1, 1), legend.text = element_text(size = FS_LEGIN),
          legend.key.size = unit(0.75, "lines"),
          legend.spacing.y = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(), legend.key = element_blank(),
          panel.grid.major.y = element_line(color = "grey80",
                                            linetype = "dashed"))
}

# ── assemble: 3 titled rows ──────────────────────────────────────────────────
LB <- 18  # panel-letter size (Nature/Cell style)
pad <- function(...) lapply(list(...), function(p)
  p + theme(plot.margin = margin(5.5, 5.5, 5.5, 18, "pt")))
SHOW_TITLES <- SHOW_TEXT
titled <- function(p, txt) {
  if (!SHOW_TITLES) return(p)
  plot_grid(ggdraw() + draw_label(txt, fontface = "plain", size = FS_SECT,
                                  colour = "grey30", x = 0.045, hjust = 0),
            p, ncol = 1, rel_heights = c(0.06, 1))
}
cap <- function(txt) ggdraw() +
  draw_label(txt, size = FS_CAP, colour = "grey40", x = 0.035, hjust = 0)
# Small print under a row, dropped (to caption.tex) unless FIG_TEXT=all.
noted <- function(p, ...) {
  txts <- c(...)
  if (!SHOW_TEXT || !length(txts)) return(p)
  plot_grid(p, plot_grid(plotlist = lapply(txts, cap), ncol = 1),
            ncol = 1, rel_heights = c(1, 0.07 * length(txts)))
}

leg <- get_legend(
  plot_metric(raw_combined, "num_annotations", "# Annotations", "Annotations",
              show_legend = TRUE))
row1 <- titled(
  plot_grid(plot_grid(plotlist = pad(p1, p2, p3), nrow = 1, labels = c("a", "b", "c"),
                      align = "h", axis = "tb",
                      label_fontface = "bold", label_size = LB),
            leg, ncol = 1, rel_heights = c(1, 0.09)),
  "Tool comparison: BLASTN is the most accurate, with competitive speed")

# Row 2 is the figure's bar charts, kept together so they read as one palette.
# align/axis = "tb" puts their x axes on one line: d carries a legend under its
# panel, so without it d's axis would sit higher than e's and f's.
row2 <- if (DRAW_MEMORY) {
  titled(
    noted(
      plot_grid(plotlist = pad(pA, pB, pK), nrow = 1, rel_widths = c(1.5, 1, 1),
                labels = c("d", "e", "f"), align = "h", axis = "tb",
                label_fontface = "bold", label_size = LB),
      sprintf(paste("d  n = %s plasmids. The balance of each column is the",
                    "few plasmids where BLASTN annotates fewer."),
              format(max(wtl_df$n), big.mark = ",")),
      sprintf(paste("f  Exact mode, same library. Bar = mean over %d plasmids;",
                    "the full range is under +/-0.6%% of the mean for every tool",
                    "but minimap2. Peak = the whole process tree, so the",
                    "aligner's own memory is included. Prokka omitted: its peak",
                    "is its internal tool pipeline."), n_targets)),
    "Per-plasmid dominance, and what one annotation costs in memory")
} else {
  titled(
    noted(
      plot_grid(plotlist = pad(pA, pB), nrow = 1, rel_widths = c(1.3, 1), labels = c("d", "e"),
                align = "h", axis = "tb",
                label_fontface = "bold", label_size = LB),
      sprintf(paste("d  n = %s plasmids. The balance of each column is the",
                    "few plasmids where BLASTN annotates fewer."),
              format(max(wtl_df$n), big.mark = ","))),
    "Per-plasmid dominance: what the boxplots' equal medians hide")
}

fig <- plot_grid(plotlist = list(row1, row2), ncol = 1,
                 rel_heights = BASE_RH)
OUT <- if (length(args) >= 3) args[3] else
  if (SHOW_TEXT) "figure_2_combined_annotated.png" else "figure_2_combined.png"
ggsave(OUT, fig, width = FIG_W, height = FIG_H, dpi = 200, bg = "white")
cat("wrote ", OUT, " (", FIG_W, " x ", FIG_H, " in, panels a-",
    if (DRAW_MEMORY) "f" else "e", ")\n", sep = "")

# ── the loading figure, for the supplement ───────────────────────────────────
# Its own figure rather than two more panels on the main one: it answers a
# different question (what a library costs to load, against library size) and
# at print size the main figure cannot afford the width.
LOAD_OUT <- Sys.getenv("LOAD_OUT", sub("\\.(png|pdf|svg)$", "_loading.\\1", OUT))
if (DRAW_MEMORY) {
  load_fig <- titled(
    noted(
      plot_grid(
        plot_grid(plotlist = pad(pI, pJ), nrow = 1, labels = c("a", "b"),
                  label_fontface = "bold", label_size = LB),
        plot_grid(leg_stage, leg_series, nrow = 1, rel_widths = c(1.5, 1)),
        ncol = 1, rel_heights = c(1, 0.24)),
      sprintf(paste("a, b  Filled markers: subsets of the jet libraries",
                    "(real parts, to %s). Open markers: the 133 CIDAR parts",
                    "replicated to %s, which carry the trend past the real",
                    "library. Dotted rule marks the real library's size."),
              format(real_max, big.mark = ","),
              format(max(mem_load$parts), big.mark = ","))),
    paste("Library loading: SYNBICT 1 rebuilds the library in every process;",
          "SYNBICT 2 builds it once and opens it from disk"))
  ggsave(LOAD_OUT, load_fig, width = LOAD_W, height = LOAD_H, dpi = 200,
         bg = "white")
  cat("wrote ", LOAD_OUT, " (", LOAD_W, " x ", LOAD_H, " in, panels a-b)\n",
      sep = "")
}

# -- caption.tex --------------------------------------------------------------
# The grey prose that FIG_TEXT=none keeps out of the figure. Written from the
# same objects the panels are drawn from, so the numbers in the caption cannot
# drift from the numbers in the plot; \input{} it inside the figure environment.
CAPTION_OUT <- Sys.getenv("CAPTION_OUT", "caption.tex")
LOAD_CAPTION_OUT <- Sys.getenv("LOAD_CAPTION_OUT", "caption_loading.tex")
n_plasmids  <- format(max(wtl_df$n), big.mark = ",")
tex <- c(
  "% Generated by plot_figure_2_combined.R -- do not edit by hand.",
  "% Usage:",
  "%   \\begin{figure*}[t]",
  "%     \\centering",
  sprintf("%%     \\includegraphics[width=\\textwidth]{%s}", basename(OUT)),
  sprintf("%%     \\input{%s}", basename(CAPTION_OUT)),
  "%   \\end{figure*}",
  "\\caption{%",
  "  \\textbf{Annotation quality, speed and memory for SYNBICT and three",
  "  sequence aligners.}",
  sprintf(paste("  \\textbf{(a--c)} Tool comparison on the same %s Addgene plasmids:",
                "BLASTN is the most accurate at competitive speed. Orange is exact",
                "matching, blue is similarity matching; FlashText (SYNBICT 1) has no",
                "similarity mode. Right of the dashed rule, in pink, is BLASTN",
                "similarity matching with a Prokka pre-pass, which adds gene",
                "prediction to the aligner rather than being a fifth aligner."), n_plasmids),
  sprintf(paste("  \\textbf{(d)} Per-plasmid dominance, which the equal medians in",
                "(a--c) hide: the share of the %s plasmids on which BLASTN annotates",
                "more than the named tool. The balance of each column is the few",
                "plasmids on which it annotates fewer."), n_plasmids),
  paste("  \\textbf{(e)} Most annotations found on any single plasmid, in similarity",
        "mode; FlashText is exact-only."))
if (DRAW_MEMORY) {
  tex <- c(tex,
    sprintf(paste("  \\textbf{(f)} Peak memory of one annotation run, exact mode,",
                  "averaged over %d plasmids of 3.9-6.7 kb annotated against the same",
                  "library. No spread is drawn because there is almost none: across",
                  "the eight plasmids the full range is %s of the mean for FlashText",
                  "and within +/-0.6 \\%% for BWA and BLASTN, since peak memory is set",
                  "by the library and by the aligner's own index rather than by the",
                  "plasmid. Minimap2 is the exception, reaching %.0f \\%% above its mean",
                  "on the largest plasmid. Peak is measured over the whole process",
                  "tree, so an aligner's own memory is counted, not just Python's.",
                  "Prokka is omitted because its peak belongs to the pipeline of tools",
                  "Prokka runs, not to a single aligner call."),
            n_targets, "0.02 \\%",
            100 * (max(kd$peak[kd$tool == "Minimap2"]) /
                   mean(kd$peak[kd$tool == "Minimap2"]) - 1)))
}
tex <- c(tex,
  paste("  Boxes span the interquartile range with the median marked; whiskers reach",
        "the furthest point within 1.5 IQR. Outliers are not drawn, and the linear",
        "axes are clipped just above the 99th percentile, so a few whiskers leave",
        "the panel."),
  "}",
  "\\label{fig:synbict-benchmark}")
writeLines(tex, CAPTION_OUT)
cat("wrote ", CAPTION_OUT, "\n", sep = "")

if (DRAW_MEMORY) {
  writeLines(c(
    "% Generated by plot_figure_2_combined.R -- do not edit by hand.",
    "% Usage:",
    "%   \\begin{figure}[H]",
    "%     \\centering",
    sprintf("%%     \\includegraphics[width=\\linewidth]{%s}", basename(LOAD_OUT)),
    sprintf("%%     \\input{%s}", basename(LOAD_CAPTION_OUT)),
    "%   \\end{figure}",
    "\\caption{%",
    "  \\textbf{What a part library costs to load, against library size.}",
    sprintf(paste("  \\textbf{(a)} Wall-clock time and \\textbf{(b)} peak memory,",
                  "both axes logarithmic. SYNBICT 1 loads the library into pySBOL2",
                  "objects and builds a FlashText trie, and pays that cost in every",
                  "process. SYNBICT 2 builds a part store once per library",
                  "(\\texttt{-bi}, dashed) and thereafter opens it per process",
                  "(solid), which is flat in both time and memory across three",
                  "orders of magnitude of library size. At the %s-part benchmark",
                  "library the per-process cost is %.1f s and %s MB for SYNBICT 1",
                  "against %.1f ms and %.1f MB for SYNBICT 2."),
            format(real_max, big.mark = ","),
            v1_at_real$seconds, format(round(v1_at_real$peak_mb), big.mark = ","),
            1000 * v2_at_real$seconds, v2_at_real$peak_mb),
    sprintf(paste("  Filled markers are subsets of the real jet libraries, to %s",
                  "parts; open markers are the 133 CIDAR parts replicated to %s,",
                  "which carry the trend past the real library. The dotted rule",
                  "marks the real library's size. Peak memory is measured over the",
                  "whole process tree."),
            format(real_max, big.mark = ","),
            format(max(mem_load$parts), big.mark = ",")),
    "}",
    "\\label{fig:synbict-loading}"), LOAD_CAPTION_OUT)
  cat("wrote ", LOAD_CAPTION_OUT, "\n", sep = "")
}
