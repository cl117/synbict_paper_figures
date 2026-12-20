#!/usr/bin/env Rscript
# Combined Figure 2: the original 2x3 boxplots PLUS a per-plasmid dominance row
# PLUS the loading/memory row.
# Two figures come out of one run over one set of inputs.
#   main  rows a-c tool comparison (+ BLASTN with Prokka), d-f bar charts,
#         g-h library loading time and memory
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
FS_BASE  <- 9.33     # theme_classic base: axis titles and anything left unset
FS_TITLE <- 10.05     # panel titles
FS_AXIS  <- 8.62     # axis tick labels
FS_LEG   <- 10.41   # legends outside a panel
FS_LEGIN <- 8.62     # legends inset inside a panel, where room is tight
FS_SUB   <- 8.26   # panel e subtitle
FS_SECT  <- 8.97   # grey section title above each row
FS_CAP   <- 7.18     # caption lines under row 4
GEOM_LAB <- 4.1    # bar-value labels drawn with geom_text

# One palette for the three bar panels (d, e, f): blue is the result being
# argued for, grey is the baseline it is measured against.
BAR_HI   <- "#0072B2"
BAR_BASE <- "#BEBEBE"
# Panels a to c: colour is the tool. FlashText (SYNBICT) is the grey baseline; the
# aligners are blues.
# FlashText uses the SYNBICT 1 grey from panels e to g (V1C, #595959).
TOOL_COL <- c(synbict = "#595959", minimap2 = "#2E86C1", bwa = "#5DADE2",
              blast = "#1B4F72", prokka = "#85C1E9")
BAR_W    <- 0.36   # bar width in panel e; d and f are matched to it on the page

# BLASTN + Prokka box: light fill with diagonal hatching, drawn as line segments
# clipped to the box (no pattern package needed). The legend key is hatched too.
PROKKA_FILL <- "#EAF2F8"
draw_key_bp_hatch <- function(data, params, size) {
  if (!identical(toupper(data$fill), PROKKA_FILL))
    return(ggplot2::draw_key_boxplot(data, params, size))
  x0 <- seq(-1, 1, by = 0.25)
  grid::grobTree(
    grid::rectGrob(width = 0.7, height = 0.6,
                   gp = grid::gpar(col = data$colour, fill = data$fill, lwd = 1)),
    grid::gTree(children = grid::gList(
      grid::segmentsGrob(x0 = x0, y0 = 0, x1 = x0 + 1, y1 = 1,
                         gp = grid::gpar(col = data$colour, lwd = 0.8))),
      vp = grid::viewport(width = 0.7, height = 0.6, clip = "on")))
}
# Diagonal hatch lines inside the Prokka box (x = 5 with half width 0.125), in the
# panel's own y scale (log10 for panel a).
prokka_hatch <- function(vals, log_y) {
  if (!length(vals)) return(NULL)
  q <- quantile(vals, c(0.25, 0.75), names = FALSE)
  tf <- if (log_y) log10 else identity
  itf <- if (log_y) function(v) 10^v else identity
  a <- tf(q[1]); b <- tf(q[2]); x1 <- 5 - 0.125; W <- 0.25; H <- b - a
  out <- lapply(seq(-H, W, length.out = 16), function(cc) {
    ya <- max(a, a - cc); yb <- min(b, a - cc + W)
    if (ya >= yb) return(NULL)
    data.frame(x = x1 + (ya - a) + cc, xend = x1 + (yb - a) + cc,
               y = itf(ya), yend = itf(yb))
  })
  do.call(rbind, out)
}

# ── boxplot panel builders (from plot_figure_2_synbict_sample.R) ──────────────
plot_metric <- function(raw_data, y_raw, ylabel, title, log_y = FALSE, show_legend = FALSE) {
  rp <- raw_data; rp$value <- rp[[y_raw]]; rp <- rp[!is.na(rp$value), ]
  if (log_y) rp <- rp[rp$value > 0, ]
  is_prokka <- rp$tool == "prokka"
  hatch <- prokka_hatch(rp$value[is_prokka], log_y)
  x_labels <- c(synbict="FlashText", minimap2="Minimap2", bwa="BWA", blast="BLASTN",
                prokka = "BLASTN\n+Prokka")
  p <- ggplot(rp, aes(tool, value, colour = tool, fill = match_type))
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
                 width = 0.5, outlier.shape = NA, linewidth = 0.6,
                 key_glyph = draw_key_bp_hatch) +
    # Its own layer so the single box is centred on its tick instead of taking
    # the left dodge slot; 0.25 is the width of one dodged box.
    geom_boxplot(data = rp[is_prokka, ], width = 0.25,
                 outlier.shape = NA, linewidth = 0.6,
                 key_glyph = draw_key_bp_hatch) +
    (if (is.null(hatch)) NULL else
       geom_segment(data = hatch, aes(x = x, xend = xend, y = y, yend = yend),
                    inherit.aes = FALSE, colour = TOOL_COL[["prokka"]], linewidth = 0.3)) +
    scale_colour_manual(values = TOOL_COL, guide = "none") +
    # white = exact, grey = similarity; the tool shows in the box outline and the x label
    scale_fill_manual(values = c(exact = "white", similar = "#AED6F1", prokka = PROKKA_FILL),
                      breaks = c("exact", "similar", "prokka"),
                      labels = c(exact = "exact", similar = "similar", prokka = "BLASTN + Prokka"),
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
  if (log_y) p <- p + scale_y_log10(limits = c(min(rp$value, na.rm=TRUE)*0.5, vmax*12),  # headroom for the legend
                labels = function(x) format(x, scientific=FALSE, big.mark=",", trim=TRUE))
  else { cy <- as.numeric(quantile(rp$value, 0.99, na.rm=TRUE))*1.1
         p <- p + scale_y_continuous(limits=c(0,cy)) + coord_cartesian(ylim=c(0,cy), clip="off") }
  p
}

p1 <- plot_metric(raw_combined, "time_s", "Time (s)", "Annotation Time", log_y = TRUE, show_legend = TRUE) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1), legend.direction = "horizontal",
        legend.title = element_blank(),
        legend.background = element_blank(), legend.key = element_blank())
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

# Panels d and e: 9 bp missed parts (FN) and extra annotations, drawn in ggplot from the
# JSON in panels_9bp/data (written by the 9 bp analysis). panels_9bp/make_panels_9bp.py is
# a matplotlib copy of the same two panels, kept to check the numbers against.
GT_N <- "3,941"   # 9 bp ground truth: 2,958 (>=14 bp BLASTN occurrences) + 810 + 173 loci
PANEL_DIR <- Sys.getenv("PANEL_DIR", "panels_9bp")
FN9  <- fromJSON(file.path(PANEL_DIR, "data", "fn_by_method_9bp.json"))
FN9F <- fromJSON(file.path(PANEL_DIR, "data", "fn_fixed_9bp.json"))
EX9  <- fromJSON(file.path(PANEL_DIR, "data", "extras_9bp.json"))
CL_LEV <- c("\u2265 40 bp", "14\u201339 bp", "9\u201313 bp")
CL_COL <- setNames(c("#1b4f72", "#5dade2", "#d6eaf8"), CL_LEV)
r3 <- function(x) c(x[["ge40"]], x[["s14_39"]], x[["s9_13"]])
ex3 <- function(k) c(EX9[[k]][["extra_ge40"]], EX9[[k]][["extra_14_39"]], EX9[[k]][["extra_9_13"]])
# rows top to bottom: list(label, c(>=40, 14-39, 9-13))
miss_rows <- list(
  list("FlashText", r3(FN9[["FlashText"]])),
  list("BLASTN\nalone", r3(FN9[["BLASTN alone"]])),
  list("BWA\nexact", r3(FN9F[["BWA"]])),
  list("Minimap2\nexact", r3(FN9F[["Minimap2"]])),
  list("BWA\n+ exh.", r3(FN9F[["BWA + exhaustive"]])),
  list("BLASTN\n+ exh.", c(0, 0, 0)))
extra_rows <- list(
  list("BLASTN\nsim. + exh.", ex3("BLASTN similar")),
  list("BWA\nsim. + exh.", ex3("BWA similar")),
  list("Minimap2\nsim. + exh.", ex3("Minimap2 similar")))
# one rectangle per (row, length class); x runs from the cumulative counts
seg_df <- function(rows) {
  n <- length(rows)
  do.call(rbind, lapply(seq_len(n), function(i) {
    v <- rows[[i]][[2]]
    data.frame(label = rows[[i]][[1]], y = n - i + 1, cls = factor(CL_LEV, levels = CL_LEV),
               xmin = cumsum(c(0, v))[1:3], xmax = cumsum(v), total = sum(v),
               stringsAsFactors = FALSE)
  }))
}
# totals are written beside the bar; a broken-axis segment shows which side gets which row
bp_panel <- function(rows, xl, lab_rows, show_y, leg = FALSE, brks = NULL) {
  d <- seg_df(rows)
  tt <- unique(d[, c("label", "y", "total")])
  tt <- tt[lab_rows(tt$total), ]
  ylabs <- setNames(vapply(rows, `[[`, "", 1), rev(seq_along(rows)))
  p <- ggplot(d) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.17, ymax = y + 0.17, fill = cls),
              colour = "grey55", linewidth = 0.25) +
    geom_text(data = tt, aes(x = total + 15, y = y,
                             label = format(total, big.mark = ",")),
              hjust = 0, fontface = "bold", size = 3.3) +
    scale_fill_manual(values = CL_COL, name = NULL, drop = FALSE) +
    scale_y_continuous(breaks = as.numeric(names(ylabs)), labels = ylabs,
                       limits = c(0.4, length(rows) + 0.6), expand = c(0, 0)) +
    coord_cartesian(xlim = xl) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = FS_BASE) +
    theme(axis.text.x = element_text(size = FS_AXIS - 2),
          axis.text.y = if (show_y) element_text(size = FS_AXIS - 2.5, lineheight = 0.95)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line() else element_blank(),
          axis.line.y = if (show_y) element_line() else element_blank(),
          legend.position = if (leg) "bottom" else "none",
          plot.margin = margin(5.5, 14, 5.5, 5.5, "pt"))
  p
}
# Missed and extra annotations at 9 bp in one panel. Missed parts (exact modes
# and the exhaustive pass) hang below zero; extra annotations (similarity mode
# with the exhaustive pass) stand above it. The two sets are different loci, so
# each bar carries one count. Stacks are by length class, as before.
div_df <- local({
  ms <- do.call(rbind, lapply(seq_along(miss_rows), function(i) {
    v <- miss_rows[[i]][[2]]; cum <- cumsum(c(0, v))
    data.frame(label = miss_rows[[i]][[1]], x = i, cls = factor(CL_LEV, levels = CL_LEV),
               ymin = -cum[2:4], ymax = -cum[1:3], total = -sum(v), stringsAsFactors = FALSE)
  }))
  ex <- do.call(rbind, lapply(seq_along(extra_rows), function(i) {
    v <- extra_rows[[i]][[2]]; cum <- cumsum(c(0, v))
    data.frame(label = extra_rows[[i]][[1]], x = i + length(miss_rows), cls = factor(CL_LEV, levels = CL_LEV),
               ymin = cum[1:3], ymax = cum[2:4], total = sum(v), stringsAsFactors = FALSE)
  }))
  # Minimap2 similarity + exhaustive: missed parts hang below the same bar that holds its extra annotations
  mm <- r3(FN9F[["Minimap2 similar + exhaustive"]]); cum_m <- cumsum(c(0, mm))
  mx <- data.frame(label = "Minimap2\nsim. + exh.", x = length(miss_rows) + 3, cls = factor(CL_LEV, levels = CL_LEV),
                   ymin = -cum_m[2:4], ymax = -cum_m[1:3], total = -sum(mm), stringsAsFactors = FALSE)
  rbind(ms, mx, ex)
})
div_tot <- unique(div_df[, c("label", "x", "total")])
# missed totals sit below their bar; extra totals sit inside the cut top of their bar
div_tot$vj <- ifelse(div_tot$total < 0, 1.35, ifelse(div_tot$total > 0, 0.5, -0.35))
# The extra-annotation axis is broken at 4,700: 0 to 4,700 is squeezed into a low
# band, a gap marks the cut, and 4,700 to 6,400 keeps its full scale above it.
# Missed parts (below zero) are not transformed.
BRK <- 4700; K_LOW <- 0.06; GAP <- 200; K_HI <- 0.2
tf <- function(v) ifelse(v <= 0, v, ifelse(v <= BRK, v * K_LOW, BRK * K_LOW + GAP + (v - BRK) * K_HI))
DIV_TOP <- tf(6400)
div_df$ymax <- tf(div_df$ymax)
div_df$ymin <- tf(div_df$ymin)
div_tot$ypos <- ifelse(div_tot$total > 0, tf(div_tot$total) - 60, div_tot$total)
div_tot$tcol <- ifelse(div_tot$total > 0, "white", "black")
div_tot$lab <- format(abs(div_tot$total), big.mark = ",")
DIV_BW <- 0.6   # wide enough for the white totals inside the cut bars
# Panel h: the three length classes are told apart by shade. The FlashText bar is grey;
# the other tools are blue. The legend shows the blue shades.
FILL_BLUE <- setNames(c("#1B4F72", "#5DADE2", "#D6EAF8"), CL_LEV)
FILL_GREY <- setNames(c("#595959", "#A6A6A6", "#E0E0E0"), CL_LEV)
FK_COL <- c(setNames(FILL_BLUE, paste("blue", CL_LEV)), setNames(FILL_GREY, paste("grey", CL_LEV)))
div_df$fk <- ifelse(div_df$x == 1, paste("grey", as.character(div_df$cls)),
                    paste("blue", as.character(div_df$cls)))
pDiv <- ggplot(div_df) +
  geom_rect(aes(xmin = x - DIV_BW / 2, xmax = x + DIV_BW / 2, ymin = ymin, ymax = ymax, fill = fk),
            colour = "grey55", linewidth = 0.25) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_text(data = div_tot, aes(x = x, y = ypos, label = lab, vjust = vj, colour = tcol),
            fontface = "bold", size = 3.3) +
  scale_colour_identity() +
  scale_fill_manual(values = FK_COL, breaks = paste("blue", CL_LEV), labels = CL_LEV,
                    name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = seq_len(length(miss_rows) + length(extra_rows)),
                     labels = c(vapply(miss_rows, `[[`, "", 1), vapply(extra_rows, `[[`, "", 1)),
                     expand = expansion(add = 0.6)) +
  coord_cartesian(ylim = c(-1250, DIV_TOP + 260)) +
  scale_y_continuous(breaks = c(-1000, -500, 0, tf(4700), tf(5000), tf(6000)),
                     labels = c("-1k", "-0.5k", "0", "+4.7k", "+5k", "+6k")) +
  labs(title = "Missed and extra parts", x = NULL, y = "Missed (-) / extra (+)") +
  theme_classic(base_size = FS_BASE) +
  theme(plot.title = element_text(face = "bold", size = FS_TITLE),
        panel.grid.major.y = element_line(color = "grey80", linetype = "dashed"),
        axis.text.x = element_text(size = FS_AXIS - 1, lineheight = 0.9,
                                   angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = FS_AXIS - 1),
        legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.direction = "horizontal",
        legend.text = element_text(size = FS_LEGIN - 2),
        legend.background = element_blank(), legend.key = element_blank(),
        plot.margin = margin(4, 8, 4, 28, "pt"))
# The three length classes share one legend, drawn under the panel.

# ── output size ──────────────────────────────────────────────────────────────
# Canvas sizes are chosen from the font sizes above and the width each figure
# gets in print: type scales with the canvas, so a point size is only legible
# if (size x print_width / FIG_W) stays at 8 pt or more. The main figure is
# sized for a ~7 in two-column journal figure, the loading figure for a ~6 in
# single-column supplement page.
FIG_W   <- 7                      # inches; 12 pt axis text -> 8.0 pt at the
                                  # 6.5 in \linewidth of the ACS manuscript,
                                  # 8.6 pt in a 7 in two-column figure*
# Row 1 also carries the match-type legend strip under its panels; row 3 is
# the loading panels and is drawn only with the memory data.
BASE_RH <- c(3.4, 1.5, 2.8)   # row 1 is the four stacked panels; they need the height
ROW_IN  <- 9 / 13.82 * 5.5 / 1.95   # inches per unit of BASE_RH
FIG_H   <- NULL                   # set from the rows actually drawn, below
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
STAGE_LTY <- c(v1 = "solid", v2_build = "42", v2_open = "solid")   # 4 on, 2 off
STAGE_FILL <- c(v1 = V1C, v2_build = "white", v2_open = V2C)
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

  # Only the replicated series is drawn, from 1,000 parts: one marker style,
  # one line per stage, evenly spaced sizes out to 30,000. The real jet subsets
  # stop at 4,889 parts and on a linear x axis sat on top of the replicated
  # points; they are not plotted, but they are what licenses the replicated
  # library as a stand-in, so the caption states how closely the two agree
  # (real_vs_rep below) and quotes the real library's per-process cost.
  LOAD_MIN_PARTS <- 1000
  # 3,000 is left over from the first, log-spaced sweep (100, 300, 1,000,
  # 3,000, ...). Every other size from 5,000 up is a multiple of 5,000, so on
  # a linear axis it reads as a stray extra point. Measured, not plotted.
  LOAD_SKIP_PARTS <- 3000
  mem_plot <- mem_load %>%
    filter(series == "replicated", parts >= LOAD_MIN_PARTS,
           !parts %in% LOAD_SKIP_PARTS)
  # Largest relative gap between the two series at the sizes both were run at,
  # over SYNBICT 1 loading and the SYNBICT 2 build, time and memory. The
  # open-store stage is left out: at ~1 ms its run-to-run noise is the signal.
  real_vs_rep <- inner_join(
      mem_load %>% filter(series == "real", stage != "v2_open"),
      mem_load %>% filter(series == "replicated", stage != "v2_open"),
      by = c("parts", "stage"), suffix = c(".real", ".rep")) %>%
    filter(parts >= LOAD_MIN_PARTS)
  agree_sizes <- sort(unique(real_vs_rep$parts))
  agree_pct <- ceiling(100 * max(abs(real_vs_rep$seconds.rep / real_vs_rep$seconds.real - 1),
                                 abs(real_vs_rep$peak_mb.rep / real_vs_rep$peak_mb.real - 1)))

  plot_loading <- function(yvar, ylabel, title, lab = STAGE_LAB) {
    ggplot(mem_plot, aes(parts, .data[[yvar]])) +
      # Thin lines, one marker shape. The one-time build is the dashed line,
      # and its markers are open circles: a white-filled marker drawn over the
      # line hides the dash ends that would otherwise butt into it, and "open
      # vs filled" separates it from the solid open-store line at a glance.
      geom_line(aes(colour = stage, linetype = stage, group = key),
                linewidth = 0.7, lineend = "round") +
      geom_point(aes(colour = stage, fill = stage), shape = 21,
                 size = 2.1, stroke = 0.85) +
      scale_colour_manual(values = STAGE_COL, labels = lab, name = NULL) +
      scale_fill_manual(values = STAGE_FILL, labels = lab, name = NULL) +
      scale_linetype_manual(values = STAGE_LTY, labels = lab, name = NULL) +
      # Linear x, log y: the library sizes are read off directly, and the y
      # axis still has to span six orders of magnitude between the versions.
      scale_x_continuous(breaks = seq(0, 30000, 10000),
                         labels = function(x) ifelse(x == 0, "0", paste0(x / 1000, "k")),
                         expand = expansion(mult = c(0.03, 0.13))) +
      scale_y_log10(breaks = decades, labels = log_lab) +
      expand_limits(x = 0) +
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
  pI <- plot_loading("seconds", "Time (s)", "Library Loading Time", lab = c(v1 = "SYNBICT 1: load + build trie",
                                 v2_build = "SYNBICT 2: build store",
                                 v2_open = "SYNBICT 2: open store")) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.38),
          legend.justification = c(1, 0.5), legend.direction = "vertical",
          legend.text = element_text(size = FS_LEGIN - 3, lineheight = 0.9),
          legend.key.height = unit(0.9, "lines"), legend.key.width = unit(1.2, "lines"),
          legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(), legend.key = element_blank())
  pJ <- plot_loading("peak_mb", "Memory (MB)", "Library Loading Memory") +
    theme(legend.position = "none")

  leg_stage <- get_legend(
    plot_loading("seconds", "Time (s)", "") +
      theme(legend.position = "bottom", legend.direction = "vertical",
            legend.text = element_text(size = FS_LEG),
            legend.key.width = unit(2.2, "lines"),
            legend.background = element_blank(), legend.key = element_blank()))

  # Panel k. Peak RSS is parent + exec'd children (mem_profile_peak.py), not
  # /usr/bin/time's largest single process: %M reported the Python process in
  # every case and never the aligner, which made all the tools look identical.
  # Prokka is left out -- its peak is dominated by the pipeline of tools Prokka
  # itself runs, so it is not comparable with a single aligner call.
  # Two FlashText bars. "flashtext" is SYNBICT 1 as released, which parses the
  # whole library into pySBOL2 before it builds the trie. "flashtext_store" is
  # the same matcher inside SYNBICT 2 (-flashtext): the trie is built from the
  # library FASTA and the parts come from the part store, exactly as for the
  # three aligners. The second is the like-for-like comparison of matching
  # methods; the first shows what the version change saved on top of it.
  K_ORDER <- c(flashtext = "SYNBICT 1", minimap2_exact = "Minimap2",
               bwa_exact = "BWA", blast_exact = "BLASTN")   # same order as panels a to c
  k_files <- if (dir.exists(MEM_PANELK))
    list.files(MEM_PANELK, "\\.json$", full.names = TRUE) else character(0)
  kd <- bind_rows(lapply(k_files, function(f) {
    j <- jsonlite::fromJSON(f)
    ph <- j$phases
    pk <- function(nm) { v <- ph$peak_mb[ph$phase == nm]; if (length(v)) v[1] else NA_real_ }
    data.frame(config = j$config, target = basename(j$target),
               peak = j$global_peak_mb,
               base = pk("open_store"), trie = pk("build_trie"), ann = pk("annotate"),
               tgt = pk("load_target"), lib = pk("load_library"))
  }))
  kd <- kd %>% filter(config %in% names(K_ORDER)) %>%
    mutate(tool = factor(K_ORDER[config], levels = unname(K_ORDER)),
           version = ifelse(config == "flashtext", "SYNBICT 1", "SYNBICT 2"))
  n_targets <- length(unique(kd$target))
  ks <- kd %>% group_by(tool, version) %>%
    summarise(mean_mb = mean(peak), base_mb = mean(base), trie_mb = mean(trie),
              ann_mb = mean(ann), tgt_mb = mean(tgt), lib_mb = mean(lib),
              lo = min(peak), hi = max(peak), .groups = "drop")
  # Segments, bottom up: Base (unlabelled process start-up), then the memory that
  # is named in the legend. FlashText 1 = SBOL library + trie + alignment;
  # FlashText 2 = trie + alignment; the aligners = index (the align phase, index
  # and alignment not separable). Stacking puts the last level at the bottom.
  # Process start-up is folded into Alignment (purple, bottom of each bar).
  SEG_LEV <- c("SBOL library", "Trie", "Alignment")
  s1 <- ks %>% filter(version == "SYNBICT 1")
  s2 <- ks %>% filter(version == "SYNBICT 2")
  ks_seg <- bind_rows(
    s1 %>% transmute(tool, seg = "Alignment", h = tgt_mb),
    s1 %>% transmute(tool, seg = "SBOL library", h = lib_mb - tgt_mb),
    s1 %>% transmute(tool, seg = "Trie", h = trie_mb - lib_mb),
    s1 %>% transmute(tool, seg = "Alignment", h = ann_mb - trie_mb),
    s2 %>% transmute(tool, seg = "Alignment", h = base_mb),
    s2 %>% filter(tool != "SYNBICT 2") %>% transmute(tool, seg = "Alignment", h = mean_mb - base_mb)) %>%
    group_by(tool, seg) %>% summarise(h = sum(h), .groups = "drop")
  ks_seg$seg <- factor(ks_seg$seg, levels = SEG_LEV)
  # FlashText bar in greys (one shade per segment); the aligner bars in blues
  ks_seg$fk <- paste(ifelse(as.character(ks_seg$tool) == "SYNBICT 1", "grey", "blue"), as.character(ks_seg$seg), sep = ":")

  # Plain bars, deliberately. Across the eight plasmids the full range is
  # -0.01..+0.02 % of the median for FlashText, under +/-0.6 % for BWA and
  # BLASTN: at this panel's size an IQR box draws 0.1-0.4 px tall, and a log
  # axis makes the largest bar thinner still. There is no distribution to show
  # for three of the four tools, so the spread is stated in the caption
  # instead -- including minimap2, the one tool that does vary (+16.6 % on the
  # largest plasmid). Peak memory is set by the library and the aligner index,
  # not by the 4-7 kb plasmid being annotated.
  # Panel f is wider than e, so the same on-page bar width is a smaller
  # fraction of its x slot (measured, as for panel d).
  BAR_W_F <- 0.37  # about 0.18 in on the page; f is wider, so fewer x units per bar
  # Base is a grey block with a dark outline, so the process start-up memory
  # (about 79 MB) is visible under every bar and has a legend entry.
  pK <- ggplot(ks_seg, aes(tool, h, fill = fk, colour = seg)) +
    geom_col(width = BAR_W_F, linewidth = 0.4) +
    scale_colour_manual(values = c("Base" = "grey20", "SBOL library" = "white",
                                   "Trie" = "white", "Alignment" = "white"),
                        guide = "none") +
    geom_text(data = ks, aes(tool, mean_mb, label = format(round(mean_mb), big.mark = ",", trim = TRUE)),
              inherit.aes = FALSE, vjust = -0.5, fontface = "bold", size = GEOM_LAB + 0.2) +
    # Purple and lavender: no other panel uses them, so the SYNBICT 2 bars stand out.
    # Base is grey: process start-up, shown in the legend as such.
    scale_fill_manual(values = c("grey:Base" = "#B8B8B8", "grey:SBOL library" = "#E0E0E0",
                                 "grey:Trie" = "#A6A6A6", "grey:Alignment" = "#6E6E6E",
                                 "blue:Base" = "#7FB3D5", "blue:SBOL library" = "#7FB3D5",
                                 "blue:Trie" = "#5DADE2", "blue:Alignment" = "#2E86C1"),
                      breaks = c("grey:SBOL library", "grey:Trie", "grey:Alignment"),
                      labels = c("SBOL library", "Trie", "Alignment"),
                      name = NULL) +
    # One FlashText bar (SYNBICT 1); the tool order matches panels a to c.
    scale_x_discrete(limits = c(unname(K_ORDER), "(none)"),
                     labels = c("FlashText 1", "Minimap2", "BWA", "BLASTN", "BLASTN\n+Prokka")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.30)),
                       labels = function(x) ifelse(x == 0, "0",
                                                   paste0(format(x / 1000, trim = TRUE), "k"))) +
    labs(title = "Peak memory", x = NULL, y = "Memory (MB)") +
    theme_classic(base_size = FS_BASE) +
    theme(plot.title = element_text(face = "bold", size = FS_TITLE),
          axis.text.y = element_text(size = FS_AXIS),
          axis.text.x = element_text(angle = 32, hjust = 1, size = FS_AXIS),
          legend.position = "inside", legend.position.inside = c(1, 1),
          legend.justification = c(1, 1), legend.text = element_text(size = FS_LEGIN - 2),
          legend.key.size = unit(0.6, "lines"),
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
              show_legend = TRUE) +
    theme(legend.text = element_text(size = FS_LEGIN - 2),
          legend.key.width = unit(1.2, "lines")))
leg_cell <- plot_grid(NULL, leg, ncol = 2, rel_widths = c(0.15, 1))
# a, f, b, c stack in that order and share one x axis: the tool labels are drawn
# only under the bottom panel (c). f uses the same five tool slots as a to c.
# Gold star marking the best item in each panel (see the panel titles for the criterion).
BEST <- function(x, y) annotate("text", x = x, y = y, label = "\u2605", colour = "#E0A800", size = 6)
# the '0' labels render about 0.12 x units right of their tick, so the stars follow the text
pDiv <- pDiv + BEST(5.12, 300) + BEST(6.12, 300) # h: zero missed, BWA and BLASTN with exhaustive pass
pDiv <- pDiv + BEST(7, tf(6340) + 190)     # h: SYNBICT 2 BLASTN sim. + exh. (its bar top is tf(6340))
row1_panels <- if (DRAW_MEMORY) pad(p1, p2, p3, pK) else pad(p1, p2, p3)
row1_labels <- if (DRAW_MEMORY) c("a", "b", "c", "d") else c("a", "b", "c")
NO_X <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
row1_panels <- lapply(seq_along(row1_panels), function(i)
  if (i < length(row1_panels)) row1_panels[[i]] + NO_X else row1_panels[[i]])
row1_heights <- if (DRAW_MEMORY) c(1.2, 1.2, 1.2, 1.5) else c(1.2, 1.2, 1.5)
row1 <- titled(
  plot_grid(plot_grid(plotlist = row1_panels, ncol = 1, labels = row1_labels,
                      rel_heights = row1_heights, align = "v", axis = "lr",
                      label_fontface = "bold", label_size = LB)),
  "Tool comparison: BLASTN is the most accurate, with competitive speed")

row2 <- titled(
  noted(
    plot_grid(pDiv,
              labels = "h", label_fontface = "bold", label_size = LB),
    sprintf(paste("h  Missed parts at 9 bp (below zero) against the %s-part ground truth:",
                  "exact-mode bars, with the exhaustive pass in the next two. The Minimap2 bar with",
                  "similarity and the exhaustive pass shows its missed parts below zero and its extra",
                  "annotations above zero.",
                  "Extra annotations (above zero) are loci outside the ground truth,",
                  "for similarity mode with the exhaustive pass. Exact modes add none."),
            GT_N)),
  "Missed and extra annotations at 9 bp")

# Panel i: on-disk size of the BWA and BLASTN indexes against library size.
# Data: memory/data/sizes.json, written by memory/scripts/size_sweep.py.
plot_index_size <- function() {
  sz <- jsonlite::fromJSON("memory/data/sizes.json")
  rep_lev <- c("SBOL library (in memory)", "SQLite part store", "BWA index", "BLASTN index")
  long <- data.frame(parts = rep(sz$parts, 4),
                     mb = c(sz$pysbol2_mb, sz$sqlite_mb, sz$bwa_mb, sz$blast_mb),
                     rep = factor(rep(rep_lev, each = nrow(sz)), levels = rep_lev))
  # Colours match the other panels: yellow = SBOL library (panel f), blue =
  # SQLite store and trie, purple = BWA, pink = BLASTN (the aligner colours).
  pal <- c("SBOL library (in memory)" = "#F0D35A", "SQLite part store" = "#4A7FB5",
           "BWA index" = "#8C6BB1", "BLASTN index" = "#C0508A")
  # SBOL library is grey; the three index/store lines are blue and told apart by line
  # pattern and marker shape.
  ggplot(long, aes(parts, mb, colour = rep, linetype = rep, shape = rep, group = rep)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.2) +
    scale_colour_manual(values = c("SBOL library (in memory)" = "#7F7F7F", "SQLite part store" = "#2E86C1",
                                   "BWA index" = "#2E86C1", "BLASTN index" = "#2E86C1"), name = NULL) +
    scale_linetype_manual(values = c("SBOL library (in memory)" = "solid", "SQLite part store" = "solid",
                                     "BWA index" = "dashed", "BLASTN index" = "dotted"), name = NULL) +
    scale_shape_manual(values = c("SBOL library (in memory)" = 16, "SQLite part store" = 16,
                                  "BWA index" = 17, "BLASTN index" = 15), name = NULL) +
    scale_x_continuous(breaks = c(0, 10000, 20000, 30000),
                       labels = c("0", "10k", "20k", "30k"),
                       expand = expansion(mult = c(0.03, 0.13))) +
    expand_limits(x = 0) +
    # Upper limit leaves an empty band above the lines for the legend.
    scale_y_log10(limits = c(0.3, 1e5), breaks = c(1, 10, 100, 1000, 10000, 1e5),
                  labels = log_lab) +
    labs(title = "Size by representation", x = "Library size (parts)",
         y = "Size (MB)") +
    theme_classic(base_size = FS_BASE) +
    theme(plot.title = element_text(face = "bold", size = FS_TITLE),
          axis.text = element_text(size = FS_AXIS),
          panel.grid.major.y = element_line(color = "grey80", linetype = "dashed"),
          legend.position = "inside", legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1), legend.text = element_text(size = FS_LEGIN - 2),
          legend.key.size = unit(0.5, "lines"), legend.background = element_blank(),
          legend.key = element_blank(), legend.spacing.y = unit(0, "pt"),
          legend.margin = margin(0, 0, 0, 0))
}
pI_index <- plot_index_size()

# Row 3: library loading time and memory against library size, with the
# legend in the third column, where rows 1 and 2 have a panel. Under the
# panels there is no room: a one-line stage label is wider than a panel, so
# the labels are wrapped and set at the inset-legend size instead.
rows <- list(row1, row2)
if (DRAW_MEMORY) {
  wrap_lab <- c(v1       = "SYNBICT 1: load library\n+ build trie (every process)",
                v2_build = "SYNBICT 2: build store\n(-bi, once per library)",
                v2_open  = "SYNBICT 2: open store\n(every process)")
  leg_theme <- theme(legend.position = "right", legend.direction = "vertical",
                     legend.text = element_text(size = FS_LEGIN, lineheight = 0.9),
                     legend.title = element_text(size = FS_LEGIN),
                     legend.key.width = unit(2.0, "lines"),
                     legend.key.height = unit(1.75, "lines"),
                     legend.justification = "left",
                     legend.background = element_blank(), legend.key = element_blank())
  # g and h share i's library-size axis: same range, tick labels drawn once, under i.
  SHARED_X_OFF <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  # g, h and i stack in that order and share one library-size axis, drawn under i.
  row3_panels <- plot_grid(plotlist = pad(pI + SHARED_X_OFF, pJ + SHARED_X_OFF, pI_index), ncol = 1,
                           labels = c("e", "f", "g"), rel_heights = c(1, 1, 1.35),
                           align = "v", axis = "lr",
                           label_fontface = "bold", label_size = LB)
  sz_end <- jsonlite::fromJSON("memory/data/sizes.json")
  sz_end <- sz_end[sz_end$parts == max(sz_end$parts), ]
  row3 <- titled(
    noted(
      row3_panels,
      sprintf(paste("g  Size of each representation against library size, log scale.",
                    "At %s parts: SBOL library in memory %s MB, SQLite part store %s MB,",
                    "BWA index %s MB, BLASTN index %s MB. The in-memory SBOL size is",
                    "pySBOL2 objects measured per library; the others are files on disk."),
              format(sz_end$parts, big.mark = ","),
              format(round(sz_end$pysbol2_mb), big.mark = ","),
              format(round(sz_end$sqlite_mb), big.mark = ","),
              format(round(sz_end$bwa_mb), big.mark = ","),
              format(round(sz_end$blast_mb), big.mark = ","))),
    paste("Library loading: SYNBICT 1 rebuilds the library in every process;",
          "SYNBICT 2 builds it once and opens it from disk"))
  rows <- c(rows, list(row3))
}
# Two columns: a, f, b, c on the left; d, g, h, i on the right.
if (DRAW_MEMORY) {
  # Top: a, f, b, c on the left, g, h, i on the right. Bottom: d across both columns.
  top <- plot_grid(row1, row3, nrow = 1, rel_widths = c(1.3, 1))
  # top row: a, b, c, f on the left and g, h, i on the right
  fig <- plot_grid(top, row2, ncol = 1, rel_heights = BASE_RH[1:2])
  FIG_H <- round(ROW_IN * sum(BASE_RH[1:2]), 2)
} else {
  fig <- plot_grid(plotlist = rows, ncol = 1,
                   rel_heights = BASE_RH[seq_along(rows)])
  FIG_H <- round(ROW_IN * sum(BASE_RH[seq_along(rows)]), 2)
}
OUT <- if (length(args) >= 3) args[3] else
  if (SHOW_TEXT) "figure_2_combined_annotated.png" else "figure_2_combined.png"
ggsave(OUT, fig, width = FIG_W, height = FIG_H, dpi = 200, bg = "white")
# Journal copies: 600 dpi TIFF for the raster art, and a vector PDF.
ggsave(sub("\\.png$", ".tif", OUT), fig, width = FIG_W, height = FIG_H, dpi = 600,
       bg = "white", compression = "lzw")
ggsave(sub("\\.png$", ".pdf", OUT), fig, width = FIG_W, height = FIG_H, device = cairo_pdf,
       bg = "white")
cat("wrote ", OUT, " (", FIG_W, " x ", FIG_H, " in, panels a-",
    if (DRAW_MEMORY) "h" else "e", ")\n", sep = "")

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
        leg_stage,
        ncol = 1, rel_heights = c(1, 0.24)),
      sprintf(paste("a, b  The 133 CIDAR parts replicated to between %s and %s",
                    "parts, each replicate a distinct sequence."),
              format(LOAD_MIN_PARTS, big.mark = ","),
              format(max(mem_plot$parts), big.mark = ","))),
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
                "SYNBICT 1 (FlashText) is grey and",
                "the aligners are blue. White boxes are exact matching, light blue boxes",
                "similarity matching; FlashText has no similarity mode. Right of the dashed rule, hatched light blue, is BLASTN",
                "similarity matching with a Prokka pre-pass, which adds gene",
                "prediction to the aligner rather than being a fifth aligner."), n_plasmids),
  sprintf(paste("  \\textbf{(h)} Missed parts (below zero) and extra annotations (above",
                "zero) at 9 bp. Missed parts are against the %s-part ground truth, by",
                "length class (${\\geq}$40 bp darkest blue, 14--39 bp mid blue, 9--13 bp palest blue; FlashText in grey): exact-mode bars, with the",
                "exhaustive pass in the next two. The Minimap2 bar with similarity and the",
                "exhaustive pass shows its missed parts below zero and its extra annotations above zero. Extra annotations are loci",
                "outside the ground truth, for similarity mode with the exhaustive pass;",
                "exact modes produce none. The extra-annotation axis is broken at 4,700: 0 to 4,700",
                "is compressed, and 4,700 to 6,400 has its own scale above the break."), GT_N))
if (DRAW_MEMORY) {
  tex <- c(tex,
    sprintf(paste("  \\textbf{(d)} Peak memory of one annotation run, exact mode,",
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
if (DRAW_MEMORY) {
  tex <- c(tex,
    sprintf(paste("  \\textbf{(e)} Wall-clock time and \\textbf{(f)} peak memory to make",
                  "a part library usable, against library size (logarithmic y axis).",
                  "SYNBICT 1 loads the library into pySBOL2 objects and builds a",
                  "FlashText trie in every process. SYNBICT 2 builds a part store once",
                  "per library (\\texttt{-bi}, dashed) and thereafter opens it per",
                  "process (solid), which is flat in both time and memory. At the",
                  "%s-part benchmark library the per-process cost is %.1f s and %s MB",
                  "for SYNBICT 1 against %.1f ms and %.1f MB for SYNBICT 2.",
                  "The libraries are the 133 CIDAR MoClo parts replicated to between %s",
                  "and %s parts, each replicate given a distinct identity and about 1 \\%%",
                  "substitutions, because the real jet libraries end at %s parts. Subsets",
                  "of the real libraries, run at %s parts, agree with the replicated",
                  "library to within %d \\%% in both time and memory for SYNBICT 1",
                  "loading and for the SYNBICT 2 build."),
            format(real_max, big.mark = ","),
            v1_at_real$seconds, format(round(v1_at_real$peak_mb), big.mark = ","),
            1000 * v2_at_real$seconds, v2_at_real$peak_mb,
            format(LOAD_MIN_PARTS, big.mark = ","),
            format(max(mem_plot$parts), big.mark = ","),
            format(real_max, big.mark = ","),
            paste(format(agree_sizes, big.mark = ","), collapse = " and "),
            agree_pct),
    local({
      sz <- jsonlite::fromJSON("memory/data/sizes.json")
      sz <- sz[sz$parts == max(sz$parts), ]
      sprintf(paste("  \\textbf{(g)} Size of each representation against library size,",
                    "logarithmic y axis: the pySBOL2 library in memory, the SQLite part",
                    "store, and the BWA and BLASTN indexes. At %s parts they are %s, %s,",
                    "%s and %s MB. The in-memory size is pySBOL2 objects measured per",
                    "library; the others are file sizes on disk."),
              format(sz$parts, big.mark = ","),
              format(round(sz$pysbol2_mb), big.mark = ","),
              format(round(sz$sqlite_mb), big.mark = ","),
              format(round(sz$bwa_mb), big.mark = ","),
              format(round(sz$blast_mb), big.mark = ","))
    }))
}
tex <- c(tex,
  paste("  Boxes span the interquartile range with the median marked; whiskers reach",
        "the furthest point within 1.5 IQR.",
        "Outliers are not drawn, and the linear axes are clipped just above the 99th",
        "percentile, so a few whiskers leave the panel."),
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
                  "on a logarithmic y axis. SYNBICT 1 loads the library into pySBOL2",
                  "objects and builds a FlashText trie, and pays that cost in every",
                  "process. SYNBICT 2 builds a part store once per library",
                  "(\\texttt{-bi}, dashed) and thereafter opens it per process",
                  "(solid), which is flat in both time and memory at every",
                  "library size measured. At the %s-part benchmark",
                  "library the per-process cost is %.1f s and %s MB for SYNBICT 1",
                  "against %.1f ms and %.1f MB for SYNBICT 2."),
            format(real_max, big.mark = ","),
            v1_at_real$seconds, format(round(v1_at_real$peak_mb), big.mark = ","),
            1000 * v2_at_real$seconds, v2_at_real$peak_mb),
    sprintf(paste("  ", "The libraries are the 133 CIDAR MoClo parts replicated to between %s",
                  "and %s parts, each replicate given a distinct identity and about 1 \\%%",
                  "substitutions, because the real jet libraries end at %s parts. Subsets",
                  "of the real libraries, run at %s parts, agree with the replicated",
                  "library to within %d \\%% in both time and memory for SYNBICT 1",
                  "loading and for the SYNBICT 2 build.",
                  "Peak memory is measured over the whole process tree."),
            format(LOAD_MIN_PARTS, big.mark = ","),
            format(max(mem_plot$parts), big.mark = ","),
            format(real_max, big.mark = ","),
            paste(format(agree_sizes, big.mark = ","), collapse = " and "),
            agree_pct),
    "}",
    "\\label{fig:synbict-loading}"), LOAD_CAPTION_OUT)
  cat("wrote ", LOAD_CAPTION_OUT, "\n", sep = "")
}
