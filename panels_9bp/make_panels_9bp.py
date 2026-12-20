"""Panels d and e of Figure 2 (9 bp): missed parts (FN) and extra annotations.

Reads data/*.json (copied from SYNBICT_experiment_and_analysis / scratchpad runs) and writes
missed_parts_9bp.png and extra_annotations_9bp.png, which plot_figure_2_combined.R embeds.
  missed:  exact-mode rows of the 9 bp comparison, FN against the 3,941-part ground truth
           (>=40 / 14-39 / 9-13 bp), broken x axis 0-200 and 850-1100.
  extra:   loci predicted outside the ground truth by similarity mode plus the exhaustive
           pass; exact modes produce none, so their rows are not drawn.
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
FN = json.load(open(os.path.join(D, "fn_by_method_9bp.json")))
FIX = json.load(open(os.path.join(D, "fn_fixed_9bp.json")))
EX = json.load(open(os.path.join(D, "extras_9bp.json")))

def fn3(d):
    return d["ge40"], d["s14_39"], d["s9_13"]

def ex3(name):
    e = EX[name]
    return e["extra_ge40"], e["extra_14_39"], e["extra_9_13"]

left_rows = [
    ("FlashText\n(exact)", fn3(FN["FlashText"])),
    ("BLASTN\n(alone)", fn3(FN["BLASTN alone"])),
    ("BWA\n(exact)", fn3(FIX["BWA"])),
    ("Minimap2\n(exact)", fn3(FIX["Minimap2"])),
    ("BWA\n+ exhaustive", fn3(FIX["BWA + exhaustive"])),
    ("BLASTN\n+ exhaustive", (0, 0, 0)),
]
right_rows = [
    ("BLASTN similar\n+ exhaustive", ex3("BLASTN similar")),
    ("BWA similar\n+ exhaustive", ex3("BWA similar")),
    ("Minimap2 similar\n+ exhaustive", ex3("Minimap2 similar")),
]
C_40, C_14, C_9 = "#1b4f72", "#5dade2", "#d6eaf8"
H = 0.34
W_MISS, W_EXTRA, HT = 4.8, 3.7, 3.6   # inches; ratio ~1.3:1 as the d/e cells in the figure
FS = 8.5
PRINT_DPI = 300

def bars(ax, yy, vals):
    left = 0
    for v, col, ec in zip(vals, (C_40, C_14, C_9), (None, None, "#888888")):
        if v <= 0:
            continue
        ax.barh(yy, v, left=left, height=H, color=col, edgecolor=ec or "none", linewidth=0.6)
        left += v
    return left

def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def legend_handles():
    return [Patch(color=C_40, label="≥40 bp"), Patch(color=C_14, label="14–39 bp"),
            Patch(color=C_9, ec="#888888", label="9–13 bp")]

# ---- missed parts -----------------------------------------------------------
fig = plt.figure(figsize=(W_MISS, HT))
L0, LW, B, HH = 0.27, 0.64, 0.27, 0.62
wA = LW * 230 / 490
wB = LW * 260 / 490
axA = fig.add_axes([L0, B, wA, HH])
axB = fig.add_axes([L0 + wA + 0.02, B, wB, HH], sharey=axA)
for i, (lab, vals) in enumerate(left_rows):
    tot = sum(vals)
    for ax, lo, hi in ((axA, 0, 230), (axB, 850, 1100)):
        end = bars(ax, i, vals)
        if lo <= end <= hi:
            ax.text(end + 6, i, f"{tot:,}", va="center", fontsize=FS, fontweight="bold")
axA.set_xlim(0, 230); axB.set_xlim(850, 1100)
style(axA); style(axB)
axB.spines["left"].set_visible(False)
axB.tick_params(axis="y", left=False, labelleft=False)
axA.set_ylim(len(left_rows) - 0.5, -0.5)
axA.set_yticks(range(len(left_rows)))
axA.set_yticklabels([r[0] for r in left_rows], fontsize=FS)
axA.set_xticks([0, 100, 200])
axB.set_xticks([900, 1100])
d = 0.02
kw = dict(color="k", clip_on=False, linewidth=1)
axA.plot((1 - d, 1 + d), (-d, +d), transform=axA.transAxes, **kw)
axB.plot((-d * 2, d * 2), (-d, +d), transform=axB.transAxes, **kw)
fig.text(L0 + LW / 2, 0.15, "missed parts (FN), 3,941 ground-truth parts", ha="center", fontsize=FS)
fig.legend(handles=legend_handles(), loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, 0.0), fontsize=FS)
fig.savefig(os.path.join(HERE, "missed_parts_9bp.png"), dpi=PRINT_DPI)
plt.close(fig)

# ---- extra annotations ------------------------------------------------------
fig = plt.figure(figsize=(W_EXTRA, HT))
R0, RW = 0.36, 0.52
axD = fig.add_axes([R0, B, RW, HH])
for i, (lab, vals) in enumerate(right_rows):
    end = bars(axD, i, vals)
    axD.text(end + 40, i, f"{sum(vals):,}", va="center", fontsize=FS, fontweight="bold")
axD.set_xlim(4500, 6500)
style(axD)
axD.set_ylim(len(right_rows) - 0.5, -0.5)
axD.set_yticks(range(len(right_rows)))
axD.set_yticklabels([r[0] for r in right_rows], fontsize=FS)
axD.set_xticks([5000, 6000])
axD.set_xticklabels(["5,000", "6,000"], fontsize=FS)
d = 0.02
axD.plot((-d * 2, d * 2), (-d, +d), transform=axD.transAxes, color="k", clip_on=False, linewidth=1)
fig.text(R0 + RW / 2, 0.15, "extra annotations (not in ground truth)", ha="center", fontsize=FS)
fig.legend(handles=legend_handles(), loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, 0.0), fontsize=FS)
fig.savefig(os.path.join(HERE, "extra_annotations_9bp.png"), dpi=PRINT_DPI)
plt.close(fig)
print("wrote missed_parts_9bp.png, extra_annotations_9bp.png")
