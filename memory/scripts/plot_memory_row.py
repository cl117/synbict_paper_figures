"""Figure 2 memory row, from measured data.

  i  library loading time    vs library size
  j  library loading memory  vs library size
  k  per-plasmid annotation peak memory, by tool

Two library series are drawn in i/j, and the distinction matters:

  --real   subsets of the jet libraries: real parts, real URIs, real object
           graph. Caps at 4,889 parts, which is all the DNA parts there are.
  --synth  the same 133 CIDAR parts replicated out to 30,000, each replicate
           given a distinct identity and 1% substitutions.

Line style carries the stage, marker fill carries the series: filled for real
parts, open for replicated. They agree closely where they overlap (3,000
parts: 13.2 s real vs 12.6 s replicated), which is what licenses reading the
replicated line as the trend past the real library's size.

SYNBICT 1 = master: FlashText exact matching, whole library in pySBOL2.
SYNBICT 2 = part-store: BWA / Minimap2 / BLASTN / Prokka over an on-disk store.

usage:
  python plot_memory_row.py --real loading_real.json [--synth loading.json]
                            [--annotation annotation.json] [--out prefix]
"""
import argparse
import glob
import json
import os

import matplotlib.pyplot as plt
import numpy as np

EXACT, SIMILAR, PROKKA = '#E69F00', '#0072B2', '#CC79A7'
V1, V2, V2_BUILD = '#9E9E9E', '#0072B2', '#56B4E9'

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 13,
    'axes.titleweight': 'bold', 'axes.titlelocation': 'left',
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.9, 'legend.frameon': False,
})

ap = argparse.ArgumentParser()
ap.add_argument('--real', required=True)
ap.add_argument('--synth')
ap.add_argument('--annotation', help='directory of mem_profile_peak JSONs')
ap.add_argument('--out', default='figure_memory_row')
args = ap.parse_args()

loading_path, annotation_path, prefix = args.real, args.annotation, args.out


def load(path):
    if not path or not os.path.exists(path):
        return []
    rows = json.load(open(path))
    rows.sort(key=lambda r: r['parts'])
    return rows


loading = load(loading_path)
synth = load(args.synth)


def series(rows, stage, field):
    xs, ys = [], []
    for r in rows:
        v = r.get(stage) or {}
        if field in v:
            xs.append(r['parts'])
            ys.append(v[field])
    return np.array(xs), np.array(ys)


def grid(ax):
    ax.yaxis.grid(True, ls=(0, (4, 4)), color='#CCCCCC', lw=0.9)
    ax.set_axisbelow(True)


def box(ax, pos, data, colour, width=0.3):
    ax.boxplot(data, positions=[pos], widths=width, showfliers=False, patch_artist=False,
               boxprops=dict(color=colour, lw=1.6), whiskerprops=dict(color=colour, lw=1.6),
               capprops=dict(color=colour, lw=0), medianprops=dict(color=colour, lw=3))


fig = plt.figure(figsize=(17, 5.2))
gs = fig.add_gridspec(1, 4, left=0.055, right=0.99, top=0.80, bottom=0.235, wspace=0.33)
ax_i, ax_j, ax_k = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2:])

# -- i / j ---------------------------------------------------------------
# Line style says which stage: solid is paid by every process, dashed is the
# one-time -bi build. Marker fill says which library series: filled for real
# jet parts, open for the replicated library that carries the trend past the
# real library's 4,889-part ceiling.
STAGES = (
    ('v1', V1, '-', 'o', 'SYNBICT 1: load library\n+ build trie (every process)'),
    ('v2_build', V2_BUILD, '--', 's', 'SYNBICT 2: build store\n(-bi, once per library)'),
    ('v2_open', V2, '-', 'o', 'SYNBICT 2: open store (every process)'),
)

for ax, field, ylabel, title in (
        (ax_i, 'seconds', 'Time (s)', 'Library Loading Time'),
        (ax_j, 'peak_mb', 'Peak memory (MB)', 'Library Loading Memory')):
    for stage, colour, ls, marker, label in STAGES:
        if synth:
            x, y = series(synth, stage, field)
            ax.plot(x, y, marker=marker, ls=ls, color=colour, lw=1.3, ms=6,
                    markerfacecolor='white', markeredgecolor=colour,
                    markeredgewidth=1.4, alpha=0.85, zorder=2)
        x, y = series(loading, stage, field)
        ax.plot(x, y, marker=marker, ls=ls, color=colour, lw=2.4, ms=7,
                label=label, zorder=3)
    ax.set(xscale='log', yscale='log', xlabel='Library size (parts)',
           ylabel=ylabel, title=title)

    # The real library ends at 4,889 parts; say so rather than leaving the
    # reader to wonder why the filled markers stop.
    if len(loading):
        ax.axvline(loading[-1]['parts'], color='#BBBBBB', lw=0.9,
                   ls=(0, (2, 3)), zorder=1)

ax_i.legend(loc='upper left', fontsize=8)
# Panel j repeated panel i's stage legend; it carries the series legend instead,
# so neither legend has to sit on top of the flat open-store line.
source_handles = [
    plt.Line2D([], [], color='#555555', marker='o', ls='none', ms=7,
               label=f'real jet parts (to {loading[-1]["parts"]:,})'),
    plt.Line2D([], [], color='#555555', marker='o', ls='none', ms=6,
               markerfacecolor='white', markeredgewidth=1.4,
               label='replicated library'),
]
ax_j.legend(handles=source_handles, loc='upper left', fontsize=8,
            title='Library series', title_fontsize=8)

# -- k -------------------------------------------------------------------
# Peak RSS is parent + exec'd children (mem_profile_peak.py), not
# /usr/bin/time's largest single process: %M reported the Python process in
# every case and never the aligner, which made all the tools look identical.
# Prokka is left out -- its peak is dominated by the pipeline of tools Prokka
# itself runs, so it is not comparable with a single aligner call.
K_ORDER = [('flashtext', 'FlashText', V1),
           ('bwa_exact', 'BWA', EXACT),
           ('minimap2_exact', 'Minimap2', EXACT),
           ('blast_exact', 'BLASTN', EXACT)]

runs = {}
if annotation_path and os.path.isdir(annotation_path):
    for path in sorted(glob.glob(os.path.join(annotation_path, '*.json'))):
        d = json.load(open(path))
        runs.setdefault(d['config'], []).append(d)

if runs:
    rng = np.random.default_rng(0)
    ticks, labels = [], []
    for i, (config, label, colour) in enumerate(K_ORDER):
        vals = [d['global_peak_mb'] for d in runs.get(config, [])]
        if not vals:
            continue
        ticks.append(i)
        labels.append(label)
        mean = float(np.mean(vals))
        ax_k.bar(i, mean, 0.52, color=colour, edgecolor='white', lw=1, zorder=2)
        ax_k.scatter(i + rng.uniform(-0.1, 0.1, len(vals)), vals, s=12,
                     facecolor='white', edgecolor='#444444', lw=0.7, zorder=3)
        ax_k.text(i, mean + 28, f'{mean:,.0f}', ha='center', va='bottom',
                  fontsize=9.5, zorder=4)
    ax_k.set_xticks(ticks, labels)
    ax_k.set(ylabel='Peak memory (MB)', title='Annotation Peak Memory')
    ax_k.set_xlim(-0.6, len(ticks) - 0.4)
    ax_k.set_ylim(0, max(np.mean([d['global_peak_mb'] for d in runs[c]])
                         for c, _, _ in K_ORDER if runs.get(c)) * 1.18)
    handles = [plt.Line2D([], [], color=V1, lw=7, label='SYNBICT 1'),
               plt.Line2D([], [], color=EXACT, lw=7, label='SYNBICT 2')]
    ax_k.legend(handles=handles, loc='upper right', fontsize=9)
    n_targets = len({d['target'] for rs in runs.values() for d in rs})
else:
    n_targets = 0
    ax_k.text(0.5, 0.5, 'no panel-k JSONs supplied', transform=ax_k.transAxes,
              ha='center', color='#999999')

for ax, letter, dx in ((ax_i, 'i', -0.28), (ax_j, 'j', -0.28), (ax_k, 'k', -0.09)):
    grid(ax)
    ax.text(dx, 1.10, letter, transform=ax.transAxes, fontsize=20, weight='bold')

fig.text(0.04, 0.925,
         'Loading and memory: SYNBICT 1 rebuilds the library in every process; '
         'SYNBICT 2 builds it once and opens it from disk',
         fontsize=11, color='#666666')
n_targets = globals().get('n_targets', 0)
fig.text(0.055, 0.065,
         'i, j  Filled markers: subsets of the jet libraries (real parts, to '
         f'{loading[-1]["parts"]:,}). Open markers: the 133 CIDAR parts replicated '
         'to 30,000, which carry the trend past the real library. Dotted rule marks '
         'the real library\'s size.',
         fontsize=8.5, color='#666666')
fig.text(0.055, 0.025,
         f'k  Exact mode, {n_targets} plasmids, same library. Bar = mean, dots = '
         'each plasmid. Peak = the whole process tree, so the aligner\'s own memory '
         'is included. Prokka omitted: its peak is its internal tool pipeline.',
         fontsize=8.5, color='#666666')

for ext in ('png', 'pdf'):
    fig.savefig(f'{prefix}.{ext}', dpi=250)   # prefix is used as given

# ---- numbers for the text ----------------------------------------------
print('real jet parts:')
print(f'{"parts":>8} {"XML MB":>8} | {"v1 load s":>10} {"v1 MB":>9} | '
      f'{"-bi s":>7} {"-bi MB":>7} | {"open s":>7} {"open MB":>8}')
for r in loading + ([{'parts': '--synth--', 'xml_mb': 0}] + synth if synth else []):
    if r['parts'] == '--synth--':
        print('replicated library:')
        continue
    v1, bl, op = r.get('v1', {}), r.get('v2_build', {}), r.get('v2_open', {})
    f = lambda d, k: f'{d[k]:.2f}' if k in d else 'FAIL'
    print(f'{r["parts"]:>8} {r["xml_mb"]:>8.1f} | {f(v1,"seconds"):>10} {f(v1,"peak_mb"):>9} | '
          f'{f(bl,"seconds"):>7} {f(bl,"peak_mb"):>7} | {f(op,"seconds"):>7} {f(op,"peak_mb"):>8}')
biggest = loading[-1]
if 'peak_mb' in biggest.get('v1', {}) and 'peak_mb' in biggest.get('v2_open', {}):
    print(f'\nat {biggest["parts"]} parts ({biggest["xml_mb"]:.0f} MB XML): '
          f'SYNBICT 1 loading {biggest["v1"]["seconds"]:.0f} s / '
          f'{biggest["v1"]["peak_mb"] / 1024:.1f} GB; SYNBICT 2 opens the store in '
          f'{biggest["v2_open"]["seconds"] * 1000:.1f} ms / '
          f'{biggest["v2_open"]["peak_mb"]:.1f} MB '
          f'(= {biggest["v1"]["peak_mb"] / biggest["v2_open"]["peak_mb"]:.0f}x less memory). '
          f'One-time -bi: {biggest["v2_build"]["seconds"]:.0f} s / '
          f'{biggest["v2_build"]["peak_mb"]:.0f} MB.')
