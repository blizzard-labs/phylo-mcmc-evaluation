#!/usr/bin/env python3
"""Figures 3-6 and S1 from the clock-like rerun (four chains per tool per dataset).

Usage: python3 make_clock_figures.py   (run from this directory)
Reads ../../clockrerun/results/ and writes fig3_trace.pdf, fig4_key.pdf,
fig5_alignment.pdf, figS_tc.pdf and fig6_spr.pdf here. Fig. 2 (realism) is
unchanged and still made by make_figures.py.
"""
import os
from collections import Counter

import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "..", "clockrerun", "results")
OUT = HERE + os.sep

H = '#D55E00'; B = '#0072B2'; NEU = '#7F7F7F'; REF = '#BDBDBD'; BAND = '#FBE3D6'; TRU = '#009E73'; TXT = '#222222'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'Helvetica', 'DejaVu Sans'],
                     'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'legend.fontsize': 6.5,
                     'axes.titlesize': 7.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': TXT, 'text.color': TXT, 'axes.labelcolor': TXT, 'xtick.color': TXT, 'ytick.color': TXT,
                     'pdf.fonttype': 42, 'legend.frameon': False, 'lines.linewidth': 1.0, 'savefig.dpi': 600})
W2 = 7.0; W1 = 3.39


def title(ax, s, lab=None):
    ax.set_title((r'$\mathbf{' + lab + '}$\u2003' if lab else '') + s, loc='left', fontsize=7.5, pad=5)


def label(ds):
    return f"{ds[:2]}/{ds[2:]}"


chains = pd.read_csv(os.path.join(RES, 'chains.csv'))
sizes = pd.read_csv(os.path.join(RES, 'dataset_sizes.csv')).set_index('dataset')
c1 = chains[chains.chain == 1]
h1 = c1[c1.tool == 'historian'].set_index('dataset')
b1 = c1[c1.tool == 'baliphy'].set_index('dataset')
d = pd.DataFrame({'Hess': h1.topology_ess, 'Bess': b1.topology_ess, 'rfH': h1.modal_rf, 'rfB': b1.modal_rf,
                  'Hstart': h1.start_rf, 'stuck': h1.frozen == 1,
                  'spH': h1.sp_recall, 'spB': b1.sp_recall, 'tcH': h1.tc, 'tcB': b1.tc}).reset_index()
d['id'] = d.dataset.map(label)
d['cols'] = d.dataset.map(sizes.true_columns)
nfrozen = int(d.stuck.sum())

# ---------- Fig 4: tree mixing and accuracy, default-start chains
d4 = d.sort_values(['stuck', 'Hess'], ascending=[True, True]).reset_index(drop=True)
y = np.arange(len(d4))
fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.6), sharey=True, gridspec_kw={'width_ratios': [1.25, 1], 'wspace': 0.06})
for ax in (a, b):
    ax.axhspan(len(d4) - nfrozen - 0.5, len(d4) - 0.5, color=BAND, zorder=0, lw=0)
a.axvline(200, color=NEU, lw=0.6, ls=(0, (2, 2)))
a.text(200 * 1.12, -1.3, 'ESS 200, a common minimum', color=NEU, fontsize=6.5, va='center')
for i, r in d4.iterrows():
    a.plot([r.Hess, r.Bess], [i, i], color=REF, lw=0.5, zorder=1)
a.scatter(d4.Hess, y, color=H, marker='o', s=12, zorder=4, label='Historian')
a.scatter(d4.Bess, y, color=B, marker='s', s=11, zorder=3, label='BAli-Phy')
a.set_xscale('log'); a.set_xlim(0.6, 2e5); a.set_xticks([1, 10, 100, 1000, 10000, 100000])
a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{v:g}')); a.set_ylim(-2, len(d4) - 0.4)
a.set_yticks(y); a.set_yticklabels(d4.id, fontsize=6); a.tick_params(axis='y', length=0)
a.set_xlabel('Topology effective sample size in 2 h (log scale)')
title(a, 'Historian\u2019s tree samples were worth a handful of independent draws', 'a')
a.legend(loc='lower right', bbox_to_anchor=(1.0, 0.03), handletextpad=0.3)
a.text(2.2, len(d4) - nfrozen / 2 - 0.5, f'Historian kept one\ntopology all run ({nfrozen}/20)', color=H, fontsize=6.5,
       va='center', ha='left', fontweight='bold')
for i, r in d4.iterrows():
    b.plot([min(r.rfB, r.rfH, r.Hstart), max(r.rfB, r.rfH, r.Hstart)], [i, i], color=REF, lw=0.5, zorder=1)
b.scatter(d4.Hstart, y, facecolor='white', edgecolor=H, marker='o', s=14, lw=0.7, zorder=3, label='Historian start')
b.scatter(d4.rfH, y, color=H, marker='o', s=6, zorder=4, label='Historian most frequent')
b.scatter(d4.rfB, y, color=B, marker='s', s=11, zorder=3, label='BAli-Phy most frequent')
b.axvline(0, color=REF, lw=0.5); b.set_xlim(-0.03, 0.95)
b.set_xlabel('Normalised RF distance to true tree (0 = exact)')
title(b, 'Where Historian froze, it kept its start tree', 'b')
b.legend(loc='upper right', bbox_to_anchor=(1.0, 1.0), handletextpad=0.3)
fig.subplots_adjust(left=0.065, right=0.99, top=0.92, bottom=0.13)
fig.savefig(OUT + 'fig4_key.pdf')
plt.close(fig)

# ---------- Fig 3: T2/S2 traces and move acceptance
th_ = pd.read_csv(os.path.join(RES, 'traces', 'T2S2_historian_chain1.csv'))
tb_ = pd.read_csv(os.path.join(RES, 'traces', 'T2S2_baliphy_chain1.csv'))
fig = plt.figure(figsize=(W2, 1.95)); gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.15, 0.8], wspace=0.62)
ax = fig.add_subplot(gs[0])
tmin = th_.seconds.to_numpy() / 60.0
ax.plot(tmin, th_.loglik, color=H, lw=0.5)
ax.set_xlabel('Time (min)'); ax.set_ylabel('Log-likelihood'); ax.set_xlim(0, 120); ax.set_xticks([0, 30, 60, 90, 120])
burn = len(th_) // 10
lo, hi = np.percentile(th_.loglik[burn:], [0.5, 99.5]); pad = (hi - lo) * 0.3
ax.set_ylim(lo - pad, hi + pad)
title(ax, 'Likelihood keeps moving\u2026', 'a')
ax = fig.add_subplot(gs[1]); W = 15
true_ids = set(tb_.topology_id[tb_.is_true == 1])
cnt = Counter(t for t in tb_.topology_id if t not in true_ids)
others = [t for t, _ in cnt.most_common()]
brow = {t: 0 for t in true_ids}
brow.update({t: 2 + i for i, t in enumerate(others)})
hrow = {t: (0 if tr == 1 else 1) for t, tr in zip(th_.topology_id, th_.is_true)}
tb = np.linspace(0, 120, len(tb_)); mb = tb <= W
mh = tmin <= W
ax.scatter(tb[mb], [brow[t] for t in tb_.topology_id[mb]], s=3, color=B, marker='s', lw=0, label='BAli-Phy', zorder=3)
ax.plot(tmin[mh], [hrow[t] for t in th_.topology_id[mh]], color=H, lw=1.8, label='Historian', zorder=2)
ax.set_yticks(range(2 + len(others)))
ax.set_yticklabels(['True topology', 'Historian\u2019s topology'] + [f'Other {i + 1}' for i in range(len(others))], fontsize=6)
ax.get_yticklabels()[0].set_color(TRU); ax.get_yticklabels()[0].set_fontweight('bold')
ax.invert_yaxis(); ax.set_xlim(0, W); ax.set_xticks([0, 5, 10, 15]); ax.set_xlabel('Time (min, first 15 of 120)')
ax.tick_params(axis='y', length=0)
ax.legend(loc='lower right', handletextpad=0.3, markerscale=2)
title(ax, '\u2026but the topology never changes', 'b')
ax = fig.add_subplot(gs[2])
mvs = pd.read_csv(os.path.join(RES, 'historian_move_summary.csv'))
g = mvs.groupby('move_type')[['decided', 'accepted']].sum()
names = [('Prune-and-regraft', 'Prune & regraft'), ('Node alignment', 'Node alignment'), ('Branch alignment', 'Branch alignment')]
rate = [100 * g.loc[k, 'accepted'] / g.loc[k, 'decided'] for k, _ in names]
bars = ax.barh([n for _, n in names], rate, color=[H, '#CFCFCF', '#CFCFCF'], height=0.6)
for bb, v in zip(bars, rate):
    ax.text(v + 2, bb.get_y() + bb.get_height() / 2, f'{v:.1f}%', va='center', fontsize=6.5)
ax.set_xlim(0, 115); ax.set_xticks([0, 50, 100]); ax.set_xlabel('Proposals accepted (%)'); ax.invert_yaxis()
ax.tick_params(axis='y', length=0, labelsize=6.5)
title(ax, 'Tree moves are rejected', 'c')
fig.subplots_adjust(left=0.075, right=0.975, top=0.86, bottom=0.21)
fig.savefig(OUT + 'fig3_trace.pdf')
plt.close(fig)


# ---------- Fig 5 (SP recall) and S1 (TC), default-start chains
def scat(h, b2, lab, fn, lo, ann=True):
    fig, ax = plt.subplots(figsize=(W1, 2.65))
    ax.plot([lo, 1.005], [lo, 1.005], color=REF, lw=0.5, ls=(0, (2, 2)))
    fr = d.stuck
    ax.scatter(d[h][~fr], d[b2][~fr], s=14, facecolor='white', edgecolor=TXT, lw=0.7, zorder=3, label='other datasets')
    ax.scatter(d[h][fr], d[b2][fr], s=14, color=H, zorder=4, label='Historian frozen')
    ax.set_xlim(lo, 1.005); ax.set_ylim(lo, 1.005); ax.set_aspect('equal')
    ax.set_xlabel(f'Historian {lab}'); ax.set_ylabel(f'BAli-Phy {lab}')
    span = 1.005 - lo
    ax.text(lo + 0.03 * span, 0.995, 'BAli-Phy better', fontsize=6.5, color=NEU, va='top')
    ax.text(0.995, lo + 0.03 * span, 'Historian better', fontsize=6.5, color=NEU, ha='right')
    if ann:
        md = np.median((d[b2] - d[h]) * 100)
        ax.text(lo + 0.03 * span, lo + 0.86 * span, f'median paired difference\n{md:.2f} percentage points', fontsize=6.5, va='top')
    ax.legend(loc='lower right', bbox_to_anchor=(1.0, 0.08), handletextpad=0.2)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.97, bottom=0.16)
    fig.savefig(OUT + fn)
    plt.close(fig)


lo_sp = np.floor(min(d.spH.min(), d.spB.min()) * 20) / 20
lo_tc = np.floor(min(d.tcH.min(), d.tcB.min()) * 10) / 10
scat('spH', 'spB', 'SP recall', 'fig5_alignment.pdf', lo_sp)
scat('tcH', 'tcB', 'TC score', 'figS_tc.pdf', lo_tc, ann=False)

# ---------- Fig 6: regraft proposals, kept vs resampled alignment
mv = pd.read_csv(os.path.join(RES, 'historian_regraft_moves.csv.gz'))
mv = mv[mv.move_type == 'Prune-and-regraft']
U = mv[mv.path == 'kept']; R = mv[mv.path == 'resampled']
fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.0), gridspec_kw={'width_ratios': [1.15, 1], 'wspace': 0.32})
bins = np.linspace(0, 4.2, 43)
a.hist(np.log10(1 + np.clip(-U.log_L_ratio, 0, None)), bins=bins, density=True, color='#CFCFCF', lw=0,
       label=f'alignment kept ({len(U):,}; {100 * U.accepted.mean():.1f}% accepted)')
a.hist(np.log10(1 + np.clip(-R.log_L_ratio, 0, None)), bins=bins, density=True, histtype='step', color=H, lw=1.1,
       label=f'alignment resampled ({len(R):,}; {100 * R.accepted.mean():.1f}% accepted)')
a.set_xticks([0, 1, 2, 3, 4]); a.set_xticklabels(['0', '\u221210', '\u2212100', '\u22121,000', '\u221210,000'])
a.set_xlabel('Change in log-likelihood of the proposed state'); a.set_yticks([]); a.spines['left'].set_visible(False)
a.legend(loc='upper right', handlelength=1.2, fontsize=6.2)
title(a, 'Resampling the alignment makes proposals far worse', 'a')
R1 = R[R.chain == 1].groupby('dataset').log_L_ratio.median()
pts = d.set_index('dataset').join(R1.rename('med'), how='inner')
fr = pts.stuck
b.scatter(pts.cols[~fr], -pts.med[~fr], s=14, facecolor='white', edgecolor=TXT, lw=0.7, zorder=3, label='other datasets')
b.scatter(pts.cols[fr], -pts.med[fr], s=14, color=H, zorder=4, label='Historian frozen')
b.set_xscale('log'); b.set_yscale('log'); b.set_xticks([30, 100, 300]); b.set_yticks([30, 100, 300, 1000, 3000])
for ax_ in (b.xaxis, b.yaxis):
    ax_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{v:,.0f}'))
    ax_.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xlabel('True alignment columns (log scale)'); b.set_ylabel('Median log-likelihood loss')
b.legend(loc='lower right', handletextpad=0.2)
title(b, 'Losses grow with alignment length', 'b')
fig.subplots_adjust(left=0.03, right=0.985, top=0.88, bottom=0.2)
fig.savefig(OUT + 'fig6_spr.pdf')
plt.close(fig)
print('wrote fig3_trace, fig4_key, fig5_alignment, figS_tc, fig6_spr')
