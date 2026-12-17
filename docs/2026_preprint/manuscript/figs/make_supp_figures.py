"""Supplementary figures S2 and S3 (EvolMoves calibration and three-way harness check),
redrawn in the same style as the main-text figures (make_figures.py).

Usage: python3 make_supp_figures.py <evolmoves-fork checkout> <output dir>
Inputs: benchmarks/nute2019/config/weights.calibration.tsv
        benchmarks/output/t0-baliphy-reproduction/analysis/summary.json
"""
import sys, csv, json, os
import numpy as np, matplotlib, matplotlib.ticker
matplotlib.use('Agg'); import matplotlib.pyplot as plt

H='#D55E00'; B='#0072B2'; NEU='#7F7F7F'; REF='#BDBDBD'; TRU='#009E73'; TXT='#222222'; EM='#CC79A7'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','Arial','Helvetica','DejaVu Sans'],
 'font.size':7,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'axes.titlesize':7.5,
 'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':TXT,'text.color':TXT,'axes.labelcolor':TXT,
 'xtick.color':TXT,'ytick.color':TXT,'pdf.fonttype':42,'legend.frameon':False,'lines.linewidth':1.0,'savefig.dpi':600})
W2=7.0
SRC, OUT = sys.argv[1], sys.argv[2]

def title(ax, s, lab):
    ax.set_title(r'$\mathbf{'+lab+'}$\u2003'+s, loc='left', fontsize=7.5, pad=5)

# ---------- S2: EvolMoves tree-move weight calibration
rows = list(csv.DictReader(open(os.path.join(SRC,'benchmarks/nute2019/config/weights.calibration.tsv')), delimiter='\t'))
C = np.array([float(r['topology_weight']) for r in rows])
m = np.array([float(r['topo_ess_mean']) for r in rows]); se = np.array([float(r['topo_ess_se']) for r in rows])
ph = np.array([float(r['topo_ess_per_hour_mean']) for r in rows])
fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.0))
a.errorbar(C, m, yerr=se, fmt='o-', color=EM, ms=3, lw=0.9, elinewidth=0.6, capsize=1.5)
b.plot(C, ph, 'o-', color=EM, ms=3, lw=0.9)
for ax in (a, b):
    ax.axvline(36, color=NEU, lw=0.6, ls=(0,(2,2)))
    ax.set_xscale('log'); ax.set_xticks([1,3,10,30,100,200])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p: f'{v:g}'))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel('Tree-move weight $C$ (log scale)')
a.text(36*1.1, m.min(), 'chosen, $C$ = 36', color=NEU, fontsize=6.5, va='bottom')
a.set_ylabel('Topology ESS per run\n(mean ± SE, 3 seeds)'); a.set_ylim(0, None)
b.set_ylabel('Topology ESS per hour'); b.set_ylim(0, None)
title(a, 'Per run: rises about 3-fold', 'a'); title(b, 'Per hour: rises about 18%', 'b')
fig.subplots_adjust(left=0.09, right=0.99, top=0.88, bottom=0.2, wspace=0.3)
fig.savefig(os.path.join(OUT, 'figS2_calibration.pdf'))

# ---------- S3: three alignment sources on 24 structural-benchmark families
d = json.load(open(os.path.join(SRC,'benchmarks/output/t0-baliphy-reproduction/analysis/summary.json')))['families']
names = [x['family'] for x in d]; y = np.arange(len(d))
STY = [('archive','Published BAli-Phy (Nute et al. 2019)',NEU,'s',-0.2),('bp','BAli-Phy 4.2 rerun',B,'o',0.0),('em','EvolMoves',EM,'^',0.2)]
fig, axs = plt.subplots(1, 2, figsize=(W2, 4.0), sharey=True)
for ax, k, lab, s in zip(axs, ['sp_score','modeler'], ['a','b'], ['SP recall','SP precision']):
    for i, x in enumerate(d):
        v = [x[mm+'_score'][k] for mm,*_ in STY]
        ax.plot([min(v), max(v)], [i, i], color=REF, lw=0.5, zorder=1)
        for mm, lbl, col, mk, off in STY:
            ax.scatter(x[mm+'_score'][k], i+off, color=col, marker=mk, s=10, lw=0, zorder=3, label=lbl if i == 0 else None)
            if mm != 'archive':
                cs = [c[k] for c in x[mm+'_chain_scores']]
                ax.scatter(cs, [i+off]*len(cs), facecolor='white', edgecolor=col, s=6, lw=0.5, zorder=2)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(len(d)-0.5, -0.5); ax.set_xlabel(s + ' against structural reference')
    title(ax, s, lab)
axs[0].set_yticks(y, names); axs[0].tick_params(axis='y', length=0)
axs[0].scatter([], [], facecolor='white', edgecolor=NEU, s=6, lw=0.5, label='single chain (open)')
axs[0].legend(loc='lower left', bbox_to_anchor=(0, 1.05), ncol=4, handletextpad=0.3, columnspacing=1.2)
fig.subplots_adjust(left=0.13, right=0.99, top=0.9, bottom=0.1, wspace=0.08)
fig.savefig(os.path.join(OUT, 'figS3_threeway.pdf'))
print('wrote', OUT)
