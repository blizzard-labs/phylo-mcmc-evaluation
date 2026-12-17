import sys; sys.path.insert(0,'/tmp/scripts')
import pandas as pd, numpy as np, matplotlib, re, matplotlib.ticker
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from collections import Counter
from topo_lib import parse,leaves,splits
H='#D55E00'; B='#0072B2'; NEU='#7F7F7F'; REF='#BDBDBD'; BAND='#FBE3D6'; TRU='#009E73'; TXT='#222222'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','Arial','Helvetica','DejaVu Sans'],
 'font.size':7,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'axes.titlesize':7.5,
 'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':TXT,'text.color':TXT,'axes.labelcolor':TXT,
 'xtick.color':TXT,'ytick.color':TXT,'pdf.fonttype':42,'legend.frameon':False,'lines.linewidth':1.0,'savefig.dpi':600,'mathtext.fontset':'custom','mathtext.bf':'Liberation Sans:bold','mathtext.rm':'Liberation Sans'})
OUT='/tmp/w/mbe/figs/'
def plabel(ax,s,x=-0.12,y=1.06):
    ax.text(x,y,s,transform=ax.transAxes,fontsize=8,fontweight='bold',va='bottom',ha='left')
def title(ax,s,lab=None):
    ax.set_title((r'$\mathbf{'+lab+'}$\u2003' if lab else '')+s,loc='left',fontsize=7.5,pad=5)
W2=7.0; W1=3.39
# ---------- Fig 2: realism
base='/tmp/w/res/data/model_gen/SCOPtype{}/'
real=pd.concat([pd.read_csv(base.format(t)+'model_info/protein_evolution_parameters_cleaned.csv') for t in [1,2,3]])
sim=pd.concat([pd.read_csv(base.format(t)+'simulated_phylo_parameters.csv') for t in [1,2,3,4]])
bench=pd.concat([pd.read_csv(base.format(t)+'experiment2_parameters.csv') for t in [1,2,3,4]])
print('real',len(real),'sim',len(sim),'bench',len(bench))
specs=[('gamma_shape','Among-site rate shape (α)',True),('insertion_rate','Insertion rate (per site)',False),
       ('mean_insertion_length','Mean insertion length (residues)',False),('normalized_colless_index','Tree imbalance (normalised Colless)',False)]
fig,axs=plt.subplots(1,4,figsize=(W2,1.62))
for k,(ax,(col,lab,lg)) in enumerate(zip(axs,specs)):
    r=real[col].dropna(); s=sim[col].dropna(); b=bench[col].dropna()
    if lg:
        r=r[r>0]; s=s[s>0]; lo,hi=np.log10(min(r.quantile(.005),s.min())),np.log10(max(r.quantile(.995),s.max()))
        bins=np.logspace(lo,hi,28); ax.set_xscale('log'); ax.set_xticks([0.1,0.3,1,3,10,30]); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v:g}')); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    else:
        lo,hi=min(r.quantile(.0),s.min()),max(r.quantile(.995),s.quantile(.995)); bins=np.linspace(lo,hi,28)
    ax.hist(r,bins=bins,density=True,color='#D9D9D9',lw=0,label='Real Pfam families')
    ax.hist(s,bins=bins,density=True,histtype='step',color=TRU,lw=1.0,label='ReconBench draws')
    yl=ax.get_ylim()[1]
    ax.plot(b,np.full(len(b),-0.06*yl),'|',color=TXT,ms=5,mew=0.8,label='20 test datasets',clip_on=False)
    ax.set_ylim(-0.1*yl,yl*1.05); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xlabel(lab); plabel(ax,'abcd'[k],x=0.0,y=1.02)
h_,l_=axs[0].get_legend_handles_labels(); fig.legend(h_,l_,loc='upper center',bbox_to_anchor=(0.5,1.0),ncol=3,handlelength=1.4,columnspacing=2.0)
fig.subplots_adjust(left=0.02,right=0.99,top=0.79,bottom=0.26,wspace=0.10)
fig.savefig(OUT+'fig2_realism.pdf')
# ---------- data for 3-5
d=pd.read_csv('/tmp/w/rep/per_dataset.csv')
d['ratio']=(d.BUr/d.BN)/(d.HUr/d.HN); d['rhr']=(d.BUr/d.wall_clock_s_B)/(d.HUr/d.wall_clock_s_H); d['stuck']=d.HUr==1
ea=pd.read_csv('/tmp/w/rep/audit_an.csv')[['id','Hess','Bess']]; sr=pd.read_csv('/tmp/w/rep/start_rf.csv')[['id','Hstart']]
d=d.merge(ea,on='id').merge(sr,on='id')
d=d.sort_values(['stuck','Hess'],ascending=[True,True]).reset_index(drop=True); y=np.arange(len(d))
# ---------- Fig 4: key
fig,(a,b)=plt.subplots(1,2,figsize=(W2,2.6),sharey=True,gridspec_kw={'width_ratios':[1.25,1],'wspace':0.06})
for ax in (a,b): ax.axhspan(len(d)-6.5,len(d)-0.5,color=BAND,zorder=0,lw=0)
a.axvline(200,color=NEU,lw=0.6,ls=(0,(2,2))); a.text(200*1.12,-1.3,'ESS 200, a common minimum',color=NEU,fontsize=6.5,va='center')
for i,r in d.iterrows(): a.plot([r.Hess,r.Bess],[i,i],color=REF,lw=0.5,zorder=1)
a.scatter(d.Hess,y,color=H,marker='o',s=12,zorder=4,label='Historian')
a.scatter(d.Bess,y,color=B,marker='s',s=11,zorder=3,label='BAli-Phy')
a.set_xscale('log'); a.set_xlim(0.6,2e5); a.set_xticks([1,10,100,1000,10000,100000]); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v:g}')); a.set_ylim(-2,len(d)-0.4)
a.set_yticks(y); a.set_yticklabels(d.id,fontsize=6); a.tick_params(axis='y',length=0)
a.set_xlabel('Topology effective sample size in 2 h (log scale)')
title(a,'Historian\u2019s tree samples were worth a handful of independent draws','a')
a.legend(loc='center',bbox_to_anchor=(0.36,0.3),handletextpad=0.3)
a.text(2.2,len(d)-3.5,'Historian kept one\ntopology all run (6/20)',color=H,fontsize=6.5,va='center',ha='left',fontweight='bold')
for i,r in d.iterrows(): b.plot([r.rfB,max(r.rfH,r.Hstart)],[i,i],color=REF,lw=0.5,zorder=1)
b.scatter(d.Hstart,y,facecolor='white',edgecolor=H,marker='o',s=14,lw=0.7,zorder=3,label='Historian start')
b.scatter(d.rfH,y,color=H,marker='o',s=6,zorder=4,label='Historian summary')
b.scatter(d.rfB,y,color=B,marker='s',s=11,zorder=3,label='BAli-Phy summary')
b.axvline(0,color=REF,lw=0.5); b.set_xlim(-0.03,0.88)
b.set_xlabel('Normalised RF distance to true tree (0 = exact)')
title(b,'Where Historian froze, it kept its wrong start tree','b')
b.legend(loc='upper right',bbox_to_anchor=(1.0,1.0),handletextpad=0.3)
fig.subplots_adjust(left=0.065,right=0.99,top=0.92,bottom=0.13)
fig.savefig(OUT+'fig4_key.pdf')
# ---------- Fig 3: mechanism (T2/S2)
def readtrue(f):
    s=open(f).read(); return parse(re.sub(r'\[[^\]]*\]','',s.strip().split('\n')[0]))
base2='/tmp/w/raw/SCOPt2e2/seq_2'
T=readtrue('/tmp/w/res/data/simulation/experiment2/SCOPt2e2/seq_2/guide.tree'); allL=leaves(T); ST=splits(T,allL)
def load(f):
    L=[];S=[]
    for k,line in enumerate(open(f)):
        p=line.rstrip('\n').split('\t')
        if k==0: li=p.index('likelihood'); ti=p.index('Tree Topology'); continue
        L.append(float(p[li])); S.append(splits(parse(p[ti]),allL))
    return np.array(L),S
LH,SH=load(base2+'/historian/historian/combined_trace.log'); LB,SB=load(base2+'/baliphy-1/baliphy-1/combined_trace.log')
cnt=Counter(SB); others=[t for t,_ in cnt.most_common() if t!=ST and t!=SH[0]]
order=[ST,SH[0]]+others; idx={t:i for i,t in enumerate(order)}
fig=plt.figure(figsize=(W2,1.95)); gs=fig.add_gridspec(1,3,width_ratios=[1,1.15,0.8],wspace=0.62)
ax=fig.add_subplot(gs[0]); th=np.linspace(0,120,len(LH))
ax.plot(th,LH,color=H,lw=0.5,label='Historian'); ax.set_xlabel('Time (min)'); ax.set_ylabel('Log-likelihood'); ax.set_xlim(0,120); ax.set_xticks([0,30,60,90,120])
title(ax,'Likelihood keeps moving…','a')
ax=fig.add_subplot(gs[1]); W=15
tb=np.linspace(0,120,len(SB)); th2=np.linspace(0,120,len(SH)); mb=tb<=W; mh=th2<=W
ax.scatter(tb[mb],[idx[t] for t,m in zip(SB,mb) if m],s=3,color=B,marker='s',lw=0,label='BAli-Phy',zorder=3)
ax.plot(th2[mh],[idx[t] for t,m in zip(SH,mh) if m],color=H,lw=1.8,label='Historian',zorder=2)
ax.set_yticks(range(len(order))); ax.set_yticklabels(['True topology','Historian’s topology']+[f'Other {i+1}' for i in range(len(others))],fontsize=6)
ax.get_yticklabels()[0].set_color(TRU); ax.get_yticklabels()[0].set_fontweight('bold')
ax.invert_yaxis(); ax.set_xlim(0,W); ax.set_xticks([0,5,10,15]); ax.set_xlabel('Time (min, first 15 of 120)'); ax.tick_params(axis='y',length=0)
ax.legend(loc='lower right',handletextpad=0.3,markerscale=2)
title(ax,'…but the topology never changes','b')
ax=fig.add_subplot(gs[2])
mv=['Prune & regraft','Node alignment','Branch alignment']; rate=[3.64,21.94,93.91]
bars=ax.barh(mv,rate,color=[H,'#CFCFCF','#CFCFCF'],height=0.6)
for bb,v in zip(bars,rate): ax.text(v+2,bb.get_y()+bb.get_height()/2,f'{v:.1f}%',va='center',fontsize=6.5)
ax.set_xlim(0,110); ax.set_xticks([0,50,100]); ax.set_xlabel('Proposals accepted (%)'); ax.invert_yaxis(); ax.tick_params(axis='y',length=0,labelsize=6.5)
title(ax,'Tree moves are rejected','c')
fig.subplots_adjust(left=0.075,right=0.975,top=0.86,bottom=0.21)
fig.savefig(OUT+'fig3_trace.pdf')
# ---------- Fig 5 SP single column + S TC
d2=d.sort_values('id')
def scat(h,b2,lab,fn,ann=True):
    fig,ax=plt.subplots(figsize=(W1,2.65))
    ax.plot([0.2,1.02],[0.2,1.02],color=REF,lw=0.5,ls=(0,(2,2)))
    fr=d2.stuck
    ax.scatter(d2[h][~fr],d2[b2][~fr],s=14,facecolor='white',edgecolor=TXT,lw=0.7,zorder=3,label='other runs')
    ax.scatter(d2[h][fr],d2[b2][fr],s=14,color=H,zorder=4,label='Historian frozen')
    ax.set_xlim(0.2,1.02); ax.set_ylim(0.2,1.02); ax.set_aspect('equal')
    ax.set_xlabel(f'Historian {lab}'); ax.set_ylabel(f'BAli-Phy {lab}')
    for idn,off in [('T1/S4',(6,-3)),('T4/S4',(-8,-12))]:
        r=d2[d2.id==idn].iloc[0]; ax.annotate(idn,(r[h],r[b2]),xytext=off,textcoords='offset points',fontsize=6)
    ax.text(0.24,0.985,'BAli-Phy better',fontsize=6.5,color=NEU,va='top'); ax.text(0.99,0.23,'Historian better',fontsize=6.5,color=NEU,ha='right')
    if ann:
        md=np.median((d2[b2]-d2[h])*100); ax.text(0.24,0.88,f'median paired difference\n{md:.2f} percentage points',fontsize=6.5,va='top')
    ax.legend(loc='lower right',bbox_to_anchor=(1.0,0.08),handletextpad=0.2)
    fig.subplots_adjust(left=0.16,right=0.97,top=0.97,bottom=0.16); fig.savefig(OUT+fn)
scat('sp_score_H','sp_score_B','SP recall','fig5_alignment.pdf')
scat('tc_H','tc_B','TC score','figS_tc.pdf',ann=False)
# ---------- Fig 6: why regraft proposals fail
import json
o=json.load(open('/tmp/w/sprlog.json'))
U=np.array([x[0] for v in o.values() for x in v if x[3]]); R=np.array([x[0] for v in o.values() for x in v if not x[3]])
fig,(a,b)=plt.subplots(1,2,figsize=(W2,2.0),gridspec_kw={'width_ratios':[1.15,1],'wspace':0.32})
def sl(x): return -np.log10(1+np.clip(-x,0,None))
bins=np.linspace(0,4.2,43)
a.hist(np.log10(1+np.clip(-U,0,None)),bins=bins,density=True,color='#CFCFCF',lw=0,label=f'alignment kept ({len(U):,}; {100*np.mean([x[2] for v in o.values() for x in v if x[3]]):.1f}% accepted)')
a.hist(np.log10(1+np.clip(-R,0,None)),bins=bins,density=True,histtype='step',color=H,lw=1.1,label=f'alignment resampled ({len(R):,}; {100*np.mean([x[2] for v in o.values() for x in v if not x[3]]):.1f}% accepted)')
a.set_xticks([0,1,2,3,4]); a.set_xticklabels(['0','−10','−100','−1,000','−10,000'])
a.set_xlabel('Change in log-likelihood of the proposed state (nats)'); a.set_yticks([]); a.spines['left'].set_visible(False)
a.legend(loc='upper right',handlelength=1.2,fontsize=6.2)
title(a,'Resampling the alignment makes proposals far worse','a')
rows=[]
for k,v in o.items():
    rr=[x[0] for x in v if not x[3]]; r=d[d.id==k].iloc[0]
    rows.append((r.cols,np.median(rr),r.stuck,np.mean([x[3] for x in v])))
rows=np.array(rows,dtype=float)
fr=rows[:,2]==1
b.scatter(rows[~fr,0],-rows[~fr,1],s=14,facecolor='white',edgecolor=TXT,lw=0.7,zorder=3,label='other runs')
b.scatter(rows[fr,0],-rows[fr,1],s=14,color=H,zorder=4,label='Historian frozen')
b.set_xscale('log'); b.set_yscale('log'); b.set_xticks([30,100,300]); b.set_yticks([30,100,300,1000,3000])
for ax_ in (b.xaxis,b.yaxis):
    ax_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v:,.0f}')); ax_.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xlabel('True alignment columns (log scale)'); b.set_ylabel('Median log-likelihood loss (nats)')
b.legend(loc='lower right',handletextpad=0.2)
title(b,'Losses grow with alignment length','b')
fig.subplots_adjust(left=0.03,right=0.985,top=0.88,bottom=0.2)
fig.savefig(OUT+'fig6_spr.pdf')
