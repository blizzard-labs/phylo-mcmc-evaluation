import sys,json,re,statistics as st, numpy as np, pandas as pd
sys.path.insert(0,'/tmp/scripts')
exec(open('/tmp/scripts/topo.py').read().split('res=[]')[0])
def ess(x):
    x=np.asarray(x,float); n=len(x)
    if n<4 or x.std()==0: return 1.0
    x=x-x.mean(); f=np.fft.rfft(x,2*n); ac=np.fft.irfft(f*np.conj(f))[:n]; ac/=ac[0]
    s=0; k=0
    while 2*k+1<n:
        p=ac[2*k]+ac[2*k+1]
        if p<=0: break
        s+=p; k+=1
    tau=-1+2*s
    return n/max(tau,1)
d=pd.read_csv('/tmp/w/rep/per_dataset_unrooted.csv').set_index('id')
spr=json.load(open('/tmp/w/sprlog.json'))
ex2=pd.read_csv('/tmp/w/res/data/results/experiment2/historian_results.csv'); exb=pd.read_csv('/tmp/w/res/data/results/experiment2/baliphy_results.csv')
rows=[]
for t in range(1,5):
 for s in range(1,6):
  i=f'T{t}/S{s}'; raw=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}'; src=f'/tmp/w/res/data/simulation/experiment2/SCOPt{t}e2/seq_{s}'
  T=readnwk(src+'/guide.tree'); A=leaves(T)
  out={'id':i}
  for tool,f,getL in [('H',raw+'/historian/historian/trace.log.1',lambda f:[l.split(None,2)[2] for l in open(f) if l.startswith('#=GF NH')]),
                     ('B',raw+'/baliphy-1/baliphy-1/C1.trees',lambda f:[l for l in open(f) if l.strip()])]:
    L=getL(f); S=[splits(parse(x),A) for x in L]
    E=readnwk(raw+('/historian/historian' if tool=='H' else '/baliphy-1/baliphy-1')+'/treetraceCCD1-MAP.tree'); SE=splits(E,A)
    rf=[len(x^SE) for x in S]
    e=ess(rf); out[tool+'ess']=e; out[tool+'n']=len(S)
    k=len(S)//10; out[tool+'Uu_burn']=len(set(S[k:]))/len(S[k:])
  w=spr.get(i,[]); out['spr']=len(w); out['spr_acc']=sum(1 for z in w if z[3])
  out['maxchg']=len(w)/max(out['Hn']-1,1)
  rs=[z for z in w if not z[2]]
  cols=d.loc[i,'cols']
  out['res_med_percol']=np.median([z[0]/cols for z in rs]) if rs else np.nan
  out['res_med_full']=np.median([z[0]+z[1] for z in rs]) if rs else np.nan
  out['res_full_within5']=np.mean([z[0]+z[1]>-5 for z in rs]) if rs else np.nan
  out['cols']=cols
  # alignment change between consecutive Historian samples (first 3000)
  blocks=open(raw+'/historian/historian/trace.log.1').read().split('//')
  al=[]; 
  for b in blocks[:3001]:
    rows_=[l for l in b.split('\n') if l and not l.startswith('#')]
    if rows_: al.append('\n'.join(sorted(rows_)))
  out['aln_change']=np.mean([a!=b for a,b in zip(al,al[1:])])
  rows.append(out); print(out, flush=True)
r=pd.DataFrame(rows).set_index('id')
r.to_csv('/tmp/w/rep/audit_an.csv')
