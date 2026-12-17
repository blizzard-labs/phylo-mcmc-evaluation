import sys,glob,os,re,statistics as st
sys.path.insert(0,'/tmp/scripts')
exec(open('/tmp/scripts/topo.py').read().split('res=[]')[0])
out=[]
for t in range(1,5):
 for s in range(1,6):
  raw=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}'; src=f'/tmp/w/res/data/simulation/experiment2/SCOPt{t}e2/seq_{s}'
  T=readnwk(src+'/guide.tree'); A=leaves(T); ST=splits(T,A)
  rf=lambda S:len(S^ST)/(len(S)+len(ST))
  first=next(l.split(None,2)[2] for l in open(raw+'/historian/historian/trace.log.1') if l.startswith('#=GF NH'))
  F=parse(first); r0=rf(splits(F,A))
  E=readnwk(raw+'/historian/historian/treetraceCCD1-MAP.tree'); rH=rf(splits(E,A))
  bf=next(l for l in open(raw+'/baliphy-1/baliphy-1/C1.trees') if l.strip()); rb0=rf(splits(parse(bf),A))
  out.append((f'T{t}/S{s}',r0,rH,rb0)); print(f'T{t}/S{s} Hstart {r0:.3f} Hsummary {rH:.3f} Bstart {rb0:.3f}')
import pandas as pd; pd.DataFrame(out,columns=["id","Hstart","Hsum","Bstart"]).to_csv("/tmp/w/rep/start_rf.csv",index=False)
print('mean Hstart',st.mean(o[1] for o in out),'Hsummary',st.mean(o[2] for o in out),'Bstart',st.mean(o[3] for o in out))
print('summary better than start',sum(o[2]<o[1] for o in out),'same',sum(o[2]==o[1] for o in out),'worse',sum(o[2]>o[1] for o in out))
print('start exact',sum(o[1]==0 for o in out))
