import sys,glob
sys.path.insert(0,'/tmp/scripts'); from topo_lib import parse,leaves,splits,canon
import statistics as st
rows=[]
for t in range(1,5):
  for s in range(1,6):
    b=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}/baliphy-1/baliphy-1/C1.trees'
    h=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}/historian/historian/trace.log.1'
    try:
      BL=[l.strip() for l in open(b) if l.strip()]
      HL=[l.split(None,2)[2] for l in open(h) if l.startswith('#=GF NH')]
    except Exception as e: print(t,s,e); continue
    def cnt(L):
      ts=[parse(x) for x in L]; A=leaves(ts[0])
      r=len(set(canon(x) for x in ts)); u=len(set(splits(x,A) for x in ts)); return r/len(ts),u/len(ts)
    br,bu=cnt(BL); hr,hu=cnt(HL)
    rows.append((t,s,br,bu,hr,hu,br/hr,bu/hu,bu*len(BL)/(hu*len(HL))))
    print(f'T{t}S{s} B rooted {br:.4f} unrooted {bu:.4f} | H rooted {hr:.5f} unrooted {hu:.5f} | ratio r {br/hr:.1f} u {bu/hu:.1f}')
print('median ratio rooted',st.median(r[6] for r in rows),'unrooted',st.median(r[7] for r in rows))
print('mean unrooted',st.mean(r[7] for r in rows),'mean rooted',st.mean(r[6] for r in rows))
print('datasets where B rooted>unrooted', sum(r[2]>r[3]+1e-12 for r in rows))
print('per-run (per-hour, equal 2h) unrooted ratio median',st.median(r[8] for r in rows),'min',min(r[8] for r in rows), 'n<1',sum(r[8]<1 for r in rows))
