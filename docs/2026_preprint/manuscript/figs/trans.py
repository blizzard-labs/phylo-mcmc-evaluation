import sys,re,glob,numpy as np
sys.path.insert(0,'/tmp/scripts'); from topo_lib import parse,leaves,splits
res={'H':[],'B':[]}
for d in sorted(glob.glob('/tmp/w/raw/SCOPt*e2/seq_*')):
    for tool,sub in [('H','historian/historian'),('B','baliphy-1/baliphy-1')]:
        f=f'{d}/{sub}/combined_trace.log'
        try: fh=open(f)
        except: continue
        prev=None; n=0; ch=0; allL=None
        for k,line in enumerate(fh):
            p=line.rstrip('\n').split('\t')
            if k==0: ti=p.index('Tree Topology'); continue
            t=parse(p[ti])
            if allL is None: allL=leaves(t)
            s=frozenset(splits(t,allL))
            if prev is not None:
                n+=1; ch+= s!=prev
            prev=s
        res[tool].append((d,n,ch))
for t in res:
    a=res[t]; tot=sum(x[1] for x in a); c=sum(x[2] for x in a)
    print(t,len(a),'pooled %.3f%%'%(100*c/tot),'median %.3f%%'%(100*np.median([x[2]/x[1] for x in a])))
