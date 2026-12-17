import sys,glob,re,os
sys.path.insert(0,'/tmp/scripts'); from topo_lib import parse,leaves,splits
def topos(lines):
    out=[]
    for l in lines:
        t=parse(l); A=leaves(t); out.append(splits(t,A))
    return out
def summ(ts):
    ch=sum(1 for a,b in zip(ts,ts[1:]) if a!=b)
    return len(ts),len(set(ts)),ch
rows=[]
for f in sorted(glob.glob('/tmp/rerun/T*_seed*.trace.1')):
    m=re.search(r'T(\d)S(\d)_seed(\d+)',f); t,s,seed=m.groups()
    L=[l.split(None,2)[2] for l in open(f) if l.startswith('#=GF NH')]
    n,d,ch=summ(topos(L))
    # original archived run, same number of samples from the start
    o=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}/historian/historian/trace.log.1'
    OL=[l.split(None,2)[2] for l in open(o) if l.startswith('#=GF NH')]
    on,od,och=summ(topos(OL[:n])); fn,fd,fch=summ(topos(OL))
    print(f'T{t}/S{s} seed{seed}: samples {n}, distinct {d}, changes {ch} | original first {n}: distinct {od}, changes {och} | original full {fn}: distinct {fd}, changes {fch}')
print('--- same frozen topology as original? does the seed change the chain?')
for f in sorted(glob.glob('/tmp/rerun/T*_seed*.trace.1')):
    m=re.search(r'T(\d)S(\d)_seed(\d+)',f); t,s,seed=m.groups()
    L=[l.split(None,2)[2] for l in open(f) if l.startswith('#=GF NH')]
    o=f'/tmp/w/raw/SCOPt{t}e2/seq_{s}/historian/historian/trace.log.1'
    OL=[l.split(None,2)[2] for l in open(o) if l.startswith('#=GF NH')]
    a=topos(L[-1:])[0]; b=topos(OL[-1:])[0]
    k=min(len(L),len(OL))-1
    print(f'T{t}/S{s} seed{seed}: same topology {a==b}; sample {k} newick identical {L[k].strip()==OL[k].strip()}')
