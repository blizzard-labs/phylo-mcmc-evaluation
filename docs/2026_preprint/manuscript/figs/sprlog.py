import re,glob,json,numpy as np
ansi=re.compile(r'\x1b\[[0-9;]*m')
out={}
for f in sorted(glob.glob('/tmp/w/raw/SCOPt*e2/seq_*/historian/historian/historian.log')):
    m=re.search(r'SCOPt(\d)e2/seq_(\d+)',f); did=f'T{m.group(1)}/S{m.group(2)}'
    inspr=False; unch=False; last=None; rows=[]
    for line in open(f,errors='ignore'):
        line=ansi.sub('',line)
        if 'Proposing prune-and-regraft' in line: inspr=True; unch=False; continue
        if inspr and 'alignment unchanged' in line: unch=True
        if line.startswith('log(L_new/L_old)'):
            v=re.findall(r'= *(\S+?)(?:,|$)',line.strip()); last=[float(x) for x in v[:3]]; continue
        if 'Prune-and-regraft move' in line:
            acc='ACCEPTED' in line
            if last: rows.append((last[0],last[1],acc,unch))
            inspr=False; last=None
        elif ' move ' in line and ('rejected' in line or 'ACCEPTED' in line): inspr=False
    out[did]=rows
json.dump(out,open('/tmp/w/sprlog.json','w'))
for k,r in out.items():
    a=np.array([(x[0],x[1]) for x in r]); 
    if len(a)==0: print(k,0); continue
    print(k,len(r),sum(x[2] for x in r),'unch',sum(x[3] for x in r),'med dL %.1f med dQ %.1f'%(np.median(a[:,0]),np.median(a[:,1])))
