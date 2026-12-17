import sys,glob,os,statistics as st,csv
sys.setrecursionlimit(10000)
def parse(s):
    s=s.strip().rstrip(';'); i=0
    def node():
        nonlocal i
        if s[i]=='(':
            i+=1; ch=[node()]
            while s[i]==',': i+=1; ch.append(node())
            assert s[i]==')'; i+=1
            while i<len(s) and s[i] not in ',)': i+=1
            return tuple(ch)
        j=i
        while s[i] not in ',):': i+=1
        name=s[j:i]
        while i<len(s) and s[i] not in ',)': i+=1
        return name
    return node()
def canon(t):
    if isinstance(t,str): return t
    return '('+','.join(sorted(canon(c) for c in t))+')'
def leaves(t):
    return frozenset([t]) if isinstance(t,str) else frozenset().union(*[leaves(c) for c in t])
def splits(t,all_):
    out=set()
    def rec(t):
        L=leaves(t)
        if not isinstance(t,str):
            for c in t: rec(c)
        if 1<len(L)<len(all_)-1:
            a=L if min(L)==min(all_) else all_-L
            out.add(frozenset(all_-L) if min(all_) in L else L)
    rec(t); return frozenset(out)
