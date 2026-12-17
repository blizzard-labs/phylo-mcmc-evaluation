"""Newick trees with branch lengths: parse, write, make ultrametric, random ultrametric trees.
Standard library only."""
import random

class Node:
    def __init__(self, name=None, length=0.0, children=None):
        self.name = name; self.length = length; self.children = children or []
    def is_leaf(self): return not self.children
    def leaves(self):
        return [self] if self.is_leaf() else [l for c in self.children for l in c.leaves()]

def parse_newick(s):
    s = s.strip().rstrip(';'); i = 0
    def node():
        nonlocal i
        n = Node()
        if s[i] == '(':
            i += 1; n.children.append(node())
            while s[i] == ',':
                i += 1; n.children.append(node())
            assert s[i] == ')'; i += 1
        j = i
        while i < len(s) and s[i] not in ',):': i += 1
        label = s[j:i].strip()
        if not n.children: n.name = label
        if i < len(s) and s[i] == ':':
            i += 1; j = i
            while i < len(s) and s[i] not in ',)': i += 1
            n.length = float(s[j:i])
        return n
    return node()

def to_newick(n, digits=10):
    def rec(x):
        if x.is_leaf(): body = x.name
        else: body = '(' + ','.join(rec(c) for c in x.children) + ')'
        return body + ':' + format(x.length, f'.{digits}g')
    if n.is_leaf(): return rec(n) + ';'
    return '(' + ','.join(rec(c) for c in n.children) + ');'

def root_to_tip(n):
    out = {}
    def rec(x, d):
        if x.is_leaf(): out[x.name] = d
        for c in x.children: rec(c, d + c.length)
    rec(n, 0.0); return out

def make_ultrametric(root):
    """Keep the topology. Set each node's height to its longest path to a leaf, which is always
    above its children's heights, then rescale all heights so the root height equals the tree's
    mean root-to-tip distance. Branch length = parent height - child height."""
    h = {}
    def height(x):
        h[id(x)] = 0.0 if x.is_leaf() else max(height(c) + c.length for c in x.children)
        return h[id(x)]
    height(root)
    rtt = root_to_tip(root); target = sum(rtt.values()) / len(rtt)
    k = target / h[id(root)]
    def setlen(x):
        for c in x.children:
            c.length = k * (h[id(x)] - h[id(c)]); setlen(c)
    setlen(root); root.length = 0.0
    return root, target

def random_ultrametric(names, height, seed):
    """Random topology (uniform random merges, as in a coalescent) with merge times drawn
    uniformly in (0, height); the last merge is at `height`."""
    rng = random.Random(seed)
    lineages = [(Node(name=n), 0.0) for n in names]
    times = sorted(rng.uniform(0, height) for _ in range(len(names) - 2)) + [height]
    for t in times:
        i, j = sorted(rng.sample(range(len(lineages)), 2), reverse=True)
        (a, ta), (b, tb) = lineages[i], lineages[j]
        del lineages[i]; del lineages[j]
        a.length = t - ta; b.length = t - tb
        lineages.append((Node(children=[a, b]), t))
    root = lineages[0][0]; root.length = 0.0
    return root

def is_ultrametric(root, tol=1e-6):
    d = list(root_to_tip(root).values())
    return max(d) - min(d) <= tol * max(1.0, max(d))
