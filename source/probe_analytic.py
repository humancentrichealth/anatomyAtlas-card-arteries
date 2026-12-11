# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Fast analytic preflight against the actual authored native loft topology."""
from collections import Counter,defaultdict
from sys import argv
from pathlib import Path
from arteries import *
from crossings import surface_pair_screen
import native_pipeline as n

def faces_for(patches,reverse=False):
    verts=[]; face=[]; seen={}; regions=[]
    def index(p):
        key=tuple(round(q*.001,10) for q in p[::-1][::-1])
        if key not in seen:
            seen[key]=len(verts)
            verts.append(key)
        return seen[key]
    for role,rings in patches:
        j=len(face)
        for a,b in zip(rings,rings[1:]):
            lo=[index(p) for p in a]; hi=[index(p) for p in b]
            for i in range(len(a)):
                k=(i+1)%len(a)
                for t in ((lo[i],hi[i],hi[k]),(lo[i],hi[k],lo[k])):
                    if len(set(t))==3:
                        face.append(tuple(reversed(t)) if reverse else t)
        regions.append((role,j,len(face)))
    return verts,face,regions

def model(shell):
    a=build_tree(shell=="inner")[0]
    v,f,reg=faces_for(a)
    d=Counter()
    for t in f:
        for i,j in zip(t,t[1:]+t[:1]):
            d[tuple(sorted((i,j)))]+=1 if i<j else -1
    bad={e:c for e,c in d.items() if c}
    print(shell,len(v),len(f),"bad winding",len(bad), list((e,v[e[0]],v[e[1]]) for e in bad)[:2],flush=True)
    return v,f,reg

def inspect(shell):
    v,f,reg=model(shell)
    out=surface_pair_screen(v,f,report_limit=20)
    for entry in out['firstCrossings']:
        entry["patchRoles"]=[next(a for a,i,j in reg if i<=k<j) for k in entry["triangles"]]
    print(shell,out,flush=True)
    return out
if __name__=="__main__":
    for sh in argv[1:]:
        inspect(sh)
