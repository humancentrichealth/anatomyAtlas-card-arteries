# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from collections import Counter
from probe_analytic import *
def whole():
    a,b,ra=faces_for(build_tree()[0]); c,d,rc=faces_for(build_tree(True)[0],True)
    regions=[("outer:"+tag,i,j) for tag,i,j in ra]+[("inner:"+tag,i+len(b),j+len(b)) for tag,i,j in rc]
    out=surface_pair_screen(a+c,b+[tuple(j+len(a) for j in q) for q in d],report_limit=10000)
    names=Counter()
    for entry in out["firstCrossings"]:
        roles=tuple(next(t for t,i,j in regions if i<=k<j) for k in entry["triangles"])
        names[roles]+=1
    print(out["crossingPairs"],out["testedPairs"],names.most_common(40),flush=True)
    for roles,count in names.most_common(15):
        e=next(e for e in out["firstCrossings"] if tuple(next(t for t,i,j in regions if i<=k<j) for k in e["triangles"])==roles)
        centre=tuple(round(1000*sum(p[i] for t in e["triangleVertices"] for p in t)/6,2) for i in range(3))
        print(roles,count,centre,flush=True)
if __name__=="__main__":
    whole()
