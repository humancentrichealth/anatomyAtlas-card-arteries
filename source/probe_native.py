# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Run directed cross section and manifold checks on actual native decoded meshes."""
from sys import argv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import native_pipeline as n
from crossings import surface_pair_screen
from author import ROOT,PLANES

def points(path):
    q,indices,lo,hi=n.mesh_sections(path)
    return [tuple(a+n*(b-a)/65535 for n,a,b in zip(p,lo,hi)) for p in q],indices

def check(p):
    top=n.topology_probe(p)
    compact=[(d["vertices"],d["openEdges"],d["nonmanifoldEdges"],d["windingDefects"],d["signedVolumeMm3"]) for d in top["components"]]
    print(p.name,top["triangles"],compact,flush=True)
    geom=surface_pair_screen(*points(p),report_limit=8)
    print(p.name,geom,flush=True)
    return {"mesh":n.pin(p),"topology":top,"properCrossings":geom,
            "nativeAnatomicalSections":{k:n.cut_contours(n.mesh_surface(p),plane,True) for k,plane in PLANES}}

def probe(p):
    leaves=sorted(p.glob("*.10d"))
    with ThreadPoolExecutor(3) as pool:
        results={path.name:result for path,result in zip(leaves,pool.map(check,leaves))}
    return n.write_json(p.parent/"native-geometry-probe.json",results)
if __name__=="__main__":
    print(probe(ROOT/argv[1]/"geometry"/"export"),flush=True)
