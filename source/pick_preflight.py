# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import native_pipeline as n
from renal_cap import raster
def one(d):
    leaf=next(d.glob("*.10d"))
    raw=next(d.glob("*.sdfb"))
    for member in (d/"sections").glob("*.json"):
        o=json.loads(member.read_bytes())
        if o["lumen_triangles"]>=350:
            try:
                q=raster(leaf,raw,member)
                print(member.name,q["trianglesWithAllVerticesInRealLumen"],q["excludedBoundaryTriangles"],q["offTargetComponents"],q["exactNativeAreasMm2"],flush=True)
            except Exception as e:
                print(member.name,repr(e),flush=True)
if __name__=="__main__":
    with ThreadPoolExecutor(4) as p:
        list(p.map(one,(d/"export" for d in (n.HERE/"native-local-a").iterdir() if d.is_dir())))
