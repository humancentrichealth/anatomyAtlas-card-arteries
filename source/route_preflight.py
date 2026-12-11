# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from physical import *
from concurrent.futures import ThreadPoolExecutor
if __name__=="__main__":
    G=ROOT/"native-f/geometry-offset/export"
    phys=SurfaceQuery(G/"systemic-arterial-lumen-boundary.10d")
    for p in build_tree(True)[1]:
        v=ROOT_VESSELS[p["child"]]
        anchors=[metres(x) for x in [p["parentInteriorAnchorMm"],p["nativeSocketMeanMm"],p["branchInteriorAnchorMm"],v.stations[1][:3]]]
        h=[phys.hit(a,b) for a,b in zip(anchors,anchors[1:])]
        print(p["child"],[len(i) for i in h],[phys.sign(p) for p in anchors],flush=True)
    def window(case):
        try:
            p=ROOT/"native-local-a"/case/"export"/(case+".10d")
            print(case,local_record(case,p,G/"anatomy.10d")["signedRoute"]["positiveNodes"],flush=True)
        except Exception as e:
            print(case,repr(e),flush=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(window,REGIONAL_CHARTS))
