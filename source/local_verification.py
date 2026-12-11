from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from sys import argv
import native_pipeline as n
from physical import local_record, raw_lattice_escape
from author import cropped_chart
from arteries import average
from release import CASES,GEO,regional_candidates,verified_region

def check(case):
    for folder in regional_candidates(case):
        leaf=folder/(case+".10d")
        if not leaf.exists():
            continue
        try:
            r=local_record(case,leaf,GEO/"anatomy.10d")
            print(case,folder,r["signedRoute"]["positiveNodes"],r["signedRoute"]["touchesNativeExterior"],r["signedRoute"]["allAnchorsReached"],flush=True)
        except AssertionError as e:
            inner,*_=cropped_chart(case)
            probe=raw_lattice_escape(leaf,average(inner[len(inner)//2]))
            print(case,folder,repr(e),{k:v for k,v in probe.items() if k!="nativeRoute"},flush=True)

if __name__=="__main__":
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(check,argv[1:] or CASES))
