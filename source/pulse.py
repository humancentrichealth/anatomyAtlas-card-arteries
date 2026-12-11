# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native same-frame longitudinal motion snapshots for a prescribed arterial pulse."""
from concurrent.futures import ThreadPoolExecutor
from math import exp
from pathlib import Path
from sys import argv
import native_pipeline as n
from author import ASSET,ROOT,merge,patches,visual
from arteries import build_tree,offset_wall,average,cap

STATIONS=(196,128,66)
PHASES=("rest","superior","middle","inferior")
TIMES=(0.,.11,.22,.34)
FOLDER=ROOT/"native-motion"
RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}

def record(phase):
    loc=FOLDER/phase
    source=loc/"source.vibe"
    model=build_tree(True)[0]
    exterior=offset_wall(model)
    reference=[(inner,outer) for (label,inner),(_,outer) in zip(model,exterior) if label=="aortic-body"]
    pair=max(reference,key=lambda x:len(x[0]))
    tail=[i for i,r in enumerate(pair[0]) if 43<average(r)[1]<238]
    start,end=tail[0],tail[-1]
    inside,outside=([*r[start:end+1]] for r in pair)
    for lst in (inside,outside):
        for k,ring in enumerate(lst):
            c=average(ring)
            scale=1+(.077*exp(-((c[1]-STATIONS[PHASES.index(phase)-1])/21)**2) if phase!="rest" else 0)
            lst[k]=[tuple(a+(b-a)*scale for a,b in zip(c,p)) for p in ring]
    for k,x in ((0,1),(-1,-2)):
        inside[k]=[tuple((a+b)*.5 for a,b in zip(p,q)) for p,q in zip(inside[k],inside[x])]
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    for tag,items,inwards in (("outside",outside,False),("inside",inside,True)):
        patches(rows,tag,[(tag+"-proximal",cap(items[0],True)),(tag+"-body",items),
                           (tag+"-distal",cap(items[-1],False))],inwards)
    rows+=merge("wall",("outside","inside"))
    rows.append(visual("geometry","wall",ASSET+"#prescribed-aortic-pulse-"+phase))
    rows.append(f'let mut asset={{files:[{{key:"descending-aortic-pulse-{phase}.10d",resource:geometry}}]}};')
    n.write_text(source,"\n".join(rows)+"\n")
    if not (loc/"native.hmc").exists():
        n.native(loc,["produce","--profile","files","--quality-profile","production16","--source",source,
                       "--out",loc/"native.hmc","--export-dir",loc/"export"],loc/"produce.log")
    return loc/"export"/f"descending-aortic-pulse-{phase}.10d"

def verify(results):
    samples={}
    for phase,path in zip(PHASES,results):
        mesh=n.mesh_surface(path)
        contours=[n.cut_contours(mesh,(0,1,0,-p*.001+.00012),True) for p in STATIONS]
        assert all(a["openVertices"]==0 and len(a["cavities"])==1 for a in contours),contours
        samples[phase]={"source":n.pin(path),"lumenAreaMm2":[a["cavities"][0]["areaMm2"] for a in contours]}
    rest=samples["rest"]["lumenAreaMm2"]
    for i,phase in enumerate(PHASES[1:]):
        ratios=[a/b for a,b in zip(samples[phase]["lumenAreaMm2"],rest)]
        assert ratios[i]>1.11 and all(.99<r<1.012 for j,r in enumerate(ratios) if j!=i),ratios
        samples[phase]["areaRatioToRest"]=ratios
    return n.write_json(ROOT/"pulse-motion-proof.json",{**RIGHTS,"pass":True,"nativeFrames":samples,
       "registeredSagittalStationsYmm":STATIONS,"phaseOrder":PHASES,"authoredDemoSeconds":TIMES,
       "scope":"Prescribed geometric pulse. No measured propagation speed, pressure, flow or living tissue inference."})

if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        items=list(pool.map(record,PHASES))
    print(verify(items),flush=True)
