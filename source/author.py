# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native systemic arterial tree author adapted from verified Wave 74 and Wave 59 Golden A."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from sys import argv
from itertools import islice
from pathlib import Path
import native_pipeline as n
from arteries import VESSELS,ROOT_VESSELS,AORTA,build_tree,offset_wall

ROOT=n.HERE
JOB="CARD-ARTERIES"
PRODUCER="w76-p5-card-systemic-arterial-tree"
ASSET="urn:qualia:anatomy:medical-atlas:cardiac:adult-reference:adult-aortic-root-arch-carotid-subclavian-thoracoabdominal-aorta-celiac-mesenteric-renal-and-iliac-femoral-arterial-tree-skl2:r3"
SLUG=ASSET.split(":")[-2]
CAVITIES=tuple(ASSET+"#"+s for s in ("ascending-arch-thoracoabdominal-aortic-lumen","carotid-subclavian-brachiocephalic-arterial-lumen","visceral-renal-iliac-bifurcation-arterial-lumen"))
WALL=ASSET+"#systemic-arterial-wall"
PLANES=(
 ("coronal-full-aorto-iliac-tree",(0,0,1,.030)),
 ("sagittal-thoracoabdominal-visceral-branches",(1,0,0,-.016)),
 ("axial-renal-aortic-ostia",(0,1,0,.013)),
)
root_joints=[("systemic-aortic-inlet",None,.19,(0,0,0,0))]
for v in VESSELS:
    if v.parent:
        parent=next(i for i,(k,*_) in enumerate(root_joints) if k==("systemic-aortic-inlet" if v.parent=="aortic" else v.parent))
        root_joints.append((v.name,parent,.04,(.013,.017,0,0)))
JOINTS=tuple(root_joints)+tuple((iri,0,.09,(0,0,0,0)) for iri in CAVITIES)

def vec(xs):
    return "["+",".join(n.fmt(float(x)) for x in xs)+"]"

def loft(var,rings,flip=False):
    sections="["+",\n".join("["+",".join(vec(tuple(v*.001 for v in p)) for p in (ring[::-1] if flip else ring))+"]" for ring in rings)+"]"
    return f'let {var}=capability.invoke("hypermedia.manifold.loft",{{sections:{sections},caps:false,interpolation:"linear",samples:1}});'

def weld(name,mesh):
    return f'let {name}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{mesh},points:[[0,0,0]]}}}});'

def merge(name,parts):
    items=",".join(f'{{key:"{s}",mesh:{s}}}' for s in parts)
    return [f'let {name}_parts=capability.invoke("hypermedia.manifold.sweep_assembly_profile",{{title:"{name}",parts:[{items}]}});',
            weld(name,name+"_parts.mesh")]

def visual(var,mesh,iri):
    return f'let {var}=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{mesh},entity_iri:"{iri}"}});'

def cut(var,scope,abcd):
    return f'let {var}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{scope}.asset,plane_abcd:{vec(abcd)}}});'

def half(var,scope,abcd):
    q,offset=abcd[:3],abcd[3]
    p=[-offset*a for a in q]
    return f'let {var}=capability.invoke("hypermedia.manifold.bisect_plane",{{mesh:{scope},plane_origin:{vec(p)},plane_normal:{vec(q)},clear_inner:false,clear_outer:true,fill_cap:false}});'

def seal(var,mesh,res,cavity,wall=WALL,refinement="",padding=.004):
    return f'let {var}=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{wall}",lumen_iri:"{cavity}",resolution:{res},padding:{padding},narrow_band_voxels:4.0{refinement}}});'

def rig():
    args=[]
    for key,parent,length,angles in JOINTS:
        iri=key if key.startswith("urn:") else ASSET+"#"+key
        p="" if parent is None else f"parent:{parent},"
        args.append(f'{{iri:"{iri}",{p}swing_twist_rad:{vec(angles)},solver_regime:0,bone_length_m:{length},segment_mass_kg:0,epistemic_tier:6,observation_method:0,confidence_q8:150,flags:0,provenance_assertion_idx:0}}')
    return 'let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+",".join(args)+']});'

def patches(rows,var,data,flip=False):
    strips=[]
    for idx,(role,rings) in enumerate(data):
        key=f"{var}_strip_{idx}"
        rows.append(loft(key,rings,flip))
        role_is_fan=role.endswith(("proximal","distal","ostial-rim"))
        if role_is_fan:
            clean=key+"_clean"
            rows.append(weld(clean,key))
            key=clean
        strips.append(key)
    batches=[]
    for j in range(0,len(strips),36):
        batch=f"{var}_batch_{j}"
        rows.extend(merge(batch,strips[j:j+36]))
        batches.append(batch)
    rows.extend(merge(var,batches))

def sources(case):
    rows=[n.HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    files={}
    offset=case.endswith("-offset")
    mode=case.removesuffix("-offset")
    if mode in ("geometry","primary"):
        outer,oc=build_tree()
        inner,ic=build_tree(True)
        if offset:
            outer=offset_wall(inner)
        patches(rows,"outer",outer)
        patches(rows,"inner",inner,True)
        rows+=merge("wall_mesh",("outer","inner"))
        if mode=="geometry":
            for key,name in (("outer","systemic-arterial-exterior"),("inner","systemic-arterial-lumen-boundary"),("wall_mesh","anatomy")):
                rows.append(visual(key+"_leaf",key,ASSET+"#"+name))
                files[name+".10d"]=key+"_leaf"
            for idx,(name,plane) in enumerate(PLANES):
                q=f"exact_{idx}"
                rows.extend((half(q,"wall_mesh",plane),visual(q+"_leaf",q,ASSET+"#"+name+"-exact-tissue")))
                files["controls/"+name+".10d"]=q+"_leaf"
        if mode=="primary":
            rows.extend((seal("sealed","wall_mesh",56,CAVITIES[0]),rig()))
            files.update({SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field","whole/primary-unrigged.10d":"sealed.asset"})
    region=case.removesuffix("-refine")
    if region in REGIONAL_CHARTS:
        regional_source(rows,region,files,case.endswith("-refine"))
    entries=[f'{{key:"{k}",resource:{v}}}' for k,v in files.items()]
    return "\n".join(rows)+"\nlet mut asset={files:[\n"+",\n".join(entries)+"\n]};\n"

def run(case,attempt="native-a"):
    folder=ROOT/attempt/case
    author=folder/"source.vibe"
    n.write_text(author,sources(case))
    bundle=folder/"native.hmc"
    if not bundle.exists():
        n.native(folder,["produce","--profile","files","--quality-profile","production16","--source",author,
                        "--out",bundle,"--export-dir",folder/"export"],folder/"produce.log")
    return folder/"export"

REGIONAL_CHARTS={
 "aortic-pick":("aortic",1,16,17.92,0, (("coronal-descending-aorta-z43mm", (0,0,1,.043)),("axial-descending-aorta-y60mm",(0,1,0,-.06)))),
 "great-carotid-pick":("left-common-internal-carotid",1,0.62,3.42,1,
      (("sagittal-left-common-carotid-x21mm",(1,0,0,-.021)),("axial-left-common-carotid-y395mm",(0,1,0,-.395)))),
 "renal-pick":("right-renal",0,0.20,2.92,2,
      (("axial-right-renal-artery-y13mm",(0,1,0,.013)),("coronal-right-renal-artery-z25mm",(0,0,1,.025)))),
 "iliac-pick":("left-iliac-femoral",0,.28,1.62,2,
      (("coronal-left-common-iliac-z26mm",(0,0,1,.026)),("axial-left-common-iliac-y145mm",(0,1,0,.145)))),
}

@lru_cache(maxsize=1)
def chart_boundaries():
    full_inner,_=build_tree(True)
    return full_inner,offset_wall(full_inner)

@lru_cache(maxsize=None)
def cropped_chart(case):
    from arteries import length,average,sub
    node,_,low,high,role,cuts=REGIONAL_CHARTS[case]
    full_inner,full_outer=chart_boundaries()
    reference=ROOT_VESSELS[node].stations
    expected0=reference[int(low)][:3]
    expected1=reference[min(len(reference)-1,int(high+1))][:3]
    spans=[]
    for (label,inside),(label_out,outside) in zip(full_inner,full_outer):
        if label!=node+"-body":
            continue
        candidates=[]
        for i,row in enumerate(inside):
            c=average(row)
            if all(min(a,b)-4<=v<=max(a,b)+4 for v,a,b in zip(c,expected0,expected1)):
                candidates.append(i)
        if len(candidates)>=4:
            start,end=candidates[0],candidates[-1]
            spans.append((end-start,start,end,inside,outside))
    _,start,end,inside,outside=max(spans,key=lambda r:r[0])
    lum=list(inside[start:end+1])
    wall=list(outside[start:end+1])
    # Move crop-plane closures into their chart. Interior ring vertices remain original.
    for endpoint,after in ((0,1),(-1,-2)):
        p,q=lum[endpoint],lum[after]
        crop_depth=4.2 if case=="iliac-pick" and endpoint==-1 else 2.7
        fraction=min(.92 if crop_depth>3 else .83,crop_depth/length(sub(average(p),average(q))))
        lum[endpoint]=[tuple(a+(b-a)*fraction for a,b in zip(o,i)) for o,i in zip(p,q)]
        if endpoint==0:
            wp,wq=wall[0],wall[1]
            wall[0]=[tuple(a+(b-a)*.05 for a,b in zip(o,i)) for o,i in zip(wp,wq)]
    return lum,wall,role,cuts

def regional_source(rows,case,files,refine=False):
    from arteries import cap
    inner,outer,idx,cuts=cropped_chart(case)
    def tube(tag,data,flip):
        p=[(tag+"-proximal",cap(data[0],True)),(tag+"-body",data),(tag+"-distal",cap(data[-1],False))]
        patches(rows,tag,p,flip)
    tube("local_outer",outer,False)
    tube("local_inner",inner,True)
    rows.extend(merge("wall_mesh",("local_outer","local_inner")))
    refine_clause=""
    if refine:
        lo=tuple((min(p[i] for ring in outer for p in ring)-.9)*.001 for i in range(3))
        hi=tuple((max(p[i] for ring in outer for p in ring)+.9)*.001 for i in range(3))
        refine_clause=f",refinement_bounds:[{vec(lo)},{vec(hi)}]"
    rows.append(seal("local","wall_mesh",48,CAVITIES[idx],wall=ASSET+"#"+case+"-arterial-wall",refinement=refine_clause))
    files[case+".10d"]="local.asset"
    files[case+".sdfb"]="local.field"
    for j,(key,plane) in enumerate(cuts):
        ctl=f"pick_{j}"
        rows.append(cut(ctl,"local",plane))
        files["sections/"+key+".json"]=ctl+".descriptor"

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=min(3,len(argv)-2)) as pool:
        for task in [pool.submit(run,case,argv[1]) for case in argv[2:]]:
            print(task.result(),flush=True)

