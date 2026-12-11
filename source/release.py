# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical arterial archive and byte-identical strict native reopen."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from struct import unpack_from
import json

import native_pipeline as n
from author import ASSET,CAVITIES,JOINTS,JOB,PLANES,PRODUCER,ROOT,SLUG,WALL
from physical import RIGHTS
from semantics import SCOPE,prepare,validate

CANON=ROOT/"canonical"
SCRIPTS=("author.py","arteries.py","crossings.py","pulse.py","native_pipeline.py","physical.py","semantics.py","release.py","exact_controls.py","renal_cap.py","probe_native.py")

def rig_readback(leaf):
    raw=n.section_bytes(leaf,16)
    cbld=n.section_bytes(leaf,8)
    version,_,count=unpack_from("<HHH",raw,4)
    assert raw[:4]==b"SKL2" and (version,count)==(2,len(JOINTS))
    rows=[]
    for i,(name,parent,length,angles) in enumerate(JOINTS):
        iri=name if name.startswith("urn:") else ASSET+"#"+name
        at=32+64*i
        ident,actual_parent=unpack_from("<QH",raw,at)
        bounds=unpack_from("<4f",raw,at+16)
        assert ident==n.q_hash(iri) and actual_parent==(65535 if parent is None else parent)
        assert all(abs(a-b)<1e-6 for a,b in zip(bounds,angles)),(name,bounds)
        if iri in CAVITIES:
            assert iri.encode("utf-8") in cbld
        rows.append({"iri":iri,"parentIndex":actual_parent,"boundAngles":bounds,"boneLengthModelM":length})
    return rows

def seal_bundle():
    bundle=CANON/(SLUG+".hmc")
    if bundle.exists():
        return bundle
    source=CANON/"canonical-pack.vibe"
    keys=[]; args=[]
    for i,(key,path) in enumerate(inventory().items()):
        kind={".sdfb":"binary",".py":"text"}.get(path.suffix,path.suffix[1:])
        handle=f"resource-{i:03d}"
        keys.append(f'{{key:"{key}",kind:"{kind}",input:"{handle}"}}')
        args.extend(("--input",handle,kind,path))
    n.write_text(source,n.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(keys)+"\n]};\n")
    n.native(CANON,["produce","--profile","files","--quality-profile","production16","--source",source,
                 "--out",bundle,"--export-dir",CANON/"export","--present",CANON/(SLUG+".html"),*args],CANON/"pack.log")
    return bundle

def native_strict(bundle):
    strict=CANON/"strict"/bundle.name
    strict.parent.mkdir(exist_ok=True)
    if not strict.exists():
        n.native(CANON,["produce","--reopen",bundle,"--out",strict,"--export-dir",strict.parent/"export"],CANON/"strict.log")
    assert n.sha(bundle)==n.sha(strict)
    records=[]
    for key,original in inventory().items():
        selected=CANON/"export"/key
        restored=strict.parent/"export"/key
        digest=n.sha(original)
        assert n.sha(selected)==n.sha(restored)==digest,key
        records.append({"memberKey":"outputs/"+key,"sha256":digest})
    receipt=n.write_json(CANON/"strict-members.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),
               "strict":n.pin(strict),"memberCount":len(records),"members":records})
    return strict,receipt

def native_previews(leaf,bundle):
    out=CANON/"preview"
    if not out.exists():
        n.native(CANON,["preview","--asset",leaf,"--out",out,"--hmc",bundle,"--asset-key",f"outputs/{SLUG}.10d"],CANON/"preview.log",gpu=True)
    return {k:n.pin(out/f"{name}-view-assumed.png") for k,name in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}

def native_verify():
    result=json.loads(n.native(CANON,["verify-outputs",CANON/"export"],timeout=400).stdout)
    assert result["overall_technical_status"]=="pass",result
    return n.write_json(CANON/"native-verify.json",{**RIGHTS,**result})



from exact_controls import archive_controls
from physical import local_record, native_root_sinuses, ostia_native, raw_lattice_escape, cropped_chart, average
from renal_cap import raster
from crossings import surface_pair_screen
from probe_native import points
from semantics import OPEN

PRIMARY=ROOT/"native-f/primary-offset/export"/(SLUG+".10d")
GEO=ROOT/"native-f/geometry-offset/export"
INNER=GEO/"systemic-arterial-lumen-boundary.10d"
CASES={
    "aortic-pick":(0,"axial-descending-aorta-y60mm"),
    "great-carotid-pick":(1,"axial-left-common-carotid-y395mm"),
    "renal-pick":(2,"axial-right-renal-artery-y13mm"),
}
PHASES=("rest","superior","middle","inferior")
RECEIPTS=("native-arterial-topology.json","native-signed-ostial-routes.json","native-regional-cut-proof.json")

def regional_candidates(case):
    if case!="aortic-pick":
        yield ROOT/"native-local-b"/(case+"-refine")/"export"
    yield ROOT/"native-local-a"/case/"export"

def chosen_regions():
    return json.loads((CANON/"native-regional-cut-proof.json").read_bytes())["windows"]

def inventory():
    items={PRIMARY.name:PRIMARY,PRIMARY.with_suffix(".sdfb").name:PRIMARY.with_suffix(".sdfb"),
           "source/native-whole-field.vibe":PRIMARY.parent.parent/"source.vibe"}
    for path in GEO.glob("*.10d"):
        items["anatomy/"+path.name]=path
    for name,_ in PLANES:
        items["controls/"+name+".10d"]=GEO/"controls"/(name+".10d")
        items["history/unscored-exact-primary/"+name+".json"]=ROOT/"native-exact-primary-controls/export"/(name+".json")
    for name in ("element.n3","element.q42",SLUG+".q42","manifest.q42.yaml","spatial-rules.n3","element.shacl.ttl","element.shex","species.md","source-register.json","native-vault-readback.json",*RECEIPTS):
        items[name]=CANON/name
    for path in (CANON/"rights").rglob("*"):
        if path.is_file():
            items[path.relative_to(CANON).as_posix()]=path
    for name in SCRIPTS:
        items["source/"+name]=ROOT/name
    for row in chosen_regions():
        case=row["local"]
        leaf=Path(row["boundaryComparison"]["leaf"]["path"])
        desc=Path(row["boundaryComparison"]["descriptor"]["path"])
        for path in (leaf,leaf.with_suffix(".sdfb")):
            items["regions/"+path.name]=path
        items["sections/"+desc.name]=desc
        items["source/"+case+".vibe"]=leaf.parent.parent/"source.vibe"
    optional=ROOT/"native-local-b/iliac-pick-refine"
    for path in (optional/"export").glob("*.*"):
        items["history/unscored-iliac/"+path.name]=path
    items["history/unscored-iliac/axial-left-common-iliac-y145mm.json"]=optional/"export/sections/axial-left-common-iliac-y145mm.json"
    items["history/unscored-iliac/source.vibe"]=optional/"source.vibe"
    items["history/unscored-iliac/diagnostic.json"]=CANON/"iliac-native-alias-diagnostic.json"
    for phase in PHASES:
        leaf=ROOT/"native-motion"/phase/"export"/("descending-aortic-pulse-"+phase+".10d")
        items["motion/"+leaf.name]=leaf
        items["source/pulse-"+phase+".vibe"]=leaf.parent.parent/"source.vibe"
    items["motion/pulse-motion-proof.json"]=ROOT/"pulse-motion-proof.json"
    return items

def verified_region(case,index,name):
    complaints=[]
    for folder in regional_candidates(case):
        leaf=folder/(case+".10d")
        if not leaf.exists():
            continue
        try:
            proof=local_record(case,leaf,GEO/"anatomy.10d")
            path=folder/"sections"/(name+".json")
            cut=raster(leaf,leaf.with_suffix(".sdfb"),path)
            desc=json.loads(path.read_bytes())
            raw=sum(g["index_count"]//3 for g in desc["pick_groups"] if g["surface_region"]==2 and g["iri"]==CAVITIES[index])
            assert raw==cut["rawLumenTriangles"]
            assert cut["trianglesWithAllVerticesInRealLumen"]>=350 and cut["wallTriangles"]>=200 and not cut["offTargetComponents"], cut
            return {**proof,"role":CAVITIES[index],"boundaryComparison":cut}
        except AssertionError as exc:
            complaints.append(str(exc))
    raise AssertionError((case,complaints))

def geometry_receipts():
    _,faces,_,_=n.mesh_sections(PRIMARY)
    assert len(faces)>=6000 and n.section_bytes(PRIMARY,1)==n.section_bytes(GEO/"anatomy.10d",1)
    geometry=n.topology_probe(PRIMARY)
    assert len(geometry["components"])==2 and not any(c[k] for c in geometry["components"] for k in ("openEdges","nonmanifoldEdges","windingDefects")),geometry
    crossing=surface_pair_screen(*points(PRIMARY))
    assert crossing["crossingPairs"]==0,crossing
    return {"geometry":geometry,"crossing":crossing,"aorticRootNativeContour":native_root_sinuses(PRIMARY),"nativeRig":rig_readback(PRIMARY),"source":n.pin(PRIMARY)}

def finish():
    if not (CANON/"native-vault-readback.json").exists():
        prepare(CANON)
    exact=archive_controls(PRIMARY)
    def optional_iliac():
        inner,*_=cropped_chart("iliac-pick")
        leaf=ROOT/"native-local-b/iliac-pick-refine/export/iliac-pick.10d"
        desc=leaf.parent/"sections/axial-left-common-iliac-y145mm.json"
        return n.write_json(CANON/"iliac-native-alias-diagnostic.json",{
            **RIGHTS,"activePick":False,"scope":"Additional iliac diagnostic. A distal finite crop end permits a measured raw-grid shortcut. The sectional contour exists at its registered plane, outside the shortcut.",
            "signedFieldEscape":raw_lattice_escape(leaf,average(inner[len(inner)//2])),
            "boundaryComparison":raster(leaf,leaf.with_suffix(".sdfb"),desc)},overwrite=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        extra=pool.submit(optional_iliac)
        regions=[pool.submit(verified_region,name,*loc) for name,loc in CASES.items()]
        proof=[n.pin(CANON/RECEIPTS[0]),n.pin(CANON/RECEIPTS[1]),
               n.write_json(CANON/RECEIPTS[2],{**RIGHTS,"pass":True,"windows":[op.result() for op in regions]},overwrite=True),extra.result()]
    bundle=seal_bundle()
    leaf=CANON/"export"/PRIMARY.name
    rig=rig_readback(leaf)
    with ThreadPoolExecutor(max_workers=4) as pool:
        calls=(lambda:native_strict(bundle),lambda:native_previews(leaf,bundle),native_verify,lambda:validate(CANON,leaf,rig))
        (strict,members),views,verdict,validation=[task.result() for task in [pool.submit(call) for call in calls]]
    targets={}
    for role in CAVITIES:
        picks=[w for w in chosen_regions() if w["role"]==role]
        pick=max(picks,key=lambda w:w["boundaryComparison"]["trianglesWithAllVerticesInRealLumen"])
        cut=pick["boundaryComparison"]
        targets[role]={"mode":"enclosed","member":"outputs/sections/"+Path(cut["descriptor"]["path"]).name,
           "sourceSha256":cut["leaf"]["sha256"],"genuineLumenTriangles":cut["trianglesWithAllVerticesInRealLumen"],
           "offTargetComponents":cut["offTargetComponents"],"excludedBoundaryTriangles":cut["excludedBoundaryTriangles"],
           "boundaryComparison":cut,"artifacts":proof,"supportingRegisteredPicks":picks}
    planes={name:{"member":"outputs/history/unscored-exact-primary/"+name+".json","planeABCD":plane,
            "sourceSha256":n.sha(leaf),"archivedDescriptor":n.pin(exact/(name+".json")),
            "activeTissueMember":"outputs/controls/"+name+".10d","wholeTissueControl":n.pin(GEO/"controls"/(name+".10d")),
            "reason":"The archived whole-field descriptor retains the exact roster plane. The visitor action opens its native tissue-only clip. Local cuts expose the registered arterial region without giving the mixed whole-field section a region-specific label."}
            for name,plane in PLANES}
    evidence=[*proof,members,verdict,validation,n.pin(ROOT/"pulse-motion-proof.json"),n.pin(CANON/"native-vault-readback.json"),
                n.pin(CANON/"source-register.json")]
    evidence.append(n.write_json(CANON/"target-review-inputs.json",{**RIGHTS,"pass":True,"bundle":n.pin(bundle),"targetReviews":targets,"planeReviews":planes}))
    scope=SCOPE
    open_scope=OPEN+" The whole 56-grid is contextual. Its nearest-node replay is positive for 345 out of 396 exact positive ostial witnesses. Each named scoring window has a separately registered signed route and finite teaching cut limits."
    files={"leaf":n.pin(leaf),"field":n.pin(leaf.with_suffix(".sdfb")),"bundle":n.pin(bundle),
           "elementVault":n.pin(CANON/"element.q42"),"structureVault":n.pin(CANON/(SLUG+".q42"))}
    selection=n.write_json(ROOT/"selection.json",{**RIGHTS,"job":JOB,"assetId":ASSET,"producer":PRODUCER,"scope":scope,
        "openScope":open_scope,"mode":"repaired","packageRoot":ROOT.as_posix(),"files":files,"threeViews":views,
        "strictHmc":n.pin(strict),"reviewEvidence":evidence})
    paths={Path(selection["path"]),*inventory().values()}
    paths.update(p for p in CANON.rglob("*") if p.is_file() and p.suffix!=".lock" and "/strict/export/" not in p.as_posix())
    report=n.write_json(ROOT/"producer-handoff.json",{**RIGHTS,"schema":"qualia.anatomy.producer-handoff/v1","job":JOB,"assetId":ASSET,
          "producer":PRODUCER,"memberKey":"outputs/"+leaf.name,"scope":scope,"openScope":open_scope,"reopenMatch":True,"threeViews":views,
          "strictHmc":n.pin(strict),"targetReviews":targets,"planeReviews":planes,"artifacts":[n.pin(p) for p in sorted(paths)]})
    print(json.dumps({"bundle":n.pin(bundle),"selection":selection,"handoff":report}),flush=True)

if __name__=="__main__":
    finish()
