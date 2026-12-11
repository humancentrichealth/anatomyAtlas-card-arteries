# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native engineering semantics, rights and validation for the systemic arterial tree."""
from pathlib import Path
import json,os,subprocess
import native_pipeline as n
from author import ASSET,CAVITIES,JOINTS,JOB,PLANES,PRODUCER,ROOT,SLUG,WALL
from arteries import VESSELS
NS="https://schema.qualiadb.org/medical-atlas#"
RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}
BASE=ROOT.parents[1]
GOLDEN=BASE/"anatomy-wave59/limb-ankle-subtalar-r2/author.py"
DESCENDANT=BASE/"anatomy-wave74/uro-bilateral-kidneys-calyces-r2/author.py"
HISTORICAL=ROOT.parents[3]/"anatomy/working/medical-atlas/production-wave-75/evidence/packages/adult-aortic-arch-coronary-ostia-and-carotid-subclavian-branches-r2"
SCOPE=("Native adult teaching systemic arterial tree with a trisinus aortic root, two early coronary approaches, aortic arch with its three great-vessel origins, both common-to-internal/external carotid courses and subclavian continuations, the descending thoracoabdominal aorta, celiac, superior and inferior mesenteric, paired renal origins, and bilateral iliac-to-femoral and profunda continuations.")
OPEN=("The teaching crop has finite terminal limits. The three target names denote registered regions of one connected arterial lumen. Full coronary distribution, distal cerebral and limb networks, histology and individualized anatomy remain outside the selected scope. Pulse-wave area modulation is a prescribed engineering demonstration. No pressure, velocity, diagnostic, patient, population, clinical-release, or visitor qualification is inferred.")
HEAD=n.HEADER+f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix dc: <http://purl.org/dc/elements/1.1/> .
@prefix fma: <http://purl.org/sig/ont/fma/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
"""
WORKS={
 "CTA atlas of conventional arch branch positions and orientations":"https://pubmed.ncbi.nlm.nih.gov/22305684/",
 "CT and cadaveric coronary ostia heights":"https://pubmed.ncbi.nlm.nih.gov/19288041/",
 "In vivo CT measurements of three aortic sinuses":"https://pmc.ncbi.nlm.nih.gov/articles/PMC6279090/",
 "Adult cadaveric visceral arterial diameters and separations":"https://doi.org/10.29333/EJGM/82876",
 "Visceral ostial position and orientation on CTA":"https://pmc.ncbi.nlm.nih.gov/articles/PMC13178336/",
}
ARTERIAL_STATIONS={
 "ascending-aortic-root":"aortic","sinus-of-valsava-right":"aortic","sinus-of-valsava-left":"aortic","sinus-of-valsava-noncoronary":"aortic",
 "aortic-arch":"aortic","descending-thoracic-aorta":"aortic","abdominal-aorta":"aortic",
 "right-common-carotid":"brachiocephalic-right-carotid","right-internal-carotid":"brachiocephalic-right-carotid",
 "left-common-carotid":"left-common-internal-carotid","left-internal-carotid":"left-common-internal-carotid",
 "left-anterior-descending-approach":"left-main-coronary","hepatic-approach":"celiac-trunk",
 **{f"{side}-{region}":f"{side}-iliac-femoral" for side in ("left","right")
          for region in ("common-iliac","external-iliac","common-femoral","superficial-femoral")},
}

def term(role):
    return f"<{ASSET}#{role}>"

def query(vault,statement):
    out=n.native(vault.parent,["sparql","--vault",vault,"--query",statement,"--format","json","--limit",1000])
    return json.loads(out.stdout)["bindings"]

def lexical(value):
    return str(value).split("^^",1)[0].strip('"').strip("<>")

def docs():
    patient=f"<{ASSET}>"
    graph=[HEAD,f'{patient} a a:SystemicArterialReference ; dct:creator "Timothy Charles Holborn" ; dct:rights "{n.RIGHTS}" ; dc:rights "{n.RIGHTS}" ; dct:license <{n.LICENSE_IRI}> .']
    graph.append(f'{term("aortic")} skos:closeMatch <http://purl.obolibrary.org/obo/UBERON_0000947> .')
    for v in VESSELS:
        here=term(v.name)
        graph.extend((f'{patient} a:arterialChart {here} .',f'{here} a a:RegisteredArterialChart .'))
        if v.parent:
            graph.append(f'{here} a:physicalOstiumOpensInto {term(v.parent)} .')
    for label,part in ARTERIAL_STATIONS.items():
        graph.append(f'{term(label)} a a:ExactArterialLandmark ; a:registeredOn {term(part)} .')
    for iri,role in zip(CAVITIES,("AorticCoreLumen","SupraAorticArterialLumen","InferiorVisceralAndLimbArterialLumen")):
        graph.extend((f'{patient} a:registeredCavity <{iri}> .',
                      f'<{iri}> a a:{role} ; a:fluidRole "regional-continuous-arterial-lumen" ; a:sampleBoundary "finite-native-teaching-window" .'))
    for name,plane in PLANES:
        graph.append(f'{term(name)} a a:ReferenceSection ; a:sectionKey "{name}" ; a:planeABCD "{plane}" .')
    for name,_,_,_ in JOINTS[:-3]:
        graph.append(f'{patient} a:registeredJoint {term(name)} .')
    shacl=HEAD+"""@prefix sh: <http://www.w3.org/ns/shacl#> .
a:TreeShape a sh:NodeShape ; sh:targetClass a:SystemicArterialReference ; sh:property a:ChartCount ; sh:property a:ThreeTargets .
a:ChartCount a sh:PropertyShape ; sh:path a:arterialChart ; sh:minCount 23 ; sh:maxCount 23 ; sh:nodeKind sh:IRI .
a:ThreeTargets a sh:PropertyShape ; sh:path a:registeredCavity ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
"""
    shex=n.HEADER+f"""PREFIX a: <{NS}>
<SystemicArterialReference> {{ a:arterialChart IRI {{23}} ; a:registeredCavity IRI {{3}} }}
<ArterialChart> {{ a:physicalOstiumOpensInto IRI ? }}
<NamedFluidTarget> {{ a:fluidRole ["regional-continuous-arterial-lumen"] }}
"""
    manifest=n.HEADER+f"""schema: yaml-ld-q42/v2
assetId: "{ASSET}"
asset_id: "{ASSET}"
jobId: {JOB}
type: SystemicArterialReference
geometry: {SLUG}.10d
field: {SLUG}.sdfb
clinicalStatus: held-pending-qualified-review
frame:
  units: metre
  axes: [left lateral, superior, anterior]
sections: outputs/sections
strata:
  L0: Signed systemic arterial geometry and regional fluid bounds
  L1: Native SKL2 regional arterial pulse coordinate nodes
  L2: Prescribed synthetic pulse-wave area modulation
  L3: Molecular and biochemical scope outside this atlas specimen
  L4: Adult arterial teaching morphology
  L5: Public atlas scope and provenance
  L6: L6QuantumPhysics
  L6QuantumPhysics: Outside this specimen
rights:
  copyright: "{n.RIGHTS}"
  license: "{n.LICENSE}"
  licenseIri: "{n.LICENSE_IRI}"
"""
    return {"element.n3":"\n".join(graph)+"\n","element.shacl.ttl":shacl,"element.shex":shex,
            "rights/authorship.n3":HEAD+f'{patient} dct:creator "Timothy Charles Holborn" ; dct:rights "{n.RIGHTS}" ; dc:rights "{n.RIGHTS}" ; dct:license <{n.LICENSE_IRI}> .\n',
            "spatial-rules.n3":HEAD+"{ ?x a:physicalOstiumOpensInto ?y . ?y a:physicalOstiumOpensInto ?z . } => { ?x a:registeredDrainageConnectivity ?z . } .\n",
            "manifest.q42.yaml":manifest,"species.md":n.HEADER+"# Adult systemic arterial tree\n\n"+SCOPE+"\n\n"+OPEN+"\n"}

def prepare(root):
    for name,text in docs().items():
        n.write_text(root/name,text)
    previous=[n.pin(p) for p in HISTORICAL.glob("*") if p.suffix in (".q42",".10d",".sdfb",".hmc")]
    letter=n.read_label(n.VAULT_UBERON,"http://purl.obolibrary.org/obo/UBERON_0000947","aorta")
    n.write_json(root/"source-register.json",{**RIGHTS,"goldenAuthor":n.pin(GOLDEN),"verifiedDescendant":n.pin(DESCENDANT),
        "historicalRegionalNativeFiles":previous,"historicalScope":"Immutable arch-only regional comparator. New systemic tree authored in the same adult anatomical conventions.",
        "primaryAnatomyStudies":WORKS,"nativeOntologyReadback":[letter],"synth":n.pin(n.SYNTH,n.SYNTH_SHA)})
    links=f"SELECT ?c ?p WHERE {{ ?c <{NS}physicalOstiumOpensInto> ?p . }}"
    targets=f"SELECT ?v WHERE {{ <{ASSET}> <{NS}registeredCavity> ?v . }}"
    rights=f"SELECT ?v WHERE {{ <{ASSET}> <http://purl.org/dc/elements/1.1/rights> ?v . }}"
    receipts=[]
    for key in ("element",SLUG):
        vault=root/(key+".q42")
        if not vault.exists():
            n.native(root,["compile","--source",root/"element.n3","--out",vault,"--format","n3"],root/(key+".compile.log"))
        labels=query(vault,targets)
        topology=query(vault,links)
        copyrighted=query(vault,rights)
        assert {lexical(row["?v"]) for row in labels}==set(CAVITIES)
        expected={(ASSET+"#"+v.name,ASSET+"#"+v.parent) for v in VESSELS if v.parent}
        assert {(lexical(row["?c"]),lexical(row["?p"])) for row in topology}==expected
        assert [lexical(row["?v"]) for row in copyrighted]==[n.RIGHTS]
        receipts.append({"vault":n.pin(vault),"regionalCavities":labels,"patentParentWitnessRoles":topology,"dcRights":copyrighted})
    n.write_json(root/"native-vault-readback.json",{**RIGHTS,"pass":True,"exactRegionalVaults":receipts})
def validate(root,leaf,rig):
    _,_,lo,hi=n.mesh_sections(leaf)
    parts={
        "height_or_length_m":(hi[1]-lo[1],"Derived"),
        "body_mass_kg":("Unmeasured","ModelAssumption"),
        "cortical_bmd_g_cm3":("Unmeasured","ModelAssumption"),
        "kinematic_solver_regime":("Prescribed systemic arterial pulse-wave area modulation","ModelAssumption"),
        "joint_swing_twist_limits":([r["boundAngles"] for r in rig],"Derived"),
        "musculotendon_actuation_pathways":("Outside this arterial engineering specimen","ModelAssumption"),
        "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
    }
    fields=[{"name":k,"value":v,"claim_basis":basis} for k,(v,basis) in parts.items()]
    n.write_json(root/"parameter-ledger.json",{**RIGHTS,"subjectClass":"HumanAnatomy","fields":fields})
    payload={"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
        "data_ttl":(root/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(root/"element.shacl.ttl").read_text(encoding="utf-8")}
    requests=(
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":payload}},
    )
    assert n.sha(n.SYNTH)==n.SYNTH_SHA
    env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=str(ROOT))
    result=subprocess.run([str(n.SYNTH),"mcp"],cwd=root,env=env,input="\n".join(map(json.dumps,requests))+"\n",
                          capture_output=True,encoding="utf-8",timeout=180,check=True)
    rows=[json.loads(line) for line in result.stdout.splitlines() if line.startswith("{")]
    response=next(x["result"] for x in rows if x.get("id")==2)
    doc=response.get("structuredContent") or json.loads(response["content"][0]["text"])
    assert doc["status"]=="pass" and doc["shacl_extension_validation"]["conforms"],doc["qudt_and_citation_violations"]
    return n.write_json(root/"native-model-validation.json",{**RIGHTS,**doc})



