# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Signed geometric ostia, true lumen picks and native arterial field readback."""
from collections import defaultdict,deque
from functools import lru_cache
from itertools import product,permutations
from math import floor,dist,sqrt,atan2,pi
from pathlib import Path
from struct import unpack_from
import json
import native_pipeline as n
from author import ROOT,ASSET,CAVITIES,PLANES,REGIONAL_CHARTS,cropped_chart
from arteries import build_tree,VESSELS,ROOT_VESSELS,AORTA,add,sub,dot,cross,times,average,length,smooth
from probe_native import points

RIGHTS={"copyright":n.RIGHTS,"license":n.LICENSE,"licenseUrl":n.LICENSE_IRI}
NEIGHBORS=tuple(tuple(sign*v for v in stride) for stride in product((0,1),repeat=3) if any(stride) for sign in (-1,1))

class SurfaceQuery:
    def __init__(self,leaf,bin_step=.004):
        self.leaf=leaf
        self.tris=n.mesh_surface(leaf)
        self.bins=defaultdict(list)
        self.step=bin_step
        for idx,t in enumerate(self.tris):
            keys=[range(floor(min(p[k] for p in t)/bin_step),floor(max(p[k] for p in t)/bin_step)+1) for k in range(3)]
            for cell in product(*keys):
                self.bins[cell].append(idx)

    def hit(self,p,q):
        delta=sub(q,p)
        values={}
        steps=[range(floor(min(a,b)/self.step),1+floor(max(a,b)/self.step)) for a,b in zip(p,q)]
        indices={i for pos in product(*steps) for i in self.bins.get(pos,())}
        for i in indices:
            a,b,c=self.tris[i]
            e1,e2=sub(b,a),sub(c,a)
            z=cross(delta,e2)
            divisor=dot(e1,z)
            if abs(divisor)<1e-17:
                continue
            l=sub(p,a)
            u=dot(l,z)/divisor
            v=dot(delta,cross(l,e1))/divisor
            t=dot(e2,cross(l,e1))/divisor
            if min(t,u,v)>=-1e-9 and u+v<=1+1e-9 and t<=1+1e-9:
                values[round(t,10)]=(i,t)
        return tuple(sorted(values.values(),key=lambda h:h[1]))

    def sign(self,p):
        perturb=(p[0],p[1]+1.31e-8,p[2]+.713e-8)
        return 1 if len(self.hit(perturb,(.400,perturb[1],perturb[2])))%2 else -1

    def distance(self,p):
        location=tuple(floor(x/self.step) for x in p)
        tested=set()
        radius=1
        best=float("inf")
        while radius<=9 and best>self.step*(radius-1):
            for cell in product(*(range(k-radius,k+radius+1) for k in location)):
                tested.update(self.bins.get(cell,()))
            if tested:
                best=min(n.point_surface_distance(p,[self.tris[i] for i in tested]),best)
            radius+=1
        if best==float("inf"):
            best=n.point_surface_distance(p,self.tris)
        return best*self.sign(p)

def metres(p):
    return tuple(x*.001 for x in p)

def field_values(path):
    dims,step,level,at,cell=n.decode_field(path)
    return dims,step,level,lru_cache(maxsize=None)(at),cell

def signed_window(path,centre,extra,negative=None):
    dims,step,level,at,cell=field_values(path)
    roots=[cell(p) for p in (centre,*extra)]
    signs=[at(p) for p in roots]
    assert min(signs)>0,(path,signs,roots,centre,extra)
    if negative:
        assert at(cell(negative))<0,(negative,at(cell(negative)))
    route=deque(roots[:1])
    visited={roots[0]:None}
    touched=False
    while route:
        a=route.popleft()
        if any(i in (0,wide-1) for i,wide in zip(a,dims)):
            touched=True
        for d in NEIGHBORS:
            b=tuple(x+y for x,y in zip(a,d))
            if b not in visited and all(0<=i<wide for i,wide in zip(b,dims)) and at(b)>0:
                route.append(b)
                visited[b]=a
    origin=unpack_from("<3f",path.read_bytes(),12)
    paths=[]
    for p,grid,sd in zip((centre,*extra),roots,signs):
        a=grid; samples=[]
        while a in visited and a is not None:
            samples.append({"xYZMetres":tuple(o+j*d for o,j,d in zip(origin,a,step)),"signedDistanceMetres":at(a)})
            a=visited[a]
        paths.append({"anchorMm":p,"signedDistanceMm":sd*1000,"reached":bool(samples),
                      "route":samples[::-1]})
    return {"field":n.pin(path),"nativeAxes":dims,"nativeLevel":level,"nativeSpacingMm":[t*1000 for t in step],"positiveNodes":len(visited),
            "touchesNativeExterior":touched,"allAnchorsReached":all(x in visited for x in roots),"landmarks":paths,
            "negativeTissueWitness":{"coordinateMm":negative,"signedDistanceMm":1000*at(cell(negative))} if negative else None}

def ostia_native(primary,inside,whole_field):
    _,ports=build_tree(True)
    phys=SurfaceQuery(inside)
    raw_dims,raw_steps,level,raw_at,raw_cell=field_values(whole_field)
    result=[]
    for p in ports:
        node=ROOT_VESSELS[p["child"]]
        pieces=[p["parentInteriorAnchorMm"],p["nativeSocketMeanMm"],p["branchInteriorAnchorMm"],node.stations[1][:3]]
        exact=[]
        for a,b in zip(pieces,pieces[1:]):
            end0,end1=metres(a),metres(b)
            crossing=phys.hit(end0,end1)
            assert not crossing,(p["child"],crossing,a,b)
            for t in (0,.2,.4,.6,.8,1):
                q=add(end0,times(sub(end1,end0),t))
                distance=phys.distance(q)
                assert distance>0,(p["child"],q,distance)
                exact.append({"positionM":q,"nativeMeshSignedDistanceMm":1000*distance,"contextualWhole56SignedDistanceMm":1000*raw_at(raw_cell(times(q,1000)))})
        result.append({**p,"exactPhysicalSegmentCrossings":0,"minimumPositiveInteriorDistanceMm":min(x["nativeMeshSignedDistanceMm"] for x in exact),
                       "nativeWallWitnesses":exact})
    for v in VESSELS:
        p=metres(smooth(v.stations,len(v.stations)-1.38)[:3])
        assert phys.sign(p)>0,(v.name,p)
    return {"primary":n.pin(primary),"physicalInwardBoundary":n.pin(inside),"wholeNominalField":n.pin(whole_field),"wholeNativeGrid":raw_dims,
            "positiveOstia":result,"outletsAtFiniteTeachingBounds":[{"vessel":v.name,"nearTerminalAnchorMm":smooth(v.stations,len(v.stations)-1.38)[:3]} for v in VESSELS],
            "scope":"Geometry-derived exact signed clearance and continuous rays through the true native ostial wall aperture; whole coarse grid samples recorded separately."}

def registered_local(case,leaf,host):
    authored_inside,authored_outer,idx,_=cropped_chart(case)
    source,_=points(host)
    sample,_=points(leaf)
    step=.000075
    buckets=defaultdict(list)
    def cell(p): return tuple(floor(q/step) for q in p)
    for p in source:
        buckets[cell(p)].append(p)
    def distance_to(data,p):
        a,b,c=cell(p)
        Q=[v for x,y,z in product((-1,0,1),repeat=3) for v in data.get((a+x,b+y,c+z),[])]
        return min((dist(p,q) for q in Q),default=.1)
    sample_cells=defaultdict(list)
    for p in sample:
        sample_cells[cell(p)].append(p)
    compared=[]
    for data in (authored_inside,authored_outer):
        for ring in data[1:-1]:
            for mm in ring:
                m=metres(mm)
                compared.append(max(distance_to(buckets,m),distance_to(sample_cells,m)))
    max_delta=max(compared)
    assert max_delta<1.4e-5,(case,max_delta)
    return {"physicalFullSource":n.pin(host),"nativeLocalSource":n.pin(leaf),"exactCoordinateMap":"identity in metre anatomical frame",
            "verifiedOriginalInteriorRingVertices":len(compared),"maximumNativeVertexDepartureM":max_delta,
            "cropExtentM":{"min":metres([min(p[i] for row in authored_outer for p in row) for i in range(3)]),
                           "max":metres([max(p[i] for row in authored_outer for p in row) for i in range(3)])},
            "scope":"Checked all retained original section-ring vertices on both walls. Only the terminal strip and teaching closure caps are cropped."}

def local_record(case,leaf,host):
    inner,outer,_,_ = cropped_chart(case)
    inside=[average(r) for r in inner]
    tube_mid=inside[len(inside)//2]
    tissue=outer[len(inside)//2][0]
    cavity=inner[len(inside)//2][0]
    neg=times(add(tissue,cavity),.5)
    proof=signed_window(leaf.with_suffix(".sdfb"),tube_mid,[inside[min(2,len(inside)//3)],inside[max(-3,-len(inside)//3)]],neg)
    assert not proof["touchesNativeExterior"] and proof["allAnchorsReached"],(case,proof["positiveNodes"])
    return {"local":case,"signedRoute":proof,"registeredGeometry":registered_local(case,leaf,host)}

def native_root_sinuses(leaf):
    from math import atan2,pi,sqrt
    body=n.mesh_surface(leaf)
    y=.2212
    result=n.cut_contours(body,(0,1,0,-y),True,True)
    loops=[p for p in result["cavities"] if p["centroidM"][2]>.030 and -.028<p["centroidM"][0]<0 and p["areaMm2"]>300]
    assert len(loops)==1 and not result["openVertices"],result
    outline=loops[0]
    x,_,z=outline["centroidM"]
    # Circumferential extrema of the actual root section.
    radial=sorted((atan2(b-z,a-x),sqrt((a-x)**2+(b-z)**2)) for a,b in outline["polygonOnPlaneM"])
    peaks=[]
    for i,(phi,r) in enumerate(radial):
        if r>=max(radial[(i+j)%len(radial)][1] for j in range(-4,5)):
            peaks.append({"azimuthDegrees":phi*180/pi,"radiusMm":r*1000})
    assert len(peaks)>=3,peaks
    return {"source":n.pin(leaf),"axialRootYM":y,"positiveNativeRootAreaMm2":outline["areaMm2"],
            "rootCentroidM":outline["centroidM"],"threeLargestNativeSinusPeaks":sorted(peaks,key=lambda p:p["radiusMm"],reverse=True)[:3],
            "localWallAndLumenContours":result["wallAndCavityContourCount"]}

def raw_lattice_escape(leaf,anchor):
    path=leaf.with_suffix(".sdfb")
    dims,steps,level,at,cell=field_values(path)
    origin=unpack_from("<3f",path.read_bytes(),12)
    start=cell(anchor)
    assert at(start)>0,(anchor,start,at(start))
    prev={start:None}
    seek=deque([start]); end=None
    while seek and end is None:
        a=seek.popleft()
        if any(x in (0,d-1) for x,d in zip(a,dims)):
            end=a
            break
        for shift in NEIGHBORS:
            b=tuple(x+y for x,y in zip(a,shift))
            if b not in prev and all(0<=x<d for x,d in zip(b,dims)) and at(b)>0:
                prev[b]=a
                seek.append(b)
    if end is None:
        return {"field":n.pin(path),"closed":True,"componentNodes":len(prev)}
    lattice=[]
    while end is not None:
        lattice.append(end)
        end=prev[end]
    coords=lambda q:tuple(o+s*i for o,s,i in zip(origin,steps,q))
    boxes=SurfaceQuery(leaf)
    hit=[]
    for a,b in zip(lattice[::-1],lattice[-2::-1]):
        p,q=coords(a),coords(b)
        crossed=boxes.hit(p,q)
        if crossed:
            hit.append({"fromM":p,"toM":q,"positiveSignedEndpointsM":(at(a),at(b)),"exactWallCrossings":crossed})
    return {"field":n.pin(path),"closed":False,"visitedAtFirstExit":len(prev),"measuredLateralOrEndWallShortcuts":hit,
            "lastFieldBoundaryMetres":coords(lattice[0]),"nativeGraphStepsM":steps}
