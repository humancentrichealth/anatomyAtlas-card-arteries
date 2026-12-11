# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Adult systemic arterial centerlines and native same-frame lateral ostial collars."""
from collections import defaultdict
from dataclasses import dataclass
from math import atan2,ceil,cos,degrees,exp,pi,sin,sqrt

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def times(a,s): return tuple(x*s for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def length(a): return sqrt(dot(a,a))
def unit(a): return times(a,1/length(a))
def average(points): return tuple(sum(v[i] for v in points)/len(points) for i in range(3))
def polar(c,u,v,r,angle): return add(c,add(times(u,r*cos(angle)),times(v,r*sin(angle))))

@dataclass(frozen=True)
class Vessel:
    name:str
    parent:str|None
    at:float|None
    stations:tuple
    wall:float
    site:float=1.0

def vessel(name,parent,at,wall,rows,site=1.0):
    return Vessel(name,parent,at,tuple(rows),wall,site)

# X is subject left, Y superior, Z anterior. All authored stations here are mm.
AORTA=vessel("aortic",None,None,2.05,[
 (-14,211,45,11.7),(-15,222,47,15.6),(-15,232,46,16.2),(-15,244,42,12.8),
 (-17,267,35,14),(-15,290,27,14),(-9,308,19,14), (8,318,9,13.7),
 (26,318,-6,13), (42,309,-24,12.9),(47,290,-36,12.5),(44,263,-41,12),
 (36,223,-43,11.9),(31,177,-43,11.6),(28,139,-42,11),(24,106,-40,10.2),
 (21,74,-38,9.4),(19,50,-37,9.0),(18,29,-37,8.8),(17,12,-37,8.7),
 (16,0,-36,8.55),(15,-14,-35,8.4),(15,-34,-35,8.35),(14,-55,-34,8.2),
 (14,-76,-33,8.2),(14,-96,-32,8),(14,-115,-31,8.25),(14,-126,-30,7.5),
 (14,-132,-30,6.0),(14,-138,-30,2.1),
])
VESSELS=[
 AORTA,
 vessel("right-coronary","aortic",1.60,1.15,[(-38,227,64,2.35),(-47,222,68,2.1),(-59,212,69,1.9),(-69,207,59,1.7)]),
 vessel("left-main-coronary","aortic",1.95,1.2,[(6,232,57,2.75),(14,229,58,2.6),(21,222,66,2.2),(29,211,75,1.9)]),
 vessel("circumflex","left-main-coronary",1.25,1.05,[(21,231,46,2.05),(31,224,44,1.85),(41,215,39,1.6)]),
 vessel("brachiocephalic-right-carotid","aortic",6.10,2.0,[(-22,333,20,7.2),(-32,350,19,6.3),(-34,369,18,5.4),(-35,396,16,4.75),(-35,425,13,4.45),(-35,448,10,4.3),(-34,464,9,4.1),(-32,478,8,3.9)]),
 vessel("right-subclavian","brachiocephalic-right-carotid",1.16,1.65,[(-48,358,16,4.9),(-63,362,13,4.4),(-81,365,11,4.05),(-99,364,9,3.8),(-116,360,10,3.7)]),
 vessel("right-external-carotid","brachiocephalic-right-carotid",5.0,1.35,[(-39,454,25,3.25),(-43,466,31,3),(-45,479,33,2.65)]),
 vessel("left-common-internal-carotid","aortic",7.18,1.75,[(14,340,15,5.3),(17,360,16,4.8),(21,385,16,4.55),(24,419,14,4.45),(25,444,11,4.25),(26,460,9,4.0),(28,478,8,3.8)]),
 vessel("left-external-carotid","left-common-internal-carotid",3.98,1.35,[(29,451,25,3.35),(34,464,31,2.9),(39,479,33,2.6)]),
 vessel("left-subclavian","aortic",8.33,1.7,[(49,333,-14,5.5),(64,344,-13,4.95),(81,351,-9,4.65),(100,354,-4,4.3),(120,353,0,4)]),
 vessel("celiac-trunk","aortic",19.0,1.5,[(15,14,-23,3.8),(12,13,-12,3.65),(4,11,0,3.25),(-9,9,10,2.7)]),
 vessel("splenic","celiac-trunk",1.33,1.1,[(23,17,-7,2.8),(36,19,-6,2.55),(50,23,-6,2.25)]),
 vessel("left-gastric","celiac-trunk",2.38,0.95,[(8,20,11,1.85),(13,31,14,1.6),(19,38,15,1.5)]),
 vessel("superior-mesenteric","aortic",20.10,1.45,[(15,-2,-20,3.75),(15,-7,-3,3.55),(13,-18,12,3.35),(13,-35,18,3.1),(15,-54,19,2.8)]),
 vessel("right-renal","aortic",20.77,1.4,[(0,-11,-32,3.25),(-14,-13,-28,3.1),(-31,-13,-24,2.95),(-50,-14,-22,2.65)]),
 vessel("left-renal","aortic",21.15,1.4,[(30,-16,-32,3.3),(44,-17,-28,3.1),(55,-17,-24,2.95),(65,-18,-21,2.75)]),
 vessel("inferior-mesenteric","aortic",23.40,1.15,[(18,-65,-21,2.25),(22,-72,-8,2.15),(27,-84,2,1.95),(32,-98,5,1.65)]),
]

for side,sign in (("left",1),("right",-1)):
    p=sign
    name=side+"-iliac-femoral"
    VESSELS.append(vessel(name,"aortic",27.0,1.75,[
      (14+p*15,-130,-28,6.15),(14+p*26,-145,-24,5.7),(14+p*36,-163,-18,5.5),
      (14+p*45,-184,-9,5.3),(14+p*49,-206,1,5.15),(14+p*50,-223,8,5.0),
      (14+p*52,-240,11,4.8),(14+p*53,-260,12,4.6),(14+p*53,-283,13,4.5),
    ]))
    VESSELS.append(vessel(side+"-internal-iliac",name,2.2,1.4,[
      (14+p*30,-172,-32,3.9),(14+p*25,-184,-42,3.65),(14+p*23,-201,-45,3.45),(14+p*23,-215,-44,3.1)]))
    VESSELS.append(vessel(side+"-profunda-femoris",name,6.15,1.35,[
      (14+p*66,-249,1,3.7),(14+p*71,-262,-6,3.5),(14+p*74,-280,-11,3.15)]))

PORT_OVERRIDES={
    "right-coronary":(2.3,3.15),"left-main-coronary":(2.5,3.4),
    "brachiocephalic-right-carotid":(6.7,7.3),"left-common-internal-carotid":(5.1,5.6),"left-subclavian":(5.6,6.1),
    "celiac-trunk":(3.1,4.3),"superior-mesenteric":(3.0,4.2),"right-renal":(3,3.9),"left-renal":(3,3.9),
    "left-iliac-femoral":(5.4,6.5),"right-iliac-femoral":(5.4,6.5),
}

ROOT_VESSELS={s.name:s for s in VESSELS}
CHILDREN=defaultdict(list)
for item in VESSELS[1:]:
    CHILDREN[item.parent].append(item)

def smooth(seq,t):
    ind=min(int(max(t,0)),len(seq)-2)
    a,b,c,d=(seq[max(ind-1,0)],seq[ind],seq[ind+1],seq[min(ind+2,len(seq)-1)])
    u=min(1,max(0,t-ind))
    return tuple(y+.5*u*(z-x+u*(2*x-5*y+4*z-w+u*(3*y-3*z+w-x))) for x,y,z,w in zip(a,b,c,d))

def tangent(stations,t):
    return unit(sub(smooth(stations,min(len(stations)-1,t+.025))[:3],smooth(stations,max(0,t-.025))[:3]))

def frame(t,basis):
    q=sub(basis,times(t,dot(basis,t)))
    if length(q)<.1:
        q=sub((0,0,1),times(t,t[2]))
    u=unit(q)
    return u,cross(u,t)

def radius(v,t,theta,inner):
    base=smooth(v.stations,t)[3]
    if v.name=="aortic":
        base+=2.5*exp(-((t-1.60)/.91)**2)*cos(3*(theta-.20))
        base*=1+.026*cos(2*theta-.38)
    return base+(0 if inner else v.wall)

def ring(v,t,u,w,n,inner):
    c=smooth(v.stations,t)[:3]
    return [polar(c,u,w,radius(v,t,a,inner),a) for a in (2*pi*j/n for j in range(n))]

def cap(points,first):
    c=[average(points)]*len(points)
    return [c,points] if first else [points,c]

def ascending(values):
    out=[values[0]]
    for value in values[1:]:
        while value<=out[-1]:
            value+=2*pi
        out.append(value)
    return out

def align_port(socket,branch):
    centre=average(socket)
    polygon_normal=unit(tuple(sum(v[k] for v in edge) for k in range(3)) for edge in []) if False else None
    vectors=[cross(sub(a,centre),sub(b,centre)) for a,b in zip(socket,socket[1:]+socket[:1])]
    outward=times(unit(tuple(sum(v[k] for v in vectors) for k in range(3))),-1)
    u,v=frame(outward,sub(socket[0],centre))
    angles=ascending([atan2(dot(sub(p,centre),v),dot(sub(p,centre),u)) for p in socket])
    if angles[-1]-angles[0]>2*pi:
        lengths=[0.]
        for a,b in zip(socket,socket[1:]):
            lengths.append(lengths[-1]+length(sub(b,a)))
        circumference=lengths[-1]+length(sub(socket[0],socket[-1]))
        angles=[2*pi*s/circumference for s in lengths]
    return socket,u,angles,outward

def fixed_bases(v,start):
    references=[start]
    for j in range(1,32*(len(v.stations)-1)+1):
        tt=tangent(v.stations,j/32)
        references.append(frame(tt,references[-1])[0])
    return references

def build_tree(inner=False,main=AORTA,include=None,windows=None,registration=None):
    """Return strips whose shared rims have precisely identical native vertices."""
    surfaces=[]
    stations_log=[]
    include=set(ROOT_VESSELS) if include is None else set(include)
    windows={} if windows is None else windows
    if registration is None:
        registration={}
        if inner:
            build_tree(False,main,include,windows,registration)

    def write(v, incoming=None, initial_basis=None, theta=None, lead=None):
        first,last=windows.get(v.name,(0,len(v.stations)-1))
        if inner:
            if incoming is None:
                before=length(sub(smooth(v.stations,first+.04)[:3],smooth(v.stations,first)[:3]))/.04
                first+=1.6/before
            after=length(sub(smooth(v.stations,last)[:3],smooth(v.stations,last-.04)[:3]))/.04
            last-=min(.32,1.6/after)
        openings=defaultdict(list)
        for ch in CHILDREN[v.name]:
            if ch.name in include and first<ch.at<last:
                openings[ch.at].append(ch)
        specs=[]
        for at,kids in sorted(openings.items()):
            c=smooth(v.stations,at)[:3]
            speed=length(sub(smooth(v.stations,at+.025)[:3],smooth(v.stations,at-.025)[:3]))/.05
            half=max(PORT_OVERRIDES.get(q.name,(q.stations[0][3]*.74,q.stations[0][3]*1.0))[1] for q in kids)
            dt=half/speed
            specs.append((at-dt,at+dt,kids))
        merged=[]
        for lo,hi,kids in specs:
            if merged and lo<merged[-1][1]:
                head,tail,prior=merged.pop()
                merged.append((head,max(hi,tail),prior+kids))
            else:
                merged.append((lo,hi,kids))
        specs=merged
        distances={first,last}
        for i in range(len(v.stations)-1):
            chord=length(sub(v.stations[i+1][:3],v.stations[i][:3]))
            count=max(2,ceil(chord/8))
            distances.update(i+j/count for j in range(count) if first < i+j/count < last)
        for lo,hi,_ in specs:
            distances={t for t in distances if not lo<t<hi}
            distances.update((lo,hi))
        params=sorted(distances)
        n=48 if incoming is None else len(incoming)
        seed_basis=initial_basis or (1,0,0)
        base_track=fixed_bases(v,seed_basis)
        rings={}
        def where(t):
            base=base_track[round(t*32)]
            tt=tangent(v.stations,t)
            if lead is not None and t<.65:
                weight=t/.65
                tt=unit(add(times(lead,1-weight),times(tt,weight)))
                base=seed_basis
            u,w=frame(tt,base)
            if theta is None:
                return ring(v,t,u,w,n,inner),u,w
            beta=min(1,t/1.1)
            c=smooth(v.stations,t)[:3]
            a=[(1-beta)*old+beta*(theta[0]+2*pi*j/n) for j,old in enumerate(theta)]
            return [polar(c,u,w,radius(v,t,k,inner),k) for k in a],u,w
        for t in params:
            rings[t]=where(t)
        if incoming:
            surfaces.append((v.name+"-collar",[incoming,rings[first][0]]))
        else:
            surfaces.append((v.name+"-proximal",cap(rings[first][0],True)))
        selected={a:(b,ch) for a,b,ch in specs}
        accumulation=[rings[first][0]]
        for start,stop in zip(params,params[1:]):
            a,u,w=rings[start]
            b=rings[stop][0]
            if start not in selected:
                accumulation.append(b)
                continue
            if len(accumulation)>1:
                surfaces.append((v.name+"-body",accumulation))
            accumulation=[b]
            _,kids=selected[start]
            mouth_c=smooth(v.stations,(start+stop)*.5)[:3]
            gone=set()
            for child in kids:
                to=sub(child.stations[0][:3],mouth_c)
                mid=round(atan2(dot(to,w),dot(to,u))*n/(2*pi))%n
                local_r=smooth(v.stations,(start+stop)*.5)[3]
                half_width=min(n//4-1,max(2,round(n*.90*child.stations[0][3]/(2*pi*local_r))))
                if not inner:
                    half_width=min(n//4-1,half_width+1)
                if inner:
                    mid,half_width,_,_,_=registration[child.name]
                raw=list(range(mid-half_width,mid+half_width+1))
                arc=[i%n for i in raw]
                removed={i%n for i in raw[:-1]}
                if removed&gone:
                    raise ValueError((v.name,child.name,"ostial windows overlap"))
                gone.update(removed)
                socket=[*(a[i] for i in arc),*(b[i] for i in reversed(arc))]
                if inner:
                    _,_,basis,theta0,lead=registration[child.name]
                    fit=socket
                else:
                    fit,basis,theta0,lead=align_port(socket,child)
                    registration[child.name]=(mid,half_width,basis,theta0,lead)
                stations_log.append({"parent":v.name,"child":child.name,"aorticStagingT":(start+stop)*.5,
                    "nativeSocketMeanMm":average(socket),"parentInteriorAnchorMm":mouth_c,"branchInteriorAnchorMm":child.stations[0][:3],
                    "angularWidthDeg":360*len(removed)/n,"parentBandAxisInterval":(start,stop),"socketVertexCount":len(socket)})
                write(child,fit,basis,theta0,lead)
            first_kept=next((k for k in range(n) if k not in gone and (k-1)%n in gone),0)
            kept=[]
            def patch_run():
                if len(kept)>=2:
                    face=[a[kept[0]],*(b[j] for j in kept),*(a[j] for j in reversed(kept[1:]))]
                    pole=average(face)
                    uv,wv=frame(tangent(v.stations,(start+stop)*.5),u)
                    c=smooth(v.stations,(start+stop)*.5)[:3]
                    offset=sub(pole,c)
                    azimuth=atan2(dot(offset,wv),dot(offset,uv))
                    pole=polar(c,uv,wv,radius(v,(start+stop)*.5,azimuth,inner),azimuth)
                    surfaces.append((v.name+"-ostial-rim",[[pole]*len(face),face]))
            for offset in range(n):
                j=(first_kept+offset)%n
                if j in gone:
                    patch_run()
                    kept=[]
                else:
                    if not kept:
                        kept=[j]
                    kept.append((j+1)%n)
                    if len(kept)==(6 if v.name=="left-main-coronary" else 13):
                        patch_run()
                        kept=[kept[-1]]
            patch_run()
        if len(accumulation)>1:
            surfaces.append((v.name+"-body",accumulation))
        surfaces.append((v.name+"-distal",cap(rings[last][0],False)))
    write(main)
    return surfaces,stations_log

def offset_wall(inner_patches):
    """Compute a curvature-limited exterior from the exact watertight luminal patches."""
    normals=defaultdict(list)
    neighbors=defaultdict(set)
    wall_refs=defaultdict(list)
    def key(p): return tuple(round(a,8) for a in p)
    for role,rings in inner_patches:
        label=next(role[:-len(suffix)] for suffix in ("-body","-collar","-proximal","-distal","-ostial-rim") if role.endswith(suffix))
        thickness=ROOT_VESSELS[label].wall
        for a,b in zip(rings,rings[1:]):
            low=[key(p) for p in a]
            high=[key(p) for p in b]
            for j in range(len(low)):
                k=(j+1)%len(low)
                for tri in ((low[j],high[j],high[k]),(low[j],high[k],low[k])):
                    if len(set(tri))!=3:
                        continue
                    p,q,r=tri
                    normal=cross(sub(q,p),sub(r,p))
                    if length(normal)<1e-9:
                        continue
                    direction=unit(normal)
                    for point in tri:
                        others=[x for x in tri if x!=point]
                        e1,e2=(unit(sub(x,point)) for x in others)
                        import math
                        angle=math.acos(max(-1,min(1,dot(e1,e2))))
                        normals[point].append(times(direction,angle))
                        neighbors[point].update(others)
                        wall_refs[point].append(thickness)
    outward={p:unit(tuple(sum(a[k] for a in directions) for k in range(3))) for p,directions in normals.items()}
    displacements={}
    for p,links in neighbors.items():
        thickness=min(wall_refs[p])
        for q in links:
            delta=sub(q,p)
            df=sub(outward[q],outward[p])
            contraction=-dot(df,delta)/max(1e-10,dot(delta,delta))
            if contraction>0:
                thickness=min(thickness,.43/contraction)
        displacements[p]=max(.11,thickness)
    exterior={p:add(p,times(outward[p],displacements[p])) for p in normals}
    return [(role,[[exterior.get(key(p),p) for p in ring] for ring in rings]) for role,rings in inner_patches]
