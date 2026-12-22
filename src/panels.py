"""Body panels cut out of the master surfaces, with real shut-lines and rolled edges."""
from body import *
GAP,RL=3.4,2.2
HR=346.   # bonnet rear edge
LF=2752.  # boot lid front edge
ulB=np.unique(np.r_[BODY.U[BODY.U<-500],np.arange(-500,3400,9.)]); 
def vlines(S,step,fine=(),fs=3.,w=22):
    v=list(np.arange(0,S.V[-1],step))+[S.V[-1]]
    for c in fine: v=[q for q in v if abs(q-c)>w]+list(np.arange(c-w,c+w+.1,fs))
    v=np.unique(np.clip(v,0,S.V[-1])); return v[np.r_[True,np.diff(v)>.4]]
vlB=vlines(BODY,10,(BODY.vC,BODY.vT)); vlB=np.unique(np.r_[vlB])
SIDE=lambda pts,step=6: on_side(resample(pts,step))
TOP=lambda pts,step=6: on_top(resample(pts,step))
def cut(P,gap=GAP/2+RL): return P.buffer(-gap,join_style='mitre',mitre_limit=2.5)
def clipv(P,vmax): x0,y0,x1,y1=P.bounds; return P.intersection(box(x0-1,-50,x1+1,vmax))
def poly(*segs): return Polygon(np.vstack(segs)).buffer(0)
VM=BODY.vM
arF=lambda ins: poly(SIDE(resample(np.array(arch_poly(ARCH_F,ins).exterior.coords),6)[:,:]))
def arch_uv(c,ins):
    p=arch_poly(c,ins).intersection(box(-1000,268,5000,2000)); r=np.array(p.exterior.coords)[:-1]
    up=r[r[:,1]>268.5]; o=np.argsort(np.arctan2(up[:,1]-268,up[:,0]-up[:,0].mean())); up=up[o]
    uv=on_side(resample(up,5),False); return Polygon(np.vstack([[[uv[0,0],-20]],uv,[[uv[-1,0],-20]]])).buffer(.01)
AF,AR=arch_uv(ARCH_F,LIP),arch_uv(ARCH_R,LIP); ARo=arch_uv(ARCH_R,-9)
hoodx=pch((-646,566),(-400,559),(HR,557))
yy=np.arange(-646,HR+1,8.); hs=TOP(np.c_[np.maximum(yy,-640),hoodx(yy)],8); hs[0,0]=-643; hs=hs[np.r_[True,np.diff(hs[:,0])>0]]
DF=np.array([(664,960),(657,925),(648,880),(640,830),(633,700),(633,600),(640,480),(650,351),(657,270)],float); DF=smooth_through(DF,80)
frontline=DF[DF[:,1]<=float(zT(664))-3]
def inner(y0,y1,o=17): y=np.arange(y0,y1+(8 if y1>y0 else -8)*.01,8. if y1>y0 else -8.); return TOP(np.c_[y,xT(y)-o])
vC,vT=BODY.vC,BODY.vT
P={}
P['hood']=clipv(cut(poly(hs,[[HR,VM+30],[-643,VM+30]])),VM)
cowls=TOP([(HR,557),(440,590),(560,636),(662,668)])
P['cowl']=clipv(cut(poly(cowls,TOP([(662,668),(780,655)]),[[780,VM+30],[HR,VM+30]])),VM)
dg=np.array([(float(diag(z)),z) for z in np.linspace(492,833,60)])
dguv=BODY.inv((1,2),dg,vr=(0.,vC)); dguv[-1]=(-643,vC)
bot=lambda a,b: np.array([(y,z) for y,z in zip(np.linspace(a,b,60),zB(np.linspace(a,b,60)))])
fend=poly(hs,cowls,SIDE(frontline),SIDE(bot(657,-300)),SIDE([(-300,300),(-300,492),(float(diag(492)),492)]),dguv)
P['fender']=cut(fend.difference(AF))
P['sill']=cut(poly(SIDE([(657,351),(2150,351)]),SIDE(bot(2150,657))).difference(ARo))
P['door_f']=cut(poly(SIDE(DF[(DF[:,1]>=351)&(DF[:,1]<=float(zT(664))-3)]),SIDE([(650,351),(1488,351)]),SIDE([(1488,351),(1488,944)]),inner(1488,668)))
P['door_r']=cut(poly(SIDE([(1488,944),(1488,351)]),SIDE([(1488,351),(2338,351)]),SIDE([(2338,351),(2338,941)]),inner(2338,1488)).difference(ARo))
te=np.array([(float(tedge(z)),z) for z in np.linspace(381,float(zT(3345))-2,80)])
lidx=pch((2560,618),(2640,622),(3000,632),(3330,628),(3368,609))
seam=np.array([(y,float(lidx(y))) for y in np.arange(3344,LF+38,-8)])
corner=[(LF+38*(1-np.sin(t)),float(lidx(LF+38))-38*(1-np.cos(t))) for t in np.linspace(0,np.pi/2,8)]
teuv=SIDE(te); teuv=np.vstack([teuv,TOP([(3350,xT(3350)-3),(3350,667),(3334,667),(3334,628)])])
q=poly(teuv,TOP(seam),TOP(corner),[[float(on_top([(LF,560)])[0,0]),VM+30]],[[2430,VM+30]],TOP([(2430,5),(2400,600),(2338,xT(2338)-17)]),SIDE([(2338,941),(2338,351)]),SIDE([(2338,351),(2338,281)]),SIDE(bot(2338,3270)))
strip=ARo.intersection(poly(SIDE([(1900,351),(2345,351)]),SIDE([(2345,351),(2345,700),(1900,700)]))).difference(AR.buffer(0))
P['quarter']=clipv(cut(q.difference(AR).union(strip)).buffer(.01),VM)
M={}
for k,p in P.items():
    m=trim(BODY,p,ulB,vlB); M[k]=flange(m,RL,30 if k=='hood' else 16)
# lid
ue=lambda z: float(np.interp(-z,-LID.P[150:,0,2],LID.U[150:]))
u0=float(np.interp(LF,LID.P[:200,0,1],LID.U[:200])); u1=ue(727)
ls=[(u,float(lidx(np.interp(u,LID.U,LID.P[:,60,1])))) for u in np.linspace(u0+38,u1,80)]
lc=[(u0+38*(1-np.sin(t)),float(lidx(LF+38))-38*(1-np.cos(t))) for t in np.linspace(np.pi/2,0,8)]
pl=cut(poly([[u0,-30]],lc,ls,[[u1,-30]])); pl=pl.intersection(box(0,0,5000,700))
M['boot_lid']=flange(trim(LID,pl,np.unique(np.r_[np.arange(0,LID.U[-1],9),np.arange(u1-190,u1,3.5)]),np.arange(0,669,9.)),RL,18)
# rolled corner between lid and fin (same surface as the lid, so the roll-over is continuous)
uc=np.linspace(float(np.interp(3335,LID.P[:200,0,1],LID.U[:200])),ue(736),60)
M['tail_corner']=trim(LID,Polygon(np.vstack([[(u,float(lidx(np.interp(u,LID.U,LID.P[:,60,1])))+3.6) for u in uc],[(u,667.5) for u in uc[::-1]]])),np.unique(np.r_[uc]),np.arange(590,669,4.))
# tail face
tw=np.array([TAILF(z,TAILF.V[-1]) for z in np.linspace(381,866,60)])
pt=Polygon(np.vstack([[[381,-30]],[[z,TAILF.V[-1]+5] for z in (381,860)],[[float(BODY(*on_top([(3340,x)]).T)[0,2])-5,float(np.interp(x,TAILF.P[60,:,0],TAILF.V))] for x in (697,690,682,675,668)],[[735,float(np.interp(667,TAILF.P[60,:,0],TAILF.V))]],[[735,float(np.interp(610,TAILF.P[60,:,0],TAILF.V))]],[[727,float(np.interp(610,TAILF.P[60,:,0],TAILF.V))]],[[727,-30]]]))
pt=cut(pt,1.8).intersection(box(0,0,2000,TAILF.V[-1]-.5))
M['tail_panel']=flange(trim(TAILF,pt,np.arange(334,885,9.),vlines(TAILF,10,(TAILF.V[-1]-30,),3,28)),1.5,14)
# apron
ap=[(z,v) for z,v in [(300,-30),(491,-30)]]; va=APRON.V[-1]
apoly=Polygon([(300,-30),(491,-30),(491,va),(300,va)])
ap_=np.array([p for p in np.array(arch_poly(ARCH_F,LIP).exterior.coords) if p[0]<-290 and 288<p[1]<494]); ap_=ap_[np.argsort(ap_[:,1])]
arc=APRON.inv((1,2),resample(ap_,5),vr=(float(APRON.V[-1]-190),float(APRON.V[-1])))
arc=arc[np.argsort(arc[:,0])]; apoly=apoly.difference(Polygon(np.vstack([[[280,va+40]],[[280,arc[0,1]]],arc,[[500,arc[-1,1]]],[[500,va+40]]])))
M['apron']=flange(trim(APRON,cut(apoly,1.8).intersection(box(0,0,2000,va)),np.arange(286,497,8.),vlines(APRON,10)),1.8,16)
# ------------- greenhouse ---------------------------------------------------------------------------
def roofz(x,y):
    y=np.asarray(y,float);c,e,w=zR(y),zE(y),xE(y);k=np.minimum(48.,(c-e)*.62);q=np.clip(np.abs(x)/w,0,1); return c-k*q**2.1-(c-e-k)*q**11
ctop=[]
for v in np.linspace(0,CABIN.V[-1],420):
    u=np.linspace(1250,1440,150); p=CABIN(u,np.full(150,v)); g=roofz(p[:,0],np.clip(p[:,1],735,2465))-p[:,2]-1.0
    i=np.argmax(g<0); ctop.append((u[i] if (g<0).any() else 1440,v))
ctop=np.array(ctop); ctop[:,0]=np.convolve(np.pad(ctop[:,0],2,'edge'),np.ones(5)/5,'valid')
SC=lambda pts,step=6: CABIN.inv((1,2),resample(pts,step),vr=(CABIN.vfe-60,CABIN.vre+60))[:, :]
FC=lambda pts,step=6: CABIN.inv((0,2),resample(pts,step),vr=(0.,CABIN.vfe-5))
RC=lambda pts,step=6: CABIN.inv((0,2),resample(pts,step),vr=(CABIN.vre+10,float(CABIN.V[-1])))
def rounded(p,r): return Polygon(p).buffer(-r).buffer(r,quad_segs=8) if r>0 else Polygon(p)
def ring(p): return np.array(p.exterior.coords)
xs=np.linspace(0,1,30)
def wsedge():
    b=[(620*t,1036-64*t**2.2) for t in xs]; t_=[(553*t,1396-46*t**2.4) for t in xs]; return np.vstack([b,t_[::-1]])
def bledge():
    b=[(610*t,1016-37*t**2.2) for t in xs]; t_=[(562*t,1352-44*t**2.6) for t in xs]; return np.vstack([b,t_[::-1]])
def symround(h,r):
    p=Polygon(np.vstack([h,(h*[-1,1])[::-1]])).buffer(0); return p.buffer(-r).buffer(r,quad_segs=10)
WSp,BLp=symround(wsedge(),52),symround(bledge(),62)
def halfuv(p,fn,v0,grow=0):
    c=resample(ring(p.buffer(grow)),5); c=c[c[:,0]>=0]; c=c[np.argsort(np.unwrap(np.arctan2(c[:,1]-1190,c[:,0]-1e-3)))]
    uv=fn(c,5); lo=uv[0].copy(); hi=uv[-1].copy(); lo[1]=hi[1]=v0; return Polygon(np.vstack([[lo],uv,[hi]])).buffer(0)
VE=float(CABIN.V[-1])
WSuv=lambda g: halfuv(WSp,FC,-30,g); BLuv=lambda g: halfuv(BLp,RC,VE+30,g)
# door upper frames, outer line and daylight openings (side view)
FRo=np.array([(694,920),(703,968),(748,1060),(806,1165),(872,1266),(918,1322),(944,1344),(975,1358),(1200,1369),(1488,1374)],float)
RRo=np.array([(1488,1374),(1750,1369),(1950,1352),(2030,1334),(2092,1298),(2160,1212),(2240,1088),(2312,972),(2338,920)],float)
FRo=gauss_poly(FRo,16,n=260);RRo=gauss_poly(RRo,20,n=260)
dfo=Polygon(np.vstack([FRo,[(1488,920)]])).buffer(0); dro=Polygon(np.vstack([RRo,[(1488,920)]])).buffer(0)
belt=Polygon([(500,900),(2500,900),(2500,951),(1488,953),(700,962),(500,962)])
def opening(d,ins,r): p=d.buffer(-ins,join_style='mitre').difference(belt.buffer(ins*.62)); return p.buffer(-r).buffer(r,quad_segs=8)
WFp,WRp=opening(dfo,21,20),opening(dro,21,20)
def cuv(p): return Polygon(SC(ring(p),5)).buffer(0)
DFuv,DRuv=cuv(dfo),cuv(dro)
base=Polygon(np.vstack([[[925,-30]],[[ctop[0,0],-30]],ctop,[[ctop[-1,0],VE+30]],[[925,VE+30]]]))
sk=base.difference(DFuv.union(DRuv).buffer(1.2)).difference(WSuv(0)).difference(BLuv(0)).intersection(box(0,0,3000,VE))
ulC=np.arange(915,1441,8.); vlC=vlines(CABIN,11,(CABIN.vfe-40,CABIN.vre+40),6,60)
M['cabin_shell']=flange(trim(CABIN,cut(sk,1.5).intersection(box(0,0,3000,VE)),ulC,vlC),1.5,16)
fl=lambda d,w: cut(d,2.9).difference(cuv(w))
M['door_f_frame']=flange(trim(CABIN,fl(DFuv,WFp),ulC,vlC),1.8,20); M['door_r_frame']=flange(trim(CABIN,fl(DRuv,WRp),ulC,vlC),1.8,20)
# roof skin
xr=np.linspace(0,1,60); rf=[]; rb=[]
def ropl():
    f=[];b=[]
    for t in xr:
        for fn,l in ((roof_front,f),(roof_rear,b)):
            x=t*600; y=fn(x)
            if x<float(xE(y))-4: l.append((y,x))
    return np.array(f),np.array(b)
f,b=ropl(); RV=float(ROOF.V[-1]); fu=ROOF.inv((1,0),f); bu=ROOF.inv((1,0),b)
yf,yb=fu[-1,0]+14,bu[-1,0]-14
rp=Polygon(np.vstack([[[fu[0,0],-30]],fu,[[yf,RV]],[[yb,RV]],bu[::-1],[[bu[0,0],-30]]])).buffer(0); rp=rp.buffer(-25).buffer(25,quad_segs=8)
M['roof']=flange(trim(ROOF,rp.buffer(-2,join_style='round').intersection(box(0,0,5000,RV)),np.unique(np.r_[np.arange(735,2466,10.)]),np.unique(np.r_[np.arange(0,RV-70,11),np.linspace(RV-70,RV,16)])),2.5,14)
CENTRE={'hood','cowl','boot_lid','tail_panel','apron','cabin_shell','roof','quarter'}
if __name__=='__main__':
    for k,m in M.items(): print(k,len(m.V),len(m.F),m.V.min(0).round(),m.V.max(0).round(),'nan' if np.isnan(m.V).any() else '')
