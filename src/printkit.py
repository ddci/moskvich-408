"""1:24 FDM kit for a Bambu Lab P2S + AMS.  Solids are rebuilt from the master surfaces (not decimated show meshes)
and combined with the Manifold kernel, so every part is watertight by construction.  Output units: mm at 1:24."""
from mech import *
import manifold3d as m3, json
import panels   # panels.pl = boot-lid outline; details.py re-uses the bare name `pl`
GT=[]; K=1/24.; MM=24.          # MM = one printed millimetre expressed at full size
CL=.15*MM                # assembly clearance
def man(M,k=1.0):
    M=Mesh(M.V,M.F).weld(2e-3); t=M.tris(); v=M.V[t]; ok=np.linalg.norm(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]),axis=1)>=0; t=t[ok]
    vol=np.einsum('ij,ij->i',M.V[t[:,0]],np.cross(M.V[t[:,1]],M.V[t[:,2]])).sum(); t=t if vol>0 else t[:,::-1]
    g=m3.Manifold(m3.Mesh64(vert_properties=M.V.astype(np.float64),tri_verts=t.astype(np.uint64)))
    if g.status()!=m3.Error.NoError: raise RuntimeError(str(g.status()))
    return g
def U(*a):
    a=[x for x in a if x is not None]; return m3.Manifold.batch_boolean(a,m3.OpType.Add) if len(a)>1 else a[0]
def shells_of(g):
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components as cc
    m=g.to_mesh64(); V=np.asarray(m.vert_properties)[:,:3]; f=np.asarray(m.tri_verts).astype(int); _,l=cc(coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),shape=(len(V),)*2),directed=False)
    lf=l[f[:,0]]; v=V[f]; vol=np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2]))/6; return V,[(vol[lf==i].sum(),f[lf==i]) for i in np.unique(lf)]
def solidify(g,mn=.02):
    """drop internal voids and stray crumbs: keep only outward shells above mn printed mm3"""
    V,S=shells_of(g); out=[]
    for vol,f in S:
        if vol*K**3>mn: u,i=np.unique(f,return_inverse=True); out.append(m3.Manifold(m3.Mesh64(vert_properties=V[u],tri_verts=i.reshape(-1,3).astype(np.uint64))))
    return U(*out)
MX=lambda g:g.mirror((1,0,0)); two=lambda g:U(g,MX(g))
def bx(x0,x1,y0,y1,z0,z1): return m3.Manifold.cube((x1-x0,y1-y0,z1-z0)).translate((x0,y0,z0))
def loops(R):
    """closed solid from equal-count loops R[n,m,3]"""
    n,m=R.shape[:2]; F=[(i*m+j,(i+1)*m+j,(i+1)*m+(j+1)%m,i*m+(j+1)%m) for i in range(n-1) for j in range(m)]; V=R.reshape(-1,3); c0,c1=len(V),len(V)+1
    V=np.vstack([V,R[0].mean(0),R[-1].mean(0)]); F+=[(c0,j,(j+1)%m) for j in range(m)]+[(c1,(n-1)*m+(j+1)%m,(n-1)*m+j) for j in range(m)]; return man(Mesh(V,F))
def slab(top,bot): 
    """solid between two equal grids"""
    n,m=top.shape[:2]; G=grid_mesh(top).F; k=n*m; F=G+[tuple(i+k for i in f[::-1]) for f in G]+[(b,a,a+k,b+k) for a,b in boundary_edges(G)]; return man(Mesh(np.vstack([top.reshape(-1,3),bot.reshape(-1,3)]),F))
def prism(p,axis,a,b):
    e=extrude(p.simplify(.15),b-a); 
    if axis=='x': R_=np.array([[0,0,1],[1,0,0],[0,1,0]])   # poly (y,z)
    elif axis=='y': R_=np.array([[1,0,0],[0,0,-1],[0,1,0]]) # poly (x,z)
    else: R_=np.eye(3)
    V=e.V.copy(); V[:,2]+=a
    if axis=='y': V[:,2]*=-1; e=Mesh(V,[f[::-1] for f in e.F])
    else: e=Mesh(V,e.F)
    return man(e.rot(R_))
# --------- outer skin --------------------------------------------------------------------------
iu=np.unique(np.r_[np.arange(0,24),np.arange(24,len(BODY.U)-6,2),len(BODY.U)-1]); H=BODY.P[iu]; 
R_=np.concatenate([H,(H*[-1,1,1])[:,::-1][:,1:]],1); low=loops(R_)
C=CABIN.P[:, ::3]; C=np.concatenate([C,(C*[-1,1,1])[:,::-1][:,1:-1]],1); cab=loops(C)
RP=ROOF.P; RP=np.concatenate([(RP*[-1,1,1])[:,::-1][:,:-1],RP],1); 
def drop(P_,z): Q=P_.copy(); Q[...,2]=z; return Q
def under(off): T=RP.copy(); T[...,2]-=off; T=np.pad(T,((1,1),(1,1),(0,0)),'edge'); T[0,:,1]-=400;T[-1,:,1]+=400;T[:,0,0]-=200;T[:,-1,0]+=200; return slab(T,drop(T,700.))
rm=trim(ROOF,rp.buffer(-2,join_style='round').intersection(box(0,0,5000,RV)),np.arange(735,2466,14.),np.unique(np.r_[np.arange(0,RV-70,16),np.linspace(RV-70,RV,14)]))
roofs=man(thicken(full(rm),40)); drip=[man(PARTS['drip_rail_'+s][0]) for s in 'LR']
skin=U(low,cab^under(4),roofs,*drip)
# --------- end faces ----------------------------------------------------------------------------
def endcut(S,z0,z1,far,rows=None,shift=0):
    P_=S.P[(S.U>=z0-.01)&(S.U<=z1+.01)][:, ::3].copy(); P_=np.concatenate([P_,P_[:,-1:]*[0,1,1]+[900,0,0]],1); P_[...,1]+=shift; P_=np.concatenate([(P_*[-1,1,1])[:,::-1][:,:-1],P_],1)
    if rows:
        a=P_[:1].copy();a[...,2]=rows[0]; b=P_[-1:].copy(); b[...,2]=rows[1]; P_=np.concatenate([a,P_,b],0)
    Q=P_.copy(); Q[...,1]=far; return slab(P_,Q)
ZF0,ZF1=492.,806.
cutF=endcut(FASCIA,496,800,-1000,(ZF0,ZF1)); cutA=endcut(APRON,286,489,-1000,(200,ZF0)); cutT=endcut(TAILF,334,884,3700,(200,950))
body=skin-U(cutF,cutA,cutT,bx(-900,900,-900,3700,0,281)); GT.append((len(GT),body.genus()))
# --------- cavity (walls ~1.5 mm printed) --------------------------------------------------------
t_=1.5*MM
def cav():
    ys=np.r_[np.arange(-372,3262,20.),3262]; L=[]
    for y in ys:
        xc=float(xC(y)); zt=float(zT(y)); zc=float(zC(y)); zm=float(zM(y)); deck=min(zm,zt-float(finh(y)))
        ztop=min(zm-t_*1.05,1010 if 420<y<2720 else 9999); zs=min(deck,zt)-t_*1.1; xs=float(xT(y))-60
        h=[(0,150),(float(side_x(y,300))-t_,150),(float(side_x(y,300))-t_,300),(float(side_x(y,500))-t_,500),(xc-t_,zc-45),(xc-t_-34,zs-20),(xs,zs),(xs*.6,(zs*.45+ztop*.55)),(0,ztop)]
        h=np.array(h); r=np.vstack([h,(h*[-1,1])[::-1][1:-1]]); L.append(np.c_[r[:,0],np.full(len(r),y),r[:,1]])
    return loops(np.array(L)[:, ::1])
def cabin_in(t):
    L=[]
    for z in np.linspace(880,1440,40):
        x=np.linspace(0,640,900); f=ws(x,z)+t*1.25; g=bl(x,z)-t*1.25; Y=lambda q:Yg(q,z)-t; i=max(3,np.argmax(x-Y(f)>0)); j=max(3,np.argmax(x-Y(g)>0)); s=np.linspace(f[i],g[j],40)
        a=np.vstack([resample(np.c_[x[:i+1],f[:i+1]],n=24),np.c_[Y(s),s][1:-1],resample(np.c_[x[:j+1],g[:j+1]],n=24)[::-1]]); a=np.vstack([a,(a*[-1,1])[::-1][1:-1]]); L.append(np.c_[a,np.full(len(a),z)])
    return loops(np.array(L))
cin=cabin_in(t_)^under(t_*1.15); inner=U(cav(),cin); body=body-inner
# --------- openings --------------------------------------------------------------------------------
wsc=prism(WSp,'y',-300,1130); blc=prism(BLp,'y',2180,2900)
bar=lambda p,y: p.difference(box(y-14,800,y+14,1500))
sd=U(prism(bar(WFp,1022),'x',430,900),prism(bar(WRp,2046),'x',430,900)); openings=U(wsc^cabshell if False else wsc,blc,two(sd))
keep=bx(-900,900,-900,3700,0,955)     # never cut the bonnet/boot with the screen prisms
low_zone=U(body^bx(-900,900,-900,470,0,1100), body^bx(-900,900,2745,3700,0,1100)); body=U(body-openings,low_zone)
arches=two(U(prism(arch_poly(ARCH_F,LIP).intersection(box(-2000,150,5000,2000)),'x',400,900),prism(arch_poly(ARCH_R,LIP).intersection(box(-2000,150,5000,2000)),'x',400,900))); body=body-arches
wells=two(U(prism(Polygon(np.c_[18+372*np.cos(np.linspace(0,np.pi,60)),300+372*np.sin(np.linspace(0,np.pi,60))]),'x',490,int(757-t_)-0),))
# --------- panel lines: 0.45 mm wide x 0.35 mm deep --------------------------------------------------
def groove(S,p,vmax,lo=False,w=.45*MM,d=.35*MM):
    c=resample(np.array(p.exterior.coords),7,closed=True); c[:,1]=np.maximum(c[:,1],0) if lo else np.minimum(c[:,1],vmax); m=c[:,1]>.5 if lo else c[:,1]<vmax-.5; out=[]
    i0=np.where(~m)[0]; runs=[c] if m.all() else [q for q in np.split(np.roll(c,-i0[-1]-1,0),np.where(~np.roll(m,-i0[-1]-1))[0]) ]
    for q in runs:
        q=q[q[:,1]>.5] if lo else q[q[:,1]<vmax-.5]
        if len(q)<4: continue
        P_=S(q[:,0],q[:,1]); n=S.normal(q[:,0],q[:,1]); cl=m.all(); 
        if not cl and P_[0,0]<9: P_=np.vstack([P_[:1]*[0,1,1],P_]); n=np.vstack([n[:1],n])
        if not cl and P_[-1,0]<9: P_=np.vstack([P_,P_[-1:]*[0,1,1]]); n=np.vstack([n,n[-1:]])
        out.append(man(sweep(P_,n,np.array([(-w/2,-d),(w/2,-d),(w/2,14),(-w/2,14)]),closed=cl)))
    return U(*out)
gr=[groove(BODY,P['hood'].buffer(3),VM),groove(BODY,P['door_f'].buffer(3),VM),groove(BODY,P['door_r'].buffer(3),VM),groove(LID,panels.pl.buffer(3),668.,lo=True)]
for d in (DFuv,DRuv): gr.append(groove(CABIN,d.buffer(-1),VE+1)^bx(0,900,0,3000,972,1352))
body=body-two(U(*gr)); GT.append((len(GT),body.genus()))
# --------- bright trim, a separate co-located solid for a second AMS filament ----------------------------
def ringP(p,w,h,emb,off=0,fn=None):
    b=np.array([(-w/2,-emb),(w/2,-emb),(w/2,h*.6),(w*.3,h),(-w*.3,h),(-w/2,h*.6)])
    if fn is None: P_,n=side_ring(p,off,9)
    else: P_,n=fullring(p,fn,off,9)
    return man(sweep(P_,n,b,closed=True))
E_=.5*MM; ht=.32*MM; W_=.85*MM
tr=[two(ringP(WFp.buffer(6),W_,ht,E_)),two(ringP(WRp.buffer(6),W_,ht,E_)),ringP(WSp.buffer(6),W_*1.1,ht,E_,fn=FC),ringP(BLp.buffer(6),W_*1.1,ht,E_,fn=RC)]
for y,p in ((1022,WFp),(2046,WRp)):
    z=np.array(p.intersection(LineString([(y,900),(y,1500)])).coords)[:,1]; z=np.linspace(z.min()-9,z.max()+9,12); uv=CABIN.inv((1,2),np.c_[np.full(12,y),z],vr=(CABIN.vfe-60,CABIN.vre+60)); P_=CABIN(*uv.T); n=CABIN.normal(*uv.T); tr.append(two(man(sweep(P_,n,np.array([(-13,-E_),(13,-E_),(13,ht*.7),(-13,ht*.7)])))))
yy_=np.linspace(2352,3338,60); P_,n=surfpath(BODY,np.c_[yy_,np.full(60,BODY.vT-1)]); n=unit(n+[0,0,1.6]); tr.append(two(man(sweep(P_,n,np.array([(-10,-E_),(10,-E_),(10,ht*.6),(5,ht),(-5,ht),(-10,ht*.6)])))))
for yc in (1385,2222):
    ys=np.linspace(yc-72,yc+66,16); uv=on_side(np.c_[ys,np.full(16,934 if yc<2000 else 929)]); P_=BODY(*uv.T); n=BODY.normal(*uv.T); tr.append(two(man(sweep(P_,n,np.array([(-10,-E_),(10,-E_),(9,22),(-9,22)])))))
def disc(p,n,r1,r2,h0,h1,seg=40): return man(place(orient(lathe([(0,h0),(r1,h0),(r1,h1*.5),(r2,h1),(0,h1)],seg,(0,0,1))),p,n))
uv=on_side([(507,890)]); tr.append(two(disc(BODY(*uv.T)[0],BODY.normal(*uv.T)[0],18,13,-14,14)))
uv=CABIN.inv((1,2),[(2258,1274)],vr=(CABIN.vfe,CABIN.vre+60)); tr.append(two(man(place(orient(lathe([(0,-12),(20,-12),(20,6),(14,11),(0,11)],32,(0,0,1))).scale((1.35,.75,1)),CABIN(*uv.T)[0],CABIN.normal(*uv.T)[0]))))
def pscript():
    sp=text('Moskvich',BRUSH,118,.1,4); from shapely.ops import unary_union
    pg=unary_union([Polygon(sp.V[list(f)][:,:2]).buffer(0) for f in sp.F if abs(np.ptp(sp.V[list(f)][:,2]))<1e-6]); l,_,h,_=pg.bounds; pg=unary_union([pg.buffer(3.2),box(l-22,-37,h+8,-26)]).simplify(.8); m=extrude(pg,E_*.6+.4*MM,-E_*.6)
    x=np.clip(352+m.V[:,0],0,660); u=us-m.V[:,1]; p=LID(u,x); n=LID.normal(u,x); return man(Mesh((p+n*m.V[:,2:3])*[-1,1,1],m.F))
scr=pscript(); tr.append(scr)
ends=(skin^endcut(FASCIA,496,800,3600,(ZF0,ZF1))^endcut(FASCIA,496,800,-1000,(ZF0,ZF1),shift=16))^U(bx(652,900,-900,0,496,800),bx(-900,-652,-900,0,496,800)); 
trim_=U(*tr)-U(inner,openings.translate((0,0,0)) if False else bx(0,1,0,1,-9,-8))
handle=man(PARTS['boot_handle'][0]); hq=bx(-190,190,QH-22,QH+6,770,814); body=U(body,handle,hq-inner)
# --------- front insert (grille + lamp bezels) --------------------------------------------------------------
XI=652.; dI=58.
def between(a,b): return endcut(FASCIA,496,800,3600,(ZF0,ZF1),shift=a)^endcut(FASCIA,496,800,-1000,(ZF0,ZF1),shift=b)
pocket=between(-60,dI+6)^bx(-XI,XI,-900,0,498,800); body=body-pocket
pl2=between(0,dI)^bx(-XI+CL,XI-CL,-900,0,498+CL,800-CL)
sl=[]; pw=1.22*MM
for r_ in range(4):
    zc=GZ0+pitch*(r_+.5)
    for i in range(-15,16):
        x=(i)*pw
        if abs(x)<GX-14 and not(abs(x)<34 and r_ in(1,2)): sl.append(LineString([(x,zc-15),(x,zc+15)]).buffer(.29*MM,quad_segs=3))
slots_=prism(shapely.union_all(sl),'y',-640,-300)^endcut(FASCIA,496,800,-1000,(ZF0,ZF1),shift=.9*MM); g=pl2-slots_
bars=[man(sweep(np.c_[xg[::4],fy(xg[::4])+6,np.full(21,GZ0+pitch*i+(4 if i==0 else -4 if i==4 else 0))],X0,np.array([(-10,-4),(10,-4),(10,12),(5,18),(-5,18),(-10,12)]))) for i in range(5)]
bez=[]; lens=[]
for s in (1,-1):
    c=(s*573,hy,638); bez.append(man(orient(lamp([(0,-30),(103,-30),(106,20),(104,40),(96,49),(0,49)])).move(c)))
sock=[man(orient(lamp([(0,6),(86+CL,6),(86+CL,80),(0,80)])).move((s*573,hy,638))) for s in (1,-1)]
shb=man(place(extrude(shield(56,74),26,-6),E0+[0,-2,0],X0))
front=(U(g,*bars,*bez,shb)-U(*sock))-U(bx(-900,900,-640,-300,300,498+CL),bx(-900,900,-640,-300,800-CL,1000))
emb=man(place(extrude(shield(56,74).buffer(-7).intersection(box(-99,-6,99,99)),10,16),E0+[0,-2,0],X0)); front=front-emb
hlens_=man(orient(lamp([(0,6+4),(86,10),(86,44),(70,53),(40,59),(0,61)])).move((573,hy,638)))-U(*[bx(573-90,573+90,hy-64,hy-54,638+z-3,638+z+3) for z in ()]) if False else man(orient(lamp([(0,10),(86,10),(86,44),(70,53),(40,59),(0,61)])).move((573,hy,638)))
# corner lamps, tail lamps, reversing lamps: pegged inserts
pegs=lambda p,n,r,l,extra=0: man(place(orient(lathe([(0,-l),(r+extra,-l),(r+extra,2),(0,2)],24,(0,0,1))),p,n))
cl_=U(man(place(ell(74,36,42,36,12,half=True,pw=.8),tp-tn*6,tn)),pegs(tp-tn*6,tn,.75*MM,46)); body=body-two(pegs(tp-tn*6,tn,.75*MM,50,CL))-two(man(place(ell(76,38,20,36,8,half=True,pw=.8),tp-tn*6,tn)))
ol_=Polygon(resample(grow(1.5),n=121,closed=True)); tsock=prism(ol_.buffer(CL),'y',3338,3600); rv_=Polygon(circ(40,48)+[560,616])
def lensdome(o,h,base,y0f): 
    d=man(dome(resample(np.array(o.exterior.coords),n=121,closed=True),h,y0f,24,2.4,.55,None,back=base)); return d
tl=lensdome(ol_.buffer(-1),20,40,lambda x,z:tedge(z)+16)
ribs=U(*[bx(600,800,3300,3500,z-.2*MM,z+.2*MM)^endcut(TAILF,334,884,3700,(200,950),shift=26) for z in (643,750)]); tl=U(tl-ribs,man(place(ell(25,25,20,32,10,half=True),(697,float(tedge(596))+22,596),(0,1,0))))
tsock2=lensdome(ol_.buffer(CL),30,40+.1*MM,lambda x,z:tedge(z)+16); body=body-two(tsock2)
rl=U(man(place(ell(38,38,24,40,12,half=True),(560,ry+5,616),(0,1,0))),pegs(np.array([560,ry,616]),(0,1,0),.75*MM,34)); body=body-two(pegs(np.array([560,ry,616]),(0,1,0),.75*MM,40,CL))
# --------- bumpers with locating tabs --------------------------------------------------------------------------------
def solid_bumper(yo,ye,z0,sgn,yt,nm):
    src=PARTS[nm][0]; b=man(src); hull=[]
    R=92.;xs=750.;x=np.linspace(0,xs-R,40); yc=yo-sgn*24; a=np.c_[x,yc-sgn*26*(x/650)**2]; t=np.linspace(0,np.pi/2,20)[1:]; c=np.c_[xs-R+R*np.sin(t),a[-1,1]-sgn*(R+8)*(1-np.cos(t))]; h=np.vstack([a,c,[[xs,ye+sgn*70]]]); h=resample(np.vstack([(h*[-1,1])[::-1][:-1],h]),n=120); P_=np.c_[h,np.full(120,z0)]; T=unit(np.gradient(P_,axis=0)); N=np.cross(T,[0,0,1.]); N=N if N[60]@np.array([0,sgn,0])>0 else -N
    k=np.clip(np.minimum(np.arange(120),119-np.arange(120))/8,.35,1)[:,None]; back=man(sweep(P_,N,np.array([(-40,-.55*MM),(40,-.55*MM),(46,1),(-46,1)]),scale=np.c_[k,np.ones(120)]))
    tabs=U(*[bx(x-30,x+30,min(yc,yt),max(yc,yt),z0-24,z0+24) for x in (-400,400)]); return solidify(U(b,back,tabs)),U(*[bx(x-30-CL,x+30+CL,min(yc,yt)-CL,max(yc,yt)+CL,z0-24-CL,z0+24+CL) for x in (-400,400)])
bf,hf=solid_bumper(-670,-372,440,-1,-470,'bumper_front'); br,hr=solid_bumper(3420,3134,465,1,3285,'bumper_rear')
body=body-hf-hr; GT.append((len(GT),body.genus()))
# keep bumper clear of the body sides
bf=bf-(skin^bx(-900,900,-460,3000,0,900)) ; br=br-(skin-cutT)
trim_=U(trim_-U(cutF,cutT,pocket,two(tsock2)),ends-pocket-cutA)-U(inner,front,two(man(place(ell(76,38,20,36,8,half=True,pw=.8),tp-tn*6,tn))),two(cl_))
trim_=U(*[c for c in trim_.decompose() if c.volume()*K**3>.05]); body=body-trim_
body=max(body.decompose(),key=lambda c:c.volume()); GT.append((len(GT),body.genus()))
# number plates
def pplate(w,h,lines,sizes,pos,n):
    o=Polygon(rrect(w,h,9)); b=man(place(extrude(o,.8*MM),pos,n)); L=[]
    from shapely.ops import unary_union
    for (s,y),z in zip(lines,sizes):
        t=text(s,NAR,z*1.08,.1,3,space=1.12); L.append(shapely.affinity.translate(unary_union([Polygon(t.V[list(f)][:,:2]).buffer(0) for f in t.F if np.ptp(t.V[list(f)][:,2])<1e-6]).buffer(1.2),0,y))
    L.append(o.buffer(-2).difference(o.buffer(-2-.42*MM))); l=man(place(extrude(unary_union(L).simplify(.4),.35*MM,.8*MM),pos,n)); return b,l
import shapely.affinity
pf=pplate(430,112,[('64-08 \u041c\u041a\u0412',0)],[96],np.array([0,-676.,407]),(0,-1,0)); pr_=pplate(268,168,[('64-08',34),('\u041c\u041a\u0412',-42)],[84,72],np.array([0,yt+16.,622]),(0,1,.06))
# --------- glazing: inner liner whose panes sit flush in the openings -----------------------------------------------------
g_out=cabin_in(t_+CL)^under(t_*1.15+CL); g_in=cabin_in(t_+CL+1.0*MM)^under(t_*1.15+CL+1.0*MM); belt_=bx(-900,900,300,2900,962,1500)
panes=(cab^under(8))^U(prism(WSp.buffer(-CL),'y',-300,1130)^bx(-900,900,-300,1130,975,1500),prism(BLp.buffer(-CL),'y',2180,2900)^bx(-900,900,2180,2900,978,1500),two(U(*[prism(shapely.union_all([bar(p,y)]).buffer(-CL),'x',430,900) for p,y in ((WFp,1022),(WRp,2046))])))
shell=(g_out-g_in)^belt_
off=m3.Manifold; panes=panes-(cabin_in(t_+CL+1.0*MM)); recess=(skin-(cab.scale((1,1,1)))) if False else None
glazing=U(shell,panes)-body-trim_-low.translate((0,0,3)); glazing=max(glazing.decompose(),key=lambda c:c.volume())
lat0=lambda p_: man(orient(lathe(p_,96)))
# --------- chassis --------------------------------------------------------------------------------------------------------------
zf=300.; FT=10+2.6*MM; plan=Polygon([(-1,-350),(-1,3245),(1,3245)]).buffer(0)
sec=[(y,float(side_x(y,300))-t_-CL) for y in np.arange(-350,3246,25.)]; plan=Polygon([(x,y) for y,x in sec]+[(-x,y) for y,x in sec[::-1]])
wc=shapely.union_all([box(s*450 if s>0 else -800,yy-372 if yy==0 else yy-355,800 if s>0 else -450,yy+385 if yy==0 else yy+355) for s in (1,-1) for yy in (0,2400)]); plan=plan.difference(wc)
ch=man(extrude(plan,FT,zf-10)); rb=[]
AX=1.55*MM  # axle radius (3.1 mm rods / printed pins)
for yy in (0,2400): rb.append(bx(-440,440,yy-3.6*MM,yy+3.6*MM,zf-2.6*MM,zf-10+FT))
rel=lambda n: man(PARTS[n][0])
def solids(M_):
    out=[]; W_=Mesh(M_.V,M_.F).weld(1e-3); 
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components as cc
    t=W_.tris(); _,lab=cc(coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),shape=(len(W_.V),)*2),directed=False)
    for l in np.unique(lab[t[:,0]]): 
        try: out.append(man(orient(Mesh(W_.V,[tuple(f) for f in t[lab[t[:,0]]==l]]))))
        except RuntimeError: pass
    return U(*out)
und=U(solids(PARTS['engine_gearbox'][0]),solids(PARTS['driveshaft_axle'][0]),rel('exhaust') if False else solids(PARTS['exhaust'][0]),solids(PARTS['suspension'][0]),solids(PARTS['subframe_rails'][0]),solids(PARTS['fuel_tank'][0]))^bx(-660,660,-330,3230,zf-3.0*MM,zf+20)
ch=U(ch,*rb,und)-U(*[man(orient(tube(np.array([[-900.,yy,300],[900,yy,300]]),AX+.1*MM,32))) for yy in (0,2400)])-bx(-900,900,-900,3700,0,zf-3.0*MM)
wenv=U(*[lat0([(0,-88),(330,-88),(330,130),(0,130)]).translate((TF/2,0,300)),lat0([(0,-88),(330,-88),(330,130),(0,130)]).translate((TR/2,2400,300))]); wenv=two(wenv); hubc=two(U(lat0([(0,-88),(60,-88),(60,-66),(0,-66)]).translate((TF/2,0,300)),lat0([(0,-88),(60,-88),(60,-66),(0,-66)]).translate((TR/2,2400,300))))
ch=ch-(wenv-hubc); ch=max(ch.decompose(),key=lambda c:c.volume())
# four ledges inside the sills for the chassis to seat against (glue or press fit)
led=two(U(bx(560,730,900,1000,zf-10+FT+CL,zf-10+FT+72),bx(560,730,1750,1850,zf-10+FT+CL,zf-10+FT+72))); led=(led^skin)-ch; body=max(U(body,led).decompose(),key=lambda c:c.volume())
# --------- interior ------------------------------------------------------------------------------------------------------------------
fz=zf-10+FT+CL
pil=[bx(x-250,x+250,900,1390,fz,430) for x in (-330,330)]+[bx(-560,560,1750,2190,fz,430)]
seats=U(*[solids(PARTS[n][0]) for n in ('seat_driver_cushion','seat_driver_back','seat_passenger_cushion','seat_passenger_back','rear_bench_cushion','rear_bench_back')],*pil,bx(-560,560,860,2240,fz,fz+1.0*MM),bx(-330-240,-330+240,1370,1440,430,640),bx(330-240,330+240,1370,1440,430,640),bx(-560,560,2150,2240,fz,700))-led-bx(-900,900,2262,3000,0,2000)
cavx=inner^bx(-900,900,-900,3700,0,1400)
relief=two(U(*[bx(560-2*CL,900,y0-CL,y0+100+CL,fz-50,1400) for y0 in (900,1750)]))   # lets the seat unit pass the chassis ledges
seats=max(((seats^inner^bx(-900,900,-900,3700,fz,2000))-wenv-relief).decompose(),key=lambda c:c.volume())
dsh=U(bx(-560,560,620,790,770,945),man(orient(fd(extrude(bn_,100).rot(R90)))),bx(-540,540,560,640,fz,945))^bx(-560,560,500,900,0,985)
sc2=sc0-sn*10; dsh=U(dsh,man(orient(tube(np.array([sc0-sn*300,sc0+sn*8]),1.0*MM,20)))) ; stw=U(man(orient(Mesh(*(lambda T:(T.V,T.F))(st(tube(np.c_[195*np.cos(aa),195*np.sin(aa),0*aa],.55*MM,12,closed=True)))))),*[man(orient(place(boxm(s*95,-14,0,200,34,20),sc0,sn))) for s in (1,-1)],man(orient(place(lathe([(0,-14),(46,-14),(46,16),(0,16)],32,(0,0,1)),sc0,sn))))
stw=stw-man(orient(tube(np.array([sc0-sn*300,sc0+sn*8]),1.0*MM+CL*.7,20))); dsh=(dsh-led)^inner; dsh=max((dsh-glazing).decompose(),key=lambda c:c.volume()); glazing=max((glazing-seats).decompose(),key=lambda c:c.volume())
# four separate panes, each with a gluing flange, fitted from inside the cabin (a one-piece liner cannot pass the window sills)
big=lambda g: max(g.decompose(),key=lambda c:c.volume())
zw=prism(WSp.buffer(26).intersection(box(-900,962,900,1500)),'y',-300,1130); zb=prism(BLp.buffer(26).intersection(box(-900,962,900,1500)),'y',2180,2900)
zs=prism(shapely.union_all([WFp,WRp]).buffer(60).buffer(-34).intersection(box(0,962,5000,1500)),'x',430,900)
zw_=prism(WSp.buffer(26+2*CL),'y',-300,1130); zb_=prism(BLp.buffer(26+2*CL),'y',2180,2900)
G_ws,G_bl,G_sl=big(glazing^zw),big(glazing^zb),big((glazing^zs^bx(548,900,-900,3700,900,1366))-zw_-zb_)
def relieve(g,d,trav=5.):
    """shave g so it can be withdrawn along d: subtract the body (+trim) swept backwards over the first `trav` printed mm"""
    b=np.array(g.bounding_box()); m=6*MM; loc=U(body,trim_)^bx(b[0]-m,b[3]+m,b[1]-m,b[4]+m,b[2]-m,b[5]+m); d=np.array(d,float); v0=g.volume()
    g=big(g-U(*[loc.translate(tuple(-d*q*MM)) for q in np.r_[np.arange(.05,2,.1),np.arange(2,trav+.1,.5)]])); RL_.append(round((v0-g.volume())*K**3,1)); return g
RL_=[]; G_ws,G_bl,G_sl=relieve(G_ws,(0,1,0)),relieve(G_bl,(0,-1,0)),relieve(G_sl,(-1,0,0))
# --------- wheels ------------------------------------------------------------------------------------------------------------------------------
def lat(p,n=160): return man(orient(lathe(p,n)))
tyreS=lat([(172,-68),(200,-76),(240,-77),(280,-70),(300,-58),(305,-40),(305,40),(300,58),(280,70),(240,77),(200,76),(172,68),(172,-68)][:-1]+[(172,-68)])
for w0 in (-30,0,30): tyreS=tyreS-lat([(296,w0-.22*MM),(320,w0-.22*MM),(320,w0+.22*MM),(296,w0+.22*MM),(296,w0-.22*MM)])
tn2=[]; 
for i in range(48): tn2.append(bx(-90,-52,-5,5,298,330).rotate((i*7.5,0,0))); tn2.append(bx(52,90,-5,5,298,330).rotate((i*7.5+3.75,0,0)))
tyreS=tyreS-U(*tn2)
rimS=lat([(0,-60),(172-CL,-60),(172-CL,62),(168,68),(160,66),(154,50),(146,30),(134,26),(126,30),(121,34),(0,34)])-man(orient(tube(np.array([[-100.,0,0],[-4,0,0]]),AX+.06*MM,32)))
capS=lat([(0,34),(120,34),(120,42),(114,50),(85,58),(60,64),(37,69),(33,76),(0,79)])
wR=lambda g,s,yy,tk: (g if s>0 else g.rotate((0,0,180))).translate((s*tk/2,yy,300))
axle=lambda L: man(orient(tube(np.array([[-L/2,0,0],[L/2,0,0.]]),AX-.04*MM,48)))-bx(-900,900,-99,99,-99,-AX+.35*MM)
axF,axR=axle(TF-2*18),axle(TR-2*18)
pr_=(pr_[0]-body-trim_,pr_[1])
rl=rl-body
KIT={}
def kit(n,g,col,qty=1,rot=None,grp=None,note=''): KIT[n]=dict(g=g,col=col,qty=qty,rot=rot,grp=grp,note=note)
flat=(0,0,0)
kit('01_body',body,'paint',rot=flat,grp='body'); kit('02_body_trim',trim_,'chrome',rot=flat,grp='body')
kit('03_front_grille',front,'chrome',rot=(-90,0,0),grp='front'); kit('04_emblem_enamel',emb,'red',rot=(-90,0,0),grp='front')
kit('05a_glass_windscreen',G_ws,'clear',rot='ws'); kit('05b_glass_rear',G_bl,'clear',rot='bl'); kit('05c_glass_side_L',G_sl,'clear',rot='sl'); kit('05d_glass_side_R',MX(G_sl),'clear',rot='sr'); kit('06_chassis',ch,'black',rot=(180,0,0)); kit('07_seats',seats,'red',rot=flat); kit('08_dashboard',dsh,'black',rot=(90,0,0))
kit('09_steering_wheel',stw,'black',rot='sw'); kit('10_bumper_front',bf,'chrome',rot=flat); kit('11_bumper_rear',br,'chrome',rot=flat)
kit('12_tyre',tyreS,'black',4,rot=(0,90,0)); kit('13_rim',rimS,'cream',4,rot=(0,-90,0),grp='rim'); kit('14_hubcap',capS,'chrome',4,rot=(0,-90,0),grp='rim')
kit('15_axle_front',axF,'black',rot=flat); kit('16_axle_rear',axR,'black',rot=flat)
kit('17_headlamp_lens',hlens_,'clear',2,rot=(-90,0,0)); kit('18_corner_lamp_L',cl_,'clear',rot='cl'); kit('19_corner_lamp_R',MX(cl_),'clear',rot='cr'); kit('20_tail_lamp_L',tl,'red',rot=(90,0,0)); kit('21_tail_lamp_R',MX(tl),'red',rot=(90,0,0)); kit('22_reversing_lamp',rl,'clear',2,rot=(90,0,0))
kit('23_plate_front',pf[0],'black',rot=(-90,0,0),grp='pf'); kit('24_plate_front_legend',pf[1],'cream',rot=(-90,0,0),grp='pf'); kit('25_plate_rear',pr_[0],'black',rot='pr',grp='pr'); kit('26_plate_rear_legend',pr_[1],'cream',rot='pr',grp='pr')
UPV={'sw':sn,'cl':tn,'cr':tn*np.array([-1,1,1]),'pr':(0,1,.06),'ws':(0,-.75,.66),'bl':(0,.8,.6),'sl':(1,0,.25),'sr':(-1,0,.25)}
def orientate(g,rot):
    """turn a part into its printing attitude (named vectors point up)"""
    if isinstance(rot,str):
        z=np.array(UPV[rot],float); z/=np.linalg.norm(z); a=np.array([1,0,0.]) if abs(z[0])<.8 else np.array([0,1.,0]); x=a-z*(a@z); x/=np.linalg.norm(x); y=np.cross(z,x); return g.transform(np.c_[np.array([x,y,z]),np.zeros(3)])
    return g.rotate(rot)
if __name__=='__main__':
    for n,d in KIT.items():
        g=d['g']; b=np.array(g.bounding_box())*K; print(f"{n:24s} {str(g.status()).split('.')[-1]:8s} genus {g.genus():4d} comps {len(g.decompose()):3d} vol {g.volume()*K**3/1000:7.2f} cm3  size {np.round(b[3:]-b[:3],1)} tris {g.num_tri()}")
