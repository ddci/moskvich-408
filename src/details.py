"""Everything that is not a painted body panel: glass, brightwork, lamps, grille, wheels,
interior, underbody.  Output: PARTS {name: (Mesh, material, collection)}"""
import bpy
from panels import *
PARTS={}
def put(n,m,mt,c): PARTS[n]=(m,mt,c)
def both(n,m,mt,c): put(n+'_L',m,mt,c); put(n+'_R',m.mirror(),mt,c)
def frame(p,n,up=(0,0,1)):
    """rotation whose local z = n, local y ~ up"""
    n=unit(np.asarray(n,float)); u=np.asarray(up,float); u=unit(u-n*(u@n)); return np.stack([np.cross(u,n),u,n],1)
def place(M,p,n,up=(0,0,1)): return M.rot(frame(p,n,up)).move(p)
def ell(rx,ry,rz,n=40,m=20,pw=1.0,half=False):
    t=np.linspace(0 if half else -np.pi/2,np.pi/2,m); a=np.linspace(0,2*np.pi,n,endpoint=False)
    c=np.cos(t)[:,None];s=np.sin(t)[:,None]; sp=lambda v:np.sign(v)*np.abs(v)**pw
    P=np.stack([rx*c*sp(np.cos(a)),ry*c*sp(np.sin(a)),rz*np.broadcast_to(s,(m,n))],-1); F=[(i*n+j,i*n+(j+1)%n,(i+1)*n+(j+1)%n,(i+1)*n+j) for i in range(m-1) for j in range(n)]
    if half: F.append(tuple(range(n))[::-1])
    return Mesh(P.reshape(-1,3),F).weld(1e-4)
def dome(out,h,y0,rings=22,p=2.2,q=.55,bump=None,back=6):
    """convex lens over a closed outline [(x,z)] facing +y: y=y0(x,z)+h*(1-r^p)^q ; closed at the back"""
    o=np.asarray(out,float); c=o.mean(0); r=np.linspace(0,1,rings)**.8; X=c+r[:,None,None]*(o-c)[None]
    Y=y0(X[...,0],X[...,1])+h*(1-r**p)[:,None]**q
    if bump is not None: Y=Y+bump(X[...,0],X[...,1])
    n=len(o); V=np.stack([X[...,0],Y,X[...,1]],-1); B=np.stack([o[:,0],y0(o[:,0],o[:,1])-back,o[:,1]],-1)
    V=np.vstack([V.reshape(-1,3),B]); F=[(i*n+j,(i+1)*n+j,(i+1)*n+(j+1)%n,i*n+(j+1)%n) for i in range(rings) for j in range(n)]; F.append(tuple(range(rings*n,(rings+1)*n))[::-1])
    M=Mesh(V,F).weld(1e-4); return orient(M)
def orient(M):
    t=M.tris(); v=M.V; vol=np.einsum('ij,ij->i',v[t[:,0]],np.cross(v[t[:,1]],v[t[:,2]])).sum()
    return M if vol>0 else Mesh(M.V,[f[::-1] for f in M.F],M.N)
_txt={}
def text(s,font,size,depth,res=6,shear=0,space=1.0):
    c=bpy.data.curves.new('t','FONT'); c.body=s; c.font=bpy.data.fonts.load(font,check_existing=True); c.size=size; c.extrude=depth/2; c.align_x='CENTER'; c.align_y='CENTER'; c.resolution_u=res; c.shear=shear; c.space_character=space
    o=bpy.data.objects.new('t',c); bpy.context.scene.collection.objects.link(o); bpy.context.view_layer.update(); me=o.to_mesh(); 
    M=Mesh(np.array([v.co[:] for v in me.vertices]),[tuple(p.vertices) for p in me.polygons]).weld(1e-4); bpy.data.objects.remove(o); return M
FN='/System/Library/Fonts/Supplemental/'; NAR=FN+'Arial Narrow Bold.ttf'; BRUSH=FN+'Brush Script.ttf'
X0=np.array([0,-1,0.])
# =============== glass and seals =======================================================================
def ringpath(p,fn,step=6):
    c=resample(ring(p),step,closed=True); return c
def side_ring(p,off=0,step=6):
    uv=SC(ring(p),step); uv=resample(uv,step,closed=True) if np.linalg.norm(uv[0]-uv[-1])>1 else uv[:-1]
    n=CABIN.normal(uv[:,0],uv[:,1]); return CABIN(uv[:,0],uv[:,1])+n*off,n
def ringsweep(p,prof,off=0): P_,n=side_ring(p,off); return sweep(P_,n,prof,closed=True)
def fullring(p,fn,off=0,step=7):
    c=resample(ring(p),step,closed=True); s=np.where(c[:,0]<0,-1,1.); uv=fn(np.c_[np.abs(c[:,0]),c[:,1]],9999) if False else None
    vr=(0.,CABIN.vfe-5) if fn is FC else (CABIN.vre+10,float(CABIN.V[-1])); uv=CABIN.inv((0,2),np.c_[np.abs(c[:,0]),c[:,1]],vr=vr)
    P_=CABIN(uv[:,0],uv[:,1]); n=CABIN.normal(uv[:,0],uv[:,1]); m=np.stack([s,np.ones(len(s)),np.ones(len(s))],1); return P_*m+n*m*off,n*m
bead=lambda w,h: np.array([(-w/2,-2),(-w/2,h*.45),(-w*.32,h*.85),(0,h),(w*.32,h*.85),(w/2,h*.45),(w/2,-2)])
def glass(p,uvp,off,name):
    m=trim(CABIN,uvp.intersection(box(0,0,3000,VE)),np.arange(915,1441,14.),vlines(CABIN,18)); m.V=m.V-m.N*off; return m
for nm,pl,fn,uvf in (('windscreen',WSp,FC,WSuv),('backlight',BLp,RC,BLuv)):
    P_,n=fullring(pl.buffer(-3),fn); put(nm+'_seal',sweep(P_,n,bead(27,6.5),closed=True),'Rubber','Glass')
    P_,n=fullring(pl.buffer(6),fn,3.5); put(nm+'_trim',sweep(P_,n,bead(12,6),closed=True),'Chrome','Brightwork')
    put(nm+'_glass',full(thicken(glass(pl,uvf(-2),3,nm),5) if False else glass(pl,uvf(-2),3,nm)),'Glass','Glass')
def vsplit(p,y): a=p.intersection(box(0,0,y,3000)); b=p.intersection(box(y,0,9000,3000)); return a,b
for nm,p,y,ventfirst in (('f',WFp,1022,1),('r',WRp,2046,0)):
    both(f'window_{nm}_trim',ringsweep(p.buffer(2),bead(16,6),.5),'Chrome','Brightwork')
    both(f'window_{nm}_seal',ringsweep(p.buffer(-7),bead(10,3),-6),'Rubber','Glass')
    both(f'window_{nm}_glass',glass(p,cuv(p),8,''),'Glass','Glass')
    zs=np.array(p.intersection(LineString([(y,900),(y,1500)])).coords)[:,1]; z=np.linspace(zs.min()-4,zs.max()+4,30); uv=SC(np.c_[np.full(30,y),z],9999) if False else CABIN.inv((1,2),np.c_[np.full(30,y),z],vr=(CABIN.vfe-60,CABIN.vre+60))
    pp=CABIN(uv[:,0],uv[:,1]); nn=CABIN.normal(uv[:,0],uv[:,1]); both(f'window_{nm}_divider',sweep(pp-nn*5,nn,bead(17,8)),'Chrome','Brightwork')
    v=vsplit(p.buffer(-7),y)[0 if ventfirst else 1].buffer(-7,join_style='mitre'); v=v.buffer(-9).buffer(9)
    both(f'quarterlight_{nm}_frame',ringsweep(v,bead(9,5),-5),'Chrome' if ventfirst else 'Rubber','Brightwork')
# drip rail, fin moulding
def surfpath(S,uv,off=0): n=S.normal(uv[:,0],uv[:,1]); return S(uv[:,0],uv[:,1])+n*off,n
yy_=np.linspace(yf+4,yb-4,170); P_=np.c_[xE(yy_)+3,yy_,zE(yy_)-3]; both('drip_rail',sweep(P_,(1,0,0),np.array([(-6,-8),(-6,6),(-2,8),(3,7),(7,3),(7,-8)])),'Paint','Body')
yy_=np.linspace(2344,3346,120); uv=np.c_[yy_,np.full(120,BODY.vT-1)]; P_,n=surfpath(BODY,uv,0); n=unit(n+[0,0,1.6]); tap=np.ones((120,2)); tap[:4,0]=[.2,.6,.85,1]; both('fin_moulding',sweep(P_,n,bead(13,6.5),scale=tap),'Chrome','Brightwork')
# =============== front end =================================================================================
GX,GZ0,GZ1=462.,507.,781.
VF=float(FASCIA.V[-1]); fv=lambda x:np.interp(x,FASCIA.P[30,:,0],FASCIA.V)
fp=box(497,-30,829,VF).difference(box(GZ0,-60,GZ1,float(fv(GX))).buffer(0))
zr=np.linspace(764,829,50); wa=BODY.inv((1,2),np.c_[diag(zr),np.minimum(zr,826.)],vr=(0.,BODY.vC)); wa=BODY(*wa.T)-[2.5,0,0]; wb=FASCIA(zr,np.full(50,VF-1.5))-[0,3.,0]
wr=np.stack([wa*(1-t)+wb*t for t in np.linspace(0,1,8)],1); wr[...,2]=zr[:,None]; wr=Mesh(wr.reshape(-1,3),grid_mesh(wr).F)
for s_,m_ in (('L',wr),('R',wr.mirror())): put('wing_return_'+s_,m_,'Paint','Body')
put('headlamp_panel',full(trim(FASCIA,fp.buffer(-1).intersection(box(0,0,2000,VF-1.5)),np.arange(478,847,8.),vlines(FASCIA,9))),'Alu','Front')
fy=lambda x,z=640: np.interp(np.abs(x),FASCIA.P[27,:,0],FASCIA.P[27,:,1])
slots=[];pitch=68.5;nz=4;sp=14.6
for r_ in range(4):
    zc=GZ0+pitch*(r_+.5)
    for i in range(-31,32):
        x=(i)*sp
        if abs(x)<GX-9 and not (abs(x)<22 and r_ in (1,2)): slots.append(LineString([(x,zc-17.5),(x,zc+17.5)]).buffer(4.3,quad_segs=4))
pl_=box(-GX-30,GZ0-6,GX+30,GZ1+6).difference(shapely.union_all(slots)); g=extrude(pl_,7)
def bend(m,off): V=np.c_[m.V[:,0],fy(m.V[:,0])-m.V[:,2]+off,m.V[:,1]]; return Mesh(V,m.F)
put('grille_slotted_plate',bend(g,8),'Chrome','Front')
xg=np.linspace(-GX,GX,81)
for i in range(5):
    z=GZ0+pitch*i; w=19 if 0<i<4 else 13; p=np.c_[xg,fy(xg)+2,np.full(81,z)]
    put(f'grille_bar_{i+1}',sweep(p,X0,np.array([(-w/2,-3),(-w/2,4),(-w*.3,10),(0,12.5),(w*.3,10),(w/2,4),(w/2,-3)])),'Chrome','Front')
put('radiator_core',boxm(0,-505,640,2*GX,8,300),'Black','Front')
xl=np.linspace(0,1,90); vl_=BODY.vC+4+(BODY.vM-BODY.vC-4)*xl; lp=BODY(np.full(90,-638.5),vl_); lp=lp[lp[:,0]<640]; lp=np.vstack([(lp*[-1,1,1])[:-1],lp[::-1]]); lp=lp[np.argsort(lp[:,0])]; lp=resample(lp,n=160)+[0,13,-13]
put('bonnet_lip_moulding',orient(sweep(lp,X0,rrect(13,18,4,3))),'Chrome','Front')
# enamel shield badge
def shield(w,h,b=.80):
    t=np.linspace(-1,1,17); top=np.c_[t*w/2,h/2-2.5*(t**2)*1.0]; s=np.array([(w/2*.97,h*.2),(w/2*b,-h*.28),(w*.22,-h*.42),(0,-h/2),(-w*.22,-h*.42),(-w/2*b,-h*.28),(-w/2*.97,h*.2)])
    return Polygon(np.vstack([top,s]))
ez=GZ0+pitch*2-1; E0=np.array([0,float(fy(0))-9,ez]); W,H=50,66
def em(m,d=0): return place(m,E0+[0,-d,0],X0)
sh=shield(W,H)
put('emblem_shield',em(orient(extrude(sh,24,-15)+extrude(sh.difference(sh.buffer(-3.2)),2.4,9))),'Chrome','Front')
inn=sh.buffer(-3.4); put('emblem_red',em(extrude(inn.intersection(box(-99,-7,99,99)),1.2,9)),'EnamelRed','Front'); put('emblem_ivory',em(extrude(inn.intersection(box(-99,-99,99,-7.4)),1.2,9)),'EnamelIvory','Front')
tower=shapely.union_all([Polygon([(-1.5,-4),(1.5,-4),(.5,19),(-.5,19)])]+[Polygon([(x-3,2.5),(x-1,.6),(x,2),(x+1,.6),(x+3,2.5),(x+2,-5.5),(x-2,-5.5)]) for x in (-15.5,-7.8,0,7.8,15.5)]+[Polygon([(0,24),(.8,21.6),(3.2,21.4),(1.4,19.9),(2,17.5),(0,18.9),(-2,17.5),(-1.4,19.9),(-3.2,21.4),(-.8,21.6)])])
put('emblem_kremlin',em(extrude(tower,1.4,10)),'Gold','Front'); put('emblem_mzma',em(text('\u041c\u0417\u041c\u0410',NAR,13,1.4,space=1.25).move((0,-17,10.6))),'Gold','Front')
# headlamps
HL=np.array([573.,0,638.]); hy=float(fy(573))-17
def lamp(prof,**k): return lathe(prof,axis=(0,-1,0),**k)
both('headlamp_bezel',orient(lamp([(98,-14),(105,8),(107,26),(105,38),(99,46),(92,49),(88.5,47),(87.5,41),(87,30),(60,-20),(60,-14)],n=128)).move((573,hy,638)),'Chrome','Front')
both('headlamp_reflector',lamp([(4,-38),(20,-36),(45,-22),(70,4),(87,36)][::-1],n=96).move((573,hy,638)),'Mirror','Front')
def hlens():
    r=np.linspace(0,1,40); a=np.linspace(0,2*np.pi,240,endpoint=False); R=88*r; X=R[:,None]*np.cos(a);Zz=R[:,None]*np.sin(a); d=43+15*(1-r[:,None]**2)**.9*np.ones_like(X)
    fl=np.abs(np.sin(X/9*np.pi/1.0))*1.6*(1-r[:,None]**8)+np.where(Zz>18,.8*np.abs(np.sin(Zz/12*np.pi)),0)
    V=np.vstack([np.stack([X,-d,Zz],-1).reshape(-1,3),np.stack([X,-(d-3.5+fl),Zz],-1).reshape(-1,3)]); n=240;m=40;F=[]
    for i in range(m-1):
        for j in range(n): F+=[(i*n+j,(i+1)*n+j,(i+1)*n+(j+1)%n,i*n+(j+1)%n),tuple(m*n+q for q in (i*n+(j+1)%n,(i+1)*n+(j+1)%n,(i+1)*n+j,i*n+j))]
    for j in range(n): F.append(((m-1)*n+j,m*n+(m-1)*n+j,m*n+(m-1)*n+(j+1)%n,(m-1)*n+(j+1)%n))
    return orient(Mesh(V,F).weld(1e-4))
both('headlamp_lens',hlens().move((573,hy,638)),'LampGlass','Front'); both('headlamp_bulb',ell(9,9,14).rot(rotx(np.pi/2)).move((573,hy-5,638)),'Bulb','Front')
# corner sidelights / indicators (clear lens, early car)
tn=unit(np.array([.60,-.80,0.])); tp=np.array([692.,-527.,509.])
both('front_indicator_base',place(ell(74,35,24,48,14,half=True,pw=.8),tp-tn*4,tn),'Chrome','Front'); both('front_indicator_lens',place(ell(66,28.5,32,48,16,half=True,pw=.8),tp+tn*6,tn),'LampGlassClear','Front')
both('front_indicator_bulb',place(ell(30,10,14,24,10),tp+tn*8,tn),'Mirror','Front')
# repeater on the wing
uv=on_side([(507,890)]); p=BODY(*uv.T)[0]; n=BODY.normal(*uv.T)[0]
both('repeater_base',place(lathe([(0,0),(17,0),(17,3),(13,6),(11,6),(0,5)][::-1],48,(0,0,1)).scale((1.15,1,1)),p-n*.5,n),'Chrome','Brightwork'); both('repeater_lens',place(ell(12.5,10.8,9,32,12,half=True),p+n*4,n),'LensAmber','Brightwork')
# =============== bumpers =====================================================================================
def bumper(yo,ye,z0,sgn,name):
    """yo outermost y at centre, ye end of the side wrap"""
    R=92.;xs=750.;x=np.linspace(0,xs-R,60); D=24; yc=yo+sgn*(-1)*D; b=26*(x/650)**2
    a=np.c_[x,yc-sgn*b]; t=np.linspace(0,np.pi/2,30)[1:]; y1=a[-1,1]; c=np.c_[xs-R+R*np.sin(t),y1-sgn*(R+8)*(1-np.cos(t))]; d=np.c_[np.linspace(xs,xs+1.5,30)[1:],np.linspace(c[-1,1],ye,30)[1:]]
    h=gauss_poly(np.vstack([a,c,d]),16,n=220); H=np.vstack([(h*[-1,1])[::-1][:-1],h]); P_=np.c_[H,np.full(len(H),z0)]
    T=unit(np.gradient(P_,axis=0)); N=np.cross(T,[0,0,1.])*1.0; 
    if (N[len(N)//2]@np.array([0,sgn,0]))<0: N=-N
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P_,axis=0),axis=1))]; e=np.minimum(s,s[-1]-s); k=np.clip(e/120,0,1); sc=np.c_[np.maximum(np.sqrt(1-(1-k)**2),.10),np.maximum(np.sqrt(1-(1-k)**2)*.35+.65*k**.5,.12)]
    th=np.linspace(-1,1,25); pr=np.c_[52*th,24*np.maximum(1-np.abs(th)**2.6,0)**.62]; pr=np.vstack([pr,[(46,-5),(0,2),(-46,-5)]])
    put(name,orient(sweep(P_,N,pr,scale=sc)),'Chrome','Bumpers')
    j=np.abs(P_[:,0])<=20; q=np.c_[np.linspace(-19,19,9),np.interp(np.linspace(-19,19,9),P_[:,0][100:-100],P_[:,1][100:-100]),np.full(9,z0)]
    pr2=pr*[1.035,1]+[0,0]; pr2[:25,1]+=2.6; put(name+'_joint',orient(sweep(q,np.array([0,sgn,0.]),pr2)),'Chrome','Bumpers')
    B=Mesh()
    for x_ in (-318,318): B=B+place(ell(10,10,6,24,8,half=True),(x_,np.interp(x_,P_[60:-60,0],P_[60:-60,1])+sgn*22.5,z0-12),(0,sgn,.0))
    put(name+'_bolts',B,'Chrome','Bumpers')
    br=Mesh()
    for x_ in (-420,420): br=br+boxm(x_,yc-sgn*75,z0,45,120,14)
    put(name+'_brackets',br,'Black','Bumpers')
bumper(-670,-372,440,-1,'bumper_front'); bumper(3420,3134,465,1,'bumper_rear')
# number plates (fictional registration, 1959-type Soviet layout)
def plate(w,h,lines,sizes,name,pos,n):
    o=Polygon(rrect(w,h,9)); m=lambda q:place(q,pos,n)
    put(name,m(extrude(o,3)),'PlateBlack','Plates'); T=extrude(o.buffer(-4).difference(o.buffer(-7)),1,3)
    for (s,y),z in zip(lines,sizes): T=T+text(s,NAR,z,1.2,space=1.12).move((0,y,3.6))
    put(name+'_legend',m(T),'PlateWhite','Plates')
plate(430,106,[('64-08 \u041c\u041a\u0412',0)],[96],'plate_front',(0,-683,407),(0,-1,0)); 
yt=float(TAILF(618,0)[1]); plate(268,168,[('64-08',34),('\u041c\u041a\u0412',-42)],[84,72],'plate_rear',(0,yt+20,622),(0,1,.06))
put('plate_rear_bracket',boxm(0,yt+8,622,150,22,60),'Black','Plates')
# =============== tail ==============================================================================================
zz_=np.array([884,860,806,736,690,636,592,567,554]);xo=pch(*zip(zz_[::-1],np.array([704,713,726,738,742,741,733,720,704])[::-1]));xi=pch(*zip(zz_[::-1],np.array([694,684,668,657,653,654,665,680,700])[::-1]))
za=554+330*(1-np.cos(np.linspace(0,np.pi,60)))/2; ol=np.vstack([np.c_[xo(za),za],np.c_[xi(za),za][::-1][1:-1]]); ol=resample(gauss_poly(np.vstack([ol,ol[:1]]),5,n=300),n=181,closed=True)
ol=ol[:180]; oc=ol.mean(0); y0=lambda x,z: tedge(z)+9
grow=lambda k: np.array(Polygon(ol).buffer(k,quad_segs=6).exterior.coords)
def bez():
    A=resample(grow(1.5),n=161,closed=True); rows=[]
    for k,dy in ((1.5,-14),(2.5,2),(2.0,10),(0,14),(-3.5,14.5),(-6,11),(-6.5,4)):
        o=resample(grow(k),n=181,closed=True); i=np.argmin(np.abs(o[:,1]-oc[1])+1e3*(o[:,0]<oc[0])); o=np.roll(o,-i,0); rows.append(np.c_[o[:,0],y0(o[:,0],o[:,1])+dy,o[:,1]])
    P_=np.array(rows); n=P_.shape[1]; F=[(i*n+j,(i+1)*n+j,(i+1)*n+(j+1)%n,i*n+(j+1)%n) for i in range(len(rows)-1) for j in range(n)]; M=Mesh(P_.reshape(-1,3),F)
    f=M.F[3*n+0]; c=M.V[list(f)]; nn=np.cross(c[1]-c[0],c[2]-c[0]); 
    return M if nn[1]>0 else Mesh(M.V,[q[::-1] for q in M.F])
both('tail_lamp_bezel',bez(),'Chrome','Tail')
def tb(x,z):
    r=np.hypot(x-697,z-596); return 13*np.clip(1-(r/27)**4,0,1)**.5-3.2*np.exp(-((z-750)/2.6)**2)-3.2*np.exp(-((z-643)/2.6)**2)+.5*np.cos(z/3.2*np.pi)*(r>30)*(np.abs(z-748)>8)*(np.abs(z-647)>8)
lo=resample(grow(-6),n=181,closed=True)
both('tail_lamp_lens',dome(lo,15,lambda x,z:y0(x,z)+9,64,2.6,.6,tb),'LensRed','Tail')
both('tail_lamp_reflector',dome(resample(grow(-8),n=121,closed=True),1,lambda x,z:y0(x,z)-3,6),'Mirror','Tail')
rv=np.array([560.,0,616.]); ry=float(TAILF.P[np.argmin(np.abs(TAILF.U-616)),np.argmin(np.abs(TAILF.P[50,:,0]-560)),1])
both('reversing_lamp_bezel',orient(lathe([(41,-4),(42,6),(39,16),(35,19),(33,17),(32,8),(10,2)],72,(0,1,0))).move((560,ry,616)),'Chrome','Tail'); both('reversing_lamp_lens',place(ell(33.5,33.5,17,64,16,half=True),(560,ry+14,616),(0,1,0)),'LampGlassClear','Tail'); both('reversing_lamp_reflector',place(ell(30,30,3,40,8),(560,ry+9,616),(0,1,0)),'Mirror','Tail')
# boot handle (body colour), lock
q=float(np.interp(-792,-LID.P[150:,0,2],LID.P[150:,0,1])); QH=q; nl=(0,1,.10)
def hexa(w,h,c): return Polygon([(-w,-h*.36),(-c,-h*.45),(-c*.28,-h),(c*.28,-h),(c,-h*.45),(w,-h*.36),(w,h*.36),(c,h*.45),(c*.28,h),(-c*.28,h),(-c,h*.45),(-w,h*.36)]).buffer(-3).buffer(3)
lay=[(1.0,9),(1.0,24),(.96,30),(.86,33)]; H=Mesh(); rr=[resample(np.array(hexa(200*k**.4,34*k,88*k**.5).exterior.coords),n=121,closed=True) for k,_ in lay]
P_=np.array([np.c_[r_,np.full(len(r_),d)] for r_,(_,d) in zip(rr,lay)]); n=P_.shape[1]; H=orient(Mesh(P_.reshape(-1,3),[(i*n+j,i*n+(j+1)%n,(i+1)*n+(j+1)%n,(i+1)*n+j) for i in range(3) for j in range(n)]+[tuple(range(n))[::-1],tuple(range(3*n,4*n))]))
put('boot_handle',place(H,(0,q-2,792),nl),'Paint','Tail'); put('boot_handle_seal',place(extrude(hexa(195,29,84),14),(0,q-4,792),nl),'Rubber','Tail')
# script on the lid
def script(s,xc,uc,size):
    m=text(s,BRUSH,size,3.2,8); w=m.V[:,0].max()-m.V[:,0].min(); l=m.V[:,0].min()
    bar=np.array([(l-26,-size*.30),(l+w*.35,-size*.30),(l+w+10,-size*.27),(l+w+10,-size*.33),(l+w*.35,-size*.37),(l-10,-size*.36)]); m=m+extrude(Polygon(bar),3.2,-1.6)
    x=np.clip(-(xc-m.V[:,0]) if False else (xc+m.V[:,0]*1.0),0,660); u=uc-m.V[:,1]; p=LID(u,x); n=LID.normal(u,x); V=p+n*(m.V[:,2]+1.4)[:,None]
    return Mesh(V*[-1,1,1],[f for f in m.F])
us=float(np.interp(3272,LID.P[:200,0,1],LID.U[:200])); sc_=script('Moskvich',345,us,98); put('script_moskvich',sc_,'Chrome','Tail')
# C-pillar parking lamps
uv=CABIN.inv((1,2),[(2258,1274)],vr=(CABIN.vfe,CABIN.vre+60)); p=CABIN(*uv.T)[0]; n=CABIN.normal(*uv.T)[0]
both('pillar_lamp_base',place(ell(29,13,7,40,10,half=True),p-n,n),'Chrome','Brightwork'); both('pillar_lamp_lens',place(ell(23,9.5,13,40,12,half=True),p,n),'LensRed','Brightwork')
# =============== door handles, wipers, mirror, vent =======================================================
for nm,yc in (('f',1385),('r',2222)):
    ys=np.linspace(yc-72,yc+58,40); uv=on_side(np.c_[ys,np.full(40,934 if nm=='f' else 929)]); p=BODY(uv[:,0],uv[:,1]); n=BODY.normal(uv[:,0],uv[:,1]); t=(ys-yc+72)/130
    off=30*np.sin(np.pi*np.clip(t*.93+.05,0,1))**.45; k=.55+.45*np.sin(np.pi*np.clip(t*.8+.12,0,1)); pth=p+n*off[:,None]
    m=orient(sweep(pth,n,rrect(17,9,4.2,5),scale=np.c_[k,np.ones(40)]))
    e=p[-3]+n[-3]*8; m=m+place(orient(lathe([(0,-10),(16,-10),(15,14),(13,20),(12,20.5)],40,(0,0,1))),e,n[-3])+place(ell(11,11,7,32,10,half=True),e+n[-3]*20,n[-3])+place(ell(15,11,6,32,10,half=True),p[1],n[1])
    both('door_handle_'+nm,m,'Chrome','Brightwork')
uv=CABIN.inv((1,2),[(0,0)]) if False else None
def onws(x,z,off): uv=CABIN.inv((0,2),[(abs(x),z)],vr=(0.,CABIN.vfe-5)); p=CABIN(*uv.T)[0];n=CABIN.normal(*uv.T)[0]; s=np.array([np.sign(x) or 1,1,1]); return p*s+n*s*off,n*s
wm=Mesh();wr=Mesh()
for xp,xt,xh in ((190,-215,30),(-275,-590,-430)):
    zc=float(np.interp(abs(xp),[0,620],[1008,950])); pv=np.array([xp,ws(xp,zc)-46,zc+6]); wm=wm+orient(lathe([(0,-20),(13,-20),(12,8),(9,16),(0,18)],28,(0,-.55,.83)).move(pv))
    zb=lambda x:1036-64*(abs(x)/620)**2.2+26
    a=np.linspace(xt,xt+350,24); bl_=np.array([onws(x,zb(x)+(x-xt)*.03,13)[0] for x in a]); nb=np.array([onws(x,zb(x),13)[1] for x in a])
    wm=wm+orient(sweep(bl_+nb*4,nb,rrect(5,7,1.5,2))); wr=wr+orient(sweep(bl_-nb*4,nb,np.array([(-3,3),(3,3),(1,-7),(-1,-7)])))
    mid=bl_[12]+nb[12]*9; h=pv+np.array([0,-8,14]); wm=wm+orient(sweep(resample(np.array([h,(h*.45+mid*.55)+nb[12]*8,mid]),n=16),nb[12],rrect(9,5,2,3),scale=np.linspace(1.25,.7,16)[:,None]*np.ones((1,2))))
put('wipers',wm,'Chrome','Brightwork'); put('wiper_rubbers',wr,'Rubber','Brightwork')
xv=np.linspace(-205,205,40); yv=402+14*(xv/205)**2; uv=on_top(np.c_[yv,np.abs(xv)]); pv=BODY(uv[:,0],uv[:,1]);pv[:,0]=xv; put('cowl_vent',sweep(pv,(0,0,1),rrect(24,3,1.2,3)),'Black','Brightwork')
gv=Mesh()
for x in np.linspace(-196,196,50):
    uv=on_top([(402+14*(x/205)**2,abs(x))]); gv=gv+boxm(x,402+14*(x/205)**2,BODY(*uv.T)[0][2]+1.4,2.2,21,1.6)
put('cowl_vent_grille',gv,'Alu','Brightwork')
# optional period accessory mirror (hidden in renders: early domestic cars left the factory without one)
uv=on_top([(770,672)]); p=BODY(*uv.T)[0]; put('OPTIONAL_door_mirror',orient(tube(np.array([p,p+[25,-10,60],p+[45,0,95]]),5))+place(ell(55,55,24,40,14,half=True),p+[60,0,115],(0,-1,0)),'Chrome','Optional')
