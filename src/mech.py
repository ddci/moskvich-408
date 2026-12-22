"""Wheels, interior and underbody."""
from details import *
# ================= wheels: 6.00-13 cross-ply on 13" pressed steel =======================
R0=306.; RW=78.
def tyre():
    half=[(176,60),(180,69),(188,74),(200,76.5),(214,78),(232,78.5),(250,77.5),(266,74.5),(280,70),(289,65),(295,60.5),(300,56),(303.2,50),(304.6,42),(305.4,30),(306,14),(306,0)]
    h=resample(gauss_poly(np.array(half),3,n=60),n=58); pr=np.vstack([h,(h*[1,-1])[::-1][1:]]); n=432
    a=np.linspace(0,2*np.pi,n,endpoint=False); r=np.broadcast_to(pr[:,0],(n,len(pr))).copy(); w=np.broadcast_to(pr[:,1],r.shape); 
    zig=3.2*np.sin(a*72)[:,None]
    tread=pr[:,0]>300.5
    for c in (-33,-12,12,33): r-=7*np.clip(1-((np.abs(w-c-zig)-1.6)/1.8),0,1)*tread
    sip=(np.abs(np.sin(a*72/1.0))[:,None]<.12)&(np.abs(w)>38)&(pr[:,0]>297); r=r-3.0*sip
    for rr in (222,226,230,262): r=r; w=w+np.sign(w)*1.3*np.exp(-((pr[:,0]-rr)/1.3)**2)
    # static deflection of the loaded tyre: ground plane 300 mm below hub
    y=np.cos(a)[:,None]*r; z=np.sin(a)[:,None]*r; dz=np.clip(-300.-z,0,None); w=w*(1+.012*dz*0+np.exp(-((a-1.5*np.pi)/.33)**2)[:,None]*.05*(pr[:,0]>235)); z=np.maximum(z,-300)
    m=len(pr); V=np.stack([w,y,z],-1).reshape(-1,3); F=[(i*m+j,((i+1)%n)*m+j,((i+1)%n)*m+j+1,i*m+j+1) for i in range(n) for j in range(m-1)]
    return orient_open(Mesh(V,F),(0,0,0))
def orient_open(M,c):
    """tyre-like open shell: faces must point away from the torus core"""
    t=M.tris(); p=M.V[t].mean(1); n=np.cross(M.V[t[:,1]]-M.V[t[:,0]],M.V[t[:,2]]-M.V[t[:,0]]); rad=np.hypot(p[:,1],p[:,2]); core=np.c_[np.zeros(len(p)),p[:,1]/rad*245,p[:,2]/rad*245]
    return M if ((p-core)*n).sum()>0 else Mesh(M.V,[f[::-1] for f in M.F])
rim=lathe([(150,-70),(178,-70),(181,-66),(178,-60),(168,-55),(160,-20),(150,0),(150,30),(163,50),(170,58),(178,60),(181,64),(181,68),(178,70.5),(173,69),(168,60),(163,53),(156,49),(150,45),(147,36),(144,25),(139,20),(131,20),(126,24),(123,34),(118,38),(110,38),(70,38),(50,38),(0,38)][::-1],128)
hc=lathe([(0,79),(8,79),(27,78),(31,76),(33,71.5),(37,69),(60,63.5),(85,57.5),(106,51.5),(114,48),(118,43.5),(119.5,39),(117,36)],128)
hm=text('\u041c',NAR,30,2).rot(np.array([[0,0,1],[1,0,0],[0,1,0]])).move((79.6,0,0))
def orient_x(M):
    t=M.tris(); n=np.cross(M.V[t[:,1]]-M.V[t[:,0]],M.V[t[:,2]]-M.V[t[:,0]]); return M if n[:,0].sum()>0 else Mesh(M.V,[f[::-1] for f in M.F])
rim,hc=orient_x(rim),orient_x(hc)
slot=Mesh()
for a in np.arange(8)*np.pi/4+np.pi/8:
    slot=slot+place(ell(19,4.6,1.4,24,6,half=True),np.array([20.0,135*np.cos(a),140*np.sin(a)]),(1,0,0),up=(0,np.cos(a),np.sin(a)))
valve=tube(np.array([[40,0,-150],[52,0,-152],[66,0,-156]]),4)
T_=tyre(); drum=orient_x(lathe([(0,20),(125,20),(128,16),(128,-30),(120,-34),(0,-34)],72))
for ax,yy,tr in (('front',0,TF),('rear',WB,TR)):
    for sd,sg in (('L',1),('R',-1)):
        for nm,m,mt in (('tyre',T_,'Tyre'),('rim',rim,'WheelPaint'),('hubcap',hc,'Chrome'),('hubcap_emblem',hm,'Chrome'),('rim_slots',slot,'Black'),('valve',valve,'Rubber'),('brake_drum',drum,'CastIron')):
            q=m if sg>0 else m.rot(rotz(np.pi)); put(f'{nm}_{ax}_{sd}',q.move((sg*tr/2,yy,300)),mt,'Wheels')
# ================= underbody ===========================================================
def housing(yc,r,x0,x1,z0=250):
    a=np.linspace(0,np.pi,40); o=np.c_[yc-r*np.cos(a),300+r*np.sin(a)]; V=[];F=[]
    P_=np.array([np.c_[np.full(40,x),o] for x in np.linspace(x0,x1,6)]); M=grid_mesh(P_); k=len(M.V); cap=Mesh(np.c_[np.full(40,x0),o],[tuple(range(40))]); return M+cap
both('wheelhouse_front',housing(22,350,470,722),'Undercoat','Underbody'); both('wheelhouse_rear',housing(2402,318,470,722),'Undercoat','Underbody')
fl=extrude(shapely.union_all([box(-688,455,688,2030),box(-468,430,468,2790),box(-468,-420,-455,460),box(455,-420,468,460)]),6,300); put('floor_pan',fl,'Undercoat','Underbody')
tn_=np.array([(-140,304),(-120,392),(-70,430),(70,430),(120,392),(140,304)]); put('tunnel',sweep(np.array([[0,430,0],[0,900,-20],[0,2050,-70]],float),(0,0,1),np.vstack([tn_*[1,1],[(134,300),(66,424),(-66,424),(-134,300)]])),'Undercoat','Underbody')
u=Mesh()
for s in (-1,1): u=u+boxm(s*330,-20,326,60,840,60,8)+boxm(s*400,2800,372,55,780,46,8)+boxm(s*672,1250,300,40,1500,40,8)
u=u+boxm(0,-10,300,760,110,62,14)+boxm(0,1050,287,560,60,30,6); put('subframe_rails',u,'Undercoat','Underbody')
en=boxm(0,120,430,240,560,190,20)+boxm(0,150,300,210,420,110,28)+boxm(0,560,345,200,330,160,40)+lathe([(0,0),(60,0),(48,260),(0,260)][::-1],32,(0,1,0)).move((0,720,345)); put('engine_gearbox',en,'CastIron','Underbody')
dr=tube(np.array([[0,960,338],[0,1600,318],[0,2270,300]],float),32,20)+ell(135,150,128,36,18).move((0,2400,300))+tube(np.array([[-560,2400,300],[0,2400,300],[560,2400,300]],float),36,20); put('driveshaft_axle',dr,'CastIron','Underbody')
sp_=Mesh()
for s in (-1,1):
    y=np.linspace(1880,2960,30); z=235+75*((y-2400)/540)**2
    for k,l in enumerate((1.,.78,.55,.34)):
        j=np.abs(y-2400)<=540*l+1; sp_=sp_+sweep(np.c_[np.full(j.sum(),s*480.),y[j],z[j]-k*7],(0,0,1),rrect(45,6,1,2))
    sp_=sp_+tube(np.array([[s*430.,2440,250],[s*400,2560,560]]),26,18)
    sp_=sp_+boxm(s*420,20,238,300,70,26,8)+boxm(s*440,5,330,210,55,24,8)+tube(np.array([[s*430.,-8+52*np.cos(t),245+t*8.5] if False else [s*400+52*np.cos(t),0+52*np.sin(t),252+t*4.4] for t in np.linspace(0,2*np.pi*5,120)]),7,8)
put('suspension',sp_,'Black','Underbody')
ex=tube(smooth_through([(-150,250,330),(-190,520,255),(-230,900,250),(-240,1250,250)],40),20,16)+ell(75,260,42,32,16,pw=.8).move((-240,1480,250))+tube(smooth_through([(-240,1700,250),(-270,2050,262),(-330,2250,420),(-335,2520,420),(-335,2900,318),(-335,3345,318)],70),17,16); put('exhaust',ex,'Exhaust','Underbody')
put('fuel_tank',boxm(130,3010,352,560,360,88,24),'Black','Underbody')
both('mud_flap',extrude(Polygon(rrect(185,235,10)),5).rot(rotx(np.pi/2)).move((620,2803,262)),'Rubber','Underbody')
hk=tube(smooth_through([(-250,-380,318),(-250,-470,306),(-250,-520,292),(-250,-512,268),(-250,-485,272)],30),7,10); put('tow_hook',hk,'Black','Underbody')
fw=boxm(0,454,622,1330,8,672); put('firewall',fw,'Undercoat','Underbody'); put('boot_floor',boxm(0,2990,398,1330,640,8),'Undercoat','Underbody'); put('rear_bulkhead',boxm(0,2560,680,1280,10,520),'Trim','Interior')
# ================= interior ================================================================
put('carpet',extrude(shapely.union_all([box(-672,470,672,2020),box(-470,2000,470,2300)]),5,308),'Carpet','Interior')
def cushion(w,l,h,r=38,pl=12,amp=4.):
    """pleated seat squab, local z up"""
    x=np.linspace(-1,1,90);y=np.linspace(-1,1,50); X,Y_=np.meshgrid(x,y,indexing='ij'); e=lambda q:np.clip(1-np.abs(q)**7,0,1)**.42; H=h*(.30+.70*e(X)*e(Y_)); X=X*w/2;Y_=Y_*l/2
    H=H-amp*np.abs(np.cos(X/(w/pl)*np.pi))**6*(np.abs(Y_)<l*.40)*(np.abs(X)<w*.44)+10*np.cos(X/w*np.pi)*np.cos(Y_/l*np.pi)
    n,m=X.shape; top=np.stack([X,Y_,H],-1); bot=top.copy(); bot[...,2]=0; V=np.vstack([top.reshape(-1,3),bot.reshape(-1,3)]); G=grid_mesh(top).F; F=G+[tuple(i+n*m for i in f[::-1]) for f in G]; 
    be=boundary_edges(G); F+=[(b,a,a+n*m,b+n*m) for a,b in be]; return orient(Mesh(V,F))
pip=lambda w,l,h:tube(np.c_[rrect(w*.97,l*.97,40,8),np.full(32,h)],5,8,closed=True)
def seat(x,y,z,w,l,bh,rec,nm):
    c=cushion(w,l,150,pl=max(8,int(w/48))).rot(rotx(np.radians(6))).move((x,y,z)); b=cushion(w,bh,120,pl=max(8,int(w/48))).rot(rotx(np.pi/2+0)).rot(rotx(0)).rot(rotx(-np.radians(rec))).move((x,y+l/2+20,z+110+bh/2*.94)); 
    put(nm+'_cushion',c,'Vinyl','Interior'); put(nm+'_back',b,'Vinyl','Interior'); return b
for nm,x in (('seat_driver',330),('seat_passenger',-330)):
    seat(x,1130,372,610,500,440,14,nm); put(nm+'_frame',boxm(x,1130,348,520,430,70,14),'Black','Interior')
seat(0,1960,372,1240,500,455,16,'rear_bench'); put('rear_seat_base',boxm(0,1970,345,1180,430,76,14),'Black','Interior')
# door cards: three bands following the door skins
for nm,pp,y0_,y1_ in (('door_f',P['door_f'],700,1455),('door_r',P['door_r'],1520,2300)):
    for bn,z0,z1,mt in (('lower',372,560,'Vinyl'),('band',563,690,'VinylLight'),('upper',693,868,'Vinyl'),('sill',871,948,'Paint')):
        q=poly(SIDE([(y0_,z0),(y1_,z0)]),SIDE([(y1_,z0),(y1_,z1)]),SIDE([(y1_,z1),(y0_,z1)]),SIDE([(y0_,z1),(y0_,z0)])).difference(ARo.buffer(30)).intersection(pp.buffer(-8))
        m=trim(BODY,q,ulB[::2],vlB[::2]); d=38 if bn!='sill' else 24; m=Mesh(m.V-m.N*d,[f[::-1] for f in m.F],-m.N); both(f'{nm}_card_{bn}',m,mt,'Interior')
    ax=.5*(y0_+y1_)+120
    both(nm+'_armrest',orient(tube(smooth_through([(700,ax-120,700),(652,ax-95,700),(645,ax,700),(652,ax+95,700),(700,ax+120,700)],30),15,14)),'Black','Interior')
    cr=orient(lathe([(0,0),(20,0),(20,8),(14,14),(0,16)][::-1],32,(-1,0,0))).move((705,ax-250,640))+tube(np.array([[684.,ax-250,640],[676,ax-265,600],[672,ax-280,560]]),6,10)+ell(9,9,9,16,10).move((662,ax-282,558)); both(nm+'_crank',cr,'Chrome','Interior')
    hd=orient(lathe([(0,0),(17,0),(15,9),(0,12)][::-1],32,(-1,0,0))).move((702,ax-200,790))+tube(np.array([[686.,ax-200,790],[678,ax-170,806],[676,ax-120,822]]),6,10); both(nm+'_inner_handle',hd,'Chrome','Interior')
# dashboard: section swept across the car, front edge following the windscreen
def dash(sec,x0,x1,n=80,gap=0):
    xs_=np.linspace(x0,x1,n); P_=np.array([[(x,y+110*(abs(x)/620)**2.4*(1-np.clip((y-560)/260,0,1)),z-(14*(abs(x)/620)**2)) for y,z in sec] for x in xs_]); k=len(sec); M=Mesh(P_.reshape(-1,3),[(i*k+j,(i+1)*k+j,(i+1)*k+(j+1)%k,i*k+(j+1)%k) for i in range(n-1) for j in range(k)]+[tuple(range(k)),tuple(range((n-1)*k,n*k))[::-1]]); return orient(M)
top_=[(470,990),(600,996),(740,1000),(790,994),(803,978),(800,962),(770,955),(470,955)]
put('dash_top_pad',dash(resample(gauss_poly(np.array(top_+top_[:1],float),6,n=60),n=60)[:-1],-585,585),'BlackPad','Interior')
put('dash_face',dash([(792,958),(812,850),(770,846),(750,956)],-622,60),'Paint','Interior'); 
put('dash_lower',dash([(818,848),(822,842),(824,770),(816,762),(700,762),(700,848)],-622,622),'BlackPad','Interior')
rib=Mesh()
for z in np.arange(772,846,7.4): rib=rib+sweep(np.c_[np.linspace(-600,600,30),825-(z-770)*.05+0*np.linspace(0,1,30),np.full(30,z)],(0,1,0),rrect(3.4,3,1,2))
put('dash_lower_ribs',rib,'Black','Interior')
# instrument binnacle in front of the driver
cx=335.; bn_=Polygon(rrect(410,150,24)); hood_=extrude(bn_.difference(Polygon(rrect(366,112,16))),92).rot(rotx(-np.pi/2)); 
def fd(m,z=905,y=770,til=-.14): return m.rot(rotx(til)).move((cx,y,z))
R90=np.array([[-1,0,0],[0,0,1],[0,1,0]]);  # local xy -> faces the driver (+y), reads left-to-right for the driver
hood_=extrude(bn_.difference(Polygon(rrect(366,112,16))),92).rot(R90); put('instrument_binnacle',orient(fd(hood_)),'BlackPad','Interior')
put('instrument_face',fd(extrude(Polygon(rrect(368,114,16)),4,30).rot(R90)),'GaugeFace','Interior'); 
G=Mesh(); G2=Mesh()
for i in range(13):
    t=(i/12-.5)*2; G=G+extrude(Polygon([(-1.6,0),(1.6,0),(1.2,15 if i%2==0 else 9),(-1.2,15 if i%2==0 else 9)]),1,34.2).rot(rotz(-t*.55)).move((t*118,14-10*t*t,0))
for i,s_ in enumerate(('0','20','40','60','80','100','120')): t=(i/6-.5)*2; G=G+text(s_,NAR,13,.6).move((t*122,38-10*t*t,34.8))
for s_ in (-1,1): el=Polygon(np.c_[52*np.cos(np.linspace(0,6.283,60)),20*np.sin(np.linspace(0,6.283,60))]); G2=G2+extrude(el.difference(el.buffer(-2.4)),2.6,34).move((s_*108,-26,0)); G=G+extrude(Polygon([(-1,-12),(1,-12),(.5,12),(-.5,12)]),1,34.2).rot(rotz(.5)).move((s_*108,-26,0))
G2=G2+extrude(Polygon(rrect(368,114,16)).difference(Polygon(rrect(362,108,13))),5,32); G=G+extrude(box(-24,-32,24,-18),1.2,34)
put('gauge_markings',fd(G.rot(R90)),'GaugeInk','Interior'); put('gauge_rings',fd(G2.rot(R90)),'Chrome','Interior'); put('speedo_needle',fd(extrude(Polygon([(-1.2,-2),(1.2,-2),(.4,38),(-.4,38)]),1.2,36).rot(rotz(.5)).move((-112,2,0)).rot(R90)),'NeedleRed','Interior')
gl=boxm(-420,806,905,330,6,78,2.8); put('glovebox_lid',gl,'Paint','Interior'); gr=Mesh()
for x in np.linspace(-205,-75,27): gr=gr+boxm(x,805,905,2.4,8,56)
put('radio_speaker_grille',gr,'Alu','Interior')
kn=Mesh()
for x in (-10,-80,-150,560): kn=kn+orient(lathe([(0,0),(11 if x!=-80 else 17,0),(11 if x!=-80 else 17,14),(9,18),(0,19)][::-1],28,(0,1,0))).move((x,824,806))
put('dash_knobs',kn,'Chrome','Interior')
# steering: two-spoke wheel with a half-diameter horn ring
sc0=np.array([cx,1000.,868.]); sn=unit(np.array([0,.80,.60])); 
def st(m): return place(m,sc0,sn)
aa=np.linspace(0,2*np.pi,120,endpoint=False); put('steering_wheel_rim',st(tube(np.c_[205*np.cos(aa),205*np.sin(aa),0*aa],11.5,14,closed=True)),'BlackGloss','Interior')
sk_=Mesh()
for s_ in (-1,1): sk_=sk_+sweep(smooth_through([(0,-4,-40),(s_*70,2,-32),(s_*140,-16,-12),(s_*201,-34,0)],24),(0,0,1),rrect(38,13,5,3),scale=np.linspace(1.25,.55,24)[:,None]*np.ones((1,2)))
sk_=sk_+ell(52,42,24,32,12).move((0,0,-38)); put('steering_wheel_spokes',st(orient(sk_)),'BlackGloss','Interior'); put('horn_ring',st(tube(np.c_[128*np.cos(aa),128*np.sin(aa),0*aa-10],4,10,closed=True)),'Chrome','Interior')
put('horn_badge',st(extrude(Polygon(np.c_[30*np.cos(aa),12*np.sin(aa)]),3,-16)),'EnamelRed','Interior')
put('steering_column',orient(tube(np.array([sc0-sn*45,sc0-sn*420]),24,20)),'BlackGloss','Interior'); put('gear_lever',orient(tube(smooth_through([sc0-sn*110,sc0-sn*108+[-90,0,16],sc0-sn*92+[-210,0,62]],24),6,10))+ell(13,13,13).move(sc0-sn*92+[-216,0,64]),'BlackGloss','Interior')
pd=Mesh()
for x in (240,330,430): pd=pd+boxm(x,640,410,52,12,60,5)+tube(np.array([[x,640,440],[x,600,560.]]),6,8)
put('pedals',pd,'Black','Interior')
# headlining, parcel shelf, mirror, visors
hl=trim(ROOF,Polygon([(815,-30),(2380,-30),(2230,RV-62),(960,RV-62)]).intersection(box(0,0,5000,RV)),ROOF.U[::8],np.arange(0,RV,30.)); hl=Mesh(hl.V-hl.N*24,[f[::-1] for f in hl.F],-hl.N); put('headlining',full(hl),'Headlining','Interior')
xq=np.linspace(-600,600,50); sh_=np.array([[(x,2250,948),(x,float(bl(x,955))-22,955)] for x in xq]); put('parcel_shelf',thicken(Mesh(sh_.reshape(-1,3),grid_mesh(sh_).F,np.tile([0,0,1.],(100,1))),6),'VinylLight','Interior')
mp=np.array([0,ws(0,1330)+70,1318.]); put('interior_mirror',boxm(*mp,205,12,52,5.9),'Black','Interior'); put('interior_mirror_glass',boxm(mp[0],mp[1]+6.4,mp[2],192,2,42),'Mirror','Interior'); put('interior_mirror_stem',tube(np.array([mp,mp+[0,-4,36],mp+[0,10,82]]),5,10),'Chrome','Interior')
for nm,s_ in (('L',1),('R',-1)): put('sun_visor_'+nm,boxm(0,0,0,430,120,14,6.5).rot(rotx(.35)).move((s_*300,885,1372)),'Headlining','Interior')
