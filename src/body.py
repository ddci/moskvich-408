"""Moskvich 408 body definition.  Every station/height below was read off the calibrated
drawings (drawing B: 2.393 mm/px along, 2.342 mm/px up; drawing A front/rear: 2.768 mm/px)
and cross-checked on photographs.  See README.md for what is verified vs estimated."""
from geom import *
NOSE,TAIL=-646.,3352.
WB,TF,TR=2400.,1237.,1227.
# ---- feature lines along the car (y = mm aft of front axle) ------------------------------
zM=pch((-646,836),(-640,857),(-617,882),(-585,908),(-534,936),(-378,970),(-139,992),(100,1006),(340,1015),(412,1020),(700,1040),(1500,1050),(2400,1040),(2704,1000),(2850,972),(2972,942),(3120,898),(3211,870),(3300,843),(3352,828))
zT=pch((-646,836),(-640,850),(-617,868),(-585,884),(-521,905),(-378,926),(-139,938),(364,948),(663,957),(1488,950),(2338,947),(2972,908),(3352,870))
xT=pch((-646,560),(-560,574),(-378,592),(0,626),(364,661),(640,680),(1488,690),(2338,689),(3000,691),(3352,699))
zC=pch((-646,834),(-640,835),(-521,843),(0,838),(663,824),(1488,804),(2338,782),(2972,759),(3352,736))
def xC(y):
    y=np.asarray(y,float); w=pch((-646,744),(-400,749),(200,755),(1200,758),(2000,757),(2900,750),(3352,741))(y)
    R=62.; d=np.clip((NOSE+R-y)/R,0,1); return w-R*(1-np.sqrt(np.maximum(1-d*d,0)))
xU=pch((-646,650),(-500,690),(-139,704),(364,708),(700,706),(1488,706),(2338,706),(2972,704),(3352,703))
zU=pch((-646,836),(-600,868),(-521,896),(-139,922),(364,905),(700,890),(1488,878),(2338,862),(2972,806),(3352,762))
finh=pch((-646,0),(2250,0),(2500,6),(2800,16),(2972,28),(3150,46),(3352,64))
zB=pch((-646,300),(400,281),(2000,281),(2700,300),(2850,345),(3247,372),(3352,380))   # lower edge
def side_x(y,z):
    """flank below the belt crease: x at height z"""
    xc=xC(y); zc=zC(y); d=np.clip((zc-z)/(zc-280),0,1.15); return xc-15*d-26*d**2.6
# ---- wheel openings (outer edge of the pressed lip) ----------------------------------------
ARCH_F=smooth_through([(-352,300),(-350,360),(-340,440),(-317,508),(-279,569),(-208,636),(-137,672),(-19,694),(76,687),(170,655),(250,599),(312,517),(359,423),(398,335),(416,281)],260)
ARCH_R=smooth_through([(2400+a,z) for a,z in [(-392,281),(-369,360),(-315,458),(-251,530),(-165,579),(-79,601),(6,604),(115,587),(221,541),(307,478),(368,392),(396,345)]],260)
def arch_poly(c,inset):
    p=Polygon(np.vstack([c,[(c[-1,0]+0,100),(c[0,0]-0,100)]])); return p.buffer(-inset,join_style='round') if inset else p
_af,_ar=LineString(ARCH_F),LineString(ARCH_R); _pf,_pr=arch_poly(ARCH_F,0),arch_poly(ARCH_R,0)
def lip(y,z):
    """pressed wheel-arch lip: raised roll just inside the arch line, blending out over ~30 mm"""
    sh=np.shape(y); y=np.ravel(np.broadcast_to(y,np.broadcast_shapes(sh,np.shape(z)))); z=np.ravel(z); pt=shapely.points(y,z); o=np.zeros(len(y))
    for l,p,cx in ((_af,_pf,0),(_ar,_pr,2400)):
        near=np.abs(y-cx)<520
        d=shapely.distance(l,pt[near])*np.where(shapely.contains(p,pt[near]),-1,1)   # + outside the arch
        o[near]+=8.5*np.where(d>0,np.exp(-(d/13)**2),1.0)
    return o
LIP=22.
# ---- lower body loft ------------------------------------------------------------------------
def cluster(n,p=1.6):       # samples on [0,1] dense at both ends
    t=np.linspace(0,1,n); a=t**p/(t**p+(1-t)**p); return .35*t+.65*a
def bow(x): return 34*(np.abs(x)/757.)**2.2
def make_body():
    d=np.r_[0,1.2,3,5.5,9,13,18,24,31,39,48,58,69,81,94,108,123,139]; Y=np.unique(np.r_[NOSE+d,np.arange(-500,TAIL,7.),TAIL,3400])
    a,b,c=cluster(70),cluster(34),cluster(90); S=[]
    for y in Y:
        zc,xc=float(zC(y)),float(xC(y)); z=zc-(zc-255)*a[::-1]; p1=np.c_[side_x(y,z)+0,z]
        C=np.array([xc,zc]);T=np.array([float(xT(y)),float(zT(y))]);U=np.array([float(xU(y)),float(zU(y))])
        U[0]=min(U[0],xc); t=b[:,None]; p2=(1-t)**2*C+2*t*(1-t)*U+t*t*T
        x=T[0]*(1-c); h=float(finh(y)); zm=float(zM(y)); q=x/T[0]
        z3=zm-(zm-(T[1]-h))*q**(2.3)+h*sstep((x-(T[0]-52))/52)**1.3
        S.append(np.vstack([p1,p2[1:],np.c_[x,z3][1:]]))
    S=np.array(S)
    for _ in range(3): S[:,1:-1]=(S[:,:-2]+2*S[:,1:-1]+S[:,2:])/4   # rounds the pressed creases
    ref=S[np.searchsorted(Y,1500)]; V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(ref,axis=0),axis=1))]
    P=np.zeros(S.shape[:2]+(3,)); P[...,0]=S[...,0]; P[...,2]=S[...,1]
    P[...,2]+=np.where(S[...,1]>850,5.5*np.exp(-(S[...,0]/12.)**2)*(sstep((Y+140)/330)*(Y<700))[:,None],0)   # centre spear on the bonnet
    n1=len(a); f=np.clip((-250-Y)/(-250-NOSE),0,1)[:,None]**1.5
    P[...,1]=Y[:,None]+bow(S[...,0])*f
    P[:,:n1,0]+=lip(P[:,:n1,1],P[:,:n1,2]).reshape(len(Y),n1)*np.clip((V[n1-1]-V[:n1])/60,0,1)
    B=Surf(Y,V,P); B.vC=V[n1-1]; B.vT=V[n1+len(b)-2]; B.vM=V[-1]; return B
BODY=make_body()
def on_side(yz,shoulder=True):
    """(y,z) seen from the side -> params"""
    return BODY.inv((1,2),yz,vr=(0.,BODY.vT if shoulder else BODY.vC))
def on_top(yx): return BODY.inv((1,0),yx,vr=(BODY.vC,BODY.vM))
# ---- front fascia (grille plane + swept chrome ends) -------------------------------------
diag=pch((480,-420),(500,-424),(585,-447),(655,-471),(726,-508),(780,-549),(823,-594),(845,-606))
def make_fascia():
    Z=np.linspace(478,846,60); P=[]
    for z in Z:
        yd=float(diag(z)); yd=-546+6*float(np.logaddexp(0,(yd+546)/6.)); q_=BODY.inv((1,2),[(yd,min(z,826.))],vr=(0.,BODY.vC)); xs=float(BODY(*q_.T)[0,0])-4; yc=-562+(800-z)*.012
        x=np.linspace(0,655,80); a=np.c_[x,yc+12*(x/655)**2]
        p0=a[-1]; c=np.array([xs-14,p0[1]+12]); e=np.array([xs,yd]); t=np.linspace(0,1,40)[1:,None]
        P.append(gauss_poly(np.vstack([a,(1-t)**2*p0+2*t*(1-t)*c+t*t*e]),10,n=240))
    P=np.array(P); Q=np.stack([P[...,0],P[...,1],np.broadcast_to(Z[:,None],P.shape[:2])],-1)
    V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q[30],axis=0),axis=1))]; return Surf(Z,V,Q,flip=True)
FASCIA=make_fascia()
# ---- front apron ------------------------------------------------------------------------------
def make_apron():
    Z=np.linspace(286,496,50); P=[]; back=pch((286,150),(310,118),(350,80),(400,42),(450,14),(496,0))
    for z in Z:
        f=-572+float(back(z)); xs=float(side_x(-420.,z)); xs2=float(side_x(-300.,z)); t=np.linspace(0,np.pi/2,60)
        R=125.; x=np.linspace(0,xs-R,60); fr=np.c_[x,f+24*(x/650)**2]
        yb=fr[-1,1]; co=np.c_[xs-R+R*np.sin(t),yb+(R+20)*(1-np.cos(t))]; sd=np.array([[xs2,-300.]])
        P.append(gauss_poly(np.vstack([fr,co[1:],sd]),14,n=260))
    P=np.array(P); Q=np.stack([P[...,0],P[...,1],np.broadcast_to(Z[:,None],P.shape[:2])],-1)
    Q[...,0]+=lip(Q[...,1],Q[...,2]).reshape(Q.shape[:2])*np.clip((Q[...,1]+430)/60,0,1)
    V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q[40],axis=0),axis=1))]; return Surf(Z,V,Q,flip=True)
APRON=make_apron()
# ---- tail face -----------------------------------------------------------------------------------
tedge=pch((330,3262),(372,3280),(430,3312),(520,3328),(600,3333),(700,3336),(780,3342),(840,3352),(880,3360))
tface=pch((330,3262),(372,3286),(430,3325),(562,3338),(700,3352),(800,3362),(890,3368))
def make_tail():
    Z=np.linspace(334,884,110); P=[]
    for z in Z:
        ye=float(tedge(z)); yc=float(tface(z)); 
        if z<=float(zC(ye)): xs=float(side_x(ye,z))
        else: xs=float(np.interp(z,[float(zC(ye)),float(zU(ye)),float(zT(ye)),900],[float(xC(ye)),711,float(xT(ye)),float(xT(ye))]))
        x=np.linspace(0,xs-34,90); a=np.c_[x,yc-(yc-ye)*.72*(x/xs)**2.4]
        e=np.array([xs,ye]);c=np.array([xs-1,a[-1,1]-1]); t=np.linspace(0,1,24)[1:,None]
        P.append(gauss_poly(np.vstack([a,(1-t)**2*a[-1]+2*t*(1-t)*c+t*t*e]),6,n=240))
    P=np.array(P); Q=np.stack([P[...,0],P[...,1],np.broadcast_to(Z[:,None],P.shape[:2])],-1)
    V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q[50],axis=0),axis=1))]; return Surf(Z,V,Q)
TAILF=make_tail()
# ---- boot lid: deck rolled over into the tail face ---------------------------------------------
def make_lid():
    X=np.linspace(0,668,120); y=np.arange(2560,3345,6.); rows=[]
    zz=None
    for x in X:
        uv=on_top(np.c_[y,np.full(len(y),x)]); top=BODY(uv[:,0],uv[:,1])
        v=np.interp(x,TAILF.P[60,:,0],TAILF.V); zf=np.linspace(top[-1,2]-4,700,60); f=TAILF(zf,np.full(60,v))
        rows.append(gauss_poly(np.vstack([top[:,1:],f[:,1:]]),11,n=300))
    P=np.array(rows); Q=np.stack([np.broadcast_to(X[:,None],P.shape[:2]),P[...,0],P[...,1]],-1)
    U=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q[0],axis=0),axis=1))]
    return Surf(U,X,Q.transpose(1,0,2),flip=True)
LID=make_lid()
# ---- greenhouse --------------------------------------------------------------------------------
def Yg(y,z): z=np.asarray(z,float); return 689-.165*(z-950)-7*((z-950)/420)**2-20*((np.asarray(y,float)-1500)/800)**2
def ws(x,z):  # windscreen
    k=np.interp(z,[930,972,1345,1430],[214,205,98,75]); xc=np.interp(z,[930,972,1345,1430],[632,622,556,545]); return 459+(z-1054)*.843+k*(np.abs(x)/xc)**2.4
def bl(x,z):  # backlight
    k=np.interp(z,[930,970,1330,1430],[222,212,128,100]); xc=np.interp(z,[930,970,1330,1430],[634,626,570,556]); return 2704-(z-1000)*.754-k*(np.abs(x)/xc)**2.6
def make_cabin():
    Z=np.linspace(915,1440,106); P=[]
    for z in Z:
        x=np.linspace(0,640,220); f=ws(x,z); g=bl(x,z)
        i=np.argmax(x-Yg(f,z)>0) or len(x)-1; j=np.argmax(x-Yg(g,z)>0) or len(x)-1
        s=np.linspace(f[i],g[j],200)
        a=gauss_poly(np.vstack([np.c_[x[:i],f[:i]],np.c_[Yg(s,z),s],np.c_[x[:j],g[:j]][::-1]]),19,step=3,n=900); 
        k=np.argmin(np.abs(a[:,1]-1488)); P.append(np.vstack([resample(a[:k+1],n=300),resample(a[k:],n=300)[1:]]))
    P=np.array(P); Q=np.stack([P[...,0],P[...,1],np.broadcast_to(Z[:,None],P.shape[:2])],-1)
    V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q[40],axis=0),axis=1))]; S=Surf(Z,V,Q,flip=True)
    m=Q[40]; S.vf=V[np.argmax(m[:,0])]; S.vfe=V[np.searchsorted(m[:299,1],760)]; S.vre=V[299+np.searchsorted(m[299:,1],2360)]; S.vmid=V[299]; return S
CABIN=make_cabin()
# ---- roof ------------------------------------------------------------------------------------------
zR=pch((730,1398),(759,1409),(800,1424),(914,1448),(1153,1471),(1393,1480),(1632,1476),(1919,1458),(2158,1430),(2398,1392),(2434,1378),(2470,1362))
zE=pch((730,1330),(860,1352),(962,1369),(1200,1381),(1488,1388),(1900,1374),(2100,1356),(2326,1332),(2470,1310))
def xE(y): return Yg(y,zE(y))+9
def make_roof():
    Y=np.linspace(735,2465,240); q=np.r_[np.linspace(0,.8,60),np.linspace(.8,1,40)[1:]]; P=[]
    for y in Y:
        c,e,w=float(zR(y)),float(zE(y)),float(xE(y)); k=min(48.,(c-e)*.62); z=c-k*q**2.1-(c-e-k)*q**11
        P.append(np.c_[w*q,np.full(len(q),y),z])
    P=np.array(P); V=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P[100],axis=0),axis=1))]; return Surf(Y,V,P,flip=True)
ROOF=make_roof()
def roof_front(x): return 750+100*(np.abs(x)/565)**2.4
def roof_rear(x): return 2446-128*(np.abs(x)/572)**2.6
