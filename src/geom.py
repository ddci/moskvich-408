"""Geometry kernel: smooth parametric surfaces, trimmed panels with rolled edges,
sweeps, lathes.  Units: millimetres at 1:1.
Axes: x = lateral (+x = car's left), y = aft of the front axle, z = up from ground."""
import numpy as np, shapely
from shapely.geometry import Polygon, LineString, box
from scipy.interpolate import RectBivariateSpline, LinearNDInterpolator, PchipInterpolator, CubicSpline
from scipy.spatial import cKDTree

def pch(*pts):
    p=np.array(pts,float); return PchipInterpolator(p[:,0],p[:,1],extrapolate=True)
def smooth_through(pts,n=200):
    p=np.asarray(pts,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    return CubicSpline(d,p)(np.linspace(0,d[-1],n))
def sstep(x): x=np.clip(x,0,1); return x*x*(3-2*x)
def unit(v): return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-12)
def resample(p,step=None,n=None,closed=False):
    p=np.asarray(p,float)
    if closed: p=np.vstack([p,p[:1]])
    d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    keep=np.r_[True,np.diff(d)>1e-9]; p=p[keep]; d=d[keep]
    if n is None: n=max(2,int(np.ceil(d[-1]/step))+1)
    t=np.linspace(0,d[-1],n); q=np.stack([np.interp(t,d,p[:,k]) for k in range(p.shape[1])],1)
    return q[:-1] if closed else q
def gauss_poly(p,sig,step=2.0,n=400):
    """round the corners of an open polyline: arclength gaussian, endpoints fixed (odd reflection)"""
    q=resample(p,step=step); k=max(1,int(4*sig/step)); w=np.exp(-.5*(np.arange(-k,k+1)*step/sig)**2); w/=w.sum()
    k2=min(k,len(q)-1)
    pad=np.vstack([2*q[0]-q[k2:0:-1],q,2*q[-1]-q[-2:-k2-2:-1]])
    r=np.stack([np.convolve(pad[:,i],w[k-k2:len(w)-(k-k2)]/w[k-k2:len(w)-(k-k2)].sum(),'valid') for i in range(p.shape[1])],1)
    return resample(r,n=n)

class Surf:
    """bicubic surface through a sample grid P[i,j] at params U[i],V[j]"""
    def __init__(s,U,V,P,flip=False):
        s.U,s.V,s.P=np.asarray(U,float),np.asarray(V,float),np.asarray(P,float); s.flip=-1 if flip else 1
        s.f=[RectBivariateSpline(s.U,s.V,s.P[...,k],kx=min(3,len(U)-1),ky=min(3,len(V)-1),s=0) for k in range(3)]
        s._inv={}
    def __call__(s,u,v): return np.stack([f.ev(u,v) for f in s.f],-1)
    def normal(s,u,v):
        a=np.stack([f.ev(u,v,dx=1) for f in s.f],-1); b=np.stack([f.ev(u,v,dy=1) for f in s.f],-1)
        return s.flip*unit(np.cross(a,b))
    def inv(s,axes,pts,vr=None,ur=None):
        """params of the points whose projection on `axes` equals pts; vr/ur restrict the branch"""
        key=(axes,vr,ur)
        if key not in s._inv:
            uu,vv=np.meshgrid(s.U,s.V,indexing='ij'); m=np.ones(uu.shape,bool)
            if vr: m&=(vv>=vr[0]-1e-6)&(vv<=vr[1]+1e-6)
            if ur: m&=(uu>=ur[0]-1e-6)&(uu<=ur[1]+1e-6)
            i=np.where(m.any(1))[0]; j=np.where(m.any(0))[0]; sl=np.ix_(i,j)
            A=s.P[...,axes[0]][sl]; B=s.P[...,axes[1]][sl]
            n,k=A.shape; idx=np.arange(n*k).reshape(n,k)
            s._inv[key]=(np.stack([A.ravel(),B.ravel()],1),np.stack([uu[sl].ravel(),vv[sl].ravel()],1))
            s._inv[key]+=(LinearNDInterpolator(*s._inv[key]),cKDTree(s._inv[key][0]))
        P,UV,L,T=s._inv[key]; pts=np.asarray(pts,float); r=L(pts); bad=np.isnan(r[:,0])
        if bad.any(): r[bad]=UV[T.query(pts[bad])[1]]
        for _ in range(6):   # Newton polish
            q=s(r[:,0],r[:,1])[:,list(axes)]-pts
            J=np.stack([np.stack([s.f[a].ev(r[:,0],r[:,1],dx=1),s.f[a].ev(r[:,0],r[:,1],dy=1)],-1) for a in axes],1)
            det=J[:,0,0]*J[:,1,1]-J[:,0,1]*J[:,1,0]; ok=(np.abs(det)>1e-5)&~bad
            st=np.zeros_like(r); st[ok,0]=(J[ok,1,1]*q[ok,0]-J[ok,0,1]*q[ok,1])/det[ok]; st[ok,1]=(-J[ok,1,0]*q[ok,0]+J[ok,0,0]*q[ok,1])/det[ok]
            r=r-np.clip(st,-8,8); r[:,0]=np.clip(r[:,0],s.U[0],s.U[-1]); r[:,1]=np.clip(r[:,1],*(vr or (s.V[0],s.V[-1])))
        return r

class Mesh:
    def __init__(s,V=None,F=None,N=None):
        s.V=np.zeros((0,3)) if V is None else np.asarray(V,float); s.F=[] if F is None else [tuple(int(i) for i in f) for f in F]
        s.N=N if N is None else np.asarray(N,float)
    def __add__(a,b):
        n=len(a.V); N=None
        if a.N is not None and b.N is not None: N=np.vstack([a.N,b.N])
        if n==0: N=b.N
        return Mesh(np.vstack([a.V,b.V]),a.F+[tuple(i+n for i in f) for f in b.F],N)
    def mirror(s):
        m=np.array([-1,1,1.]); return Mesh(s.V*m,[f[::-1] for f in s.F],None if s.N is None else s.N*m)
    def move(s,d): return Mesh(s.V+np.asarray(d,float),s.F,s.N)
    def rot(s,R): R=np.asarray(R,float); return Mesh(s.V@R.T,s.F,None if s.N is None else s.N@R.T)
    def scale(s,k): k=np.broadcast_to(np.asarray(k,float),3); return Mesh(s.V*k,s.F,None if s.N is None else unit(s.N/k))
    def weld(s,tol=1e-3):
        pr=cKDTree(s.V).query_pairs(tol,output_type='ndarray'); par=np.arange(len(s.V))
        if len(pr):
            from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components as cc
            _,lab=cc(coo_matrix((np.ones(len(pr)),(pr[:,0],pr[:,1])),shape=(len(par),)*2),directed=False)
        else: lab=par
        _,first,inv=np.unique(lab,return_index=True,return_inverse=True)
        N=None
        if s.N is not None:
            N=np.zeros((len(first),3)); np.add.at(N,inv,s.N); N=unit(N)
        F=[]
        for f in s.F:
            g=[inv[i] for i in f]; g=[a for k,a in enumerate(g) if a!=g[k-1]]
            if len(set(g))>=3 and len(set(g))==len(g): F.append(tuple(g))
        return Mesh(s.V[first],F,N)
    def tris(s): return np.array([(f[0],f[i],f[i+1]) for f in s.F for i in range(1,len(f)-1)],int)
def rotx(a): c,s=np.cos(a),np.sin(a); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def roty(a): c,s=np.cos(a),np.sin(a); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def rotz(a): c,s=np.cos(a),np.sin(a); return np.array([[c,-s,0],[s,c,0],[0,0,1]])

def trim(surf,poly,ul,vl):
    """mesh the part of `surf` inside the shapely polygon `poly` given in (u,v)"""
    x0,y0,x1,y1=poly.bounds; ul=np.unique(ul); vl=np.unique(vl)
    ul=ul[max(0,np.searchsorted(ul,x0)-1):np.searchsorted(ul,x1)+1]; vl=vl[max(0,np.searchsorted(vl,y0)-1):np.searchsorted(vl,y1)+1]
    n,m=len(ul)-1,len(vl)-1; I,J=np.meshgrid(np.arange(n),np.arange(m),indexing='ij'); I=I.ravel();J=J.ravel()
    B=shapely.box(ul[I],vl[J],ul[I+1],vl[J+1]); shapely.prepare(poly); bd=poly.boundary; shapely.prepare(bd)
    cr=shapely.intersects(bd,B); ins=~cr&shapely.contains_xy(poly,(ul[I]+ul[I+1])/2,(vl[J]+vl[J+1])/2)
    uv=[];F=[]
    for i,j in zip(I[ins],J[ins]):
        k=len(uv); uv+=[(ul[i],vl[j]),(ul[i+1],vl[j]),(ul[i+1],vl[j+1]),(ul[i],vl[j+1])]; F.append((k,k+1,k+2,k+3))
    for g in shapely.get_parts(shapely.intersection(poly,B[cr])):
        if g.geom_type!='Polygon' or g.area<1e-5: continue
        for t in shapely.get_parts(shapely.constrained_delaunay_triangles(g)):
            c=np.array(t.exterior.coords)[:3]
            ar=(c[1,0]-c[0,0])*(c[2,1]-c[0,1])-(c[2,0]-c[0,0])*(c[1,1]-c[0,1])
            if ar<0: c=c[::-1]
            if abs(ar)<1e-7: continue
            k=len(uv); uv+=[tuple(q) for q in c]; F.append((k,k+1,k+2))
    uv=np.array(uv); M=Mesh(np.c_[uv,np.zeros(len(uv))],F).weld(2e-4); uv=M.V[:,:2]
    if surf.flip<0: M.F=[f[::-1] for f in M.F]
    V=surf(uv[:,0],uv[:,1]); N=surf.normal(uv[:,0],uv[:,1]); c=np.abs(V[:,0])<.05; V[c,0]=0; N[c,0]=0; return Mesh(V,M.F,unit(N))

def boundary_edges(F):
    e={}
    for f in F:
        for a,b in zip(f,f[1:]+f[:1]): e[(a,b)]=e.get((a,b),0)+1
    return [k for k in e if (k[1],k[0]) not in e]

def flange(M,r=2.0,depth=14,sym=True,rows=3):
    """roll the free edges of a panel inwards: rounded lip of radius r and a return flange"""
    be=[(a,b) for a,b in boundary_edges(M.F) if not (sym and abs(M.V[a,0])<1e-2 and abs(M.V[b,0])<1e-2)]
    vs=sorted({i for e in be for i in e}); ix={v:k for k,v in enumerate(vs)}; vs=np.array(vs)
    o=np.zeros((len(vs),3))
    for a,b in be:
        t=M.V[b]-M.V[a]; 
        for q in (a,b):
            d=np.cross(t,M.N[q]); L=np.linalg.norm(d)
            if L>1e-9: o[ix[q]]+=d/L
    onsym=np.abs(M.V[vs,0])<1e-2
    if sym: o[onsym,0]=0
    ln=np.linalg.norm(o,axis=1); o=unit(o)
    n=M.N[vs]; V=[M.V];N=[M.N];F=list(M.F); prev=vs; base=len(M.V)
    ang=np.linspace(0,np.pi/2,rows+1)[1:]
    lay=[(o*r*np.sin(a)-n*r*(1-np.cos(a)),o*np.sin(a)+n*np.cos(a)) for a in ang]+[(o*r-n*(r+depth),o)]
    for d,nn in lay:
        V.append(M.V[vs]+d);N.append(unit(nn)); cur=np.arange(base,base+len(vs)); base+=len(vs)
        for a,b in be: F.append((b,a,cur[ix[a]],cur[ix[b]]) if False else (int(prev[ix[b]]),int(prev[ix[a]]),int(cur[ix[a]]),int(cur[ix[b]])))
        prev=cur
    return Mesh(np.vstack(V),F,np.vstack(N))

def full(M):
    """half panel -> full width, welded on the centreline"""
    return (M+M.mirror()).weld(1e-2)

def thicken(M,t):
    """closed solid: offset -t along normals plus side walls"""
    n=len(M.V); F=list(M.F)+[tuple(i+n for i in f[::-1]) for f in M.F]
    F+=[(b,a,a+n,b+n) for a,b in boundary_edges(M.F)]
    return Mesh(np.vstack([M.V,M.V-M.N*t]),F,None)

def sweep(path,nrm,prof,closed=False,cap=True,scale=None):
    """sweep closed 2D profile prof[(a,b)] : a along (tangent x normal), b along normal"""
    P=np.asarray(path,float); n=len(P); T=np.gradient(P,axis=0) if not closed else np.roll(P,-1,0)-np.roll(P,1,0)
    T=unit(T); Nn=np.broadcast_to(np.asarray(nrm,float),P.shape); Nn=unit(Nn-T*(Nn*T).sum(1,keepdims=True)); S=np.cross(T,Nn)
    q=np.asarray(prof,float); m=len(q); k=np.ones((n,2)) if scale is None else np.asarray(scale,float).reshape(n,-1)*np.ones((1,2))
    V=(P[:,None]+S[:,None]*q[None,:,0,None]*k[:,None,0,None]+Nn[:,None]*q[None,:,1,None]*k[:,None,1,None]).reshape(-1,3)
    F=[]
    for i in range(n if closed else n-1):
        a=i*m;b=((i+1)%n)*m
        for j in range(m): F.append((a+j,a+(j+1)%m,b+(j+1)%m,b+j))
    if not closed and cap: F+= [tuple(range(m))[::-1],tuple(range((n-1)*m,n*m))]
    M=Mesh(V,F); 
    A=0
    ar=.5*np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1])
    if ar>0: M.F=[f[::-1] for f in M.F]
    return M
def rrect(w,h,r,n=5):
    r=min(r,w/2-1e-6,h/2-1e-6); c=[]
    for cx,cy,a in ((w/2-r,h/2-r,0),(-w/2+r,h/2-r,90),(-w/2+r,-h/2+r,180),(w/2-r,-h/2+r,270)):
        for t in np.radians(np.linspace(a,a+90,n)): c.append((cx+r*np.cos(t),cy+r*np.sin(t)))
    return np.array(c)
def circ(r,n=16): t=np.linspace(0,2*np.pi,n,endpoint=False); return np.c_[r*np.cos(t),r*np.sin(t)]
def tube(path,r,n=12,closed=False):
    P=np.asarray(path,float); T=unit(np.gradient(P,axis=0)); up=np.array([0,0,1.]) if np.abs(T[:,2]).max()<.9 else np.array([1,0,0.])
    if np.abs(T@up).max()>.97: up=np.array([.35,.9,.25])
    return sweep(P,up,circ(r,n),closed)
def lathe(prof,n=96,axis=(1,0,0),ang=None):
    """revolve [(radius, axial)] about `axis`; profile order -> outward normals by signed area"""
    p=np.asarray(prof,float); a=np.linspace(0,2*np.pi,n,endpoint=False); ax=unit(np.asarray(axis,float))
    e=unit(np.cross(ax,[0,0,1.] if abs(ax[2])<.9 else [1,0,0.])); g=np.cross(ax,e)
    V=(p[None,:,0,None]*(np.cos(a)[:,None,None]*e+np.sin(a)[:,None,None]*g)+p[None,:,1,None]*ax).reshape(-1,3); m=len(p);F=[]
    for i in range(n):
        b=(i+1)%n
        for j in range(m-1): F.append((i*m+j,b*m+j,b*m+j+1,i*m+j+1))
    return Mesh(V,F).weld(1e-4)
def extrude(poly,h,z0=0,seg=None):
    """solid prism from a shapely polygon in xy"""
    P=shapely.get_parts(poly); out=Mesh()
    for g in P:
        if g.area<1e-6: continue
        T=[np.array(t.exterior.coords)[:3] for t in shapely.get_parts(shapely.constrained_delaunay_triangles(shapely.geometry.polygon.orient(g)))]
        v=[];f=[]
        for c in T:
            ar=(c[1,0]-c[0,0])*(c[2,1]-c[0,1])-(c[2,0]-c[0,0])*(c[1,1]-c[0,1]); c=c if ar>0 else c[::-1]
            k=len(v); v+=[tuple(q) for q in c]; f.append((k,k+1,k+2))
        M=Mesh(np.c_[np.array(v),np.full(len(v),z0+h)],f).weld(1e-5); n=len(M.V); lo=M.V.copy(); lo[:,2]=z0
        F=list(M.F)+[tuple(i+n for i in q[::-1]) for q in M.F]+[(b,a,a+n,b+n) for a,b in boundary_edges(M.F)]
        out=out+Mesh(np.vstack([M.V,lo]),F)
    return out
def boxm(cx,cy,cz,w,l,h,r=0,n=5):
    """rounded box (all edges) centred at c"""
    if r<=0: return extrude(box(-w/2,-l/2,w/2,l/2),h,-h/2).move((cx,cy,cz))
    a=np.linspace(-np.pi/2,np.pi/2,2*n); rows=[]
    for t in a:
        q=rrect(w-2*r+2*r*np.cos(t)+1e-3,l-2*r+2*r*np.cos(t)+1e-3,max(r*np.cos(t),1e-3)+0,n)
        rows.append(np.c_[q,np.full(len(q),(h/2-r)*np.sign(t)+r*np.sin(t))])
    m=len(rows[0]);V=np.vstack(rows);F=[tuple(range(m))[::-1],tuple(range((len(a)-1)*m,len(a)*m))]
    for i in range(len(a)-1):
        for j in range(m): F.append((i*m+j,i*m+(j+1)%m,(i+1)*m+(j+1)%m,(i+1)*m+j))
    return Mesh(V,F).move((cx,cy,cz))
def grid_mesh(P,closed_u=False):
    n,m=P.shape[:2]; F=[(i*m+j,((i+1)%n)*m+j,((i+1)%n)*m+j+1,i*m+j+1) for i in range(n if closed_u else n-1) for j in range(m-1)]
    return Mesh(P.reshape(-1,3),F)
