"""Procedural image textures (packed, tileable) + box-projected UVs, so that .blend and .glb both carry real textures."""
import bpy, numpy as np
from scipy.ndimage import gaussian_filter as gf
rng=np.random.default_rng(408)
def img(name,A,data=False):
    h,w=A.shape[:2]; B=np.ones((h,w,4),np.float32); B[...,:3]=A if A.ndim==3 else A[...,None]; i=bpy.data.images.new(name,w,h,alpha=False); 
    if data: i.colorspace_settings.name='Non-Color'
    i.pixels.foreach_set(B.ravel()); i.pack(); return i
def nrm(h,s): dx=(np.roll(h,-1,1)-np.roll(h,1,1))*s; dy=(np.roll(h,-1,0)-np.roll(h,1,0))*s; n=np.stack([-dx,-dy,np.ones_like(h)],-1); n/=np.linalg.norm(n,axis=-1,keepdims=True); return n*.5+.5
def noise(n,s): a=gf(rng.standard_normal((n,n)),s,mode='wrap'); return (a-a.mean())/a.std()
def height(k,n=512):
    if k=='leather': a=np.abs(noise(n,5))**.6+.35*np.abs(noise(n,2.2))**.7; return gf(a,.8,mode='wrap')
    if k=='cloth': y,x=np.mgrid[:n,:n]; q=2*np.pi*64/n; return .5*np.sin(x*q)*np.sin(y*q)+.12*noise(n,1.)
    if k=='pile': return noise(n,1.3)
    return .6*noise(n,1.6)+.3*noise(n,5)
SPEC=dict(Vinyl=('leather',.075,2.2,.07),VinylLight=('leather',.075,2.2,.06),BlackPad=('leather',.12,5.,.12),Headlining=('cloth',.14,1.6,.05),Trim=('cloth',.12,1.6,.08),Carpet=('pile',.22,3.,.45),Tyre=('rough',.25,1.2,.18),Undercoat=('rough',.3,3.,.25))   # kind, tile size m, bump, albedo variation
def boxuv(ob,size):
    me=ob.data; n=len(me.loops); vi=np.empty(n,int); me.loops.foreach_get('vertex_index',vi); co=np.empty(len(me.vertices)*3); me.vertices.foreach_get('co',co); co=co.reshape(-1,3)
    fn=np.empty(len(me.polygons)*3); me.polygons.foreach_get('normal',fn); ax=np.abs(fn.reshape(-1,3)).argmax(1); lt=np.empty(len(me.polygons),int); me.polygons.foreach_get('loop_total',lt); ax=np.repeat(ax,lt); p=co[vi]
    uv=np.where((ax==0)[:,None],p[:,[1,2]],np.where((ax==1)[:,None],p[:,[0,2]],p[:,[0,1]]))/size; l=me.uv_layers.new(name='UVMap'); l.data.foreach_set('uv',uv.astype(np.float32).ravel())
def apply():
    H={}
    for mn,(k,size,b,var) in SPEC.items():
        m=bpy.data.materials.get(mn)
        if not m: continue
        T=m.node_tree; P=T.nodes['Principled BSDF']; c=np.array(P.inputs['Base Color'].default_value[:3]); h=H.setdefault(k,height(k)); g=(h-h.mean())/h.std()
        lin=np.clip(c*(1+var*np.clip(g,-2.5,2.5)[...,None]*.5),0,1); s=np.where(lin<=.0031308,lin*12.92,1.055*lin**(1/2.4)-.055)
        a=T.nodes.new('ShaderNodeTexImage'); a.image=img(mn+'_basecolor',s); T.links.new(a.outputs[0],P.inputs['Base Color'])
        d=T.nodes.new('ShaderNodeTexImage'); d.image=img(mn+'_normal',nrm(h,b*.35),True); q=T.nodes.new('ShaderNodeNormalMap'); q.inputs[0].default_value=.6; T.links.new(d.outputs[0],q.inputs[1]); T.links.new(q.outputs[0],P.inputs['Normal'])
        for o in bpy.data.objects:
            if o.type=='MESH' and o.data.materials and o.data.materials[0]==m: boxuv(o,size)
