"""Assemble the 1:1 car in Blender: .blend, .glb and the part cache"""
import sys,pickle,os; from bl import *; reset()
from mech import PARTS,M,CENTRE,full,Mesh
OUT=os.path.abspath('../out')
def srgb(r,g,b): return tuple(((c/255+.055)/1.055)**2.4 if c>10 else c/3294.6 for c in (r,g,b))
MATS=dict(Paint=dict(color=srgb(156,194,190),rough=.32,coat=1,coat_rough=.02),Chrome=dict(color=(.83,.84,.86),metal=1,rough=.045),Alu=dict(color=(.80,.81,.82),metal=1,rough=.10),Mirror=dict(color=(.93,.93,.93),metal=1,rough=.03),
 Glass=dict(color=(.86,.93,.90),rough=0,trans=1,ior=1.45),LampGlass=dict(color=(.97,.98,.98),rough=.015,trans=1,ior=1.42),LampGlassClear=dict(color=(.93,.93,.9),rough=.12,trans=1,ior=1.4),LensRed=dict(color=(.62,.008,.012),rough=.06,trans=.82,ior=1.45,coat=1),LensAmber=dict(color=(.95,.32,.01),rough=.08,trans=.75,coat=1),
 Bulb=dict(color=(.9,.9,.85),rough=.2),Rubber=dict(color=(.018,.018,.019),rough=.55),Tyre=dict(color=(.021,.021,.022),rough=.72),WheelPaint=dict(color=srgb(226,220,200),rough=.35,coat=.6),CastIron=dict(color=(.10,.10,.105),metal=.6,rough=.55),
 Black=dict(color=(.012,.012,.013),rough=.55),BlackPad=dict(color=(.02,.02,.021),rough=.6),BlackGloss=dict(color=(.012,.012,.013),rough=.18,coat=.6),Undercoat=dict(color=(.022,.022,.022),rough=.85),Exhaust=dict(color=(.22,.19,.17),metal=.8,rough=.5),
 Vinyl=dict(color=srgb(150,48,42),rough=.42,coat=.15),VinylLight=dict(color=srgb(206,198,180),rough=.48),Trim=dict(color=srgb(110,60,52),rough=.8),Carpet=dict(color=(.035,.03,.03),rough=.95,sheen=.3),Headlining=dict(color=srgb(222,216,200),rough=.7),
 EnamelRed=dict(color=(.55,.012,.015),rough=.12,coat=1),EnamelIvory=dict(color=(.82,.77,.62),rough=.15,coat=1),Gold=dict(color=(.95,.72,.32),metal=1,rough=.18),PlateBlack=dict(color=(.01,.01,.01),rough=.35),PlateWhite=dict(color=(.85,.85,.82),rough=.4),GaugeFace=dict(color=(.05,.05,.052),rough=.3),GaugeInk=dict(color=(.85,.83,.72),rough=.5),NeedleRed=dict(color=(.8,.05,.03),rough=.4))
for k,m in M.items():
    if k in CENTRE: PARTS[k]=(full(m),'Paint','Body')
    else: PARTS[k+'_L']=(m,'Paint','Body'); PARTS[k+'_R']=(m.mirror(),'Paint','Body')
def glass_shader(m):
    """thin architectural glass: fresnel reflection over tinted transparency (lets lamps light the cabin)"""
    t=m.node_tree; N=t.nodes; out=N['Material Output']; tr=N.new('ShaderNodeBsdfTransparent'); tr.inputs[0].default_value=(.86,.93,.90,1); gl=N.new('ShaderNodeBsdfGlossy'); gl.inputs['Roughness'].default_value=.0
    fr=N.new('ShaderNodeFresnel'); fr.inputs[0].default_value=1.5; mx=N.new('ShaderNodeMixShader'); L=t.links; L.new(fr.outputs[0],mx.inputs[0]); L.new(tr.outputs[0],mx.inputs[1]); L.new(gl.outputs[0],mx.inputs[2]); L.new(mx.outputs[0],out.inputs[0])
def assemble():
    root=bpy.data.objects.new('Moskvich_408',None); bpy.context.scene.collection.objects.link(root); root.empty_display_size=.5
    order=['Body','Glass','Brightwork','Front','Tail','Bumpers','Plates','Wheels','Interior','Underbody','Optional']
    for c in order: coll(c)
    for n,(m,mt,c) in PARTS.items():
        assert not np.isnan(m.V).any(),n
        o=add(n,m,mat(mt,**MATS[mt]),c); o.parent=root
    glass_shader(bpy.data.materials['Glass'])
    import tex; tex.apply()
    for o in bpy.data.collections['Optional'].objects: o.hide_render=True; o.hide_set(True)
    if 'scale_note' not in root: root['scale_note']='1 unit = 1 m, 1:1 scale'; root['variant']='Moskvich 408 sedan, 1964-66 domestic trim'
if __name__=='__main__':
    os.makedirs(OUT,exist_ok=True); os.makedirs(OUT+'/../cache',exist_ok=True); assemble(); pickle.dump({k:(v[0],v[1]) for k,v in PARTS.items() if v[2]!='Optional'},open(OUT+'/../cache/parts.pkl','wb'))
    b=np.vstack([v[0].V for k,v in PARTS.items() if v[2]!='Optional']); print('BOUNDS',b.min(0).round(1),b.max(0).round(1),'faces',sum(len(v[0].F) for v in PARTS.values()),'objects',len(PARTS))
    studio(); [cam(v) for v in VIEWS]; gpu(256,(1920,1080)); bpy.context.scene.camera=bpy.data.objects['Cam_front34']; bpy.ops.wm.save_as_mainfile(filepath=OUT+'/moskvich408.blend',compress=True); print('saved')
