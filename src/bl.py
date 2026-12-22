"""Blender helpers: mesh transfer, materials, studio, cameras."""
import bpy, numpy as np, math
from mathutils import Vector
K=.001
def reset():
    bpy.ops.wm.read_factory_settings(use_empty=True)
def coll(name):
    c=bpy.data.collections.get(name)
    if not c: c=bpy.data.collections.new(name); bpy.context.scene.collection.children.link(c)
    return c
def add(name,M,mat,collection='Body',smooth=35,k=K):
    me=bpy.data.meshes.new(name); me.from_pydata((M.V*k).tolist(),[],[list(map(int,f)) for f in M.F]); 
    ob=bpy.data.objects.new(name,me); coll(collection).objects.link(ob)
    if mat: me.materials.append(mat)
    if M.N is not None:
        me.polygons.foreach_set('use_smooth',[True]*len(me.polygons)); me.normals_split_custom_set_from_vertices(M.N.tolist())
    elif smooth: 
        me.polygons.foreach_set('use_smooth',[True]*len(me.polygons)); me.set_sharp_from_angle(angle=math.radians(smooth))
    me.update(); return ob
def mat(name,color,metal=0,rough=.5,coat=0,trans=0,ior=1.45,emit=None,alpha=1,spec=None,coat_rough=.03,sheen=0):
    m=bpy.data.materials.get(name)
    if m: return m
    m=bpy.data.materials.new(name); m.use_nodes=True; b=m.node_tree.nodes['Principled BSDF']; I=b.inputs
    I['Base Color'].default_value=(*color,1); I['Metallic'].default_value=metal; I['Roughness'].default_value=rough
    I['Coat Weight'].default_value=coat; I['Coat Roughness'].default_value=coat_rough; I['Transmission Weight'].default_value=trans; I['IOR'].default_value=ior
    I['Sheen Weight'].default_value=sheen
    if emit: I['Emission Color'].default_value=(*color,1); I['Emission Strength'].default_value=emit
    m.diffuse_color=(*color,1); return m
def gpu(samples,res,denoise=True):
    s=bpy.context.scene; s.render.engine='CYCLES'; p=bpy.context.preferences.addons['cycles'].preferences
    p.compute_device_type='METAL'; p.get_devices()
    for d in p.devices: d.use=d.type=='METAL'
    c=s.cycles; c.device='GPU'; c.samples=samples; c.use_adaptive_sampling=True; c.adaptive_threshold=.02; c.use_denoising=denoise; c.max_bounces=12; c.transparent_max_bounces=16; c.caustics_reflective=False; c.caustics_refractive=False
    s.render.resolution_x,s.render.resolution_y=res; s.render.resolution_percentage=100
    s.view_settings.view_transform='AgX'; s.view_settings.look='AgX - Medium High Contrast'
def area(name,loc,target,size,power,color=(1,1,1),shape='RECTANGLE'):
    L=bpy.data.lights.new(name,'AREA'); L.shape=shape; L.size,L.size_y=size; L.energy=power; L.color=color
    o=bpy.data.objects.new(name,L); coll('Studio').objects.link(o); o.location=loc; o.rotation_euler=(Vector(target)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); return o
def studio(bg=(.115,.12,.128)):
    s=bpy.context.scene; w=bpy.data.worlds.new('Studio'); s.world=w; w.use_nodes=True; T=w.node_tree; bgN=T.nodes['Background']
    # soft vertical gradient environment so that chrome has a horizon to reflect
    tc=T.nodes.new('ShaderNodeTexCoord'); sp=T.nodes.new('ShaderNodeSeparateXYZ'); cr=T.nodes.new('ShaderNodeValToRGB'); T.links.new(tc.outputs['Generated'],sp.inputs[0]); T.links.new(sp.outputs[2],cr.inputs[0]); T.links.new(cr.outputs[0],bgN.inputs[0])
    e=cr.color_ramp.elements; e[0].position=0; e[0].color=(.03,.03,.033,1); e[1].position=1; e[1].color=(.75,.78,.82,1); a=e.new(.12); a.color=(.10,.105,.115,1); a=e.new(.45); a.color=(.42,.45,.49,1); bgN.inputs[1].default_value=.55
    m=mat('Studio_Floor',bg,rough=.34); me=bpy.data.meshes.new('Cyc'); n=128; R=6.; t=np.linspace(0,np.pi/2,22)[1:]
    rad=[.01]+list(np.linspace(1,13,24))+[13+R*math.sin(q) for q in t]; zz=[0]*25+[R*(1-math.cos(q)) for q in t]; ang=np.linspace(0,2*np.pi,n,endpoint=False)
    V=[(r*math.cos(a),1.35+r*math.sin(a),z) for r,z in zip(rad,zz) for a in ang]; F=[(i*n+j,i*n+(j+1)%n,(i+1)*n+(j+1)%n,(i+1)*n+j) for i in range(len(rad)-1) for j in range(n)]
    me.from_pydata(V,[],[f[::-1] for f in F]); me.polygons.foreach_set('use_smooth',[True]*len(F)); me.materials.append(m); o=bpy.data.objects.new('Cyclorama',me); coll('Studio').objects.link(o)
    area('Key_overhead',(0,1.35,4.4),(0,1.35,0),(2.4,6.4),260)
    area('Strip_left',(5.2,.6,2.5),(0,1.2,.75),(6.2,1.1),210,(1,.975,.94)); area('Strip_right',(-5.2,1.8,2.5),(0,1.2,.75),(6.2,1.1),170,(.93,.965,1))
    area('Front_fill',(1.4,-6.,2.2),(0,0,.6),(4.2,1.5),150); area('Rear_fill',(-1.2,8.8,2.4),(0,3,.6),(4.2,1.5),150)
    for o in bpy.data.collections['Studio'].objects:
        if o.type=='LIGHT': o.visible_camera=False
VIEWS=dict(front34=((3.9,-4.3,1.75),(0,1.22,.60),62),rear34=((3.7,7.6,1.95),(0,1.47,.60),62),side=((9.5,1.36,.95),(0,1.36,.70),70),front=((0,-7.6,1.05),(0,0,.70),88),rear=((0,10.6,1.15),(0,2.7,.70),88),top=((0,1.36,12),(0,1.36,0),78),
  front34r=((-3.3,-4.8,1.25),(0,1.1,.60),58),low=((3.2,-3.1,.42),(0,.6,.55),40),detail_front=((1.35,-2.2,.95),(.35,-.5,.62),60),detail_rear=((1.5,5.1,1.15),(.35,3.3,.68),60),interior=((.02,1.80,1.22),(.10,.75,.90),19),wheel=((2.2,-.5,.55),(.65,0,.33),75),under=((2.2,-1.6,-1.6),(0,1.35,.2),28))
def cam(name,ortho=None):
    l,t,f=VIEWS[name]; c=bpy.data.cameras.new(name); o=bpy.data.objects.new('Cam_'+name,c); coll('Cameras').objects.link(o); o.location=l
    d=Vector(t)-Vector(l); o.rotation_euler=d.to_track_quat('-Z','Y').to_euler() if name!='top' else (0,0,math.pi/2); c.lens=f; c.clip_end=100
    if ortho: c.type='ORTHO'; c.ortho_scale=ortho
    return o
def shoot(name,path,ortho=None):
    s=bpy.context.scene; s.camera=bpy.data.objects.get('Cam_'+name) or cam(name,ortho); s.render.filepath=path; s.render.image_settings.file_format='PNG'; il=bpy.data.objects.get('Cabin_fill')
    if name=='interior' and not il: il=area('Cabin_fill',(0,1.75,1.33),(0,.9,.75),(.9,.25),9); il.visible_camera=False
    u=name in('under','belly'); bpy.data.objects['Cyclorama'].hide_render=u; s.world.node_tree.nodes['Background'].inputs[1].default_value=2.2 if u else .55
    if il: il.hide_render=name!='interior'
    bpy.ops.render.render(write_still=True)
