"""Export the textured 1:1 car as GLB (Draco) and verify it by re-importing."""
import bpy,os; O=os.path.abspath('../out'); bpy.ops.wm.open_mainfile(filepath=O+'/moskvich408.blend')
g=bpy.data.materials['Glass']; T=g.node_tree; [T.nodes.remove(n) for n in list(T.nodes) if n.type!='OUTPUT_MATERIAL']; b=T.nodes.new('ShaderNodeBsdfPrincipled'); b.inputs['Base Color'].default_value=(.72,.82,.78,1); b.inputs['Roughness'].default_value=.02; b.inputs['Alpha'].default_value=.22; T.links.new(b.outputs[0],T.nodes['Material Output'].inputs[0]); g.surface_render_method='BLENDED'
for c in ('Studio','Cameras','Optional'):
    for o in list(bpy.data.collections[c].objects): bpy.data.objects.remove(o,do_unlink=True)
n0=len([o for o in bpy.data.objects if o.type=='MESH'])
bpy.ops.export_scene.gltf(filepath=O+'/moskvich408.glb',export_format='GLB',export_yup=True,export_apply=True,export_draco_mesh_compression_enable=True,export_draco_mesh_compression_level=6,export_draco_position_quantization=16,export_draco_normal_quantization=10,export_image_format='JPEG',export_jpeg_quality=88,export_extras=True,export_cameras=False,export_lights=False,export_animations=False)
bpy.ops.wm.read_factory_settings(use_empty=True); bpy.ops.import_scene.gltf(filepath=O+'/moskvich408.glb'); ms=[o for o in bpy.data.objects if o.type=='MESH']; import numpy as np
P=np.vstack([np.array([o.matrix_world@v.co for v in o.data.vertices])[[0,-1]] if 0 else np.array([o.matrix_world@__import__('mathutils').Vector(c) for c in o.bound_box]) for o in ms]); print('GLB MB %.1f'%(os.path.getsize(O+'/moskvich408.glb')/1e6),'objects out/in',n0,len(ms),'materials',len(bpy.data.materials),'images',len([i for i in bpy.data.images if i.size[0]]),'bounds m',P.min(0).round(3),P.max(0).round(3))
