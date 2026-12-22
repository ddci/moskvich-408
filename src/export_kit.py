"""Write STL components, and Bambu Studio project 3MFs (P2S, 0.4 and 0.2 mm nozzles, 6 filaments, 5 plates of <=4 colours)."""
from printkit import *
import os, sys, zipfile, subprocess, tempfile, trimesh, pickle
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','out','print'); os.makedirs(OUT+'/stl',exist_ok=True); os.makedirs(OUT+'/../../cache',exist_ok=True)
BB='/Applications/BambuStudio.app/Contents'; PR=BB+'/Resources/profiles/BBL/'
FIL=[('paint','#A9CFC9','Bambu PLA Matte'),('chrome','#C4C7CC','Bambu PLA Basic'),('black','#161616','Bambu PLA Basic'),('red','#B3261E','Bambu PLA Basic'),('cream','#EDE6D3','Bambu PLA Basic'),('clear','#DFE9EC','Bambu PLA Translucent')]
FI={c:i+1 for i,(c,_,_) in enumerate(FIL)}
PLATES=[('Body (paint + bright trim)',['01_body']),('Black parts',['06_chassis','08_dashboard','09_steering_wheel','12_tyre','15_axle_front','16_axle_rear']),('Bright parts, wheels, plates',['03_front_grille','10_bumper_front','11_bumper_rear','13_rim','23_plate_front','25_plate_rear']),('Red parts',['07_seats','20_tail_lamp_L','21_tail_lamp_R']),('Clear parts',['05a_glass_windscreen','05b_glass_rear','05c_glass_side_L','05d_glass_side_R','17_headlamp_lens','18_corner_lamp_L','19_corner_lamp_R','22_reversing_lamp'])]
SUP={'01_body','10_bumper_front','11_bumper_rear','05a_glass_windscreen','05b_glass_rear','05c_glass_side_L','05d_glass_side_R','09_steering_wheel','20_tail_lamp_L','21_tail_lamp_R','08_dashboard','07_seats'}
def mesh(g): m=g.to_mesh64(); return np.asarray(m.vert_properties)[:,:3],np.asarray(m.tri_verts).astype(int)
# objects: lead part + every other part sharing its group, all in the lead part's printing frame
OBJ={}
for _,ns in PLATES:
    for n in ns:
        grp=KIT[n]['grp']; mem=[n]+[k for k in KIT if k!=n and grp and KIT[k]['grp']==grp]; gs=[orientate(KIT[k]['g'],KIT[n]['rot']).scale((K,K,K)).simplify(.004) for k in mem]
        b=np.array([g.bounding_box() for g in gs]); o=np.array([(b[:,0].min()+b[:,3].max())/2,(b[:,1].min()+b[:,4].max())/2,b[:,2].min()]); OBJ[n]=[(k,)+mesh(g.translate(tuple(-o))) for k,g in zip(mem,gs)]
bad=0
for n,ps in OBJ.items():
    for k,V,F in ps:
        t=trimesh.Trimesh(V,F,process=False); ok=t.is_watertight and t.is_winding_consistent and t.volume>0; bad+=not ok
        q=KIT[k]['qty']; fn=f"{k}_x{q}_{KIT[k]['col']}.stl" if q>1 else f"{k}_{KIT[k]['col']}.stl"; t.export(f'{OUT}/stl/{fn}'); r=trimesh.load(f'{OUT}/stl/{fn}'); r.merge_vertices(); print(f"{fn:42s} {str(np.round(t.extents,1)):22s} tris {len(F):7d} watertight {ok} / reloaded STL {r.is_watertight}")
print('non-watertight parts:',bad)
def flat_profile(kind,name):
    d=json.load(open(f'{PR}{kind}/{name}.json')); base={}
    if d.get('inherits'): base=flat_profile(kind,d['inherits'])
    for i in d.get('include',[]): base.update({k:v for k,v in flat_profile(kind,i).items() if k not in('name','inherits','type','from','instantiation','include')})
    base.update(d); return base
def settings(noz,tmp):
    s='' if noz=='0.4' else ' 0.2 nozzle'; mach=flat_profile('machine',f'Bambu Lab P2S {noz} nozzle'); proc=flat_profile('process','0.12mm High Quality @BBL P2S' if noz=='0.4' else '0.08mm High Quality @BBL P2S 0.2 nozzle'); fs=[]
    for i,(c,h,f) in enumerate(FIL):
        nm=next(x for x in (f'{f} @BBL P2S{s}',f'{f} @BBL P2S {noz} nozzle') if os.path.exists(f'{PR}filament/{x}.json')); d=flat_profile('filament',nm); d['filament_colour']=[h]; d['from']='system'; fs.append(d)
    proc.update(enable_support='1',support_type='tree(auto)',support_on_build_plate_only='0',brim_type='auto_brim',wall_loops='3',seam_position='aligned',sparse_infill_density='15%'); 
    P=[]
    for i,d in enumerate([mach,proc]+fs): d.pop('inherits',None) if 0 else None; d['from']='system'; fn=f'{tmp}/{i}.json'; json.dump(d,open(fn,'w')); P.append(fn)
    return P
def run(a,log,to=170): 
    r=subprocess.run([BB+'/MacOS/BambuStudio']+a,capture_output=True,text=True,timeout=to); open(log,'w').write(r.stdout+r.stderr); return r.returncode
BED,ST=256.,256*1.2
def write3mf(path,proj):
    ob=[];items=[];cfg=[];pl_=[];oid=1;ident=100;nc=int(np.ceil(np.sqrt(len(PLATES))))
    for pi,(pn,ns) in enumerate(PLATES):
        ox,oy=(pi%nc)*ST,-(pi//nc)*ST; inst=[]; x=y=0; row=0; W=[(n,)+tuple(np.ptp(np.vstack([p[1] for p in OBJ[n]]),axis=0)[:2]) for n in ns for _ in range(KIT[n]['qty'])]; W.sort(key=lambda w:-w[2]); pos=[]; gap=9.
        for n,w,d in W:
            if x+w>195: x=0; y+=row+gap; row=0
            pos.append((n,x+w/2,y+d/2)); x+=w+gap; row=max(row,d); mx=y+row
        wx=max(px+w/2 for (n,px,py),(_,w,_) in zip(pos,W)); ids={}
        for n,px,py in pos:
            if n not in ids:
                comp=[]; parts=[]
                for k,V,F in OBJ[n]:
                    ob.append(f'<object id="{oid}" type="model"><mesh><vertices>'+''.join('<vertex x="%.5f" y="%.5f" z="%.5f"/>'%tuple(v) for v in V)+'</vertices><triangles>'+''.join('<triangle v1="%d" v2="%d" v3="%d"/>'%tuple(f) for f in F)+'</triangles></mesh></object>'); comp.append(oid); parts.append(f'<part id="{oid}" subtype="normal_part"><metadata key="name" value="{k}"/><metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/><metadata key="extruder" value="{FI[KIT[k]["col"]]}"/></part>'); oid+=1
                ob.append(f'<object id="{oid}" type="model"><components>'+''.join(f'<component objectid="{c}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>' for c in comp)+'</components></object>'); cfg.append(f'<object id="{oid}"><metadata key="name" value="{n}"/><metadata key="extruder" value="{FI[KIT[n]["col"]]}"/><metadata key="enable_support" value="{int(n in SUP)}"/>'+''.join(parts)+'</object>'); ids[n]=[oid,0]; oid+=1
            i=ids[n]; items.append(f'<item objectid="{i[0]}" transform="1 0 0 0 1 0 0 0 1 {ox+px+(BED-wx)/2-0:.4f} {oy+py+(BED-mx)/2:.4f} 0" printable="1"/>'); inst.append(f'<model_instance><metadata key="object_id" value="{i[0]}"/><metadata key="instance_id" value="{i[1]}"/><metadata key="identify_id" value="{ident}"/></model_instance>'); i[1]+=1; ident+=1
        pl_.append(f'<plate><metadata key="plater_id" value="{pi+1}"/><metadata key="plater_name" value="{pn}"/><metadata key="locked" value="false"/>'+''.join(inst)+'</plate>')
    H='<?xml version="1.0" encoding="UTF-8"?>\n'
    with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml',H+'<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/><Default Extension="config" ContentType="text/xml"/></Types>')
        z.writestr('_rels/.rels',H+'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr('3D/3dmodel.model',H+'<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021"><metadata name="Application">BambuStudio-02.09.02.62</metadata><metadata name="BambuStudio:3mfVersion">1</metadata><metadata name="Title">Moskvich 408 1:24</metadata><resources>'+''.join(ob)+'</resources><build>'+''.join(items)+'</build></model>')
        z.writestr('Metadata/model_settings.config',H+'<config>'+''.join(cfg)+''.join(pl_)+'</config>'); z.writestr('Metadata/project_settings.config',proj)
pickle.dump({n:[(k,V,F,KIT[k]['col']) for k,V,F in o] for n,o in OBJ.items()},open(OUT+'/../../cache/kit_print.pkl','wb')); pickle.dump({n:mesh(d['g'])+(d['col'],) for n,d in KIT.items()},open(OUT+'/../../cache/kit_asm.pkl','wb'))
for noz in ('0.4','0.2'):
    tmp=tempfile.mkdtemp(dir=sys.argv[1]); P=settings(noz,tmp); trimesh.creation.box((10,10,10)).export(tmp+'/c.stl')
    rc=run(['--load-settings',P[0]+';'+P[1],'--load-filaments',';'.join(P[2:]),'--load-filament-ids','1','--allow-newer-file','--export-3mf','c.3mf','--outputdir',tmp,tmp+'/c.stl'],tmp+'/log.txt'); print(noz,'settings export rc',rc,tmp)
    if rc or not os.path.exists(tmp+'/c.3mf'): print(open(tmp+'/log.txt').read()[-900:]); continue
    pj=json.loads(zipfile.ZipFile(tmp+'/c.3mf').read('Metadata/project_settings.config')); pj['wipe_tower_x']=['178']*len(PLATES); pj['wipe_tower_y']=['182']*len(PLATES)   # clear of the parts and fully on the 256 mm bed
    write3mf(f'{OUT}/moskvich408_1-24_P2S_{noz}mm.3mf',json.dumps(pj,indent=1))
