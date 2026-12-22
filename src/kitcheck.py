"""Print-kit QA: voids, part collisions, wall thickness (ray cast)."""
from printkit import *
import trimesh, itertools
def tm(g): m=g.to_mesh64(); return trimesh.Trimesh(np.asarray(m.vert_properties)[:,:3]*K,np.asarray(m.tri_verts).astype(int),process=False)
def shells(t):
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components as cc
    f=t.faces; _,l=cc(coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),shape=(len(t.vertices),)*2),directed=False); lf=l[f[:,0]]; v=t.vertices[f]; vol=np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2]))/6
    return [(vol[lf==i].sum(),v[lf==i].reshape(-1,3).mean(0).round(1)) for i in np.unique(lf)]
if __name__=='__main__':
    print('GENUS by stage',GT)
    for n in KIT:
        s=shells(tm(KIT[n]['g'])); neg=[x for x in s if x[0]<0]
        if neg: print('VOIDS',n,len(neg),'total mm3 %.3f'%sum(x[0] for x in neg),[(round(v,4),tuple(c)) for v,c in neg[:4]])
    asm={n:d['g'] for n,d in KIT.items()}
    for s,yy,tk,l in ((1,0,TF,'FL'),(-1,0,TF,'FR'),(1,2400,TR,'RL'),(-1,2400,TR,'RR')):
        for p in ('12_tyre','13_rim','14_hubcap'): asm[p+l]=wR(KIT[p]['g'],s,yy,tk)
    for p in ('12_tyre','13_rim','14_hubcap'): del asm[p]
    asm['15_axle_front']=axF.translate((0,0,300)); asm['16_axle_rear']=axR.translate((0,2400,300)); asm['17b']=MX(hlens_); asm['22b']=MX(rl)
    for a,b in itertools.combinations(asm,2):
        v=(asm[a]^asm[b]).volume()*K**3
        if v>.02: print('COLLIDE %-20s %-20s %.2f mm3'%(a,b,v), np.round(np.array((asm[a]^asm[b]).bounding_box())*1).astype(int))
    for n in ('01_body','05a_glass_windscreen','05c_glass_side_L','07_seats','08_dashboard','03_front_grille','10_bumper_front','06_chassis','09_steering_wheel'):
        t=tm(KIT[n]['g']); rng=np.random.default_rng(1); w=t.area_faces/t.area; i=rng.choice(len(t.faces),2500,p=w); o=t.triangles_center[i]-t.face_normals[i]*1e-3; loc,ri,_=t.ray.intersects_location(o,-t.face_normals[i],multiple_hits=False); d=np.linalg.norm(loc-o[ri],axis=1); q=np.percentile(d,[1,5,25,50]).round(2); lo=d<.6; print('WALL %-18s p1/5/25/50 mm'%n,q,'below 0.6: %.1f%%'%(lo.mean()*100), 'e.g.',(o[ri][lo][:5]/K).round().tolist())
