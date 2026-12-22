"""Assembly simulation: withdraw every part along its fitting direction and report the worst interference (printed mm3)."""
from printkit import *
def path(g,obst,d,steps=(0,.5,1,2,3,5,8,12,18,26,36,48)):
    r=[]
    for s in steps:
        m=g.translate(tuple(np.array(d,float)*s*MM)); r.append(max((m^o).volume() for o in obst)*K**3)
    i=int(np.argmax(r)); return r[i],steps[i]
if __name__=='__main__':
    print('pane material shaved (mm3)',RL_,'left',[round(g.volume()*K**3) for g in (G_ws,G_bl,G_sl)])
    kg={n:d['g'] for n,d in KIT.items()}; B=[kg['01_body'],kg['02_body_trim']]
    T=[('06_chassis',(0,0,-1),B),('07_seats',(0,0,-1),B),('08_dashboard',(0,0,-1),B),('03_front_grille',(0,-1,0),B),('10_bumper_front',(0,-1,0),B),('11_bumper_rear',(0,1,0),B),('18_corner_lamp_L',tuple(tn),B),('20_tail_lamp_L',(0,1,0),B),('22_reversing_lamp',(0,1,0),B),('17_headlamp_lens',(0,-1,0),[kg['03_front_grille']])]
    for n in kg:
        if 'glaz' in n or 'glass' in n:
            d={'05a':(0,1,0),'05b':(0,-1,0),'05c':(-1,0,0),'05d':(1,0,0)}.get(n[:3],(0,0,-1)); T.append((n,d,B))
    ax=[wR(kg[p],s,y,t) for p in('12_tyre','13_rim') for s in(1,-1) for y,t in((0,TF),(2400,TR))]; T.append(('wheels+axles',(0,0,-1),B)); kg['wheels+axles']=U(*ax)
    for n,d,o in T: v,s=path(kg[n],o,d,*([(0,.12,.25,.5,.75,1,1.5,2,3,4,5)] if n.startswith('05') else [])); print('%-20s worst %.2f mm3 at %.1f mm'%(n,v,s),'OK' if v<.1 else '<<< BLOCKED')
