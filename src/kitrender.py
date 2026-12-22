"""kitrender.py samples WxH outdir view...  - renders the real 1:24 print solids (assembled views, 'exploded', 'plates')"""
import sys,pickle; from bl import *; from types import SimpleNamespace as NS
reset(); COL=dict(paint=(.33,.54,.51),chrome=(.52,.53,.55),black=(.02,.02,.021),red=(.42,.012,.015),cream=(.80,.75,.62),clear=(.8,.88,.88))
MT={c:mat('PLA_'+c,v,rough=.42 if c!='chrome' else .3,metal=.7 if c=='chrome' else 0,trans=.75 if c=='clear' else 0) for c,v in COL.items()}
def put(n,V,F,c,col): return add(n,NS(V=V,F=F,N=None),MT[c],col,smooth=28)
A=pickle.load(open('../cache/kit_asm.pkl','rb')); studio(); TF,TR=1237,1227
def asm():
    EX={'01':(0,0,900),'02':(0,0,900),'05':(0,0,520),'07':(0,0,250),'08':(0,0,250),'09':(0,0,300),'03':(0,-520,900),'04':(0,-620,900),'17':(0,-900,900),'18':(260,-420,900),'19':(-260,-420,900),'10':(0,-620,500),'11':(0,620,500),'20':(120,420,900),'21':(-120,420,900),'22':(0,560,900),'23':(0,-900,500),'24':(0,-900,500),'25':(0,900,800),'26':(0,900,800)}
    for n,(V,F,c) in A.items():
        ex=np.array(EX.get(n[:2],(0,0,0)))
        if n[:2] in('12','13','14'):
            for s in(1,-1):
                for y,t in((0,TF),(2400,TR)):
                    W=V*([1,1,1] if s>0 else [-1,-1,1])+[s*t/2,y,300]; w=dict([('12',300),('13',470),('14',640)])[n[:2]]
                    put(f'{n}{s}{y}',W,F,c,'asm'); put(f'x{n}{s}{y}',W+[s*w,0,0],F,c,'exp')
            continue
        z=(0,0,0) if n[:2] not in('15','16') else (0,0 if n[:2]=='15' else 2400,300); V=V+np.array(z)
        for v,q in [(V,n)]+([(V*[-1,1,1],n+'m')] if n[:2] in('17','22') else []): f=F if q==n else F[:,::-1]; put(q,v,f,c,'asm'); put('x'+q,v+ex,f,c,'exp')
asm()
P=pickle.load(open('../cache/kit_print.pkl','rb')); x=y=row=0
for n,ps in sorted(P.items(),key=lambda i:-np.ptp(np.vstack([p[1] for p in i[1]])[:,1])):
    a=np.vstack([p[1] for p in ps]); w,d=np.ptp(a,axis=0)[:2]
    if x+w>250: x=0;y+=row+7;row=0
    for k,V,F,c in ps: put('p'+k,(V+[x+w/2-125,y+d/2,0])*17,F,c,'plates')
    x+=w+7; row=max(row,d)
VIEWS['exploded']=((6.6,-6.2,4.3),(0,1.35,.95),46); VIEWS['plates']=((0,-2.6,8.6),(0,1.95,0),50); VIEWS['belly']=((2.6,-2.2,-2.6),(0,1.35,.25),36)
w,h=map(int,sys.argv[2].split('x')); gpu(int(sys.argv[1]),(w,h))
for v in sys.argv[4:]:
    m={'exploded':'exp','plates':'plates'}.get(v,'asm')
    for c in('asm','exp','plates'): bpy.data.collections[c].hide_render=c!=m
    shoot(v,f'{sys.argv[3]}/kit_{v}.png')
    if v=='belly': pass
