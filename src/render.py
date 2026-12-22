"""render.py samples WxH outdir view[:orthoscale] ..."""
import sys,bpy; from bl import *
bpy.ops.wm.open_mainfile(filepath='../out/moskvich408.blend'); w,h=map(int,sys.argv[2].split('x')); gpu(int(sys.argv[1]),(w,h))
for v in sys.argv[4:]: shoot(v,f'{sys.argv[3]}/{v}.png')
