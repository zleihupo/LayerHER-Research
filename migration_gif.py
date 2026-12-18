"""Direct orthographic rendering of measured frames for the README preview."""
from migration import atoms,links,frames,out
import numpy as np,math
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
from functools import lru_cache
import os
fonts=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
@lru_cache(None)
def font(size,bold=False):
    path=fonts/('arialbd.ttf' if bold else 'arial.ttf')
    if not path.exists():
        from matplotlib.font_manager import findfont,FontProperties
        path=findfont(FontProperties(family='DejaVu Sans',weight='bold' if bold else 'normal'))
    return ImageFont.truetype(str(path),size*2)
palette=dict(Mo=(42,192,177),W=(156,134,237),S=(246,196,77),Se=(222,115,61),H=(250,76,62))
@lru_cache(None)
def sphere(symbol,r):
    y,x=np.mgrid[-r:r+1,-r:r+1]/r
    z=np.sqrt(np.maximum(0,1-x*x-y*y))
    v=np.clip(.31+.8*(-.4*x-.5*y+.76*z),.2,1)
    rgb=v[:,:,None]*palette[symbol]+140*np.maximum(0,-.35*x-.38*y+.856*z)[:,:,None]**16
    return Image.fromarray(np.dstack((np.clip(rgb,0,255),255*(x*x+y*y<=1))).astype('uint8'))
def draw(n):
    f=frames[n]
    img=Image.new('RGB',(1920,1080),'#f2f6f6')
    c=ImageDraw.Draw(img)
    def label(x,y,s,size=15,color='#173744',bold=False,anchor='lm'):
        c.text((2*x,2*y),s,font=font(size,bold),fill=color,anchor=anchor)
    def P(x,y,z):
        a=2.11;b=1.04
        u=x*math.cos(a)-y*math.sin(a)
        v=x*math.sin(a)+y*math.cos(a)
        return round(570+u*151),round(550-(v*math.sin(b)+z*math.cos(b))*151),z*math.sin(b)-v*math.cos(b)
    pts=[P(x,y,z+f['dz'][k]) for s,k,x,y,z in atoms]
    layers=[]
    for i,j in links:
        layers.append(((pts[i][2]+pts[j][2])/2,lambda i=i,j=j:c.line([pts[i][:2],pts[j][:2]],'#60818a',11)))
    c.rectangle((0,0,1130,1080),fill='#102c39')
    def ball(s,pt):
        r=dict(H=37,Mo=68,W=68,S=48,Se=48)[s]
        obj=sphere(s,r);img.paste(obj,(pt[0]-r,pt[1]-r),obj)
    for i,(s,k,x,y,z) in enumerate(atoms):
        layers.append((pts[i][2],lambda s=s,i=i:ball(s,pts[i])))
    for _,func in sorted(layers,key=lambda v:v[0]):func()
    for i,(s,k,x,y,z) in enumerate(atoms):
        if k in (3,5) and math.hypot(x,y)<2.2:
            label(pts[i][0]/2,pts[i][1]/2,s,15,'white',True,'mm')
    path=[P(*v['h'])[:2] for v in frames]
    c.line(path,fill='white',width=4)
    for x,y in path:c.ellipse((x-4,y-4,x+4,y+4),fill='white')
    x,y=path[n];c.ellipse((x-40,y-40,x+40,y+40),fill='white');ball('H',path[n])
    label(x/2,y/2,'H',14,'white',True,'mm')
    c.rectangle((0,0,1130,134),fill='#102c39')
    label(22,33,'LayerHER   /   C07',22,'white',True)
    label(542,33,f'{n+1:02d}  /  15',16,'#b1d9dc',True,'rm')
    c.rectangle((0,970,1130,1080),fill='#102c39')
    for j,s in enumerate(['Mo','W','S','Se','H']):
        x=72+100*j;c.ellipse((2*x-12,1014,2*x+12,1038),fill=palette[s])
        label(x+14,513,s,14,'#e3ebee',True)
    c.rectangle((1130,0,1920,1080),fill='#f2f6f6')
    label(596,40,'HYDROGEN MIGRATION',15,'#13766c',True)
    label(596,85,'Energy relative to Mo',23,'#18333e',True)
    label(596,133,f"{f['energy']:+.3f} eV",32,'#13766c',True)
    X=lambda r:round(2*(645+260*r['s']/frames[-1]['s']))
    Y=lambda v:round(2*(192+325*(.10-v)))
    for e in [.1,0,-.2,-.4]:
        c.line([(1280,Y(e)),(1820,Y(e))],fill='#c0ced1',width=2)
        label(632,Y(e)/2,f'{e:.1f}',13,'#526c77',anchor='rm')
    coords=[(X(r),Y(r['energy'])) for r in frames]
    c.line(coords,'#10786e',width=6)
    for i,(x,y) in enumerate(coords):
        r=12 if i==n else 6
        c.ellipse((x-r,y-r,x+r,y+r),fill='#f24c3c' if i==n else '#10786e')
    label(645,399,'Mo',14,anchor='mm');label(905,399,'W',14,anchor='mm')
    label(775,399,'Path length (Å)',14,anchor='mm')
    label(596,455,'H–Mo   %.3f Å'%f['mo'],16,bold=True)
    label(782,455,'H–W   %.3f Å'%f['w'],16,bold=True)
    label(596,501,'Sample order only  /  not physical time',14,'#536f78')
    return img.resize((960,540),Image.Resampling.LANCZOS)
shots=[draw(n) for n in range(15)]
shots[0].save(out/'migration.gif',save_all=True,append_images=shots[1:],duration=[1100]+[400]*6+[1300]+[400]*6+[1600],loop=0,disposal=2)
assert Image.open(out/'migration.gif').n_frames==15

