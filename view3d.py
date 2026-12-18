from ase.io import read
import numpy as np,json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
colors=dict(Mo='#157f90',W='#5a50ac',S='#ecaf2e',Se='#da6244')
models={}
for i in range(1,13):
    key=f'C{i:02}'
    a=read(f'results/{key}.cif').repeat((3,3,1))
    p=a.positions-a.positions.mean(0)
    atoms=[[s,*r.round(6)] for s,r in zip(a.get_chemical_symbols(),p)]
    edges=[[j,k] for j,r in enumerate(p) for k in range(j) if 2<np.linalg.norm(r-p[k])<2.85]
    models[key]=[atoms,edges]
fig=plt.figure(figsize=(11,6),facecolor='#f4f7fa')
ax=fig.add_axes([0,0,1,.87],projection='3d',facecolor='#f4f7fa')
atoms,edges=models['C07']
p=np.array([r[1:] for r in atoms])
for j,k in edges:
    ax.plot(*p[[j,k]].T,color='#8495aa',lw=2)
ax.scatter(*p.T,s=[340 if r[0] in ['W','Mo'] else 180 for r in atoms],c=[colors[r[0]] for r in atoms],edgecolors='white',linewidth=.8,depthshade=False)
ax.set_box_aspect(np.ptp(p,axis=0),zoom=1.38)
ax.view_init(24,-74)
ax.set_axis_off()
fig.text(.05,.9,'C07   /   Mo₃WS₅Se₃',fontsize=22,weight='bold',color='#17304b')
fig.text(.05,.845,'Unrelaxed parent   ·   3 × 3 periodic copies   ·   108 atoms',color='#49617a')
fig.legend(handles=[Line2D([],[],marker='o',ls='',color=c,label=s,ms=10) for s,c in colors.items()],loc='upper right',bbox_to_anchor=(.96,.95),ncol=4,frameon=False,columnspacing=1)
fig.savefig('results/C07_3D.png',dpi=150)
Path('results/viewer.html').write_text("""<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1"><title>LayerHER 3D</title>
<style>body{background:#f4f7fa;color:#18324b;text-align:center;font:16px system-ui}canvas{width:96vw;height:65vh;touch-action:none;cursor:grab}button,select{padding:7px 12px;border:1px solid #ccd7df;background:white;border-radius:8px;font:inherit}span{margin:10px}</style>
<h2>LayerHER · 三维晶体结构</h2><select id="pick"></select> <button onclick="setView(-.28,.42)">斜视</button> <button onclick="setView(0,Math.PI/2)">俯视</button> <button onclick="setView(0,0)">侧视</button>
<p id="legend"></p><canvas></canvas><p>拖动旋转 · 滚轮缩放 ｜ 未弛豫母体，面内 3 × 3 平铺，连线表示 2–2.85 Å 的近邻</p>
<script>const data="""+json.dumps(models)+",colors="+json.dumps(colors)+""";
const c=document.querySelector('canvas'),ctx=c.getContext('2d'),sel=document.querySelector('select');
for(let k in data)sel.add(new Option(k,k));sel.value='C07';
document.querySelector('#legend').innerHTML=Object.entries(colors).map(([s,v])=>'<span style="color:'+v+'">● </span>'+s).join(' ');
let a,b,z;
function setView(x,y){a=x;b=y;z=1;draw()}
function draw(){
let w=c.width=c.clientWidth*2,h=c.height=c.clientHeight*2,f=Math.min(w/30,h/24)*z;
let [atoms,edges]=data[sel.value],p=atoms.map(([s,x,y,t])=>{
let u=x*Math.cos(a)-y*Math.sin(a),v=x*Math.sin(a)+y*Math.cos(a);
return [w/2+u*f,h/2-(v*Math.sin(b)+t*Math.cos(b))*f,t*Math.sin(b)-v*Math.cos(b),s]});
let items=p.map(([x,y,d,s])=>[d,()=>{let r=f*(['Mo','W'].includes(s)?.88:.65),g=ctx.createRadialGradient(x-r*.35,y-r*.42,0,x,y,r);g.addColorStop(0,'white');g.addColorStop(.45,colors[s]);g.addColorStop(1,colors[s]);ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,r,0,7);ctx.fill()}]);
for(let [i,j] of edges){let [x,y,d]=p[i],[u,v,e]=p[j];items.push([(d+e)/2,()=>{ctx.strokeStyle='#93a7b9';ctx.lineWidth=f*.16;ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.stroke()}])}
items.sort((x,y)=>x[0]-y[0]).forEach(x=>x[1]())}
c.onpointerdown=e=>c.setPointerCapture(e.pointerId);c.onpointermove=e=>{if(c.hasPointerCapture(e.pointerId)){a+=e.movementX*.01;b+=e.movementY*.01;draw()}};
c.onwheel=e=>{e.preventDefault();z=Math.max(.4,Math.min(4,z*Math.exp(-e.deltaY*.001)));draw()};sel.onchange=window.onresize=draw;setView(-.28,.42)
</script>""",encoding='utf8')
