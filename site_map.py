from ase.io import read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import csv
a=read('results/C01.cif')
v,w=a.cell.array[:2,:2]
fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
p=np.array([[0,0],v,v+w,w,[0,0]])
ax.plot(*p.T,ls='--',lw=1.1,c='#8896a2')
dist=[]
for i in [1,4,7,10]:
    xy=a.positions[i,:2]
    ax.scatter(*xy,s=1060,c='#f7d383' if i!=4 else '#167463',zorder=4)
    ax.text(*xy,'S'+str(i+1),ha='center',va='center',color='white' if i==4 else '#3c3629',weight='bold',zorder=6)
    neigh=[]
    for m in a:
        if m.symbol not in ['W','Mo']:continue
        d,vector=a.get_distance(i,m.index,mic=True),a.get_distance(i,m.index,mic=True,vector=True)
        if d>2.8:continue
        end=xy+vector[:2]
        neigh.append(m.symbol)
        ax.plot(*np.array([xy,end]).T,c='#b4c5d4',lw=2,zorder=1)
        ax.scatter(*end,s=450,c='#23496a' if m.symbol=='W' else '#974051',zorder=2)
        ax.text(*end,m.symbol,fontsize=8,color='white',ha='center',va='center',zorder=3)
    assert len(neigh)==3
    dist.append([i+1,neigh.count('Mo'),neigh.count('W'),round(a.get_distance(i,5,mic=True),4)])
ax.set_aspect('equal')
ax.margins(.13)
ax.axis('off')
ax.set_title('C01   /   Top sulfur sites and nearest metals',weight='bold')
fig.text(.5,.015,'Periodic images shown   •   Lower chalcogen layer omitted',ha='center',fontsize=9)
fig.savefig('results/site_map.png',dpi=150)
with open('results/neighbors.csv','w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow(['index','Mo_neighbors','W_neighbors','nearest_Se_A'])
    wr.writerows(dist)
print(dist)
