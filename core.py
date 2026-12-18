"""Conditional DDPM over hexagonal MX2 cell parameters."""
import csv,sys,itertools
from pathlib import Path
import torch as t
from torch import nn
from ase.data import atomic_numbers as Z,covalent_radii as R
from ase.build import mx2
from ase.io import write,read
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

t.set_num_threads(2)
t.manual_seed(71)
out=Path('results')

def features(m,x,p):
    return [[Z[s]/80,float(R[Z[s]])/2,float(i==0),float(p)] for i,s in enumerate([m,x,x])]
rows={}
for r in list(csv.reader(open('train.csv')))[1:]:
    key=tuple(r[1:4])
    if key not in rows or r[-1]!='nan': rows[key]=r[4:]
g=t.tensor([features(m,x,int(p)) for m,x,p in rows])
y=t.tensor([[float(v) for v in r] for r in rows.values()])
mu=y[:,:2].mean(0)
sd=y[:,:2].std(0)
clean=(y[:,:2]-mu)/sd
beta=t.linspace(.001,.20,64)
ab=(1-beta).cumprod(0)
class Graph(nn.Module):
    def __init__(self):
        super().__init__()
        self.node=nn.Linear(4,48)
        self.msg=nn.Sequential(nn.Linear(98,64),nn.SiLU(),nn.Linear(64,48))
        self.head=nn.Sequential(nn.Linear(53,96),nn.SiLU(),nn.Linear(96,64),nn.SiLU(),nn.Linear(64,4))
    def forward(self,g,x,u):
        h=self.node(g)
        a=h[:,[0,1,0,2]]
        b=h[:,[1,0,2,0]]
        msg=self.msg(t.cat([a,b,x[:,None].expand(-1,4,-1)],2)).mean(1)
        return self.head(t.cat([msg,x,u,t.sin(6*u),t.cos(6*u)],1))

def train(model,opt,history,g,y,clean):
    for step in range(1000):
        i=t.randint(1,65,(len(g),1))
        q=ab[i-1]
        eps=t.randn_like(clean)
        noise=model(g,clean*q.sqrt()+eps*(1-q).sqrt(),i/64)[:,:2]
        pred=model(g,clean,t.zeros_like(q))[:,2:]
        err=(pred-y[:,2:].nan_to_num()/t.tensor([1.,200.])).square()
        loss=(noise-eps).square().mean()+.3*err[:,0].mean()+.2*err[t.isfinite(y[:,3]),1].mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        history.append(loss.item())

@t.no_grad()
def draw(model,graph):
    z=t.randn(len(graph),2)
    u=t.ones_like(z[:,:1])
    for i in reversed(range(64)):
        noise=model(graph,z,u*((i+1)/64))[:,:2]
        z=(z-beta[i]*noise/(1-ab[i]).sqrt())/(1-beta[i]).sqrt()
        if i:z+=t.randn_like(z)*(beta[i]*(1-ab[i-1])/(1-ab[i])).sqrt()

    return z
