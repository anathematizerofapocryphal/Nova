"""Gate 1 analysis with the pre-set definition: folded = d6 < 7.5 A and >= 4 of 6 i/i+6 contacts. usage: an1.py RUN=t.gro ... -> gate1.json"""
import sys,os,json,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/.."); import hold8 as h
from collections import deque
nb=[[b.GetIdx() for b in a.GetNeighbors()] for a in h.m.GetAtoms()]; O=[]; seen={0}; Qe=deque([0])
while Qe:
    i=Qe.popleft()
    for j in nb[i]:
        if j not in seen: seen.add(j); O.append((i,j)); Qe.append(j)
F=os.path.dirname(os.path.abspath(__file__))+"/gate1.json"; R=json.load(open(F)) if os.path.exists(F) else {}
for a in sys.argv[1:]:
    n,p=a.split("="); L=open(p).read().split("\n"); N=h.nat+3; t=[];d=[];c=[]
    for k in range(0,len(L)-N+1,N):
        X=np.array([[float(l[20:28]),float(l[28:36]),float(l[36:44])] for l in L[k+2:k+2+h.nat]])*10; B=np.array([float(v) for v in L[k+N-1].split()[:3]])*10
        for i,j in O: X[j]-=B*np.round((X[j]-X[i])/B)
        t.append(float(L[k].split("t=")[1].split()[0])/1000); d.append(round(h.d6(X),2)); c.append(h.n6(X))
    d,c,t=map(np.array,(d,c,t)); f=(d<7.5)&(c>=4); w=t>=25
    s=lambda m:round(float(f[m].mean()),3) if m.any() else None
    R[n]=dict(ns=round(float(t[-1]),2),folded_all=s(t>=0),folded_last25=s(w) if t[-1]>49.9 else None,folded_last5=s(t>t[-1]-5),d6_last5=round(float(d[t>t[-1]-5].mean()),2),n6_last5=round(float(c[t>t[-1]-5].mean()),2),d6=d[::5].tolist(),n6=c[::5].tolist()); print(n,{k:v for k,v in R[n].items() if k not in("d6","n6")})
json.dump(R,open(F,"w"))
