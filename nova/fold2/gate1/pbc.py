import sys,numpy as np
sys.path.insert(0,"/home/user/nova/nova/fold2"); import hold8 as h
from collections import deque
nb=[[b.GetIdx() for b in a.GetNeighbors()] for a in h.m.GetAtoms()]; O=[]; seen={0}; Q=deque([0])
while Q:
    i=Q.popleft()
    for j in nb[i]:
        if j not in seen: seen.add(j); O.append((i,j)); Q.append(j)
ring=np.array([a.GetIsAromatic() for a in h.m.GetAtoms()]); hv=np.array([a.GetAtomicNum()>1 for a in h.m.GetAtoms()])
for r in sys.argv[1:]:
    L=open(f"/tmp/claude-0/s/238311045798/scratchpad/pbc/{r}.gro").read().split("\n"); N=h.nat+3; print(r)
    out=[]
    for k in range(0,len(L)-N+1,N):
        X=np.array([[float(l[20:28]),float(l[28:36]),float(l[36:44])] for l in L[k+2:k+2+h.nat]])*10; b=[float(v)*10 for v in L[k+N-1].split()]
        M=np.zeros((3,3)); M[0,0],M[1,1],M[2,2]=b[:3]
        if len(b)==9: M[0,1],M[0,2],M[1,0],M[1,2],M[2,0],M[2,1]=b[3:]
        Mi=np.linalg.inv(M)
        for i,j in O: X[j]-=np.round((X[j]-X[i])@Mi)@M
        Y=X[hv]; mn=99; ar=99
        for a in(-1,0,1):
            for c in(-1,0,1):
                for e in(-1,0,1):
                    if (a,c,e)==(0,0,0): continue
                    s=np.array([a,c,e])@M; D=np.linalg.norm(Y[:,None]-Y[None]-s,axis=-1); mn=min(mn,D.min()); R=X[ring]; ar=min(ar,np.linalg.norm(R[:,None]-R[None]-s,axis=-1).min())
        ext=np.linalg.norm(Y[:,None]-Y[None],axis=-1).max()
        out.append((float(L[k].split("t=")[1].split()[0])/1000,h.d6(X),h.n6(X),ext,mn,ar))
    o=np.array(out); print(" box",[round(v,1) for v in b],"frames",len(o))
    print(" ns     d6   n6  longest  min-image(heavy) min-image(ring) | frac of frames with heavy image contact <4.5 A")
    for lo in np.arange(0,50,2.5):
        m=(o[:,0]>=lo)&(o[:,0]<lo+2.5); q=o[m]; print(f" {lo:4.1f} {q[:,1].mean():6.1f} {q[:,2].mean():4.1f} {q[:,3].mean():6.1f} {q[:,4].min():6.1f} {q[:,5].min():8.1f}   {(q[:,4]<4.5).mean():.2f}")
