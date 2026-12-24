"""guard G1DIR RUN...: T 298.15 +- 1 K (newest 0.3 ns +- 1.5), no 100-ps block above 303 K, density within 1% (newest 1.5%) of acn 761 / chcl3 1469. verdict JSON RUN...: section 4 rule."""
import sys,json
if sys.argv[1]=="verdict":
    R=json.load(open(sys.argv[2])); f=[R[k]["folded_last25"] for k in sys.argv[3:]]; hi=sum(x>=.5 for x in f); lo=sum(x<=.1 for x in f)
    v=("HOLDS",0) if hi>=2 else ("MELTS",1) if lo>=2 else ("SPLIT",2) if len(f)==2 else ("NOT_RESOLVED",1); print("ACN_VERDICT",v[0],f); sys.exit(v[1])
import numpy as np; ok=True
for r in sys.argv[3:]:
    a=np.array([[float(v) for v in l.split()] for l in open(f"{sys.argv[2]}/{r}/g.xvg") if l[0] not in "@#"]); a=a[a[:,0]>=min(50,a[-1,0]/2)]; ref=761. if r[:3]=="acn" else 1469.; n=a[a[:,0]>a[-1,0]-300]
    k=np.floor(a[:,0]/100); hot=max(a[k==b,1].mean() for b in set(k)); T,D,Tn,Dn=a[:,1].mean(),a[:,2].mean(),n[:,1].mean(),n[:,2].mean()
    g=abs(T-298.15)<1 and abs(Tn-298.15)<1.5 and abs(D/ref-1)<.01 and abs(Dn/ref-1)<.015 and hot<303; ok&=g
    print(f"guard {r} T {T:.2f} newest {Tn:.2f} hottest block {hot:.1f} | density {D:.1f} newest {Dn:.1f} | {'ok' if g else 'GUARD FAILED'}")
sys.exit(0 if ok else 1)
