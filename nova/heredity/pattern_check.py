import pattern_copy as P, numpy as np, json
out=[]
for lattice in ("square","triangular"):
    for Jh,Jv in [(4,3),(4,6),(2,4),(2,6)]:
        for n_eq in (60,300):
            mis=[P.run(lattice,Jv,Jh,L=64,G=20,n_eq=n_eq,seed=s)['MI'] for s in range(3)]
            m=np.mean(mis,0); sd=np.std(mis,0)
            out.append(dict(lattice=lattice,Jh=Jh,Jv=Jv,n_eq=n_eq,MI=m.tolist(),sd=sd.tolist()))
            print(f"{lattice:10s} Jh={Jh} Jv={Jv} n_eq={n_eq}: MI g=1,2,5,10,20 = {np.round(m,3).tolist()} (sd {np.round(sd,3).tolist()})",flush=True)
json.dump(out,open("pattern_check.json","w"),indent=1)
