"""Container 8 (22 Dec), PLAN_METHOD.md revision 2 cross-check: re-evaluate saved acetonitrile MD frames (hold8) in ALPB
chloroform, same geometry and topology. dE = E(CHCl3) - E(MeCN) per frame. Then, for folded F (d6 < 7.5 A) and unfolded U:
dF_X = -RT ln<exp(-dE/RT)>_X and ddG = dG_fold(MeCN) - dG_fold(CHCl3) = dF_U - dF_F. ddG < 0: helix favoured more in MeCN
(experiment). Frames are correlated and U comes only from melted helices, so the error is taken from the spread over runs.
usage: solv8.py SCRATCH [stride] ; appends to solv8.jsonl (resumable); solv8.py report"""
import os,sys,glob,json,shutil,re,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import pipe2 as pp
J=os.path.join(pp.HERE,"solv8.jsonl"); RT=8.314462e-3*298.15; H=2625.4996
if sys.argv[1]!="report":
    import ctrl; import hold8 as h
    S=sys.argv[1]; st=int(sys.argv[2]) if len(sys.argv)>2 else 20; done={json.loads(l)["id"] for l in open(J)} if os.path.exists(J) else set()
    def E(d,sol):
        pp.sh([pp.XTB,"c.xyz","--gfnff","--alpb",sol,"--sp"],d,"l.log"); L=[l for l in open(d+"/l.log") if "TOTAL ENERGY" in l]; return float(L[-1].split()[3]) if L else None
    for r in sorted(glob.glob(os.path.join(h.W,"hold8","helix_*"))):
        n=os.path.basename(r); topo=os.path.join(h.CK,n,"gfnff_topo")
        for p in sorted(glob.glob(r+"/p*"),key=lambda x:int(re.search(r"p(\d+)_",os.path.basename(x)).group(1))):
            k=int(re.search(r"p(\d+)_",os.path.basename(p)).group(1)); f=p+"/xtb.trj"
            if not os.path.exists(f) or not os.path.exists(p+"/mdrestart") and "helix8_s8" not in n: continue
            fr=[x for x in pp.frames(f) if len(x)==h.nat+2]
            for i in range(st-1,len(fr),st):
                key=f"{n}|{k}|{i}"
                if key in done: continue
                X=h.rd(fr[i])
                if not h.fs.topo_ok(h.m,X): break
                d=os.path.join(S,"sp"); shutil.rmtree(d,ignore_errors=True); os.makedirs(d); open(d+"/c.xyz","w").write("\n".join(fr[i])+"\n"); shutil.copy(topo,d)
                a,c=E(d,"acetonitrile"),E(d,"chcl3")
                if None in (a,c): continue
                open(J,"a").write(json.dumps(dict(id=key,run=n,ps=(k-1)*h.PPS+(i+1)*.25,d6=round(h.d6(X),2),n6=h.n6(X),dE=round((c-a)*H,2)))+"\n")
D=[json.loads(l) for l in open(J)]; F=lambda v:-RT*np.log(np.mean(np.exp(-(v-v.min())/RT)))+v.min()
def dd(D):
    f=np.array([x["dE"] for x in D if x["d6"]<7.5]);u=np.array([x["dE"] for x in D if x["d6"]>=7.5])
    return None if min(len(f),len(u))<5 else dict(nF=len(f),nU=len(u),mean_ddG=round(float(u.mean()-f.mean()),1),exp_ddG=round(float(F(u)-F(f)),1),sdF=round(float(f.std()),1),sdU=round(float(u.std()),1))
print("all",dd(D)); [print(r[6:22],dd([x for x in D if x["run"]==r])) for r in sorted({x["run"] for x in D})]
if len(D)>5: print("slope dE vs d6 (kJ/mol/A)",round(float(np.polyfit([x["d6"] for x in D],[x["dE"] for x in D],1)[0]),2),"n",len(D))
