"""Can every queued job form its separated-reactant reference? (ts_opt.run needs it only at the very end.)"""
import sys, re, math; sys.argv=["x"]; import tsrun; B=tsrun.B
J=re.search(r'^JOBS="(.*)"$',open("../queue.sh").read(),re.M).group(1).split(); bad=0
for n in J:
    import analyze; import importlib; importlib.reload(analyze); T=tsrun.setup(n); nu,el,_,sh=B.REACTIONS[n]
    try:
        p=[]
        for s in (nu,el):
            g=analyze.G_solvent("NH3") if s=="N" else analyze.G_solute(s,"NH3")
            if g is None:
                d=tsrun.RUN.load(s); k=min(d["G_rrho"],key=lambda k:abs(float(k)-B.T)); g=(d["E_gas"]+d["E_d3"]+d["dG_pcm_svp"]["NH3"]+d["G_rrho"][k])*B.H2KJ+B.R*B.T*math.log(0.0831446*B.T)
            p.append(g)
        if sh==1: p.append(analyze.G_solvent("NH3"))
        elif sh>=2: p.append(T.cat_G(B.SHUTTLE[sh]))
        print("ok  ",n,[round(x,1) for x in p], "eps",B.EPS_NH3)
    except Exception as e: bad+=1; print("FAIL",n,repr(e))
    B.EPS_NH3=22.4
print("bad:",bad)
