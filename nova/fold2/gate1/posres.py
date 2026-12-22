"""Adds position restraints (heavy atoms of mPE, active only with -DPOSRES) to sys.top for the solvent equilibration."""
import sys,re
for p in sys.argv[1:]:
    t=open(p).read()
    if "POSRES" in t: continue
    i=t.index("[ moleculetype ]"); j=t.index("[ moleculetype ]",i+5); b=t[i:j]; at=b[b.index("[ atoms ]"):b.index("[ bonds ]")]
    H=[l.split() for l in at.split("\n") if l.strip() and l.strip()[0].isdigit()]; assert len(H)==302
    r="".join(f"{a[0]:>6s} 1 1000 1000 1000\n" for a in H if not a[4].upper().startswith("H")); open(p,"w").write(t[:j]+"#ifdef POSRES\n[ position_restraints ]\n"+r+"#endif\n\n"+t[j:]); print(p,r.count("\n"),"restrained atoms")
