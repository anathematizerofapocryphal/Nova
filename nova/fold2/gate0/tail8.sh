#!/bin/bash
# After both 3.2 A points exist: find each orientation's best distance (parabola through the lowest 3 points, rounded to 0.05 A), stop
# nothing, then run SAPT0 and wB97M-V/def2-TZVP (counterpoise) there. usage: tail8.sh SCRATCH
S=$1; P=$(cd $(dirname $0); pwd); export MAMBA_ROOT_PREFIX=$S/mm/root; R="$S/mm/bin/micromamba run -n psi python -u $P/qm.py"; mkdir -p $S/qmrun3; cd $S/qmrun3
until [ $(grep -c '"item": "dim:..:3.2"' $P/qm.jsonl) -ge 2 ]; do sleep 20; done
Z=$(python3 -I - $P/qm.jsonl <<'E'
import json,sys
D=[json.loads(l) for l in open(sys.argv[1])]
for o in("pd","ap"):
    r=sorted({float(d["item"].split(":")[2]):d["Eint_kJ"] for d in D if d["item"].startswith("dim:"+o)}.items()); z=[a for a,_ in r]; e=[b for _,b in r]; i=min(max(e.index(min(e)),1),len(z)-2)
    (a,b,c),(x,y,w)=z[i-1:i+2],e[i-1:i+2]; n=(b-a)**2*(y-w)-(b-c)**2*(y-x); d=(b-a)*(y-w)-(b-c)*(y-x); print(o,"%.2f"%(round((b-n/d/2)*20)/20))
E
); echo "best distances: $Z"; set -- $Z
$R 1 sapt:$1:$2 sapt:$3:$4 & while pgrep -f '[q]m.py [12] (resp|dim)' >/dev/null; do sleep 15; done; $R 3 wb:$1:$2 wb:$3:$4; wait; echo TAIL_DONE
