#!/bin/bash
# Gate 1 driver. usage: run1.sh SCRATCH. Order: 2 acetonitrile runs side by side (2 threads each), then 2 chloroform. Resumable: rerun the same command.
# ~25-min chunks (-maxh), GROMACS checkpoint every 5 min, after each chunk: temperature+density guard (check1.py; stops the driver), analysis + checkpoint copy to branch ws8-ckpt (single commit).
# Early stop (pre-set): both acetonitrile runs 0% folded over the last 10 ns with d6 > 12 A -> file STOP_MELTS, chloroform not started.
S=$1; H=$(cd $(dirname $0); pwd); G=$S/mm/root/envs/gmx/bin.AVX2_256/gmx; PY=/tmp/claude-0/s/494505667444/scratchpad/venv/bin/python; export GMX_MAXBACKUP=-1 OPENBLAS_CORETYPE=Haswell; NS=${NS:-50}; MAXH=${MAXH:-0.42}
prep(){ d=$S/g1/$1_$2; mkdir -p $d; cd $d; T=$S/g1/$1/sys.top; [ -s md.tpr ] && return 0
  sed "s/SEED/$((1000*$2+17))/" $H/nvt.mdp > nvt.mdp; (echo define=-DPOSRES; cat nvt.mdp) > a.mdp
  (echo define=-DPOSRES; echo refcoord_scaling=com; sed 's/nsteps=.*/nsteps=100000/; s/nstxout-compressed=6000/nstxout-compressed=0/' $H/md.mdp) > b.mdp
  sed "s/nsteps=.*/nsteps=$(python3 -c "print(int($NS*1000/0.002))")/" $H/md.mdp > c.mdp
  $G grompp -f a.mdp -c ../$1/em.gro -r ../$1/em.gro -p $T -o nvt.tpr -maxwarn 1 > g1 2>&1 && $G mdrun -deffnm nvt -ntmpi 1 -ntomp ${NT:-2} -pin off > l1 2>&1 &&
  $G grompp -f b.mdp -c nvt.gro -t nvt.cpt -r ../$1/em.gro -p $T -o npt.tpr -maxwarn 1 > g2 2>&1 && $G mdrun -deffnm npt -ntmpi 1 -ntomp ${NT:-2} -pin off > l2 2>&1 &&
  $G grompp -f c.mdp -c npt.gro -t npt.cpt -p $T -o md.tpr -maxwarn 1 > g3 2>&1 || { echo "PREP FAILED $1 $2"; rm -f md.tpr; return 1; }; }
chunk(){ cd $S/g1/$1_$2; [ -e md.gro ] && return 0; $G mdrun -deffnm md -cpi md.cpt -cpt 5 -maxh $MAXH -ntmpi 1 -ntomp ${NT:-2} -pin off > l3 2>&1 || { echo "MD FAILED $1 $2: $(grep -m1 -A3 -i 'fatal\|error' l3 | tr '\n' ' ')"; return 1; }; }
ana(){ a=(); for r in "$@"; do d=$S/g1/$r; [ -s $d/md.xtc ] || continue; [ -s $S/g1/mpe.gro ] || (head -1 $d/npt.gro; echo 302; sed -n 3,304p $d/npt.gro; tail -1 $d/npt.gro) > $S/g1/mpe.gro; echo 0 | $G trjconv -f $d/md.xtc -s $S/g1/mpe.gro -dt 24 -o $d/t.gro > /dev/null 2>&1; a+=($r=$d/t.gro); done; $PY $H/an1.py "${a[@]}"; }
ck(){ python3 - $S/g1 $H <<'E'
import subprocess as sp,os,sys,glob
g,H=sys.argv[1:]; R="/home/user/nova"; e=dict(os.environ,GIT_INDEX_FILE=g+"/idx"); 
if os.path.exists(g+"/idx"): os.remove(g+"/idx")
run=lambda *a,**k:sp.run(["git","-C",R,*a],env=e,capture_output=True,text=True,**k)
F=[f for f in glob.glob(g+"/*_[123]/md.*") if f.rsplit(".",1)[1] in("cpt","tpr","xtc","edr","gro","log")]+glob.glob(g+"/*/em.gro")+glob.glob(g+"/*/sys.top")+glob.glob(g+"/mpe.gro")
for f in sorted(F):
    if os.path.getsize(f)<90e6:
        b=run("hash-object","-w",f).stdout.strip(); run("update-index","--add","--cacheinfo",f"100644,{b},g1/{os.path.relpath(f,g)}")
t=run("write-tree").stdout.strip(); c=run("commit-tree",t,"-m","container 8: latest gate-1 checkpoint (single commit, overwritten)\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>\nClaude-Session: https://claude.ai/code/session_019c1vskK2KeD2Rb5SoLKNrv").stdout.strip()
assert not run("ls-tree","-r","--name-only",c).stdout=="" ; p=run("push","-q","--force","origin",f"{c}:refs/heads/ws8-ckpt"); print("ckpt",c[:7],"push",p.returncode,p.stderr.strip()[-150:] if p.returncode else "")
E
}
verdict(){ python3 $H/check1.py verdict $H/gate1.json "$@"; }
guard(){ for r in "$@"; do (cd $S/g1/$r; printf 'Temperature\nDensity\n\n' | $G energy -f md.edr -o g.xvg > g.out 2>&1); done; python3 $H/check1.py guard $S/g1 "$@"; }
for sol in acn chcl3; do
  [ -e $S/g1/STOP_MELTS ] && break
  if [ $sol = chcl3 ]; then  # section 4: both >= 50% HOLDS; both <= 10% MELTS -> stop; else third run alone on 4 threads, majority of three
    verdict acn_1 acn_2; v=$?; [ $v = 1 ] && { echo STOP_ACN; break; }
    if [ $v = 2 ]; then NT=4; prep acn 3 || exit 1; echo "$(date -u +%d.%H:%M) acn_3 prepared"
      while [ ! -e $S/g1/acn_3/md.gro ]; do chunk acn 3 || exit 1; echo "$(date -u +%d.%H:%M)"; guard acn_3 || exit 1; ana acn_3; ck; done; NT=2
      verdict acn_1 acn_2 acn_3 || { echo STOP_ACN; break; }; fi
  fi
  prep $sol 1 & p1=$!; prep $sol 2 & p2=$!; wait $p1 || exit 1; wait $p2 || exit 1; echo "$(date -u +%d.%H:%M) $sol prepared"
  while [ ! -e $S/g1/${sol}_1/md.gro ] || [ ! -e $S/g1/${sol}_2/md.gro ]; do
    chunk $sol 1 & p1=$!; chunk $sol 2 & p2=$!; wait $p1 || exit 1; wait $p2 || exit 1
    echo "$(date -u +%d.%H:%M)"; guard ${sol}_1 ${sol}_2 || exit 1; ana acn_1 acn_2 acn_3 chcl3_1 chcl3_2; ck; [ -n "$ONCE" ] && exit 0
    [ $sol = acn ] && python3 - $H/gate1.json <<'E' && { touch $S/g1/STOP_MELTS; echo STOP_MELTS; break; }
import json,sys; R=json.load(open(sys.argv[1])); r=[R.get(k) for k in("acn_1","acn_2")]; st=.12
def bad(x):
    if not x or x["ns"]<10: return False
    k=int(10/st); d,n=x["d6"][-k:],x["n6"][-k:]; return min(d)>7.5 and sum(d)/len(d)>12 or (not any(a<7.5 and b>=4 for a,b in zip(d,n)) and sum(d)/len(d)>12)
sys.exit(0 if all(map(bad,r)) else 1)
E
  done
done; echo GATE1_DONE
