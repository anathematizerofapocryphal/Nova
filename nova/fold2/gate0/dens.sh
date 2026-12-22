#!/bin/bash
# usage: dens.sh NAME SMILES NMOL BOX_A MW SCRATCH [frcmod] : liquid density, GAFF2 + RESP, 298 K, 1 bar. 0.2 ns equilibration + 1 ns.
set -e; n=$1; smi=$2; N=$3; L=$4; W=$6; H=$(cd $(dirname $0); pwd); S=$W/mm; export AMBERHOME=$S/root/envs/md PATH=$S/root/envs/md/bin:$PATH GMX_MAXBACKUP=-1; G=$S/root/envs/gmx/bin.AVX2_256/gmx
d=$W/g0/$n; mkdir -p $d; cd $d
python - $n $H <<'P'
import sys; sys.path.insert(0,sys.argv[2]); import resp8,numpy as np,json; from rdkit import Chem; from rdkit.Chem import AllChem
m,s,q,e=resp8.fit(sys.argv[1]); AllChem.EmbedMolecule(m,randomSeed=1); np.savetxt("q.dat",q); Chem.MolToMolFile(m,"m.sdf")
P
antechamber -i m.sdf -fi mdl -o a.mol2 -fo mol2 -at gaff2 -c rc -cf q.dat -rn SOL -pf y -dr no >ac.log 2>&1; parmchk2 -i a.mol2 -f mol2 -o a.frcmod -s gaff2; [ -n "$7" ] && cp $7 a.frcmod
python -c "import parmed as p;p.load_file('a.mol2',structure=True).save('a.pdb',overwrite=True)"
printf "tolerance 2.0\nfiletype pdb\noutput box.pdb\nseed 1\nstructure a.pdb\n number $N\n inside box 1. 1. 1. $L. $L. $L.\nend structure\n" > p.inp; packmol < p.inp > p.log
printf "source leaprc.gaff2\nloadamberparams a.frcmod\nSOL=loadmol2 a.mol2\nb=loadpdb box.pdb\nset b box {$((L+1)) $((L+1)) $((L+1))}\nsaveamberparm b b.prmtop b.inpcrd\nquit\n" > l.in; tleap -f l.in > l.log
python -W ignore -c "import parmed as p;s=p.load_file('b.prmtop','b.inpcrd');s.save('b.top',overwrite=True);s.save('b.gro',overwrite=True)"
C="cutoff-scheme=Verlet\ncoulombtype=PME\nrcoulomb=0.9\nrvdw=0.9\nDispCorr=EnerPres\n"; T="tcoupl=v-rescale\ntc-grps=System\ntau-t=0.5\nref-t=298.15\n"; P="pcoupl=c-rescale\ntau-p=2\nref-p=1\ncompressibility=1e-4\n"
printf "integrator=steep\nnsteps=500\n$C" > em.mdp; printf "integrator=md\ndt=0.001\nnsteps=20000\nconstraints=h-bonds\n$C${T}gen-vel=yes\ngen-temp=298\n" > nvt.mdp
printf "integrator=md\ndt=0.002\nnsteps=600000\nconstraints=h-bonds\nnstenergy=250\n$C$T$P" > npt.mdp; prev=b.gro
for k in em nvt npt; do $G grompp -f $k.mdp -c $prev -p b.top -o $k.tpr -maxwarn 2 > $k.g 2>&1; $G mdrun -deffnm $k -ntmpi 1 -ntomp 1 -pin off > $k.l 2>&1; prev=$k.gro; done
printf "Density\nTemperature\n\n" | $G energy -f npt.edr -b 200 -o d.xvg 2>/dev/null | grep -E 'Density|Temperature' | sed "s/^/$n /" | tee $H/dens_$n.txt
grep Performance npt.log
