#!/bin/bash
# Gate 0(a), the ONE repair for chloroform: AmberTools' published model (frcmod.chcl3 + chcl3box.off), nothing tuned.
# Same settings as dens.sh; 0.5 ns equilibration + 2 ns. usage: dens_chcl3fix.sh SCRATCH
set -e; W=$1; H=$(cd $(dirname $0); pwd); S=$W/mm; export AMBERHOME=$S/root/envs/md PATH=$S/root/envs/md/bin:$PATH GMX_MAXBACKUP=-1; G=$S/root/envs/gmx/bin.AVX2_256/gmx
d=$W/g0/chcl3fix; mkdir -p $d; cd $d
printf "source leaprc.gaff2\nloadamberparams frcmod.chcl3\nloadoff chcl3box.off\nsaveamberparm CHCL3BOX b.prmtop b.inpcrd\nquit\n" > l.in; tleap -f l.in > l.log
python -W ignore -c "import parmed as p;s=p.load_file('b.prmtop','b.inpcrd');print(len(s.residues),'molecules, box',s.box);s.save('b.top',overwrite=True);s.save('b.gro',overwrite=True)"
for k in em nvt npt; do cp $W/g0/chcl3/$k.mdp .; done; sed -i 's/nsteps=600000/nsteps=1250000/' npt.mdp; prev=b.gro
for k in em nvt npt; do $G grompp -f $k.mdp -c $prev -p b.top -o $k.tpr -maxwarn 2 > $k.g 2>&1; $G mdrun -deffnm $k -ntmpi 1 -ntomp 1 -pin off > $k.l 2>&1; prev=$k.gro; done
for b in 500 1500; do printf "Density\n\n" | $G energy -f npt.edr -b $b -e $((b+1000)) -o d.xvg 2>/dev/null | grep ^Density | sed "s/^/chcl3fix from $b ps /"; done | tee $H/dens_chcl3fix.txt
