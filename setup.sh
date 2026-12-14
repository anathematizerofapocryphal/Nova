#!/bin/bash
# One-command setup for a fresh Linux container. Run from the repo root: bash setup.sh
# Recreates the exact paths the scripts expect (no code edits needed):
#   /home/user/nova                                  -> symlink to <repo>/nova
#   /tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb   (xtb 6.7.1)
#   /tmp/claude-0/s/494505667444/scratchpad/venv     (Python venv: rdkit pyscf geometric pyscf-dispersion)
set -e
REPO=$(cd "$(dirname "$0")" && pwd)
S=/tmp/claude-0/s/494505667444/scratchpad
mkdir -p $S/tools /home/user
[ -x $S/tools/xtb-dist/bin/xtb ] || tar xf $REPO/tools/xtb.tar.xz -C $S/tools
if [ "$REPO" = "/home/user/nova" ]; then   # repo itself cloned at /home/user/nova: expose nova/* at the top level
  for d in $REPO/nova/*; do [ -e $REPO/$(basename $d) ] || ln -s $d $REPO/$(basename $d); done
else
  [ -e /home/user/nova ] || ln -s $REPO/nova /home/user/nova
fi
if [ ! -x $S/venv/bin/python ]; then
  python3 -m venv $S/venv
  $S/venv/bin/pip install -q --upgrade pip
  $S/venv/bin/pip install -q rdkit pyscf geometric pyscf-dispersion numpy scipy h5py
fi
$S/venv/bin/python -c "import rdkit, pyscf, geometric; print('python ok')"
$S/tools/xtb-dist/bin/xtb --version 2>&1 | grep -m1 version
echo "cores: $(nproc)   activate with: . $S/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited"
