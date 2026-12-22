#!/bin/bash
# 22 Dec, one-off: once the restrained C:Fe:HS- optimisation is saved, restart slot 2 so its energies use the consistent-state code.
D=/home/user/nova/readout2
until [ -f "$D/cu2fix/restr_C_Fe_HS-.npy" ]; do sleep 20; pgrep -f "ws3slo[t]2 2" >/dev/null || exit 0; done
g=$(pgrep -of "ws3slo[t]2 2"); kill -TERM -"$g"; sleep 3
rm -f "$D/cu2fix/w_C_Fe_HS-/"r_m06_* ; rmdir "$D/cu2fix/claim_C_Fe_HS-"; bash $D/run_ws3.sh 2
