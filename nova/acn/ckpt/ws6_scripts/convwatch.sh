#!/bin/bash
# wake once when a PN1 search converges, so the job can be restarted onto the faster final Hessian
W=/home/user/nova/acn/work_tsopt
until [ -f $W/amm_PN1_shuttle/ts_conv.xyz ] || [ -f $W/amm_PN1_NH4/ts_conv.xyz ]; do sleep 60; done
echo "PN1 search converged: $(ls $W/amm_PN1_*/ts_conv.xyz | tr '\n' ' ') - restart that job to use the warm-start Hessian" > ~/WAKE
