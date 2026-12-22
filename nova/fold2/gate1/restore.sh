#!/bin/bash
# After a container reset: puts the latest gate-1 checkpoint from branch ws8-ckpt back. usage: restore.sh SCRATCH ; then rerun run1.sh SCRATCH
set -e; cd /home/user/nova; git fetch -q --depth=1 origin +refs/heads/ws8-ckpt:refs/remotes/origin/ws8-ckpt; mkdir -p $1; git archive origin/ws8-ckpt g1 | tar x -C $1; find $1/g1 -type f | xargs ls -la | awk '{print $5,$9}'
