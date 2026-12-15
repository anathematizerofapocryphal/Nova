#!/bin/bash
# delete PySCF scratch files (work/tmp, and stray /tmp/tmp* HDF5) that no running process holds open
cd "$(dirname "$0")"
open=$(ls -l /proc/[0-9]*/fd 2>/dev/null | grep -o -- "-> .*" | cut -c4- | sort -u)
for f in work/tmp/* /tmp/tmp*; do
  [ -f "$f" ] || continue
  case "$f" in /tmp/*) file -b "$f" | grep -q -e "^Hierarchical" -e "^empty" || continue;; esac
  grep -qxF "$(readlink -f "$f")" <<< "$open" || rm -f "$f"
done
