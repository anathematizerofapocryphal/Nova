#!/bin/bash
# Installed at the CREST path run.py uses (real binary in ./real/crest). For L=20 work dirs, gate.py decides the
# --len value (REVIEW_14Dec fix 1). Lets the already-running runner obey the gate without a restart.
REAL="$(dirname "$0")/real/crest"
if [[ "$PWD" == *_L20_* ]]; then
  a=("$@")
  for i in "${!a[@]}"; do [ "${a[$i]}" = "--len" ] && a[$((i+1))]=$(/tmp/claude-0/s/494505667444/scratchpad/venv/bin/python /home/user/nova_repo/nova/fold2/gate.py "${a[$((i+1))]}"); done
  echo "gate: --len ${a[*]}" > gate.used
  exec "$REAL" "${a[@]}"
fi
exec "$REAL" "$@"
