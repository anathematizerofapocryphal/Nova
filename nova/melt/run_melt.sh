#!/bin/bash
# resumable launcher: clears stale claims (none valid after a reset), runs N workers
cd /home/user/nova/melt; pgrep -f "python melt[.]py" >/dev/null || rm -rf claim_*
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
for i in $(seq 1 ${1:-1}); do nohup python melt.py >> melt.log 2>&1 & sleep 2; done
