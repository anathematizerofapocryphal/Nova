#!/bin/bash
# Detached queue supervisor (coordinator 15 Dec 22:31; runs until the container is reclaimed, no Claude turns):
# - keeps run.py going (run.py works through tasks() in value order; a failed task is retried on the next pass, then
#   written as .skip); every relaunch is one retry pass
# - every 30 min: mirror restart files into ckpt/, regenerate tables.md and tables_eng.md, commit, push
# - writes ~/WAKE with a one-line reason when: the queue is empty, the last 4 finished tasks all failed, or disk > 90%
cd "$(dirname "$0")"; REPO=$(git rev-parse --show-toplevel); last=-9999
PY=/tmp/claude-0/s/494505667444/scratchpad/venv/bin/python
wake() { [ -e ~/WAKE ] || echo "$(date -u +%d.%H:%M) $1" > ~/WAKE; }
push() {
  rm -rf ckpt; mkdir -p ckpt
  (cd work 2>/dev/null && find . \( -name 'seg_*' -o -name meta.json -o -name start.xyz -o -name 'frame*.json' \) \
     -size -50M -print0 | xargs -0 -r cp --parents -t ../ckpt)
  if (cd "$REPO" && git fetch -q origin ws5-c10) 2>/dev/null; then    # container 10's finished mdx results
    git -C "$REPO" ls-tree -r --name-only FETCH_HEAD nova/cryo5/res/ | grep '/mdx_[^/]*\.json$' | while read f; do
      [ -e "$REPO/$f" ] || { git -C "$REPO" show "FETCH_HEAD:$f" > "$REPO/$f.tmp" && $PY -m json.tool "$REPO/$f.tmp" > /dev/null && mv "$REPO/$f.tmp" "$REPO/$f"; }; done
  fi
  $PY analyze.py > /dev/null 2>&1; $PY eng_analyze.py > /dev/null 2>> run.log; $PY two_pop.py > /dev/null 2>> run.log
  (cd "$REPO" && git add -A nova/cryo5/ckpt nova/cryo5/res nova/cryo5/run.log nova/cryo5/tables.md nova/cryo5/tables_eng.md nova/cryo5/tables_fold.md \
     nova/cryo5/lit_l12.md > /dev/null 2>&1
   git commit -qm "cryo5: checkpoints $(date -u +%d.%H:%M)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskiUDdu4UeMunVZhDH" > /dev/null 2>&1
   for t in 1 2 3 4; do git push -q origin ws5-cryo 2>/dev/null && break; sleep $((t * 15)); done)
}
while true; do
  bash cleantmp.sh
  use=$(df --output=pcent / | tail -1 | tr -dc 0-9); [ "$use" -gt 90 ] && wake "disk ${use}% full after cleanup"
  st=$(sed -n '/^--- reset/,$p;' run.log | grep -E " (ok [0-9]+s|ERR)$" | tail -4)
  [ $(grep -c "ERR$" <<< "$st") -ge 4 ] && wake "4 failures in a row: $(awk '{print $2}' <<< "$st" | tr '\n' ' ')"
  if ! pgrep -f "python run.py" > /dev/null; then
    if tail -1 run.log | grep -q "QUEUE EMPTY"; then wake "queue empty"
    else echo "$(date +%H:%M) queue.sh: run.py not running, (re)launching" >> run.log; bash launch.sh; fi
  fi
  [ $((SECONDS - last)) -ge 1790 ] && { push; last=$SECONDS; }
  sleep 300
done
