# ~9.7 min keep-awake: exits early if ~/WAKE exists or queue.sh's heartbeat is over 10 min old (then writes WAKE).
import time, os, sys
W = os.path.expanduser("~/WAKE"); HB = "/tmp/claude-0/s/960124325837/scratchpad/heartbeat"
for _ in range(58):
    time.sleep(10)
    if os.path.exists(W): sys.exit(0)
    stale = False
    for _try in range(3):   # the queue rewrites HB every minute; an empty read is a race, so retry
        try: stale = time.time() - float(open(HB).read()) > 600; break
        except FileNotFoundError: stale = True; break
        except ValueError: time.sleep(1)
    if stale:
        open(W, "w").write("queue.sh heartbeat is stale or missing (queue not running; container restart?)\n"); sys.exit(0)
