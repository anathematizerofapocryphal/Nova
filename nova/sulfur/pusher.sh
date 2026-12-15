#!/bin/bash
# checkpoint pusher: every 25 min while the queue runs (detached)
while pgrep -f "bash queue.sh" >/dev/null; do sleep 1500; bash /home/user/nova/nova/sulfur/push.sh; done
