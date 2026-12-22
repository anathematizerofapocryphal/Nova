"""Keep-awake step (~9.7 min) that also restarts runner.py after a container reboot.
Exits at once if ~/WAKE exists (the runner wants attention). Run repeatedly by the keep-awake loop."""
import os, sys, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); WAKE = os.path.expanduser("~/WAKE")
T0 = time.time()
def bye():
    if os.path.exists(WAKE): print("WAKE:", open(WAKE).read().strip())
    else: print(f"ok, waited {time.time() - T0:.0f} s, runner checked; call again")
    sys.exit(0)
if os.path.exists(WAKE): bye()
if subprocess.run(["pgrep", "-f", "python3 runner.py"], capture_output=True).returncode != 0:
    with open(os.path.join(HERE, "runner.log"), "a") as f: f.write(time.strftime("%d %H:%M ") + "watchdog: runner not running, restarting\n")
    subprocess.Popen(f"cd {HERE} && nohup setsid python3 runner.py >> runner.out 2>&1 < /dev/null &", shell=True)
for _ in range(58):
    time.sleep(10)
    if os.path.exists(WAKE): bye()
bye()
