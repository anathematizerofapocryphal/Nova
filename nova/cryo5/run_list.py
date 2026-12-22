"""python run_list.py jobs_c10.txt [ncores]: run a list of container-5 tasks in order. Finished ones (res/<task>.json) are skipped."""
import sys, os, time
from multiprocessing import Pool, BoundedSemaphore
import run
if __name__ == "__main__":
    os.makedirs(run.RES, exist_ok=True)
    T = [l.strip() for l in open(sys.argv[1]) if l.strip() and l[0] != "#"]; n = int(sys.argv[2]) if len(sys.argv) > 2 else os.cpu_count()
    with Pool(n, initializer=run.init, initargs=(BoundedSemaphore(3),), maxtasksperchild=1) as p:
        for t, s in p.imap_unordered(run.run, T, chunksize=1): print(time.strftime("%H:%M"), t, s, flush=True)
