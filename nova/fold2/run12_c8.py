"""Container 8: run only the L=12 tasks of pipe2.py (unchanged pipe2.run, same settings and order), so L=20 waits
for Container 1's len_L20.txt decided across all five families. usage: python run12_c8.py [ncpu]"""
import os, sys, time, multiprocessing as mp
import pipe2
if __name__ == "__main__":
    for d in (pipe2.RES, pipe2.CK, pipe2.WORK): os.makedirs(d, exist_ok=True)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    T = [t for t in pipe2.tasks() if t[1] == 12]
    print(time.strftime("%H:%M"), f"run12_c8: {len(T)} L=12 tasks", flush=True)
    with mp.Pool(n) as p:
        for tg, s in p.imap_unordered(pipe2.run, T, chunksize=1): print(time.strftime("%H:%M"), tg, s, flush=True)
