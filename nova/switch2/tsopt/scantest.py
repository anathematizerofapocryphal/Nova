"""xTB-only test of the TS guesses: python scantest.py NAME  (work_scan/NAME, nothing touches the DFT work dirs)"""
import sys, os
n = sys.argv[1]; sys.argv = ["x"]
import tsrun; T = tsrun.setup(n); B = tsrun.B
B.CHARGE = 0; wd = os.path.join(B.HERE, "work_scan", n); os.makedirs(wd, exist_ok=True)
try: T.soft_scan(n, wd)
except Exception as e: print(repr(e))
