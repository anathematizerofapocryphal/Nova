"""WS4 task 2: DFT barriers of the best 2 energy currencies (IM2, PP3) with a copy of acn/ts_opt.py (main 7be06d7).
Amine aminolysis Nu-H + X-imidazole -> Nu-X + imidazole, NH3-shuttle (liquid NH3, 240 K). Usage: python tsrun.py NAME"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import barrier as B
sys.path.insert(0, "/home/user/nova/solvolysis"); import run as RUN
RUN.DATA = os.path.join(os.path.dirname(HERE), "edata")      # switch2 composite cache (energy.py results)
B.REACTIONS.update({
    "IM2_MeNH2_shuttle": ("CN", "CNS(=O)(=O)n1ccnc1", "subst:[S:1]-[n:2]", 1),
    "PP3_MeNH2_shuttle": ("CN", "COP(C)(=O)n1ccnc1", "subst:[P:1]-[n:2]", 1)})
import ts_opt
for n in sys.argv[1:]: print(ts_opt.run(n), flush=True)
