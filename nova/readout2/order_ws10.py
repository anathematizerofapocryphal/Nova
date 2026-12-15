"""C10: print readout2 job names, most expensive first (basis-size proxy ~ nbf^3), so the long SO2/H2S 6-coordinate
DFT jobs start early and the short ones fill the tail.  Usage: python order_ws10.py > queue_ws10.txt"""
import readout2 as r
NBF = {"H": 6, "C": 31, "N": 31, "O": 31, "F": 31, "Mg": 37, "S": 37, "Ca": 40, "Zn": 60, "Cu": 60}
def cost(j):
    S = r.geom(j)[0][0]
    return sum(NBF.get(a, 40) for a in S) ** 3
J = r.jobs()
for j in sorted(J, key=cost, reverse=True): print(j)
