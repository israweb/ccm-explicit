import sys; sys.path.insert(0,'.')
from pt1_Mstar import Theta7Odd, crude_sup, STATS
from flint import arb
T7=Theta7Odd()
for cap in (2.0, 1.85):
    STATS['cells']=0
    try:
        G=crude_sup(T7.G, arb(1)/2, arb(1)/6, 64, 64, cap=cap); print(f"n=1: sup |1/((1-2eta)rho_-)| on |p|<=1/2,|eta|<=1/6 <= {G.upper().str(5)} (cap {cap}, cells {STATS['cells']})", flush=True)
    except ValueError as e: print(cap, e)
