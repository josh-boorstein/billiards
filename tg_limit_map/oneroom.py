"""[Deposit] Section 5 of III, "finiteness one room up depends on the scale": at xi = c_K + theta_0, K = 0..5, for the six theta_0 printed,
every lattice interval followed exactly (`python oneroom.py 200000`, the research run's cap): F = all close (a finite point), N =
some interval never closes, certified by the position-shift return of I, Lemma 6.1. Paper III: "The limit map of perpendicular
beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale".
Research name: data/scratch/s1093/oneroom.py (a scratch script of the research repository; output
data/scratch/s1093/oneroom_out.txt), copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/;
no copy into the paper's source tree) and this paragraph. Run through run_all.py.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys
from fractions import Fraction as Fr
from census_nonfinite import follow
def cf(d):
    x=Fr(d[-1])
    for a in reversed(d[:-1]): x=a+1/x
    return x
TH=[[4,3],[2,7],[2,1,1,2],[1,2,1,3],[2,5],[2,3]]
for th in TH:
    row=[]
    for K in range(0,6):
        c=(K+2)*(K+3)-1
        xi=cf([c]+th); G=1/(2*xi); r,q=G.numerator,G.denominator
        if q%4: row.append((K,'q%4')); continue
        res=[follow(i,r,q,int(sys.argv[1]))[0] for i in range(q//2)]
        v='F' if set(res)=={'closes'} else ('N' if 'never' in res else '?')
        row.append((K,str(G),v))
    print(th,row,flush=True)
