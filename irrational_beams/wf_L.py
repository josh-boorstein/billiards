"""[Deposit] Open problem 4 (Section 6), "Other shapes": the gluing equation with (m-2)^(2l) in place of (m-2)^4, l = 1..6, m = 3..200: roots
in the window and the value of B there. Paper: "Irrational right triangles with finitely many perpendicular beams". Research name:
data/scratch/s1056/r13_wf_L.py (a scratch script of the research repository), copied verbatim except imports (deposit names),
paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

R13: does WF(m, 2L) have a root in the window (pi/(2m+1), pi/(2m)) for L >= 3?  S_{m,L} from [WF-ALL] (general_triangles §s979).
Count sign changes of S on a fine grid of the window (mpmath, 40 digits); at any root report B = 2 cot(a) sin(eps), eps = pi - 2 m a."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import mpmath as mp
mp.mp.dps = 40
def S(m, L, a):
    return (mp.sin((2*m+1)*a) + (L+1)*mp.sin((2*m-1)*a) + L*mp.sin((2*m-3)*a) - L*mp.sin(a) - (L+1)*mp.sin(3*a))
out = {}
for L in range(1, 7):
    roots_tot, Bs, mlist = 0, [], range(3, 201)
    for m in mlist:
        lo, hi = mp.pi/(2*m+1), mp.pi/(2*m); N = 400
        xs = [lo + (hi-lo)*i/N for i in range(N+1)]
        vals = [S(m, L, x) for x in xs]
        for i in range(N):
            if vals[i] == 0 or vals[i]*vals[i+1] < 0:
                a = mp.findroot(lambda t: S(m, L, t), (xs[i], xs[i+1]), solver='bisect')
                eps = mp.pi - 2*m*a; Bs.append((m, float(2*mp.cot(a)*mp.sin(eps))))
                roots_tot += 1
    print(f"L={L}: roots in window over m=3..200: {roots_tot}; B range {min(b for _,b in Bs):.4f}..{max(b for _,b in Bs):.4f}" if Bs else f"L={L}: roots in window over m=3..200: 0")
