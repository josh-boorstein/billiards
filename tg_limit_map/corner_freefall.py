"""[Deposit] *Check* of Proposition 3.3 of III (proved by hand there): every launch in (b_{i-1}, b_i) falls freely and folds at step 2i - 1, so
the corner G*_J = 1/(2J(J+1)) is a finite point with J cells; exact, with controls off the corners. Paper III: "The limit map of
perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every
scale". Research name: probes/s1055_corner_freefall.py, copied verbatim except imports (deposit names), paths (data/ and figs/
under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1055 (queue s1054-c) — exact check of the direct T_G proof that the corners are finite points.

CLAIM (T_G I, Section `sec:rest`, `prop:corners`, proved by hand there): for every G in (0, 1), with e := 2G and
b_i := e*i*(i+1), every launch s in (b_{i-1}, b_i) with b_i <= 1 has itinerary (+^i, -^i), n == 0 (delta == 0) and first
meets the fold at step 2i - 1 (free fall). At G*_J = 1/(2J(J+1)) one has b_J = 1, so the leg is exactly J cells.

PRIOR ART: grep `J(J+1)` / `corner` in rulings.py → none; ledgers: general_triangles.md §s974 (T_G limit 1/(4j(2j+1)),
MEASURED), §s985 (1) (all J, leading order via the billiard), s988 rigorous form = FA' cor:Flimits (billiard-side proof, run
in the limit calculus). No T_G-side proof found; tex/tg1 grep `i(i+1)`, `triangular`, `free fall` → none.
DATA: none needed (exact Fractions, seconds).

Checks, all exact (fractions.Fraction), straight from Definition `def:TG` (not the unfolded orbit):
  (A) at G*_J, J = 1..10: 200 random rational launches per cell fold at step 2i-1 with itinerary (+^i, -^i), n == 0;
  (B) random G in (0, 1/4): the same for every i with b_i <= 1 (the general free-fall statement);
  (C) CONTROLS that can fire, so (A)'s tiling is not automatic: (C1) at G = G*_J (1 + 1/1000), b_J > 1 but a launch in
      (b_{J-1}, 2eJ^2 - 1) does NOT free-fall (the last step leaves the window, y < -1/2); (C2) at G = G*_J (1 - 1/1000),
      b_J < 1 and a launch in (b_J, 1) does not free-fall with J + 1 hits.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as F
import math
import random


def floor_half(z):  # n = floor(z + 1/2)
    return math.floor(z + F(1, 2))


def tg_fold(G, s, cap=10_000):
    """Orbit of (0, s/2) under T_G; return (fold step, itinerary [(sgn y, n)]) or None."""
    mu, y = 0, s / 2
    it = []
    for k in range(cap):
        sg = 1 if y > 0 else -1
        if y == 0:
            return None
        mu1 = mu + sg
        n = floor_half(y - mu1 * G)
        y1 = y - 2 * mu1 * G - 2 * n
        it.append((sg, n))
        if mu1 == -mu - sg and y1 == y:  # fold: T_G(X) = iota(X)
            return k, it
        mu, y = mu1, y1
    return None


def rand_in(a, b, rng):
    d = 10**6
    t = F(rng.randint(1, d - 1), d)
    return a + (b - a) * t


def freefall_ok(G, i, s):
    r = tg_fold(G, s)
    if r is None:
        return False
    k, it = r
    return k == 2 * i - 1 and it == [(1, 0)] * i + [(-1, 0)] * i


def main():
    rng = random.Random(1055)
    bad = 0
    for J in range(1, 11):  # (A)
        G = F(1, 2 * J * (J + 1))
        e = 2 * G
        b = [e * i * (i + 1) for i in range(J + 1)]
        assert b[J] == 1
        for i in range(1, J + 1):
            for _ in range(200):
                if not freefall_ok(G, i, rand_in(b[i - 1], b[i], rng)):
                    bad += 1
    print(f"(A) corners J=1..10: bad = {bad}")
    badB, nB = 0, 0
    for _ in range(300):  # (B)
        G = F(rng.randint(1, 10**5), 4 * 10**5)
        e = 2 * G
        i = 1
        while e * i * (i + 1) <= 1:
            s = rand_in(e * (i - 1) * i, e * i * (i + 1), rng)
            nB += 1
            badB += not freefall_ok(G, i, s)
            i += 1
    print(f"(B) random G, {nB} launches: bad = {badB}")
    fired = 0
    for J in range(1, 11):  # (C)
        Gs = F(1, 2 * J * (J + 1))
        # (C1) G above the corner: b_J > 1, but launches in (b_{J-1}, 2eJ^2 - 1) miss the fold condition y > -1/2
        G = Gs * F(1001, 1000); e = 2 * G
        lo, hi = e * (J - 1) * J, 2 * e * J * J - 1
        fired += (hi > lo) and not freefall_ok(G, J, (lo + hi) / 2)
        # (C2) G below the corner: b_J < 1, and a launch in (b_J, 1) does not free-fall with J + 1 hits up and down
        G = Gs * F(999, 1000); e = 2 * G
        bJ = e * J * (J + 1)
        fired += not freefall_ok(G, J + 1, (bJ + 1) / 2)
    print(f"(C) controls off the corner (two per J): free fall fails at {fired}/20")
    print("ALL_OK" if bad == 0 and badB == 0 and fired == 20 else "FAIL")


if __name__ == "__main__":
    main()
