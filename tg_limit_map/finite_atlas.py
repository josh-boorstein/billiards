"""[Deposit] Section 6 of I, the census: every rational G with even denominator q <= 128 (odd q is never finite, Lemma 4.3 of I), the leg
partition at G split exactly (cap max(200, 12q)), the finite points, their cells, levels, junction lines and the in-range test
(every step delta <= 0); its record is read by Table 1 and Figure 1 of III and by most checks of I. Paper I: "The limit map of
perpendicular beams in right triangles I: the integer atlas and the finite points". Research name: probes/s1021_finite_atlas.py,
copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and this paragraph. Its comparison
(P2) with the research census data/s979_limit_census_Q60.json is skipped here (that file is
irrational_beams/data/limit_census_Q60.json). Also a library (cells_at, tight_lines). Run through run_all.py (python
finite_atlas.py 128).

s1021 — `s1013-d`: FINITE POINTS OF T_G AS ATLAS GEOMETRY. At a finite point G* the leg partition is the section of
finitely many atlas polygons (engine/tg_atlas.py) by the vertical line e = e* = 2G*; this probe reads off, at every
junction of that section, the LOCAL atlas structure: which constraint lines pass through the junction point, and on which
side of e* (if any) the two adjacent cells pull apart (a GAP, filled for e != e* by other cells).

OBJECT. The limit calculus of paper 2 Def `def:calc` (= T_G by Prop `prop:K`), carried with 2-D affine forms in (e, s):
p = A e + B s + C with A, C integers and B = +-1 (B alternates, A and C stay even). Every decision is the sign of such a
form: p = 0 (an O-graze), or sg F = 2d +- 1 with F = -p + k1' e - k2 (an A-graze). So every constraint line is
s = A' e + C' with A', C' integers, and every atlas vertex is rational.

JUNCTION TYPES. At a junction s_j of the section (and at s = 0, s = 1) collect the lines of the constraints tight there,
from the cell below (upper-bound lines) and the cell above (lower-bound lines); the box lines s = 0, s = 1 count as lines.
  FLAT    : below and above have the same single line — the two polygons share an edge through the point, so their
            closures cover a neighbourhood of it.
  DEFECT  : anything else; the point is an atlas vertex. GAP SIDES: sigma in {-1, +1} such that just to the side sigma of
            e* the upper end of the cell below lies under the lower end of the cell above.

PRE-REGISTERED (s1021, before the run).
 (P1) [the proof's prediction, can fail] at every finite point found, the union of the GAP SIDES over its junctions is
      {-1, +1}: each side of e* has a defect that opens. (The proof of [TG-RATIONAL]: if one side had none, a one-sided
      neighbourhood of G* would be finite points, against [TG-PARITY] at the dense odd-q rationals.) An OVERLAP (cells
      crossing on one side) is an instrument failure, counted separately.
 (P2) [s1013-d's question, can fail both ways] Theorem L's first-order non-degeneracy — s979's census verdict
      (`degenerate == []` and `pattern`) — holds iff: exactly two junctions are DEFECT, they are the two ends of ONE cell,
      each carries exactly two distinct lines, and their gap sides are OPPOSITE. Reported as a 2x2 table on the overlap
      with data/s979_limit_census_Q60.json; every off-diagonal row printed.
 (P3) [arithmetic, NOT evidence — automatic once the vertex is on the line] at an A–O defect (an A-graze line and an
      O-graze line, or s = 1 with an O-line, or s = 0 with an A-line) v2(q) = 1 + v2(A'_1 - A'_2); recorded per vertex
      to read off WHICH vertex types occur at q = 2 mod 4 (`s1004-b`).
 Could come out otherwise: (P1) a finite point with all gaps on one side (the proof is wrong); (P2) a non-degenerate
 point with a third defect (H2 read wrongly), or a degenerate point with clean geometry (the degeneracy is (H3)/(H5) or
 in-range, not geometric).
PRIOR ART: rulings.py --grep atlas / non-degenerate / rational vertex / irrational G -> nothing on this object;
 general_triangles.md §s1013 (1) (the polygon atlas, integer lines), §s979 (5) + [NCYL-752] (the s979 census and its 9
 degenerate points: tight-constraint lists, multi-gluing), paper 2 Def `def:nondeg`, Thm `thm:L`; [TG-PARITY]
 (cf_width_laws.md §s870 (0′)).
DATA: data_index.py --grep "finite point" -> none; data/s979_limit_census_Q60.json (37 in-range points, verdicts).
Usage: python probes/s1021_finite_atlas.py Qmax [cap_per_q] -> data/s1021_finite_atlas_Q<Qmax>.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import sys
import time
from fractions import Fraction as Fr
from collections import Counter

HALF = Fr(1, 2)


def v2(n):
    n = abs(n)
    if n == 0:
        return None
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return k


def cells_at(G, cap, maxpieces=20000):
    """Exact leg partition at e = 2G with 2-D constraint forms. Returns (cells, status).
    cell = dict(lo, hi, ell, word, cons): cons = list of (form, tag), form (a, b, c) = a e + b s + c > 0 on the cell,
    tag = ('O', hit) | ('A', hit, k1n) | ('box', 0/1).  status in 'finite' | 'capped' | 'toomany'."""
    e = 2 * Fr(G)
    box = [((0, 1, 0), ('box', 0)), ((0, -1, 1), ('box', 1))]
    stack = [(Fr(0), Fr(1), 0, 0, (0, 1, 0), (), box)]
    cells = []
    while stack:
        lo, hi, k1, k2, p, word, cons = stack.pop()
        n = len(word)
        if n >= cap:
            return cells, 'capped'
        if len(cells) + len(stack) > maxpieces:
            return cells, 'toomany'
        pa, pb, pc = p
        pe = pa * e + pc                      # p(e, s) = pe + pb s at this e
        z = -pe / pb                          # pb = +-1
        pieces = []
        if lo < z < hi:
            pieces = [(lo, z), (z, hi)]
        else:
            pieces = [(lo, hi)]
        for (u, v) in pieces:
            mid = (u + v) / 2
            sg = 1 if pe + pb * mid > 0 else -1
            k1n = -k1 + sg
            F = (-pa + k1n, -pb, -pc - k2)    # F = -p + k1n e - k2
            G2 = (sg * F[0], sg * F[1], sg * F[2])
            g_e = G2[0] * e + G2[2]
            gu, gv = g_e + G2[1] * u, g_e + G2[1] * v
            glo, ghi = min(gu, gv), max(gu, gv)
            # cuts where sg F = odd
            cuts = []
            for kk in range(math.ceil((glo - 1) / 2), math.floor((ghi - 1) / 2) + 1):
                val = 2 * kk + 1
                s0 = (val - g_e) / G2[1]
                if u < s0 < v:
                    cuts.append(s0)
            pts = sorted(set([u] + cuts + [v]))
            for (a_, b_) in zip(pts, pts[1:]):
                m2 = (a_ + b_) / 2
                gm = g_e + G2[1] * m2
                d = math.floor(gm / 2 + HALF)
                k2n = -k2 - 2 * sg * d
                c2 = cons + [((sg * pa, sg * pb, sg * pc), ('O', n + 1)),
                             ((G2[0], G2[1], G2[2] - (2 * d - 1)), ('A', n + 1, k1n)),
                             ((-G2[0], -G2[1], (2 * d + 1) - G2[2]), ('A', n + 1, k1n))]
                w = word + ((k1n, k2n),)
                if k1n == 0 and k2n == 0:
                    cells.append(dict(lo=a_, hi=b_, ell=n + 1, word=w, cons=c2))
                    continue
                pn = (-pa + 2 * k1n, -pb, -pc + 2 * k2n)
                stack.append((a_, b_, k1n, k2n, pn, w, c2))
    cells.sort(key=lambda c: c['lo'])
    return cells, 'finite'


def line_of(form):
    """form a e + b s + c (b = +-1) -> line s = A e + C as (A, C), and whether it is an upper bound (s < line) on the cell."""
    a, b, c = form
    A, C = Fr(-a, b), Fr(-c, b)
    return (A, C), (b < 0)


def tight_lines(cell, e, s, upper):
    out = {}
    for form, tag in cell['cons']:
        a, b, c = form
        if a * e + b * s + c == 0:
            L, is_upper = line_of(form)
            if is_upper == upper:
                out.setdefault(L, []).append(tag)
    return out


def junctions(cells, G):
    e = 2 * Fr(G)
    pts = [Fr(0)] + [c['hi'] for c in cells[:-1]] + [Fr(1)]
    out = []
    for j, s in enumerate(pts):
        below = cells[j - 1] if j > 0 else None
        above = cells[j] if j < len(cells) else None
        Lo = tight_lines(below, e, s, upper=True) if below else {(Fr(0), Fr(0)): [('box', 0)]}
        Up = tight_lines(above, e, s, upper=False) if above else {(Fr(0), Fr(1)): [('box', 1)]}
        lines = set(Lo) | set(Up)
        flat = (len(Lo) == 1 and len(Up) == 1 and set(Lo) == set(Up))
        gaps, overlap = [], []
        for sig in (-1, 1):
            end_up = min(sig * L[0] for L in Lo)       # upper end of the cell below, slope*sigma
            end_lo = max(sig * L[0] for L in Up)       # lower end of the cell above
            if end_up < end_lo:
                gaps.append(sig)
            elif end_up > end_lo:
                overlap.append(sig)
        # vertex types (P3)
        types = []
        tagsets = {L: (Lo.get(L, []) + Up.get(L, [])) for L in lines}
        def kind(L):
            ks = set(t[0] for t in tagsets[L])
            if L == (Fr(0), Fr(1)):
                return 'A1'                       # s = 1: A-class (C' odd, A' = 0 even)
            if L == (Fr(0), Fr(0)):
                return 'O0'                       # s = 0: O-class
            return 'A' if 'A' in ks else ('O' if 'O' in ks else '?')
        kinds = {L: kind(L) for L in lines}
        if not flat:
            Ls = sorted(lines)
            for i in range(len(Ls)):
                for k in range(i + 1, len(Ls)):
                    L1, L2 = Ls[i], Ls[k]
                    if L1[0] == L2[0]:
                        continue
                    types.append(dict(kinds=sorted([kinds[L1][0], kinds[L2][0]]), dA=int(L1[0] - L2[0]),
                                      v2dA=v2(int(L1[0] - L2[0]))))
        out.append(dict(s=str(s), j=j, flat=flat, nlines=len(lines), nlo=len(Lo), nup=len(Up), gaps=gaps,
                        overlap=overlap,
                        lines=[dict(A=str(L[0]), C=str(L[1]), kind=kinds[L],
                                    tags=[list(map(str, t)) for t in tagsets[L]][:4]) for L in sorted(lines)],
                        pairs=types))
    return out


def geom_nondeg(J, ncells):
    """P2's geometric criterion."""
    D = [x for x in J if not x['flat']]
    if len(D) != 2:
        return False
    j1, j2 = D[0]['j'], D[1]['j']
    if j2 != j1 + 1:                      # the two ends of cell j1 (junction j1 = its lower end, j1 + 1 its upper end)
        return False
    if D[0]['nlines'] != 2 or D[1]['nlines'] != 2:
        return False
    return set(D[0]['gaps']) | set(D[1]['gaps']) == {-1, 1} and len(D[0]['gaps']) == 1 and len(D[1]['gaps']) == 1


def main(Qmax, capq=12):
    t0 = time.time()
    rows, nfin, nchk = [], 0, 0
    for q in range(2, Qmax + 1, 2):                       # odd q is never finite ([TG-PARITY])
        for pnum in range(1, q):
            if math.gcd(pnum, q) != 1:
                continue
            G = Fr(pnum, q)
            nchk += 1
            cells, st = cells_at(G, cap=max(200, capq * q))
            if st != 'finite':
                continue
            nfin += 1
            # tiling check
            ok = cells[0]['lo'] == 0 and cells[-1]['hi'] == 1 and all(
                a['hi'] == b['lo'] for a, b in zip(cells, cells[1:]))
            J = junctions(cells, G)
            # in range: every step delta <= 0 ; delta_{nu+1} = -(k2' + k2)/(2 g)
            ir = True
            for c in cells:
                prev = (0, 0)
                for (k1n, k2n) in c['word']:
                    g = k1n + prev[0]
                    dl = Fr(-(k2n + prev[1]), 2 * g)
                    if dl > 0:
                        ir = False
                    prev = (k1n, k2n)
            maxlev = max(abs(k1) for c in cells for (k1, k2) in c['word'])
            rows.append(dict(G=str(G), q=q, ncells=len(cells), tiles=ok, inrange=ir, maxlev=maxlev,
                             ells=[c['ell'] for c in cells], ndefect=sum(1 for x in J if not x['flat']),
                             gapsides=sorted(set(g for x in J for g in x['gaps'])),
                             overlap=any(x['overlap'] for x in J), geom_nondeg=geom_nondeg(J, len(cells)),
                             junctions=J))
        if q % 20 == 0:
            print(f'q<={q}: checked {nchk}, finite {nfin}, {time.time() - t0:.0f}s', flush=True)
    # P1
    p1_fail = [r['G'] for r in rows if r['gapsides'] != [-1, 1]]
    ovl = [r['G'] for r in rows if r['overlap']]
    # P2 vs s979
    try:
        s979 = {x['G']: x for x in json.load(open('data/s979_limit_census_Q60.json'))}
    except FileNotFoundError:
        s979 = {}
    tab = Counter()
    off = []
    for r in rows:
        if r['G'] in s979:
            x = s979[r['G']]
            nd = (x['degenerate'] == [] and x['pattern'])
            tab[(nd, r['geom_nondeg'])] += 1
            if nd != r['geom_nondeg']:
                off.append((r['G'], nd, r['geom_nondeg'], r['ndefect'], [(j['j'], j['nlines'], j['gaps']) for j in r['junctions'] if not j['flat']]))
    missing = sorted(set(s979) - set(r['G'] for r in rows), key=Fr)
    summ = dict(Qmax=Qmax, checked=nchk, finite=len(rows), tiles_all=all(r['tiles'] for r in rows),
                P1_fail=p1_fail, overlap=ovl,
                P2_table={f'{k[0]}|{k[1]}': v for k, v in tab.items()}, P2_off=off, s979_missing=missing,
                q_mod4=dict(Counter(r['q'] % 4 for r in rows)),
                inrange=dict(Counter(r['inrange'] for r in rows)),
                ndefect=dict(Counter(r['ndefect'] for r in rows)), secs=round(time.time() - t0))
    json.dump(dict(summary=summ, rows=rows), open(f'data/finite_atlas_Q{Qmax}.json', 'w'), indent=0)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 12)
