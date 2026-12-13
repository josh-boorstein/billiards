"""[Deposit] Section 6, the sets F_L for L <= 20 (and the abstract's "L <= 17"): the exact atlas of T_G (tg_atlas.py) scanned at every vertex
abscissa; each point classified from limit_census.py's and overstep_lift.py's records, else by lift_check. Paper: "Non-degenerate
finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research
name: probes/s1105_FL_list.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and
this paragraph. Run through run_all.py.

s1105 — beamcorr referee A R12 (a): list F_L, the finite points of T_G all of whose cells have at most L hits, for small L.

Cor. 6.3 (cor:conv) proves F_L finite and never lists it.  Exact method: engine/tg_atlas.atlas over the panel e = 2G in (0, 2),
s in (0, 1), split to Lmax hits, in Fractions.  Every edge of a polygon lies on a line s = a + b e (p and F have s-coefficient
+-1), so no edge is vertical inside the box: at an interior e the section of a closed polygon is an open interval of launches
with ONE itinerary.  Let S_L(e) := total section length of the closed polygons with ell <= L.  S_L <= 1, it is linear between
consecutive vertex abscissae, and F_L is finite (cor:conv), so S_L = 1 only at vertex abscissae: F_L = {vertex e : S_L(e) = 1}
(exact).  An itinerary that holds only on the line e = e* would need a vertical edge, so every cell of a finite point is the
interior section of a positive-area polygon; atlas drops only area-0 pieces (amin = 0 here).

PRE-REGISTERED (s1105, before the run): (L1) F_L for L = 2, ..., LMAX, exactly, as G = e/2.  (L2) control that can fire: every point
of the q <= 60 census (data/s979_limit_census_Q60.json, 37 in-range, with per-cell hits) and of the five over-step points
(data/s1104_overstep_lift.json) with max hits <= L is found in F_L, and every point found with q <= 60 is one of those 42 with the
same max hits; (L3) no point with G >= 1/2 ([TGI, Thm 1]); every point has 4 | q.  Classification (non-degenerate / degenerate) is read
from the census and s1104 data; a point outside them is classified with the same instrument as s1104 (s979_limit_census.split_fans ->
s979_lift.check -> second_order): 'non-degenerate' if check passes, else 'fails strict check' with its tight-constraint pattern (a third
tight constraint at a gluing end may still pass (H5): then by hand).
Could come out otherwise: a census point missing (instrument or hit-count convention wrong), a point with q > 60 in F_L for small L
(new, unclassified), or a point above 1/2 (contradicts TGI).
PRIOR ART: rulings.py --grep "F_L" / "bounded hits" -> none on this object (L3a-* unrelated); grep F_L general_triangles.md §s1048 (3)-(4)
(the corollary, no list), audits/s1104_referee_FC.md R12; no listing anywhere.
DATA: data_index.py --grep F_L -> unrelated keys; data/s979_limit_census_Q60.json holds per-cell hits of the 37 in-range q <= 60
points; data/s1104_overstep_lift.json the five over-step points.  Neither is organised by L.
Usage: .venv/bin/python3.13 probes/s1105_FL_list.py [LMAX]  -> data/s1105_FL_list.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import sys
import time
from fractions import Fraction as Fr

import tg_atlas as A
import lift_check as SL
import limit_census as C

OUT = 'data/FL_list.json'
H5_POINTS = {'3/16', '1/16'}


def classify(G):
    e = 2 * G
    closed, opened = C.split_fans(e, cap=2000, maxpieces=20000)
    cells = sorted(C.merge(closed), key=lambda z: -z[0])
    toks = [C.tok(st) for lo, hi, st in cells]
    rec = dict(shapes=toks, max_delta=max(d for _, _, st in cells for _, d in st), open_measure=str(opened))
    chk = SL.check(str(G), toks, str(e))
    rec['check'] = {k: chk.get(k) for k in ('ok', 'tiles', 'pattern', 'glue_fan', 'gprime', 'shared')}
    rec['degenerate_ends'] = [(d['fan'], d['lo'], d['hi']) for d in chk.get('degenerate', [])]
    if chk['ok']:
        rec['e2'] = str(SL.second_order(toks, str(e))['e2'])
        rec['class'] = 'non-degenerate'
    else:
        rec['class'] = 'fails strict check'
    return rec


def main(LMAX=10):
    t0 = time.time()
    cells = A.atlas(Fr(0), Fr(2), Lmax=LMAX, amin=Fr(0))
    closed = [c for c in cells if c['kind'] == 'closed']
    kinds = {}
    for c in cells:
        kinds[c['kind']] = kinds.get(c['kind'], 0) + 1
    xs = sorted({v[0] for c in closed for v in c['poly'] if 0 < v[0] < 2})
    t1 = time.time()
    found = {}                                         # e -> max ell of the covering cells, smallest L that covers
    for e in xs:
        secs = []
        for c in closed:
            r = A.crosses(c['poly'], e)
            if r is not None and r[1] > r[0]:
                secs.append((r[0], r[1], c['ell']))
        for L in range(1, LMAX + 1):
            tot = sum(b - a for a, b, ell in secs if ell <= L)
            if tot == 1:
                cov = sorted((a, b, ell) for a, b, ell in secs if ell <= L)
                found[e] = dict(L=L, cells=[[str(a), str(b), ell] for a, b, ell in cov])
                break
    # classification from stored data
    census = {r['G']: r for r in json.load(open('data/limit_census_Q60.json'))}
    over = json.load(open('data/overstep_lift.json'))
    overd = {o['G']: o for o in over['points']}
    rows = []
    for e, f in sorted(found.items()):
        G = e / 2
        row = dict(G=str(G), q=G.denominator, maxhits=f['L'], ncells=len(f['cells']),
                   hits=[c[2] for c in f['cells']])
        c = census.get(str(G))
        if c is not None:
            row['source'] = 'census_Q60'
            row['census_maxhits'] = max(c['hits'])
            if str(G) in H5_POINTS:          # beamcorr App A: non-degenerate through (H5) (third tight constraint slack at order alpha^2)
                row['class'] = 'non-degenerate (H5)'
            else:
                row['class'] = 'degenerate' if (c['degenerate'] or not c['lift_ok']) else 'non-degenerate'
        elif str(G) in overd:
            o = overd[str(G)]
            row['source'] = 's1104_overstep'
            row['census_maxhits'] = max(o['hits'])
            row['class'] = 'non-degenerate' if o['check']['ok'] else 'degenerate'
            row['e2'] = o.get('e2')
        else:
            row['source'] = 'new'
            row.update(classify(G))
        rows.append(row)
    FL = {L: [r['G'] for r in rows if r['maxhits'] <= L] for L in range(1, LMAX + 1)}
    # controls
    known = {g: max(c['hits']) for g, c in census.items()}
    known.update({g: max(o['hits']) for g, o in overd.items()})
    miss = [g for g, h in known.items() if h <= LMAX and g not in {r['G'] for r in rows}]
    hitmismatch = [r['G'] for r in rows if 'census_maxhits' in r and r['census_maxhits'] != r['maxhits']]
    above = [r['G'] for r in rows if Fr(r['G']) >= Fr(1, 2)]
    not4 = [r['G'] for r in rows if r['q'] % 4]
    ell_counts = {}
    for c in closed:
        ell_counts[c['ell']] = ell_counts.get(c['ell'], 0) + 1
    out = dict(LMAX=LMAX, atlas_kinds=kinds, closed_ell_counts=dict(sorted(ell_counts.items())), all_ell_even=all(l % 2 == 0 for l in ell_counts), n_closed=len(closed), n_vertex_e=len(xs),
               t_atlas=round(t1 - t0, 1), t_scan=round(time.time() - t1, 1),
               FL={str(L): v for L, v in FL.items()}, rows=rows,
               controls=dict(census_missing=miss, census_maxhits_mismatch=hitmismatch, above_half=above, q_not_div4=not4),
               )
    json.dump(out, open(OUT, 'w'), indent=1)
    print({k: v for k, v in out.items() if k not in ('rows',)})
    for r in rows:
        print(r['G'], r['q'], r['maxhits'], r['hits'], r['source'], r['class'], r.get('e2', ''), r.get('degenerate_ends', ''))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
