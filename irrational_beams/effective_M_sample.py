"""[Deposit] New (a thin driver; no research counterpart). Proposition 4.3 / Remark 4.4 of the correspondence paper on a SAMPLE of the 59 points, for the
default run of run_all.py: it runs effective_M.py's own computation (effective_M.effective, effective_M.numeric_check, the same
r-grid and the same panels as effective_M.main) at the points named below, and compares every recomputed row with the research
record data/effective_M_record.json (M_eff, the minimising r, e_2, the binding condition, soundness against M_true, the
control ratio <= 1). The full computation over all 59 points is `python effective_M.py` (run_all.py --full), which writes
data/effective_M.json; the default run checks the paper's figures over all 59 points on the record.

The sample: the ten named families (all of the twelve points of Appendix A except 3/16 and 1/16), the five (1/6, 1/4) points of
smallest denominator, and the class points of smallest denominator at each scale K = -1, 0, 1, 2. It is chosen for runtime (the
points with large M_eff take minutes each), not at random.

It also runs effective_M.setup at ALL 59 points: that is where effective_M.py asserts that the constraints omitted in (c) are
exactly those named in Appendix B (one per non-gluing end, the designated pair, its reversal image at the far end) — cheap, so
it is checked everywhere, not on the sample only.

Usage: python effective_M_sample.py [NAME ...] [--out FILE]   (default: the sample below -> data/effective_M_sample.json)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import sys
import time
from fractions import Fraction as Fr

import effective_M as E
import lift_check as L

SAMPLE = ['ST1', 'F2', 'ST2', 'ST3', 'ST4', 'ST5', 'ST6', 'F3', 'WF-2', 'Y',
          '5/24', '13/60', '17/72', '17/76', '25/108',
          '3/8', '3/32', '3/68', '3/116']


def main():
    rec = json.load(open('data/effective_M_record.json'))
    byname = {(r['src'], r['name']): r for r in rec}
    Mt = {r['name']: r['M_true'] for r in json.load(open('data/lift_threshold.json')) if 'M_true' in r}
    Mt.update({r['G']: r['M_true'] for r in json.load(open('data/lift_threshold_census.json')) if 'M_true' in r})
    so_ref = {r['name']: r.get('e2') for r in json.load(open('data/lift_check.json')).get('second_order', [])}
    args = sys.argv[1:]
    out = 'data/effective_M_sample.json'
    if '--out' in args:
        i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
    sample = args or SAMPLE
    allpts = E.points()
    for src, name, shape, estar in allpts:                     # the omitted-constraint assertion, at every point
        E.setup(shape, estar)
    print(f'omitted constraints in (c) exactly those of Appendix B at all {len(allpts)} points (effective_M.setup asserts)', flush=True)
    pts = [p for p in allpts if p[1] in sample]
    rows, bad = [], []
    for src, name, shape, estar in pts:
        t0 = time.time()
        mmin = max(1, 1 - min(d for t in shape for _, d in L.expand(t)))
        best = None
        for r in (Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16), Fr(1, 32), Fr(1, 64)):
            r = min(r, estar / 2, (2 - estar) / 2)
            res = E.effective(shape, estar, r, mmin)
            if res and (best is None or res['M_eff'] < best[1]['M_eff']):
                best = (r, res)
        r, res = best
        e2ok = (str(res['e2']) == so_ref[name]) if name in so_ref and so_ref[name] not in (None, 'None') else None
        bound = E.numeric_check(shape, estar, r, list(range(res['M_eff'], res['M_eff'] + 41, 4)) + [1000])
        row = dict(src=src, name=name, estar=str(estar), mmin=mmin, M_true=Mt.get(name), M_eff=res['M_eff'], r=str(r),
                   binding=res['why_below'], e2=str(res['e2']), e2_matches_s979=e2ok, bound_worst_ratio=bound,
                   sound=(Mt.get(name) is None or res['M_eff'] >= Mt[name]), sec=round(time.time() - t0, 1))
        old = byname.get((src, name))
        agree = old is not None and all(str(old[k]) == str(row[k]) for k in ('M_eff', 'r', 'binding', 'e2', 'mmin', 'M_true'))
        row['agrees_with_record'] = agree
        rows.append(row)
        if not (agree and row['sound'] and bound <= 1 and e2ok is not False):
            bad.append(name)
        print(f"{src:5s} {name:7s} M_eff={res['M_eff']:4d} (record {old and old['M_eff']}) r={r} M_true={Mt.get(name)} "
              f"bind={res['why_below']} e2ok={e2ok} bound<={bound:.7f} agree={agree} ({row['sec']} s)", flush=True)
    json.dump(rows, open(out, 'w'), indent=1, default=str)
    print(f'{len(rows)} sample points recomputed; {len(rows) - len(bad)} agree with the record, sound, control ratio <= 1')
    print('ALL OK' if not bad and len(rows) == len(sample) else f'FAILED: {bad} (rows {len(rows)} of {len(sample)})')


if __name__ == '__main__':
    main()
