"""[Deposit] New (a thin driver over one_gluing.py; no research counterpart). Open problem 1 (Section 6), "One gluing": "In every finite
partition we have tested (826 certified ones: the census of Section 5 and 32 others, among them the four partitions with G > 1/2 of
Section 5, with up to 32 beams), exactly one fan does, and every condition that does not hold identically sits at an end of that fan
and is one polynomial up to sign." Paper: "Irrational right triangles with finitely many perpendicular beams".

  (1) The default run's sample: data/one_gluing_census.jsonl, written by `python one_gluing.py census 0 20` (the first 20 census
      points in the keeper's seeded random order, so a uniform sample), compared row by row with the research record
      data/one_gluing_census_record.jsonl (research data/s1083_one_gluing_census.jsonl): n, the mixed fans, the conditions and their
      classes must agree.
  (2) The two points of the second search added in research session s1084 (panel 3, n = 18; panel 10, n = 32): one_gluing.analyse
      run here at each, compared with the research record data/one_gluing_s976_record.json (research data/scratch/s1084/gluing_*.json);
      written to data/one_gluing_s976.json.
  (3) The tally over the tested set, as the research tally (data/scratch/s1083/gluing_tally.py): rows de-duplicated by x within each
      record (a failed row superseded by a later 'ok' row); per point the fans with both an A- and an O-graze at their ends recomputed
      from the row's 'fans', the ends of those fans, and the conditions' classes. Records: the census record (794 rows), the named
      record data/one_gluing_named_record.jsonl (research data/s1083_one_gluing_named.jsonl: the T_G lifts, the coincidence censuses,
      the unit census, ...), and (2). With --full, the records are replaced by data/one_gluing_{census,named}.jsonl from full runs of
      `one_gluing.py census` and `one_gluing.py named`. Distinct partitions are counted by x to 1e-9 across all three sets.
Usage: python gluing_check.py [--full]   (after python one_gluing.py census 0 20, or the two full runs)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import sys

import one_gluing as G

S976 = [([1, -15, 91, -286, 495, -463, 215, -42, 1], 0.26212344522058406), ([1, -9, 27, -30, 9, -1], 0.09304076612634438)]
ABOVE_HALF = [0.26291744223122054, 0.26212344522058406, 0.1727247842260471, 0.09304076612634438]
KEYS = ('n', 'n_mixed', 'mixed', 'n_conds', 'n_classes', 'C1', 'C3', 'C4', 'conds_at_mixed')


def load(path):
    D = {}
    for line in open(path):
        r = json.loads(line)
        if r['status'] == 'ok' or round(r['x'], 9) not in D:
            D[round(r['x'], 9)] = r
    return list(D.values())


def score(r):
    """the research tally's per-point verdict: exactly one mixed fan, every condition at its ends, one class, of A-O type."""
    N = len(r['fans'])
    mixed = [f['k'] for f in r['fans'] if {'A', 'O'} <= set(f['lo']) | set(f['hi'])]
    E = set()
    for k in mixed:
        E |= {'bottom' if k == 1 else 'end%d' % (2 * k - 2), 'top' if k == N else 'end%d' % (2 * k)}
    C4 = all(any(c['AO'] for c in r['conds'] if c['cls'] == j) for j in range(r['n_classes']))
    return dict(one_mixed=len(mixed) == 1, at_ends=all(c['where'] in E for c in r['conds']), one_class=r['C3'],
                C1=r['C1'], C4=C4)


def main():
    full = '--full' in sys.argv
    ok = []
    rec = {round(r['x'], 9): r for r in load('data/one_gluing_census_record.jsonl')}
    # (1) the sample
    if not full:
        smp = load('data/one_gluing_census.jsonl')
        diff = [r['x'] for r in smp if r['status'] != 'ok' or any(r.get(k) != rec[round(r['x'], 9)].get(k) for k in KEYS)]
        ok.append((f'sample: {len(smp)} census points re-analysed from scratch (one_gluing.py census 0 20), every one agreeing with the research '
                   f'record (n, mixed fans, conditions, classes): disagreements {diff}', len(smp) == 20 and not diff))
    # (2) the two s1084 points
    old = {round(r['x'], 9): r for r in json.load(open('data/one_gluing_s976_record.json'))}
    new = []
    for co, x in S976:
        o = G.analyse(co, x, 's976')
        new.append(o)
        print({k: o.get(k) for k in ('x', 'n', 'n_mixed', 'mixed', 'n_conds', 'n_classes', 'C3', 'conds_at_mixed', 'sec')}, flush=True)
    json.dump(new, open('data/one_gluing_s976.json', 'w'), indent=1, default=str)
    agree = all(o['status'] == 'ok' and all(o.get(k) == old[round(o['x'], 9)].get(k) for k in KEYS) for o in new)
    ok.append((f'the two points of the second search added in s1084: n = {[o.get("n") for o in new]}, one mixed fan each '
               f'({[o.get("mixed") for o in new]}), {[o.get("n_conds") for o in new]} conditions in {[o.get("n_classes") for o in new]} class; '
               'agrees with the research record', agree))
    # (3) the tally
    census = load('data/one_gluing_census.jsonl') if full else list(rec.values())
    named = load('data/one_gluing_named.jsonl' if full else 'data/one_gluing_named_record.jsonl')
    sets = dict(census=[r for r in census if r['status'] == 'ok'], named=[r for r in named if r['status'] == 'ok'], s976=new)
    fails = {k: sum(1 for r in v if r['status'] != 'ok') for k, v in dict(census=census, named=named).items()}
    allrows = [r for v in sets.values() for r in v]
    bad = [r['x'] for r in allrows if not all(score(r).values())]
    xs = {}
    for name, v in sets.items():
        for r in v:
            xs.setdefault(round(r['x'], 9), []).append(name)
    dup = sorted(k for k, v in xs.items() if len(v) > 1)
    others = len(xs) - len({round(r['x'], 9) for r in sets['census']})
    ok.append((f'tested set: {len(sets["census"])} census rows ⊕ {len(sets["named"])} named ⊕ {len(sets["s976"])} = {len(allrows)} rows '
               f'(failed rows left: {fails}); {len(dup)} named points are census angles, so {len(xs)} distinct certified partitions = '
               f'{len(sets["census"])} census ⊕ {others} others (paper: 826 = the census ⊕ 32 others)', len(xs) == 826 and others == 32))
    ok.append((f'among them the four partitions with G > 1/2 of Section 5: {sum(1 for x in ABOVE_HALF if round(x, 9) in xs)} of 4; '
               f'up to {max(r["n"] for r in allrows)} beams (paper: 32)',
               all(round(x, 9) in xs for x in ABOVE_HALF) and max(r['n'] for r in allrows) == 32))
    ok.append((f'at every one of the {len(allrows)} rows exactly one fan has an A-graze and an O-graze at its ends, every non-identical '
               f'condition sits at an end of that fan, and all are one polynomial up to sign (of A-O type): exceptions {bad}', not bad))
    for label, c in ok:
        print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
    print('ALL OK' if all(c for _, c in ok) else 'FAILED')


if __name__ == '__main__':
    main()
