"""[Deposit] New (a thin check over lift_check.py's record; no research counterpart). Appendix A of the correspondence paper, "Theorem 4.2 at small
denominators", Example 4.6 and the kappa values of Section 7: reads data/lift_check.json (written by lift_check.py, which must
run first) and checks each figure the paper prints. The only computation not in lift_check.py's record is gamma'(e*) for the
designated pairs at 3/16 and 1/16, which lift_check.check leaves unset there (it designates a pair only when each gluing end has
exactly two tight constraints); it is computed here with lift_check's own limit constraints, by the formula check() uses for
the other points (the difference of the e-slopes of the two constraints' root lines s = -(c_e e + c_0)/c_s).

Usage: python lift_twelve.py   (after python lift_check.py)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr

import lift_check as L

# research family name -> G* = e*/2, as named in Appendix A
TWELVE = {'WF-2': '5/24', 'N3': '3/16', 'Z': '1/16', 'Y': '7/24', 'ST1': '1/4', 'F2': '1/12', 'F3': '1/24',
          'ST2': '3/8', 'ST3': '5/12', 'ST4': '7/16', 'ST5': '9/20', 'ST6': '11/24'}
DESIGNATED = {'N3': ('dir2', 't10>-1', 10, -24, '73/512'), 'Z': ('dir3', 't14>-1', 14, -40, '23/512')}
KAPPA = {'WF-2': '-0.0596', 'N3': '-0.218', 'Y': '0.152', 'Z': '0.0428'}      # Section 7, as printed


def main():
    d = json.load(open('data/lift_check.json'))
    fam = {r['name']: r for r in d['families']}
    so = {r['name']: r for r in d['second_order']}
    shapes = {n: (sh, e) for n, sh, e in L.FAMILIES}
    res = []

    def chk(label, ok):
        res.append(ok)
        print(f'  [{"ok" if ok else "FAIL"}] {label}', flush=True)

    gs = sorted((Fr(TWELVE[n]) for n in TWELVE), key=lambda g: g)
    chk(f'the twelve points: G* = {", ".join(str(g) for g in gs)} (denominators <= 24), e* = 2G* as in lift_check.FAMILIES',
        all(Fr(fam[n]['estar']) == 2 * Fr(g) for n, g in TWELVE.items()) and max(g.denominator for g in gs) <= 24)
    chk('cells tile (0, 1) at e* at all twelve (H1)', all(fam[n]['tiles'] for n in TWELVE))
    chk('junctions are shared vertices / shared O-grazes of a common prefix at all twelve (H3)', all(fam[n]['shared'] for n in TWELVE))
    ten = [n for n in TWELVE if n not in DESIGNATED]
    chk('ten points (all but 3/16, 1/16): one gluing cell with exactly two tight constraints at each end, every other end one, '
        'every other constraint strict on the closed cell ((H2), strict (H5))',
        all(fam[n]['ok'] and fam[n]['pattern'] and len(fam[n]['glue_fan']) == 1 and not fam[n]['degenerate'] for n in ten))
    chk('gamma\'(e*) != 0 at those ten (H4): ' + ', '.join(f'{TWELVE[n]}: {fam[n]["gprime"]}' for n in ten),
        all(fam[n]['gprime'] not in ('None', '0') for n in ten))
    for n, (l1, l2, hit, gp_want, slack_want) in DESIGNATED.items():
        r = fam[n]
        deg = r['degenerate']
        three = len(deg) == 1 and deg[0]['fan'] == 0 and len(deg[0]['lo']) == 3 and len(deg[0]['hi']) == 3
        chk(f'{TWELVE[n]}: the gluing cell (top) has three tight constraints at each end ({deg[0]["lo"]} / {deg[0]["hi"]}); '
            f'every other end one; cells tile', three and r['tiles'] and r['shared'])
        sh, e = shapes[n]
        cons, _ = L.limit_fan(L.expand(sh[0]))
        c = {lab: g for g, lab in cons}
        gp = (-c[l1].e / c[l1].s) - (-c[l2].e / c[l2].s)
        chk(f'{TWELVE[n]}: designated pair = the O-graze {l1} and the A-graze at hit {hit} ({l2}), both tight at the lower end; '
            f'gamma\'(e*) = {gp} (paper: {gp_want})', l1 in deg[0]['lo'] and l2 in deg[0]['lo'] and gp == gp_want)
        third = [x for x in deg[0]['lo'] if x not in (l1, l2)]
        s = so[n]
        far = [k for k in s if k not in ('name', 'e2', 'kappa', third[0])]
        chk(f'{TWELVE[n]}: the third constraint ({third[0]}, and its reversal image {far[0]} at the far end) is slack at order '
            f'alpha^2: order 0 = {s[third[0]]["order0"]}, coefficient {s[third[0]]["order1"]} (paper: {slack_want})',
            s[third[0]]['order0'] == '0' and s[third[0]]['order1'] == slack_want and s[far[0]]['order1'] == slack_want)
    chk('e_2 nonzero at all twelve: ' + ', '.join(f'{TWELVE[n]}: {so[n]["e2"]}' for n in TWELVE),
        all(so[n]['e2'] not in ('0', 'None') for n in TWELVE))
    chk(f'Example 4.6: at 3/8 e_2 = {so["ST2"]["e2"]}, kappa = {so["ST2"]["kappa"]:.4f} (paper: 45/128, 0.434...)',
        so['ST2']['e2'] == '45/128' and f'{so["ST2"]["kappa"]:.3f}' == '0.434')
    kap = {n: so[n]['kappa'] for n in KAPPA}

    def printed(x, want):
        dec = len(want.split('.')[1])
        sig = f'{x:.{dec}f}'
        return sig == want
    chk('Section 7: kappa = pi^2 e_2 / 8 at 5/24, 3/16, 7/24, 1/16 = ' + ', '.join(f'{kap[n]:.5f}' for n in KAPPA)
        + ' (paper: -0.0596, -0.218, 0.152, 0.0428)', all(printed(kap[n], w) for n, w in KAPPA.items()))
    chk('controls (lift_check.CONTROLS: the 0.2322 hybrid, N4, N5): no limit tiling at any e', all(c['n'] == 0 for c in d['controls']))
    print('ALL OK' if all(res) else 'FAILED')


if __name__ == '__main__':
    main()
