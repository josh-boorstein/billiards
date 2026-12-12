"""[Deposit] Section 6 of I, the census is complete: of the 435 rationals with 4 | q <= 128 below 1/2, the 281 that do not tile within the cap
are certified non-finite by the position-shift return of Lemma 6.1 (control: the 154 finite points close, with the census's
closing hits). Paper I: "The limit map of perpendicular beams in right triangles I: the integer atlas and the finite points".
Research name: probes/s1093_census_nonfinite.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1093 (queue s1093-a, referee B on T_G I (A) B5) — certify NON-finiteness in T_G I's census by a level-shift return.

PRE-REGISTERED. At G = r/q the map T_G commutes with the level shift (mu, y) -> (mu + q, y): (mu' + q)G = mu'G + r, so n
drops by r and y' is unchanged; the sign test reads y only. T_G maps lattice cells {mu} x (i*w, (i+1)*w), w = 1/q (q even),
onto lattice cells (T_G I lem:tgparity). Follow the midpoint of each leg lattice interval (0, (i + 1/2) w), 0 <= i < q/2.
  * fold (T_G X = iota X, i.e. mu' = 0 and n = 0): the interval closes, at hit = step + 1;
  * the state (mu mod q, y) recurs at a level higher by d*q, d >= 1, with no fold before: the orbit from the first visit is
    the shifted copy of itself forever, X_{k+i} = X_{j+i} + (dq, 0), and a fold at a later step would need a level
    mu' = -t*d*q < 0 before the fold, against T_G I lem:slope (mu >= 0 up to the fold). So the interval NEVER closes and G is
    not a finite point (certificate);
  * the state recurs at the SAME level: the orbit is periodic, so it folds (T_G I lem:unfold: a periodic leg orbit of
    minimal period P folds at step P/2 - 1) — cannot happen before a fold; nor can a recurrence at a LOWER level (the proof
    of lem:slope: mu >= 0 up to the fold). Both are asserted, never certified;
  * neither within the cap: undecided.
  * (added in-session, after the level-shift return fired on NONE of the 281: there the level stays bounded (2 or 4) and y
    drifts linearly) the POSITION-shift return: T_G(mu, y + c) = (mu', y' - c) for an integer c with sgn(y + c) = sgn y
    (n shifts by c). If at steps j < k, k - j even, mu_k = mu_j and y_k = y_j + m, m a nonzero integer, and along the segment
    every state has sgn y_i = sgn((-1)^(i-j) m), n_i != 0 and sgn n_i = sgn y_i, then X_{j+i+t(k-j)} = (mu_{j+i},
    y_{j+i} + t(-1)^i m) for all t >= 0 (the shifts move y and n away from 0, so the signs and n != 0 persist), and the
    fold, which needs n = 0, never comes: the interval NEVER closes (certificate).
Positions are exact: y in (1/(2q)) Z, stored as the integer Y = 2q*y.
Could this come out otherwise? Yes: an orbit whose y drifts without bound revisits no state, and the interval stays
undecided; the certificate is one-sided. Control: every one of the 154 census finite points must come out with all its
lattice intervals CLOSING, with closing hits that reproduce the census cells' hits (set equality), and no certificate.
PRIOR ART: rulings.py --grep 'level shift' -> [NCYL-755] (Farey renormalization of skew products, unrelated);
  --grep 'non-finite' -> none; general_triangles.md / cf_width_laws.md grepped for 'mod q' level periodicity, 'positive drift',
  'escapes' -> s993 open-law escape cap |k1| >= 2q + 4 (a CAP, not a certificate). T_G I §8 census: closes within
  max(200, 12q) steps, 281 of 435 undecided.
DATA: data/s1021_finite_atlas_Q128.json (the 154 certified finite points, cells with closing hits 'ells') -> used as control.
Output: data/s1093_census_nonfinite.json.
AUDIT: audits/s1093_audit_shift_cert.md — TRUE 37 · FALSE 0 · GAP 1 (the census control fires only if BOTH window
conditions are dropped; each is carried by the proof) · WORDING 4 (repaired here).
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import sys
from fractions import Fraction as Fr

QMAX = 128
CAP = int(sys.argv[1]) if len(sys.argv) > 1 else 20_000          # the stored run (no interval left undecided)


def step(mu, Y, r, q):
    """One step of T_G at G = r/q on (mu, Y = 2q*y). Returns (mu', Y', n)."""
    sg = 1 if Y > 0 else -1                       # sgn 0 := -1
    mu2 = mu + sg
    # n = floor(y - mu2*G + 1/2), y = Y/(2q), G = r/q  ->  floor((Y - 2*mu2*r + q) / (2q))
    n = (Y - 2 * mu2 * r + q) // (2 * q)
    Y2 = Y - 4 * mu2 * r - 4 * q * n              # y' = y - 2 mu' G - 2n
    return mu2, Y2, n


def follow(i, r, q, cap):
    mu, Y = 0, 2 * i + 1                          # y = (i + 1/2)/q  ->  Y = 2q*y = 2i + 1
    seen, seen_y, hist = {}, {}, []
    for k in range(cap):
        mu2, Y2, n = step(mu, Y, r, q)
        if mu2 == 0 and n == 0:                   # T_G X = iota X: X is on the fold
            return ('closes', k + 1)              # closing hit = fold step + 1
        hist.append((mu, Y, n))
        key = (mu % q, Y)                         # level-shift return
        if key in seen:
            j, muj = seen[key]
            assert mu > muj, ('periodic without a fold', r, q, i, k, j)      # control (lem:rev)
            return ('never', ('level', j, k, (mu - muj) // q))
        seen[key] = (k, mu)
        ykey = (mu, Y % (2 * q), k % 2)           # position-shift return
        if ykey in seen_y:
            j = seen_y[ykey]
            m2 = Y - hist[j][1]                   # = 2q * m
            if m2 != 0:
                ok = True
                for t in range(j, k):
                    mt, Yt, nt = hist[t]
                    want = (1 if m2 > 0 else -1) * (1 if (t - j) % 2 == 0 else -1)
                    if not ((Yt > 0) == (want > 0) and Yt != 0 and nt != 0 and (nt > 0) == (Yt > 0)):
                        ok = False
                        break
                if ok:
                    return ('never', ('position', j, k, m2 // (2 * q)))
        seen_y[ykey] = k
        mu, Y = mu2, Y2
    return ('undecided', cap)


def main():
    census = {Fr(row['G']): row for row in json.load(open('data/finite_atlas_Q128.json'))['rows']}
    out, tally = [], {'finite': 0, 'certified_nonfinite': 0, 'undecided': 0}
    for q in range(4, QMAX + 1, 4):
        for r in range(1, q // 2, 2):
            if math.gcd(r, q) != 1:
                continue
            G = Fr(r, q)
            res = [follow(i, r, q, CAP) for i in range(q // 2)]
            kinds = {x[0] for x in res}
            if kinds == {'closes'}:
                verdict = 'finite'
            elif 'never' in kinds:
                verdict = 'certified_nonfinite'
            else:
                verdict = 'undecided'
            tally[verdict] += 1
            if G in census:                       # control: the census finite points
                assert verdict == 'finite', (G, verdict)
                assert {h for _, h in res} == set(census[G]['ells']), (G, sorted({h for _, h in res}), census[G]['ells'])
            nev = [x[1] for x in res if x[0] == 'never']
            out.append({'G': str(G), 'q': q, 'verdict': verdict,
                        'n_never': len(nev), 'n_undecided': sum(x[0] == 'undecided' for x in res),
                        'max_close_hit': max([x[1] for x in res if x[0] == 'closes'], default=None),
                        'first_cert': nev[0] if nev else None})
    new_finite = [o['G'] for o in out if o['verdict'] == 'finite' and Fr(o['G']) not in census]
    summ = dict(tally, candidates=len(out), cap=CAP, census_finite=len(census), new_finite=new_finite,
                max_return_step=max([o['first_cert'][2] for o in out if o['first_cert']], default=None),
                cert_kinds=sorted({o['first_cert'][0] for o in out if o['first_cert']}))
    json.dump({'summary': summ, 'rows': out}, open('data/census_nonfinite.json', 'w'), indent=0)
    print(json.dumps(summ))
    print('ALL_OK')


if __name__ == '__main__':
    main()
