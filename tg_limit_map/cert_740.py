"""[Deposit] Remark 5.5 of I: the certificate that G* = 7/40 is a finite point -- the four cells, their step words and the constraint lines
tight at their ends, as printed in the remark's table. Paper I: "The limit map of perpendicular beams in right triangles I: the
integer atlas and the finite points". Research name: probes/s1092_cert_740.py, copied verbatim except imports (deposit names),
paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1092 (referee B (A) B2 (a), user): the CERTIFICATE that G* = 7/40 is a finite point of T_G, printed in T_G I
(`tex/tg1`, Remark `rem:cert`): the four cells, their step words, and the constraint lines tight at their ends.

OBJECT. T_G I Definition `def:finite` (finite point), Definition `def:calc` (unfolded orbit (k1, k2, p)), Prop. 0(iii) /
Lemma `lem:atlas` (every constraint is a line s = A e + C in the panel, A, C integers: a SIGN constraint y_nu = 0 or a ROUNDING
constraint y_nu - mu_{nu+1} G in 1/2 + Z, met at step nu), the step word of Prop. 0(iv): g_nu = k_{1,nu} + k_{1,nu-1},
delta_nu = -(k_{2,nu} + k_{2,nu-1}) / (2 g_nu) (proof of Thm `thm:pal`). Engine: probes/s1021_finite_atlas.cells_at (exact,
Fractions), whose constraint tags are ('O', hit) = sign, ('A', hit, k1') = rounding, ('box', 0/1); tag hit h = step h - 1.

ASSERTS (each would fire if the printed remark were wrong):
  (a) status 'finite'; cells (0, 7/10), (7/10, 4/5), (4/5, 9/10), (9/10, 1) with closing hits 2, 18, 22, 26 (tile (0, 1));
  (b) step words: l = 2: g = (1, 1), delta = (0, 0); l = 18, 22, 26: g = (1, -1^(l-2), 1),
      delta = (0, 0, -1, ..., -h, -h, ..., -1, 0, 0), h = l/2 - 2; levels |k1| = 1, 2, 1, 2, ..., 1 up to the fold;
  (c) every constraint of every cell is >= 0 at both ends (closed cell, e = e*), and the tight ones are EXACTLY the table:
      (type, step, A, C) per end, as printed in the remark;
  (d) kinks (spread of tight slopes at the lower end) 20 and 40, sum 60 = (q/2) * 3.
Not a measurement; a certificate for a printed example, no claim registered.
Usage: PYTHONPATH=... python probes/s1092_cert_740.py  -> prints the table and ALL_OK
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as Fr

from finite_atlas import cells_at

G = Fr(7, 40)
E = 2 * G
TYPE = {'O': 'sign', 'A': 'rounding', 'box': 'box'}

# (lower-end tight, upper-end tight): (type, step, A, C); box lines carry step None
TABLE = {
    2: ([('box', None, 0, 0)], [('sign', 1, 2, 0)]),
    18: ([('sign', 1, 2, 0), ('rounding', 7, 22, -7)], [('rounding', 9, 28, -9), ('sign', 16, 48, -16)]),
    22: ([('rounding', 9, 28, -9)], [('rounding', 11, 34, -11)]),
    26: ([('rounding', 11, 34, -11), ('rounding', 25, 74, -25)], [('box', None, 0, 1), ('rounding', 13, 40, -13)]),
}


def line(form):
    """a e + b s + c = 0 with b = +-1  ->  s = A e + C."""
    a, b, c = form
    return Fr(-a, b), Fr(-c, b)


def tight(cell, s):
    out = set()
    for form, tag in cell['cons']:
        a, b, c = form
        v = a * E + b * s + c
        assert v >= 0, (cell['lo'], s, tag, v)
        if v == 0:
            A, C = line(form)
            step = None if tag[0] == 'box' else tag[1] - 1
            out.add((TYPE[tag[0]], step, int(A), int(C)))
    return out


def main():
    cells, status = cells_at(G, 200)
    assert status == 'finite', status
    cells.sort(key=lambda c: c['lo'])
    assert [(c['lo'], c['hi'], c['ell']) for c in cells] == [
        (0, Fr(7, 10), 2), (Fr(7, 10), Fr(4, 5), 18), (Fr(4, 5), Fr(9, 10), 22), (Fr(9, 10), 1, 26)]
    kinks = []
    for c in cells:
        ell = c['ell']
        k = [(0, 0)] + list(c['word'])
        assert len(k) == ell + 1 and k[-1] == (0, 0)
        g = [k[i][0] + k[i - 1][0] for i in range(1, ell + 1)]
        d = [Fr(-(k[i][1] + k[i - 1][1]), 2 * g[i - 1]) for i in range(1, ell + 1)]
        if ell == 2:
            assert g == [1, 1] and d == [0, 0]
        else:
            h = ell // 2 - 2
            assert g == [1] + [-1] * (ell - 2) + [1], g
            assert d == [0, 0] + [-i for i in range(1, h + 1)] + [-i for i in range(h, 0, -1)] + [0, 0], d
            assert [abs(x[0]) for x in k[1:-1]] == [1, 2] * ((ell - 2) // 2) + [1], k
        lo_t, hi_t = tight(c, c['lo']), tight(c, c['hi'])
        lo_x, hi_x = TABLE[ell]
        # the box line s = 0 at the bottom: the sign constraint of step 0 (y_0 = s/2) is the same line; keep the box name
        lo_t = {x for x in lo_t if not (x[0] == 'sign' and x[1] == 0)}
        assert lo_t == set(lo_x), (ell, sorted(lo_t, key=str))
        assert hi_t == set(hi_x), (ell, sorted(hi_t, key=str))
        slopes = [x[2] for x in lo_x]
        kinks.append(max(slopes) - min(slopes))
        print(f"cell ({c['lo']}, {c['hi']}), l = {ell}: lower {sorted(lo_x, key=str)}; upper {sorted(hi_x, key=str)}")
    assert kinks == [0, 20, 0, 40] and sum(kinks) == 20 * 3, kinks
    print('ALL_OK')


if __name__ == '__main__':
    main()
