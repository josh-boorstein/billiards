"""[Deposit] TGT, Example 10.1 (the RS window at m = 9; rho - lambda, 1/rho_1, rho_2 at (6, 1.7); the five non-tree cells: length
0.084039, 11%). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the
limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_tgt_digits.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): the digits of Example ex:A that are neither in data/s1156_tgt_examples.json nor asserted by
probes/s1169_fig_spine.py.

Supports tgt (tex/tgt/tgt.tex) Example ex:A: "the e-window of RS at m = 9 is (1.239145, 1.279547), just above e = 1.236068"; at
(m, e) = (6, 1.7): "rho - lambda = 0.84466 between 1/rho_1 = 0.51344 and rho_2 = 1.43420"; "Together they have length 0.084039, that
is 11% of the staying part" (the five non-tree cells at m = 9). The rest of Example ex:A is in s1156_tgt_examples.py's record, and
the m = 9 spine digits (kappa_0, lambda, rho^(1), 0.82734, 1/rho_2, rho_3) are asserted by s1169_fig_spine.py.
Research source: none as a file -- the s1173 inventory (audits/s1173_tgt_deposit_inventory.md R21) recomputed these from the
keeper's own functions; this file records that computation. Same functions: s1156_tgt_examples.edges / tree_width (the closed form
of Theorem thm:cell, a 4000-point e-grid with 60 bisections), rho(x) = sin((x + 1) alpha)/sin(x alpha) of Definition def:spine,
the spine and the billiard partition of s1156_tgt_examples.table1.

PRE-REGISTERED (s1173, promotion of a scratch run -- here an inventory recomputation): (1) RS at m = 9: one e-window
(1.239145, 1.279547), its lower end above sqrt5 - 1 = 1.236068 (so the cell of RS is empty at Example ex:A's angle); (2) at (6, 1.7)
the spine is SSRS, stopped in the gap, with rho - lambda = 0.84466, 1/rho_1 = 0.51344, rho_2 = 1.43420 and 1/rho_1 < rho - lambda <
rho_2; (3) at (9, sqrt5 - 1) the cells of the billiard partition not of tree family have total length 0.084039 = 11.0 % of
(U_{e-1}, 1).
CONTROL (added s1173): RS at m = 8 = 2H + 6 is evaluated by the same edges() and must give Table tab:B1's window (1.23633, 1.27803)
-- the window finder reproduces a printed, independently recorded window.
PRIOR ART: audits/s1173_tgt_deposit_inventory.md R21 (these values, recomputed in-session); data/s1156_tgt_examples.json (table1,
  table2.RS).
DATA: data/s1156_tgt_examples.json -> the m = 9 cells and the (6, 1.7) ratios used in (2)-(3) are recomputed, not read.
Output: data/s1173_tgt_digits.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_tgt_digits.py   (~20 s)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import contextlib
import io
import json
import math

with contextlib.redirect_stdout(io.StringIO()):
    import s1156_tgt_examples as X

OUT = 'data/s1173_tgt_digits.json'


if __name__ == '__main__':
    out = {}
    ed, *_ = X.edges(X.tree_width('RS', 9), 1, 2)
    out['RS_m9'] = [x for x, _ in ed]
    print(f"RS at m = 9: e-window ({ed[0][0]:.6f}, {ed[-1][0]:.6f}) ({len(ed)} ends); sqrt5 - 1 = {math.sqrt(5) - 1:.6f}")
    ed8, *_ = X.edges(X.tree_width('RS', 8), 1, 2)
    out['RS_m8'] = [x for x, _ in ed8]
    print(f"CONTROL RS at m = 8: e-window ({ed8[0][0]:.5f}, {ed8[-1][0]:.5f}) (Table tab:B1: (1.23633, 1.27803))")
    m, e = 6, 1.7
    W, st, stop, lam, Hm = X.spine(e, m)
    al = math.pi / (2 * m + e); rho = lambda x: math.sin((x + 1) * al) / math.sin(x * al)
    d = st[-1] - lam
    out['m6'] = dict(spine=W, stop=stop, rho_minus_lam=d, inv_rho1=1 / rho(1), rho2=rho(2))
    print(f"(m, e) = (6, 1.7): spine {W} stop={stop}; rho - lambda = {d:.5f}, 1/rho_1 = {1 / rho(1):.5f}, rho_2 = {rho(2):.5f}")
    with contextlib.redirect_stdout(io.StringIO()):
        t1 = X.table1()
    r9 = t1[0]
    nt = sum(c['hi'] - c['lo'] for c in r9['cells'] if c['fam'] != 'T:tree')
    out['m9_nontree'] = dict(length=nt, share=nt / (1 - r9['stay']), n=sum(c['fam'] != 'T:tree' for c in r9['cells']))
    print(f"(m, e) = (9, sqrt5 - 1): {out['m9_nontree']['n']} non-tree cells, length {nt:.6f} = {100 * nt / (1 - r9['stay']):.1f}% "
          f"of the staying part")
    ok = (len(ed) == 2 and ed[0][0] > math.sqrt(5) - 1 and abs(ed8[0][0] - 1.23633) < 5e-6 and abs(ed8[-1][0] - 1.27803) < 5e-6
          and W == 'SSRS' and stop == 'gap' and 1 / rho(1) < d < rho(2))
    out['all_ok'] = bool(ok)
    json.dump(out, open(OUT, 'w'), indent=1)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'} -> {OUT}")
