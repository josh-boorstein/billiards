"""[Deposit] TGT, Example 10.2 (T at m = 4: sufficient window (1.377387, 1.509641), region (1.377387, 1.523854)). Run by run_tgt.py.
Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region
in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_exact_window.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): for T at m = 4 the sufficient conditions of Theorem thm:thresh hold on a smaller window than the region.

Supports tgt (tex/tgt/tgt.tex) Example ex:B1: "For T at m = 4 they [the sufficient conditions in the proof of Theorem thm:thresh]
hold on (1.377387, 1.509641), while the region is non-empty on the larger window (1.377387, 1.523854): above 1.509641 condition (b)
of that proof fails at the stage T, but the cut ov_0 still leaves an interval."
Research source: data/scratch/s1149/exact_window.py (s1149; its output was kept only as data/scratch/s1156/rerun.txt l.5, "W=T H=1
m= 4: exact up@1.377387(core) down@1.523854(cut) sufficient (1.377387,1.509641)"). Same functions: the exact e-window from the
closed form (s1132_tree_cell.cell, a 4000-point e-grid refined by 60 bisections; edge type core/cut) and the sufficient window
(s1131_tree_thresh_proof.window, the roots of kappa_0 - J). The 1.377387 and 1.523854 are also in data/s1156_tgt_examples.json
(table2, T, m = 4); the 1.509641 is produced only here.

PRE-REGISTERED (s1173, promotion of a scratch run): W = T (H = 1), m = 4 = 2H + 2: exact window up@1.377387 (core), down@1.523854
(cut); sufficient window (1.377387, 1.509641) -- same lower end, upper end strictly inside the region, and the region's upper end is a
CUT end (an overlap binds), as the text says.
CONTROL (added s1173): RS at m = 4 = 2H + 2, both of whose ends are CORE ends (Table tab:B1, unmarked), must give a sufficient
window EQUAL to the region (to 1e-6) -- the comparison can come out 'equal', so T's strict inclusion at a cut end is not an artefact
of the two root finders. DISCLOSED (s1173): a first control (T at m = 3 below the threshold: empty region) did not fire -- the closed
form evaluated below its hypotheses still returns an interval there (as Example ex:B1 says of RR at m = 5); replaced before any
DATA was read from this file.
PRIOR ART: data/s1156_tgt_examples.json table2 (the region ends); audits/s1147_transfer_outline.md l.426 quotes 1.509641 (same
  scratch); rulings.py --grep sufficient -> none on this window.
DATA: data/s1156_tgt_examples.json (table2.T.rows['4']) -> the two region ends, reproduced here.
Output: data/s1173_exact_window.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_exact_window.py   (~5 s)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import contextlib
import io
import json

with contextlib.redirect_stdout(io.StringIO()):
    from s1132_tree_cell import cell
    from s1131_tree_thresh_proof import window

OUT = 'data/s1173_exact_window.json'


def width(W, e, m):
    lo, hi, c, core, ov = cell(W, e, m)
    return hi - lo, core


def edges(W, m, N=4000):
    es = [1 + (k + 0.5) / N for k in range(N)]; alive = [width(W, e, m)[0] > 1e-15 for e in es]
    out = []
    for i in range(N - 1):
        if alive[i] != alive[i + 1]:
            a, b = es[i], es[i + 1]
            for _ in range(60):
                c = (a + b) / 2
                (a, b) = (c, b) if (width(W, c, m)[0] > 1e-15) == alive[i] else (a, c)
            e = (a + b) / 2; w, core = width(W, e + (1e-9 if not alive[i] else -1e-9), m)
            out.append((e, 'up' if not alive[i] else 'down', 'core' if abs(core - w) < 1e-12 else 'cut'))
    return out, sum(alive)


if __name__ == '__main__':
    W, m = 'T', 4
    ed, n = edges(W, m); sw = window(W, m)
    print(f"W={W} H=1 m={m}: exact " + " ".join(f"{d}@{e:.6f}({k})" for e, d, k in ed) +
          (f"   sufficient ({sw[0]:.6f},{sw[1]:.6f})" if sw else "   sufficient none"))
    edc, _ = edges('RS', 4); swc = window('RS', 4)
    print("CONTROL W=RS m=4 (core ends): exact " + " ".join(f"{d}@{e:.6f}({k})" for e, d, k in edc) +
          (f"   sufficient ({swc[0]:.6f},{swc[1]:.6f})" if swc else "   sufficient none"))
    cok = (len(edc) == 2 and all(k == 'core' for _, _, k in edc) and swc is not None
           and abs(swc[0] - edc[0][0]) < 1e-6 and abs(swc[1] - edc[1][0]) < 1e-6)
    ok = (len(ed) == 2 and ed[0][1:] == ('up', 'core') and ed[1][1:] == ('down', 'cut') and sw is not None
          and abs(sw[0] - ed[0][0]) < 1e-6 and sw[1] < ed[1][0] - 1e-3 and cok)
    json.dump(dict(W=W, m=m, exact=ed, sufficient=sw, control=dict(W='RS', m=4, exact=edc, sufficient=swc, fires=cok), all_ok=bool(ok)),
              open(OUT, 'w'), indent=1)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'} -> {OUT}")
