"""[Deposit] Section 5, Table 2 and "Where they lie" (the note's Section 1 repeats the counts): the certified irrational angles of the census
by panel, number of beams and half-panel. Paper: "Irrational right triangles with finitely many perpendicular beams". Research
name: probes/s1081_census_by_panel.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
irrational_beams/) and this paragraph. Run through run_all.py.

s1081 — the Theorem A note's census table by panel and half-panel (referee B15/B16, option (a)).

Reads the deposited exact census record (irrational_beams/data/census_exact_all.json, 804 coincidences, the
research run sweep N = 5000, dx = 2.5e-5 on x in [0.1, 0.9]) and tabulates the CERTIFIED points by
  n(alpha) in {2, 4, 6} x panel m = floor(1/x) x half-panel (G = 1/x - m below / above 1/2),
de-duplicating angles found by more than one coincidence (x agreeing to 1e-9). Rational points are listed apart.
A tabulation of an existing record, not a new measurement (not pre-registered).
PRIOR ART: general_triangles.md §s978 (5), §s979 (6) (the census; counts by n only), §s973 (3) (two points in (pi/4, pi/3)) -> no
per-panel breakdown. DATA: data_index.py --grep census -> 16 files, none of the s97x beam-census records (those are not indexed) and no per-panel field.

Output: data/s1081_census_by_panel.json ; prints the table rows used in tex/beamA §5.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import collections
import json
import math
import sys
from pathlib import Path

REC = Path(sys.argv[1] if len(sys.argv) > 1 else
           "data/census_exact_all.json")
OUT = Path("data/census_by_panel.json")


def main():
    rows = json.load(open(REC))
    assert len(rows) == 804, len(rows)
    cert = [r for r in rows if r["CERTIFIED"]]
    seen, pts = set(), []
    for r in cert:
        key = round(r["x"], 9)
        if key in seen:
            continue
        seen.add(key)
        pts.append(r)
    table = collections.Counter()
    rational = []
    for r in pts:
        x = r["x"]
        m = math.floor(1 / x)
        G = 1 / x - m
        if not r["irrational"]:
            rational.append((round(x, 10), r["n_exact"], m))
            continue
        assert r["unit"], x
        half = "lo" if G < 0.5 else "hi"
        table[(r["n_exact"], m, half)] += 1
    irr = [r for r in pts if r["irrational"]]
    out = {
        "record": str(REC), "coincidences": len(rows), "certified": len(cert),
        "distinct_certified": len(pts), "distinct_irrational": len(irr),
        "rational": sorted(rational),
        "table": {f"n{n}_m{m}_{h}": c for (n, m, h), c in sorted(table.items())},
        "in_pi4_pi3": sum(1 for r in irr if 0.5 < r["x"] < 2 / 3),
        "panel1": sum(1 for r in irr if r["x"] > 0.5),
        "G_above_half": sum(c for (n, m, h), c in table.items() if h == "hi"),
        "degree_range_irrational": [min(r["degree"] for r in irr), max(r["degree"] for r in irr)],
    }
    OUT.write_text(json.dumps(out, indent=1))
    print({k: v for k, v in out.items() if k != "table"})
    for m in range(1, 10):
        cells = [table[(2, m, "lo")] + table[(2, m, "hi")],
                 table[(4, m, "lo")], table[(4, m, "hi")], table[(6, m, "lo")], table[(6, m, "hi")]]
        print(m, cells)
    tot = [sum(table[(2, m, h)] for m in range(1, 10) for h in ("lo", "hi"))] + \
          [sum(table[(n, m, h)] for m in range(1, 10)) for n in (4, 6) for h in ("lo", "hi")]
    print("total", tot, sum(tot))


if __name__ == "__main__":
    main()
