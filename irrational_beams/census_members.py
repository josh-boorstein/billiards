"""[Deposit] Section 5: which members of Theorem A and Proposition 4.6 with at most six beams the census finds (36 of 44; the eight it misses;
the 13/5/12/6 split). Paper: "Irrational right triangles with finitely many perpendicular beams". Research name:
probes/s1084_census_members.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/)
and this paragraph. Run through run_all.py.

s1084 — the s1082 census tie-back (probes/s1082_census_members.py) re-run with Theorem A(ST) at its new range m >= max(2, j + 1) ([ST-FOLD], [ST-SHARP]; queue s1083-b). Unchanged otherwise.

Reads the deposited exact census record (irrational_beams/data/census_exact_all.json; as probes/s1081_census_by_panel.py),
keeps the CERTIFIED irrational angles (deduplicated at 1e-9 in x = 2 alpha / pi), and matches them (to 1e-9) against the
theorem roots with n(alpha) <= 6 inside the grid x in [0.1, 0.9]: (F) J = 1, 2, 3 and (ST) j = 1, 2, 3 for m = 2..9 (J = 1 and
j = 1 are the same equation), Prop W for m = 3..9. A tabulation of an existing record, not a new measurement (not pre-registered).
PRIOR ART: probes/s1081_census_by_panel.py (counts by panel, no membership); general_triangles.md §s976 (4) (census extension
`34/34`, F/ST points located by hand) -> no per-family membership count. DATA: data_index.py --grep census -> no membership field.
Output: data/s1084_census_members.json; prints the counts used in tex/beamA §5.
Run: .venv/bin/python3.13 probes/s1082_census_members.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import collections
import json
import math
from pathlib import Path

from scipy.optimize import brentq

REC = Path("data/census_exact_all.json")
OUT = Path("data/census_members.json")


def F(m, J, a):
    return (-1) ** J * math.cos(a) * math.sin((2 * J + 1) * m * a) - math.sin((m - 1) * a)


def ST(m, j, a):
    return 2 * math.cos(a) * math.sin(j * a) * math.sin((2 * m - j + 1) * a) + math.sin(a) ** 2 - 2 * math.sin(j * a) ** 2


def W(m, a):
    return (math.sin((2 * m + 1) * a) + 3 * math.sin((2 * m - 1) * a) + 2 * math.sin((2 * m - 3) * a)
            - 2 * math.sin(a) - 3 * math.sin(3 * a))


def main():
    rows = json.load(open(REC))
    seen, pts = set(), []
    for r in rows:
        if r["CERTIFIED"] and r["irrational"] and round(r["x"], 9) not in seen:
            seen.add(round(r["x"], 9))
            pts.append(r)
    assert len(pts) == 794, len(pts)
    roots = {}
    for m in range(2, 10):
        P = math.pi / (2 * m)
        for J in (2, 3):
            roots[f"F J={J} m={m}"] = brentq(lambda a: F(m, J, a), P - P / (2 * m * J + 1) + 1e-13, P - 1e-13)
        for j in (1, 2, 3):
            if m >= max(2, j + 1):
                key = "J=j=1" if j == 1 else f"ST j={j}"
                roots[f"{key} m={m}"] = brentq(lambda a: ST(m, j, a), math.pi / (2 * m + 1) + 1e-13, P - 1e-13)
        if m >= 3:
            roots[f"W m={m}"] = brentq(lambda a: W(m, a), math.pi / (2 * m + 1) + 1e-13, P - 1e-13)
    J1 = {m: brentq(lambda a: F(m, 1, a), math.pi / (2 * m) * (1 - 1 / (2 * m + 1)) + 1e-13, math.pi / (2 * m) - 1e-13)
          for m in range(2, 10)}
    for m, a in J1.items():                                         # control: F J=1 is ST j=1
        assert abs(a - roots[f"J=j=1 m={m}"]) < 1e-12
    cx = {round(r["x"], 9): r["n_exact"] for r in pts}
    found, missed = collections.Counter(), []
    for k, a in roots.items():
        x = round(2 * a / math.pi, 9)
        assert 0.1 <= x <= 0.9
        fam = k.rsplit(" m=", 1)[0]
        if x in cx:
            found[fam] += 1
        else:
            missed.append(k)
    out = {"found": dict(found), "total_found": sum(found.values()), "in_range": len(roots), "missed": missed,
           "certified_irrational": len(pts)}
    json.dump(out, open(OUT, "w"), indent=1)
    print(out)


if __name__ == "__main__":
    main()
