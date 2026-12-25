# Billiards in triangles and polygons — code deposit

Exact-arithmetic code supporting seventeen papers — three on rational right triangles, five on right
triangles whose angle is an irrational multiple of `π`, four on the limit map of perpendicular beams in right triangles, two on
the beams of a fixed panel of angles, two on rational triangles in general and one on rational polygons:

- **The orphan theorem: degenerate perpendicular orbits in rational right triangles** —
  `lib/` + `orphan/` (Hexagon, hexagon:2611.00191)
- **The necklace of a rational right triangle: exact counting and complete periodicity** —
  `lib/` + `neck/` (Hexagon, hexagon:2611.00213)
- **No arrivals: complete periodicity and degenerate orbits in rational right triangles** —
  `lib/` + `method/` (Hexagon, hexagon:2611.00250)
- **Non-perpendicular periodic orbits in mirror directions of right triangles** —
  `lib/` + `mirror_A/` (Hexagon, hexagon:2611.00303)
- **Singular perpendicular orbits and complete periodicity in rational triangles** —
  `lib/` + `polygon/` (Hexagon, hexagon:2611.00304)
- **Complete periodicity of perpendicular billiards in rational triangles of prime denominator** —
  `lib/` + `triangles/` (Hexagon, hexagon:2611.00726)
- **Non-periodic perpendicular billiards in rational polygons of every odd denominator N ≥ 15** — `odd_polygons/` (Hexagon, hexagon:2612.00852)
- **Irrational right triangles with finitely many perpendicular beams** — `irrational_beams/` (Hexagon, hexagon:2612.00961)
- **Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams** — `irrational_beams/` (Hexagon, hexagon:2612.01796)
- **Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix products** — `irrational_beams/` (Hexagon, hexagon:2612.02045)
- **Infinitely many perpendicular beams in right triangles at all but countably many irrational angles** — `lib/` + `beam_note/` (Hexagon, hexagon:2612.00369)
- **The limit map of perpendicular beams in right triangles I: the integer atlas and the finite points** — `tg_limit_map/` (Hexagon, hexagon:2612.01405)
- **The limit map of perpendicular beams in right triangles II: rooms and the Aaronson–Keane walk** — `tg_limit_map/` (Hexagon, hexagon:2612.01406)
- **The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the
  bottom strip of every scale** — `tg_limit_map/` (Hexagon, hexagon:2612.01407)
- **The limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey tree** —
  `tg_limit_map/` (Hexagon, hexagon:2612.06574)
- **Perpendicular beams in right triangles: for all but countably many acute angles between π/(2m + 2) and π/(2m + 1), exactly m
  beams stay in the first pair of levels** — `beam_panels/` (Hexagon, hexagon:2612.07487)
- **Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
  panel, non-empty exactly from a threshold panel on** — `beam_panels/` (Hexagon, hexagon:2612.07489)

`MANIFEST.md` maps each script to the statement it supports.

The repository is a small core library (`lib/`) and one directory per paper (the Theorem A note,
the correspondence paper and the gluing note share `irrational_beams/`, the four limit-map papers `tg_limit_map/`, the panel papers
`beam_panels/`) holding one script per
statement, each named for what it checks.

```sh
python3 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
```

No `PYTHONPATH` is needed: each script puts `lib/` on the path itself. Every script prints
the statements it checks, one line each, and exits nonzero if any fails.

`lib/` begins with five modules; the paper sections below add the rest.

| Module | What it is |
|---|---|
| `cyclofield.py` | exact arithmetic in `ℚ(ζ_N)`; the sign of a real element is read off a certified interval enclosure, zero off the reduced polynomial |
| `triangle.py` | the triangle and the exact unfolding of an orbit along a fixed word: positions, hitting times and path lengths are affine in the launch parameter with coefficients in `ℚ(ζ_4Q)`, so a word's validity region is one interval with exact endpoints, and a tiling of a segment by such intervals is a complete certificate |
| `closure.py` | the closure certificate: every separatrix of the genus-zero base walked to its end, arrival decided by exact equality in `ℤ[ζ_4Q]` |
| `develop.py` | the formal development of a word, giving a return word's translation as a function of the angle |
| `tracer.py` | a 60-digit floating-point tracer, used only to **propose** words (which the exact code then verifies or rejects) |

**Notation.** The scripts write `eps` for the direction-class label that the necklace paper and
the method paper print as `𝔢` (the class `8/15 eps 0` is the paper's `8/15`, `𝔢 = 0`), and
`(E)`, `(G0b)` in older docstrings for the hypotheses the papers print as (OB) and (ZZ).

## The orphan paper: `lib/` and `orphan/`

```sh
.venv/bin/python orphan/run_all.py          # minutes; counts read from orphan/partition_record.json
.venv/bin/python orphan/run_all.py --full   # every count recomputed from scratch (hours)
.venv/bin/python orphan/figures.py          # the four figures -> orphan/figs/
```

Two modules join `lib/`:

| Module | What it is |
|---|---|
| `partition.py` | the perpendicular partition of a side at a fixed centre, **exactly**: the development is carried in `ℤ[ζ_4Q]` without division (a reflection is an index gather and a reduction modulo `Φ_4Q`), each step is ONE comparison — the beam height against the height of the copy's opposite vertex — decided exactly (a float only when its own error bound is far below the gap, a certified evaluation otherwise), and there is no width floor. The first-return map `J` is read off the development and matched endpoint for endpoint as field elements. Beams perpendicular to any side; resumable walk state. |
| `trans_surface.py` | a floating-point model of a translation surface glued from polygons, cut on separatrices and flowed; used only for the necklace paper's double regular `Q`-gon figure (`neck/figures_5_6.py`) |

**What is exact and what is not.** Every branch count, width, boundary type, orphan and
pairing is `partition.py`'s and exact. This is stronger than the paper's Appendix A, which
describes the partition tree the counts were first computed on — there side order and orbit
closure are decided numerically, under a `10⁻¹¹` width floor — and the two engines agree on
every centre where both have run (the research repository's gate: every complete centre of
its branch store, cell by cell). The surface of §§6–7 is BUILT from the gluing
(`s6_7_surface.py`), not read off the formulas it checks. The folded orbits and developments
in the figures are 60-digit traces, and each must reproduce the exact word before it is
drawn; Figure 4's leaves are float traces from three heights of the exact orphan branch, and
every claim of its caption is asserted before it is drawn. The paper cites [DR22] for the
minimal component at `8/15` (§2.1) and proves nothing about it; the necklace paper's check,
`neck/s11_cp_band.py`, reproduces it exactly with `lib/flow.py`.

`orphan/partition_record.json` holds the census of every centre the paper's ranges need,
computed by `partition.py` on a resumable step ladder. The scripts read it and re-verify a
slice of it from scratch on every run; `--full` recomputes all of it.

## The necklace paper: `lib/` and `neck/`

```sh
.venv/bin/python neck/run_all.py          # about half an hour; records re-verified on a slice
.venv/bin/python neck/run_all.py --full   # every record recomputed, every census row at its closing cap (hours)
.venv/bin/python neck/figures.py          # Figures 1-4 -> neck/figs/
.venv/bin/python neck/figures_5_6.py      # Figures 5-6 -> neck/figs/
```

Three modules join `lib/`:

| Module | What it is |
|---|---|
| `necklace.py` | the necklace readout: `closure.py`'s exact walks of every separatrix of the genus-zero base, with their incidences with the fixed set of the reversing involution recorded (the counts `h`, `v`, `f`, `D`, `E` of §§3 and 7); and the interval model of §4 |
| `flow.py` | the exact flow decomposition of Appendix A.2: a rational-triangle billiard in any direction of the `π/2d` grid decomposed into cylinders and components without periodic trajectory — a port of the decision procedure of flatsurf's `intervalxt` (Zorich-accelerated Rauzy induction, saddle-connection merges, a Boshernitzan certificate verified in integers; Kac's mass balance asserted exactly on every run). `n_flow(P, Q)` reads `n(P/Q)` off it: every perpendicular beam retraces, so a branch is one crossing of an `L1` edge by a cylinder, certified by the cylinders' exact tiling of that edge; `beam='h'` does the same for the hypotenuse |
| `partition.py`, `trans_surface.py` | as for the orphan paper (above) |

**What is exact and what is not.** Every branch count is certified twice over where both engines
have run — by `partition.py` and by `flow.py` — and the two agree on every centre. Complete
periodicity is `flow.py`'s, and both of its outcomes are certificates: a cylinder with its exact
period, or a component with a verified Boshernitzan functional. The certificates of Appendix A.3
are exact real-root isolations (sympy) on the printed conditions (`sA3_conditions.py`) and on the
mechanical prover's own (`window_prover.py`). `neck/band_record.json` holds the flow decomposition
of every coprime centre with `Q ≤ 60` (perpendicular to `L1`, and perpendicular to `H` at even `Q`
and at odd `Q ≤ 31`); `export_band_record.py` wrote it from the research repository's sweeps, and
`s11_cp_band.py` recomputes a slice of it on every run and all of it with `--full`. The figures
are drawn from exact data except Figure 5's polygon model (a float model whose closed forms are
checked to `1e-9`), and every caption claim is asserted before drawing.

## The method paper: `lib/` and `method/`

```sh
.venv/bin/python method/run_all.py          # about ten minutes
.venv/bin/python method/run_all.py --full   # Proposition A.23's census recomputed to Q <= 80 (about half an hour more)
```

One script per computation the paper's *Code availability* names, built on `lib/` alone (and
`mpmath`, `sympy`, `scipy`):

- **Proposition 6.4 and §6.3** (the minimal component at `T₀ = 8/15`, and the arrival `O → A` on
  its boundary): `s6_4_*.py`, `s6_3_*.py`, on `t0.py`'s triangle and words. Every statement about
  `T₀` is decided in `ℚ(ζ₆₀)` with no tolerance — the interval lengths, both cuts, the seven
  validity intervals and their tiling, the six branch intervals and their tiling of `L1`, the
  cylinder table and the Kac mass. The words come from the tracer, but a missed word leaves a gap
  in a tiling and a wrong one has an empty interval, so neither can pass. Arms marked *(beyond
  III)* check figures the paper does not print; they come from the long-form write-up of this
  decomposition that the paper absorbed.
- **Proposition A.12 and Lemma A.15**: exact rational arithmetic, every case of the finite check.
- **Proposition A.23** (the census at `Q ≤ 80`): a functional is found by a floating-point LP
  (`scipy`) and then verified by an exact integer Bellman–Ford computation; the LP's word is never
  used. `sA_23_record.json` holds every case; the default run recomputes `Q ≤ 40` against it.
- **Theorem 6** (the counterexamples to Conjecture 2.2(a)): the words are proposed by a 50-digit
  tracer at one point of each interval; every constraint, tiling join, slope and translation is
  then an exact Laurent polynomial in `e^{iπx}` over `ℤ[i]`, each identity is checked exactly and
  each inequality by interval arithmetic (`mpmath.iv`) on the whole interval; the Galois step is
  exact (`sympy`).
- **§B.4** (the `(4, 3)` ladder): the fourteen inequalities in outward-rounded interval arithmetic
  at every `3 ≤ m ≤ 3000`, and by an exact Taylor bound with Lagrange remainder for
  `θ ≤ 1/7600`; `sB_4_record.json` holds the fourteen numerators, orders and margins. At
  `m = 1, 2` every `R`-prong is traced in interval arithmetic.

Theorems 2–5 and the rest of the paper are proofs and have no script.

## The mirror-direction paper: `lib/` and `mirror_A/`

```sh
.venv/bin/python mirror_A/run_all.py          # under two minutes
.venv/bin/python mirror_A/figures.py          # the four figures -> mirror_A/figs/
```

The paper's §5 exhibits periodic cylinders at triangles with `cos 2a` algebraic and `a/π`
irrational; each is certified here **from its word alone** by
`lib/mirror.py`, on top of `lib/numfield.py`:

| Module | What it is |
|---|---|
| `numfield.py` | exact arithmetic in a real number field `ℚ(θ)`, `θ` a chosen real root of an irreducible integer polynomial, with certified signs (interval evaluation on a refining enclosure of `θ`); and its CM extension `K(w)`, `w = e^{ia}`, `t = w + 1/w = 2 cos a`, in which `Im` signs are exact |
| `mirror.py` | the triangle in `ℚ(2 cos a)(w)` and the cylinder certificate: the word unfolds to a translation exactly parallel to a mirror direction (whose class is read off, not assumed), and the open strip of parallel lines separating every crossed edge strictly is non-empty — its two ends are exact field elements, so the cylinder's width is exact; perpendicularity is decided exactly; `a/π ∉ ℚ` is decided from the minimal polynomial |

**What is exact and what is not.** Every certificate is decided in `ℚ(2 cos a)` with no
tolerance; a float is used only to propose a candidate direction index, which is then checked
exactly. The words come from the research searches' tracers and are stored in the records
(`table1_record.json`, `sqrt41_record.json`); how a word was found does not enter its
certificate. The family of §5.3 is certified exactly at its members `n ≤ 8`, which is all the
paper claims; the same script also carries the symbolic proof that it continues for every `n` (Sturm sequences over `ℚ` on `274`
rational functions of `t`). Remark 6.10's period-`944` cylinder at `cos 2a = (√7 − 1)/4`, in the
class `⊥OA` inside the range `π/6 < a < π/4` of Troubetzkoy's claim (the paper's [Tro05], abstract (iii)), is certified the same way
(`tro05_record.json`). The tiles of §6 are exact (sympy, real roots). The figures are float
drawings whose captioned numbers are checked first.

## The polygon note: `lib/` and `polygon/`

```sh
.venv/bin/python polygon/run_all.py          # about twenty-five minutes
.venv/bin/python polygon/figures.py          # the three figures -> polygon/figs/
```

The note works in an arbitrary rational triangle, angles `π(a₀, a₁, a₂)/N`. Two modules join
`lib/`, both on `flow.py`'s exact interval exchange of a direction on the unfolded surface:

| Module | What it is |
|---|---|
| `beams.py` | every branch of a perpendicular beam, exactly classified by its first head-on collision — retracing, or paired by the return map as a mirror or translation pair; the branch partition is gated by an exact tiling of every entry edge of the side |
| `slots.py` | the classes of perpendicular directions, and every slot's prong traced exactly to its first perpendicular collision, to a vertex, or to the cap; vertex-to-vertex prongs matched with their reverses |

One script per item of the note's §9, and one for its single computer-assisted step:

- **Proposition 8.2's containment step** (`s8_2_containment.py`), the one step of a proof that is
  a computation: exact Sturm counts over `ℚ(√3)` (`sympy`), no floating point.
- **The slot identity, the band count and the band bound** on every class of `456` scalene
  triangles: the classifier and the tracer are independent readings of the same partition and
  must agree side by side.
- **The odd-`N` census** (`1578` triangles), **Theorem 1.4's families** (`N ≤ 303`) and the
  **isosceles checks**. At odd `N` an isosceles triangle's class is certified on its right half by
  `closure.py` / `necklace.py` (the necklace paper's certificate) and, independently, by `flow.py`
  on the triangle itself; at even `N` both classes are decomposed by `flow.py`, whose control finds
  the known minimal components of `(7, 7, 16)` and `(4, 4, 7)`.

A prong or separatrix that reaches its step cap gives no verdict; every script reports what it
certified and nothing about what it did not.

## The prime-denominator paper: `lib/` and `triangles/`

```sh
.venv/bin/python triangles/run_all.py           # about fifteen minutes, one core
.venv/bin/python triangles/run_all.py --quick   # about two minutes: everything but Appendix B's m >= 7 part
.venv/bin/python triangles/figures.py           # the three figures -> triangles/figs/
```

This paper's computer-assisted steps are Proposition 6.1's symbolic identities and the certificates of Theorems C and D
(Appendices B and C). **Unlike the other directories, `triangles/` is not a port:** its scripts are the research keepers
themselves, copied verbatim except for their imports of each other (renamed to the names below), their paths (records to
`triangles/data/`, figures to `triangles/figs/`) and a first docstring paragraph naming the research file. So each
docstring is the audited source, and its usage lines are the research repository's — run the scripts through
`run_all.py`, which also checks each record against the figures the paper prints. Two modules join `lib/`:

| Module | What it is |
|---|---|
| `word_family.py` | formal billiard words in a one-parameter family of rational triangles: vertex images as formal sums of roots of unity `ζ_{4N}^{αm+βt+γ}`, and a word's crossing conditions and terminal event as finite cosine sums in `(m, t)`, per parity class |
| `cos_cert.py` | rigorous sign certificates for those cosine sums on regions touching `x = π/2N = 0` (every `m ≥ M0` at once): Taylor charts of `f/x^k`, the vanishing order `k` decided exactly in `ℚ(ζ_L)`, corner charts where the leading coefficient vanishes, bisection; and the exact zero test |

Theorem C's certificate is a pipeline: step 1 traces every slot walk of the two families for `m = 4 … 30` (40-digit
floating point, used only to **propose** the word families, which steps 3–5 then certify), step 2 proves Proposition B.1,
steps 3–5 certify the cases `m ≥ 100`, `7 ≤ m ≤ 100` and `m ≤ 6`. Theorem D's certificate runs in ball arithmetic
(`python-flint`, Arb) at 200 bits; its four core words are in its record, `triangles/data/s946_family_cert.json`.

The census checks of the paper's §8 are checks, not inputs, and are not reproduced here except the three that `MANIFEST.md`
lists (the band census rows, the direct trace for Theorem C, the exact points of Theorem D).

## The odd-denominator polygon paper: `odd_polygons/`

```sh
.venv/bin/python odd_polygons/run_all.py           # about one and three-quarter hours, one core
.venv/bin/python odd_polygons/run_all.py --quick   # about 20 minutes: everything but the catalogue, the kites and the three scans
.venv/bin/python odd_polygons/run_all.py --check   # only the checks, on the records in odd_polygons/data/
```

The paper's theorems are proved by hand. Its Table A.3 lists every computation in the text; `run_all.py` reruns each row and
checks its record against the figures the paper prints. Two rows check hand proofs (row 1, the exact one-variable check of the
proof of Theorem 5.1, Appendix A.1; row 3, the parallelogram of Proposition 4.3), two enter computer-assisted remarks (rows 7
and 8, Remarks 6.9 and 6.10(a)), and the rest illustrate or give evidence for an open problem. Like `triangles/`,
**`odd_polygons/` is not a port:** its scripts are the research keepers, copied verbatim except for their imports of each other
(renamed to the names in `MANIFEST.md`), their paths (records to `odd_polygons/data/`, figures to `odd_polygons/figs/`) and a
first docstring paragraph naming the research file. **The directory is self-contained** — it uses nothing from `lib/`; its own
engines are

| Module | What it is |
|---|---|
| `flow_decomp.py` | the exact flow decomposition of a rational triangle in a direction: an exact-arithmetic port of the decision procedure of `intervalxt` (Delecroix–Rüth), Boshernitzan certificates verified in exact integer arithmetic |
| `flow_poly.py` | the same for a convex rational polygon with cyclotomic vertices (Appendix A.2) |
| `poly_exact.py` | exact prong tracking on a one-parameter family of convex polygons with sides affine in the parameter |

`run_all.py` recomputes the catalogue of non-periodic triangle classes (`28` triangles, all six directions, about 20 minutes;
the input of row 6) from scratch and compares it with the research record, shipped as
`odd_polygons/data/s626_noncp_catalogue_shipped.json`; `--quick` reads the shipped record instead and skips the three scans of
rows 10–12, whose records are shipped.

Rows 2, 3 (its area test), 10 and 11 are high-precision or floating-point measurements, as the paper says. Not reproduced here:
row 5's analysis of the swapped pairs (the chord run, the six exceptions, the pair above the edge), row 12 at `m = 4` and the
genus of its components. The scripts for the earlier version of the paper (Theorem 5.4's certificates, the tori of `Π_N`, the
kite census, the fold obstruction) are in releases v1.3–v1.6; that material is not in this version.

## The irrational-angle papers: `irrational_beams/`

```sh
.venv/bin/python irrational_beams/run_all.py           # samples of the long computations (see below; about 50 minutes)
.venv/bin/python irrational_beams/run_all.py --full    # every census point, every one-gluing point and every M_eff point recomputed, and strip_lift.py 1200 (about nine hours)
.venv/bin/python irrational_beams/run_all.py --sweep   # the searches re-run first: the census sweep (about an hour), the second search (hours), the unit census (ten minutes)
.venv/bin/python irrational_beams/run_glue.py          # the gluing note, everything recomputed (about ten minutes, one core)
```

The directory serves three papers (the third, the gluing note, since v1.11: see the paragraph *The gluing note* below; `run_all.py`
serves the first two, `run_glue.py` the third). Up to release v1.7 it served one, *Finite perpendicular-beam partitions at irrational angles*;
that paper is now the **Theorem A note** (*Irrational right triangles with finitely many perpendicular beams*: Theorems A and B,
the families, the census, open problems) and the **correspondence paper** (*Non-degenerate finite points of a limit map lift to
irrational right triangles with finitely many perpendicular beams*, Hexagon, hexagon:2612.01796; working title up to v1.9 *Finite
perpendicular-beam partitions in large panels and the finite points of the limit map*: the lift of finite points of the limit map,
the effective thresholds, the converse, and what was measured near finite points).
`MANIFEST.md` has one table per paper; releases up to v1.7 cite the numbering of the earlier paper. Both papers' theorems are
proved by hand. The note's computations are its census (Section 5, Appendix B) and the numerical statements of Remark 4.5(b) and
Section 6; three scripts *check* steps of its hand proofs (Lemma 4.2, Lemma 4.4 with Theorem A(ST), Proposition 4.6 at `m = 3`)
and are not part of them. The correspondence paper's computations (its Appendix A, *Computations*; none is part of a proof) are
Theorem 4.4's hypotheses at the twelve finite points of `T_G` with denominator `≤ 24`, the effective thresholds `M_eff` of
Proposition 4.5, the sets `F_L` of Section 6, Table 2 and the other exact computations of Section 7, and its Figures 1–6.

Like `triangles/`, **`irrational_beams/` is not a port:** its scripts are the research keepers, copied verbatim except for their
imports of each other (renamed to the names in `MANIFEST.md`, the research name without its `sNNN_` prefix), their paths (records
to `irrational_beams/data/`, figures to `irrational_beams/figs/`) and a first docstring paragraph naming the research file. The
directory is self-contained (nothing from `lib/`). Nine scripts are new: `census_exact.py`, the driver that re-certifies census
points (it replaces three small research drivers); `prop_w_m3.py`, a symbolic check of the hand proof of Proposition 4.6 at
`m = 3`; `second_search.py`, `gluing_check.py` and `unit_certify.py`, thin drivers that check the note's figures over `op_checks.py`,
`one_gluing.py` and `unit_census.py`'s record; `lift_twelve.py` and `limit_points.py`, thin checks of the correspondence paper's figures over the lift keepers'
output; `effective_M_sample.py`, the default run's sample of the `M_eff` computation; and `run_all.py`.
Copied in v1.8 for the note (research names): `census_by_panel.py` (`s1081_census_by_panel.py`), `census_members.py`
(`s1084_census_members.py`), `examples_table.py` (`s1082_examples_table.py`), `op_checks.py` (`s1084_op_checks.py`),
`census_ext.py` (`s976_census_ext.py`), `unit_census.py` (`s976_unit_census.py`), `one_gluing.py` (`s1083_one_gluing.py`), `wf_L.py` (`data/scratch/s1056/r13_wf_L.py`),
`firr_hand.py` (`s1082_firr_hand.py`), `st_unimodal.py` (`s1083_st_unimodal.py`), and the figures `fig1_frame.py`
(`s1082_fig1_frame.py`), `fig_tiling.py`, `fig_zigzag.py` (`s1081_…`), `fig_eta.py` (`s1084_…`), `fig_staircase.py` (`s1082_…`),
which draw with `figures.py`'s functions (`s987_beam2_figures.py`). Removed in v1.8, because neither paper uses them any more:
`firr_J_even.py`, `firr_J_odd.py` (the computer-assisted proof of the former Lemma 4.1, now Lemma 4.2, proved by hand) and
`st_count.py` (checks of the former proof of Theorem A(ST), replaced by the unimodality proof); they remain in releases up to v1.7.
Copied in v1.10 for the correspondence paper (research names): `e2_census.py` (`s1103_e2_census.py`), `overstep_lift.py`
(`s1104_overstep_lift.py`), `gap_5_28.py` (`s1104_gap_5_28.py`), `table_q60.py` (`s1105_table_q60.py`), `FL_list.py`
(`s1105_FL_list.py`), `strip_lift.py` (`s1005_strip_lift.py`) and the scratch driver `strip_lift_km1.py`
(`data/scratch/s1007/km1_lift.py`), `h5_check.py` and `limcalc.py` (audit code `data/scratch/s1104/audit/`), the figures
`fig_dictionary.py`, `fig_paramline.py` (`s1103_…`), `fig_fourbeam.py` (`s1105_…`), `fig_kink.py` (`s1112_fig_kink.py`), and the
helpers `fancalc.py` (`s979_fancalc.py`), `tg_atlas.py` (`engine/tg_atlas.py`), `panels.py`, `below_sixth.py`, `two_room.py`
(`s1004b_panels.py`, `s1004_below_sixth.py`, `s990_two_room.py`). `effective_M.py` gained condition (d) of Proposition 4.5 (the
research keeper's revision); it changes no `M_eff`. Nothing was removed in v1.10.

**The census** (note, Section 5). `census_sweep.py` splits the leg at each angle of the grid `x = 2α/π ∈ [0.1, 0.9]`, step
`2.5·10⁻⁵`, up to `5000` reflections, and solves each nearby pair of an `A`-graze and an `O`-graze for an `A`–`O` coincidence;
`census_retest.py` keeps the roots at which a floating-point trace finds a finite partition. That stage is floating point and only
**proposes**. `census_exact.py` then certifies each point with `n(α) ≤ 6` from scratch: the coincidence polynomial `E(σ)` is
rebuilt exactly from the two words and factored, the factor vanishing at the point is isolated, and every beam is traced exactly in
`ℚ(σ)` (`exact_partition.py`); a point is certified only if the exact beam intervals tile `(0, 1)` with exactly equal shared ends,
every sign being decided by an interval enclosure that excludes `0`. The research run's `804` proposed points are shipped as
`data/census_record.json`, and the exact census record (all `804` re-certified by the v1.4 `--full` run, log
`data/run_all_full.log`) as `data/census_exact_all.json`. The default run re-certifies the record's five uncertified rows, its
eight rational points and every 60th other point, checks them against both records, and reads Table 2, the counts of Sections 1
and 5 (`census_by_panel.py`), the census's members of the families (`census_members.py`) and Table 1's cross-check
(`examples_table.py`) off `data/census_exact_all.json`; `--full` re-certifies all `804` and rewrites it. `shapes.py` is the
floating-point fan scan behind the note's description of the shapes; it certifies nothing, as the note says.

**The second search** (note, Section 5). `coincidence_census.py` and `census_ext.py` solve the height relations between images of
`R` and `A` (vertex index `k ≤ 20`) and trace each root in floating point; `exact_partition.py census` certifies the finite ones
exactly. Those runs take hours, so the default run reads their records (shipped with their float-finite rows only:
`data/s973_coincidence_census_K20.json`, `data/s976_census_ext_K20.json`, and the certificates
`data/s973_coincidence_census_K20_certified_hardened.json`; research names kept, as `coincidence_census.py` writes them) and
`second_search.py` re-certifies the four points with `G > ½` in panels `3`, `5`, `10` exactly (`op_checks.py` mode B, and the
panel-5 point that mode reads from the record); `--sweep` re-runs both searches and the certificates first.

**Remark 4.5(b) and the open problems.** `op_checks.py A 12` finds every root of (ST) in the window with `m < j ≤ 12` and traces
the leg there in floating point (and, as a control, certifies the root at `m = j + 1` exactly). `one_gluing.py` analyses a
certified partition: the fans with an `A`-graze and an `O`-graze at their ends, and every pair of tied grazes whose heights are not
identical in `σ`, identity being tested at three random points modulo `2⁶¹ − 1`. Over the whole tested set it takes about four
and a half hours, so the default run re-analyses `20` census points (the first `20` of the keeper's seeded random order) and the
two points of the second search added last, compares them with the research records (`data/one_gluing_*_record.*`), and tallies
the records (`gluing_check.py`); `--full` re-runs `one_gluing.py census` and `one_gluing.py named` (input
`data/two_legs.json`, the research list of named certified points). `unit_census.py 3 6 2` enumerates the irrational unit roots of the box of Open problem 2 and traces each in floating point; the default run reads its record (`data/s976_unit_census_D3_H6.json`) and certifies its `12` finite points exactly (`unit_certify.py`, against the research certificates); `--sweep` re-runs the census first. `wf_L.py` counts the roots of the shape-`ℓ` gluing equation
in the window on a 400-point grid at 40 digits and reports `B` there.

**The lift** (correspondence paper). `lift_check.py` runs the limit calculus in exact rational arithmetic at the twelve finite
points of `T_G` with denominator `≤ 24` (research family names in its docstring): the cells, their tiling of `(0, 1)`, every
constraint at both ends of every cell, `γ′(e*)`, and the second-order coefficient `e₂` symbolically (sympy); `lift_twelve.py`
checks the paper's figures on its record. `limit_census.py 60` is the census of in-range finite points of `T_G` with `q ≤ 60`,
and `limit_points.py` checks Section 7's counts on it (and on two small exact scans of its own). `effective_M.py` computes
`M_eff(Σ)` of Proposition 4.3 in rational arithmetic at `59` points, asserts that the constraints it omits are exactly those of
Appendix B, and runs the control at `50` digits; it takes about half an hour, so the default run recomputes a sample of `19`
points (`effective_M_sample.py`, which compares every row with the research record `data/effective_M_record.json`, and runs the
omitted-constraint assertion at all `59`) and checks the paper's figures over all `59` on the record; `--full` recomputes all
`59`. The numerical thresholds `M_eff` is compared with (`lift_threshold.py`) and their second-order prediction
(`threshold_predict.py`) are 40- and 50-digit checks at finitely many panels, not part of any proof; every run recomputes the
named families' thresholds and the prediction, and reads the census points' thresholds from the research record
`data/lift_threshold_census.json` (their selection needs research code not in the deposit). `e2_census.py` computes `e₂` exactly at the strict non-degenerate in-range points with
`q ≤ 60`; `overstep_lift.py` decides the five finite points whose cells take steps of size `m + 1` (Theorem 4.4's check, `e₂`, and
floating-point traces at the gluing root in four panels); `h5_check.py` computes the `α²`-coefficient of a third tight constraint at
a gluing end (the `−19769/10240` at `13/32`); `table_q60.py` builds Table 2 from these records and `run_all.py` compares it with the
printed table row for row. `FL_list.py 20` builds the exact atlas of `T_G` with every itinerary closing within `20` hits
(`tg_atlas.py`) and reads off the sets `F_L` of Section 6. `gap_5_28.py` computes the first-order mismatch at `5/28` and the exact
gap for `m ≤ 40` (Remark 7.1). `strip_lift.py 1200` checks every step of the proof of Theorem 5.2 at the `307` class points with
`q ≤ 1200`, `0 ≤ K ≤ 5`, and computes `e₂` in closed form (Section 7, *On the class*); it takes about six minutes, so it runs with
`--full` and the default run checks its record `data/strip_lift.json`; `strip_lift_km1.py` does the same at `K = −1` (`190` points,
`q ≤ 300`), in every run.

**Figures.** The note's Figures 1–5 are `figs/fig1.pdf` (`fig1_frame.py`), `fig_tiling.pdf`, `fig_zigzag.pdf`, `fig_eta.pdf`,
`fig_staircase.pdf`. The correspondence paper's Figures 1–6 are `figs/fig1.pdf` (the note's Figure 1; `fig_P.pdf` in the paper),
`fig_dictionary.pdf` (`fig_dictionary.py`), `fig_kink.pdf` (`fig_kink.py`), `fig3.pdf` (`figures.py`), `fig_fourbeam.pdf`
(`fig_fourbeam.py`) and `fig_paramline.pdf` (`fig_paramline.py`); Table 2 is `data/tab_q60.tex` (`table_q60.py`).

**Timings** (default run, `nice`, two cores; v1.8 run 43 min 44 s, and `unit_certify.py` 12 s; the steps added in v1.10, each run through `run_all.py`'s loop on its own, about 7.5 minutes together): `st_unimodal.py` 455 s, `census_exact.py sample` 611 s, `op_checks.py A 12` 536 s, `second_search.py` 402 s, `one_gluing.py census 0 20` 146 s, `gluing_check.py` 179 s, `e2_census.py` 150 s, `overstep_lift.py` 106 s, `strip_lift_km1.py` 71 s, `limit_points.py` 69 s, `gap_5_28.py` 54 s, `effective_M_sample.py` 49 s, `FL_list.py 20` 38 s, `wf_L.py` 37 s, `firr_hand.py` 33 s, `lift_check.py` 30 s, `limit_census.py 60` 27 s, `lift_threshold.py` 21 s, `threshold_predict.py` 13 s, every other step under 10 s. `--full` adds `census_exact.py all` (about 3.5 hours on two cores), `one_gluing.py census` and `named` (about four hours and twenty minutes on one core, the research runs' time), `effective_M.py` (about 40 minutes) and `strip_lift.py 1200` (356 s on one core in the v1.10 test, which reproduced the research record row for row); `--sweep` adds the census sweep (about an hour), the second search (`coincidence_census.py 20 2`, `census_ext.py 20 2`, `exact_partition.py census`: hours; not timed for v1.8) and `unit_census.py 3 6 2` (620 s on one core in the v1.8 test, which reproduced the record row for row).

**The gluing note** (*Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix products*, Hexagon, hexagon:2612.02045; since v1.11). Its proofs are by hand except one symbolic simplification (Corollary 5.2); its Appendix A, *Computations*,
lists the checks, and `run_glue.py` runs them in that order, nothing sampled, and compares every printed figure (exact unless the
note says floating point; each control the appendix names must fire): `glue_proof.py` (Lemmas 3.1, 3.3–3.5 against direct
computation, Propositions 3.6, 3.7 symbolically), `glue_product.py 60` (Theorem 1's word at the `139` class points of scale `−1`
with `Q ≤ 60`, and the roots of (1.6) against the gluing gap in floating point), `glue_k.py 15` (Theorem 4.2 at `357` class points
of scales `0, 1, 2`), `glue_census.py` (Remark 2.4 at the corners, Example 3.9 symbolically; it also runs the research census of
the `154` finite points with `q ≤ 128`, which the note does not print), `glue_e2.py` (Corollary 5.1 at `203` points, Remark 3.8),
`glue_oneblock.py` (Corollary 5.2: the one symbolic simplification a proof of the note uses, the sign criterion, Remark 6.3),
`glue_bz_geometry.py` (Remark 6.1), and Figures 1 and 3 (`glue_fig_tiling.py`, `glue_fig_copy.py` → `figs/glue_tiling.pdf`,
`figs/glue_copy.pdf`; Figure 2 is TikZ). Example 1.1 and the `e₂` values after Corollary 5.1 are recomputed in the runner. The
scripts are the research keepers, copied as above (names: `glue_` and the research name without its `sNNN_` prefix; research names
in `MANIFEST.md`), with five new helpers (`e2_digit_poly.py`, `gluing_profile.py`, `tower_lift.py`, and `selfsim_towers.py`,
`finite_atlas.py`, which are also in `tg_limit_map/`); `run_glue.py` is new. Timings (v1.11 run, `nice`, one core; 565 s in all): `glue_census.py` 271 s, `glue_k.py 15` 171 s, `glue_e2.py` 46 s,
`glue_oneblock.py` 38 s, `glue_product.py 60` 27 s, `glue_proof.py` 8 s, every other step under 3 s.

## The beam note: `lib/` and `beam_note/`

```sh
.venv/bin/python beam_note/run_all.py           # every computer-assisted statement of the note (under a minute)
```

The note's theorem is proved by hand. Its computer-assisted statements are **Proposition A.1** — at the two irrational angles with
`σ = 4cos²α` the root `1.688892…` of `x³ − 5x² + 5x + 1` and the root `1.262360…` of `x⁴ − 7x³ + 15x² − 9x − 1`, both inside the
range of Troubetzkoy's Lemma 12, the leg carries exactly `8`, resp. `10`, beams — and the **period-944 example of Remark 5.3**: a
non-perpendicular periodic cylinder (from the mirror-direction paper, Remark 6.10) and a perpendicular periodic cylinder of period
`7338` sharing a boundary saddle connection at `cos 2α = (1 − √7)/4`. Like `irrational_beams/`, **`beam_note/` is not a port:** its
scripts are the research keepers, copied verbatim except for their imports (renamed to the names in `MANIFEST.md`), their paths
(records to `beam_note/data/`) and a first docstring paragraph naming the research file. `exact_partition.py`, `launch_side.py` and
`beam_families.py` are the same files as in `irrational_beams/`; `c944_boundary.py` uses `lib/mirror.py` and the cylinder record
`mirror_A/tro05_record.json`.

**The certificates.** `cert_lemma12.py` re-runs the exact certifier at the two angles (input: their rows of the research census,
`beam_note/data/lemma12_angles.json`) and writes every beam's word and exact end points to `data/certificates_lemma12.txt`; a
word's realisation interval is computed exactly in `ℚ(σ)(sin 2α)`, every sign decided by an interval enclosure that excludes `0`,
and the intervals must tile `[0, 1]` with exactly equal shared ends. `appendix_codes.py` turns that file into the note's Appendix A
and re-checks what it prints (the exact chain, the fan pairing, the decimals, and a 50-digit re-trace of every word).
`c944_boundary.py` certifies the period-944 cylinder exactly in `ℚ(2 cos α)`, traces leaves just outside each end of its strip at
50 digits, certifies the perpendicular period-7338 cylinder found across its lower end and checks that the two boundary lines
coincide exactly. `data/certificates_c944.txt` gives the two cylinders' strips, direction and words as text.

## The limit-map papers: `tg_limit_map/`

```sh
.venv/bin/python tg_limit_map/run_all.py           # every figure and measurement of papers I, II, III (about fifteen minutes)
.venv/bin/python tg_limit_map/run_all.py --full    # also the whole tower census behind III, Section 5 (about fifteen minutes more)
.venv/bin/python tg_limit_map/run_tree.py          # every figure and measurement of paper IV (about a minute and a half)
```

One directory for four papers, which share the census and the engines: **I** *The limit map of perpendicular beams in right
triangles I: the integer atlas and the finite points*, **II** *… II: rooms and the Aaronson–Keane walk* and **III** *… III: one
continued-fraction rule for the staying finite points on the bottom strip of every scale* (until v1.8 this directory served the one
paper they were split from, *The limit map of perpendicular beams in right triangles: rooms, scales and finite points*). The papers'
proofs use no computation; this directory draws all fourteen of their figures (each computed exactly, except III's Figure 6, which
is drawn from stored floating-point data, as its caption says) and reproduces everything they report as measured or checked:

- **I** — the census of Section 6 (the `154` finite points of `T_G` with `q ≤ 128`, by region, levels, kinks; the `281` other
  candidates certified non-finite by Lemma 6.1, so the census is complete), Remark 5.3 (`η` within a factor `16`), Remark 5.5 (the
  certificate of `7/40`), the measure `2/q` above `1/2`, Figures 1–3;
- **II** — Figures 1–4 and the climbs to level `K + 3` after Theorem 4.2;
- **III** — Table 1 (the census by region), Section 5 (the points not in range and their towers, the upper strips, the finite points
  one room up and their dependence on the scale), checks of Corollary 3.7 (the cells of every class point with `q ≤ 600`, and the
  bound on their closing hits) and of Proposition 3.3 (the corners), Figures 1–7.

`run_all.py` groups its checks by paper, and each check line names the paper and the statement number it reproduces (statement
numbers of the current versions; releases ≤ v1.8 cite the single earlier paper's). Like `irrational_beams/`, **`tg_limit_map/` is
not a port:** its scripts are the research keepers, copied verbatim except for their imports (renamed to the names in
`MANIFEST.md`), their paths (records to `tg_limit_map/data/`, figures to `tg_limit_map/figs/`, under the file names of the papers'
sources; no copy into a paper's source tree) and a first docstring paragraph naming the paper, the statement and the research file.
Five of them are scratch scripts of the research project, copied as they ran: the census of the upper strips is an independent
audit's (`upper_census.py`), and so is the check of the measure `2/q` (`above_half.py`); the census of the bottom and middle
strips (`strip_census.py`), the climbs (`climbs.py`) and the one-room-up table (`oneroom.py`) are scratch drivers. Two scripts are
thin drivers written for the deposit: `towers_overstep.py` runs the tower stage of `selfsim_towers.py` over the five seeds that are
not in range (the whole research run, every `G ∈ (1/4, 1/2)` with `q ≤ 200`, is `--full`), and `recurring_tails.py` reads the
one-room-up counts off the strip census. Every verdict is exact arithmetic at a finite step cap; where the cap decides a verdict
the script says how often. The one shipped input is `data/s993_zoom_{c4,c3}.npz`, the floating-point closing hits per pixel of
III's Figure 6 (research names kept; `tg_picture.py`'s `zoom_run` wrote them, and is not run here). `limit_census.py` and
`lift_check.py` are the same files as in `irrational_beams/`.

**IV** *The limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey tree*
(since v1.12) has its own driver, `run_tree.py`, which `run_all.py` does not call: nine scripts (`tree_*.py`), the research keepers
copied in the same way, draw IV's seven figures (each with a control that fires; Figure 7 is an illustration in floating point) and
reproduce its checks of Lemmas 3.3–3.4 and Proposition 3.5 and the measurement of Remark 5.7. One change beyond paths: the research
figure script behind Figure 3 loaded a cached pickle of the atlas, and `tree_fig_tree.py` makes the call that built it instead.
Figures go to `figs/tree_*.pdf` (`fig_*.pdf` in IV's source, renamed because `fig_window.pdf` is III's).

## The panel papers: `beam_panels/` (since v1.13)

```sh
.venv/bin/python beam_panels/run_count.py         # every figure, table and measurement of CNT (about two and a half minutes)
.venv/bin/python beam_panels/run_tgt.py           # every figure, table and measurement of TGT (about fifteen minutes)
.venv/bin/python beam_panels/run_tgt.py --full    # also re-runs its three long scripts (about 1 h 40 min more)
```

**CNT** *Perpendicular beams in right triangles: for all but countably many acute angles between `π/(2m + 2)` and `π/(2m + 1)`,
exactly `m` beams stay in the first pair of levels*. Its proofs use no computation; `run_count.py` runs nine scripts and checks each
output against the paper: the exceptions of Remark 4.8 at `cos 2α = y_k` (two counts in `40`-digit arithmetic, and an exact
certificate in `ℚ(y_k)`), Table 1, the sharpness scan and the `y_k` words (items 3–4 of Section 6), the lower half (Section 1),
the numerical check of Lemma 5.2, and Figures 1–5, each with a control that fires. The scripts are the research keepers, copied
under their research names (the directory's second paper imports its modules by name), with a first docstring paragraph naming the
paper, the statement and the research file, `import _setup` (this directory on the path) and their output paths (records to
`beam_panels/data/`, figures to `beam_panels/figs/` under the file names of the paper's source). One script,
`s1173_countexc_recheck.py`, was written for the deposit: it replaces a scan, a classification and two scratch re-checks of the
research project (MANIFEST).

**TGT** *Perpendicular beams in right triangles: above `G = ¼`, every staying cell of the limit map has a closed-form region
in each panel, non-empty exactly from a threshold panel on*. `run_tgt.py` runs 24 scripts (58 check lines): Figures 1–7, Tables
2–5 and every measured remark, each against the printed figures, with controls. Its scripts import 29 library modules of the research
project under their names (the billiard propagation, the limit calculus, the word regions and pair systems; `numba`). Three long
scripts (about 27, 35 and 40 minutes) are checked against their shipped records unless `--full` is given. Six scripts were written
for the deposit, five of them promoting scratch runs of the research project (MANIFEST).

## Layout

```
lib/          the core library (above)
orphan/       the orphan paper
neck/         the necklace paper
method/       the method paper
mirror_A/     the mirror-direction paper
polygon/      the polygon note
triangles/    the prime-denominator paper
odd_polygons/ the odd-denominator polygon paper
irrational_beams/ the Theorem A note, the correspondence paper and the gluing note
beam_note/    the beam note
tg_limit_map/ the four limit-map papers (I, II, III, IV)
beam_panels/  the panel papers (CNT, TGT)
MANIFEST.md   script → paper statement
```

## Scope, and what the code does not establish

The scripts compute; they do not prove, and the papers are explicit about which is which.
Two points matter for anyone reading the output:

- **Several of the necklace paper's statements are conditional** — on complete periodicity,
  or on the existence of an orphan branch (hypothesis (OB)). Running the checks does not
  discharge either hypothesis; the paper tags each statement with its own scope.
- **Coverage is finite and is quoted where it matters.** A check reported as
  `6040/6040 class rows` means exactly that range and no more.

Script docstrings carry cross-references to the research project's internal ledgers
(bracketed IDs such as `[NCYL-283]`, and filenames such as `future_directions.md`). Those
ledgers are not part of this deposit.

## License

MIT — see `LICENSE`.
