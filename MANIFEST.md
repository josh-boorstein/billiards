# Manifest — script to paper statement

Which script supports which statement. Each script's own docstring carries its
pre-registration, its arms and its controls: **the manuscript presents, the docstring is
the source.** Where a docstring and this table disagree, the docstring wins.

The scripts need no setup: each puts `lib/` on the path itself.

---

## The orphan paper (`orphan/`)

Built on `lib/` alone (`partition.py` for every count). Each script's docstring lists the
statements it checks.

| Statement | Script |
|---|---|
| §4.3, Rem 5.2, Fig 3, §A.3 — the named counts `n(8/15)`, `n(5/22)`, `n(5/24)`, `n(5/9)`, `n(2/9)`, `n(3/29)`, and the `311`-letter return word of the orphan at `5/24` | `s1_named_counts.py` |
| Theorem A (Thms 4.6, 4.7), Prop 4.5, Cor 5.1 at every centre of the record; §A.3's record tallies (`598` centres, `572` certified, the `26` open, `394` / `245` / `178`) | `s4_theorem_a.py` |
| Theorem 5.3 — the three-sided refinement at the `116` centres `4 ≤ Q ≤ 19` | `s5_3_three_sided.py` |
| Thm 6.1, Cor 6.2, Props 7.1, 7.2, Rems 7.3, 7.4 — `S_α`, its hyperelliptic involution and its base, built from the gluing at every coprime `(P,Q)`, `Q ≤ 200`; §7.5's McMullen correspondence on `min(P, Q−P) = 1`, `Q = 4, …, 15` | `s6_7_surface.py` |
| §A.1, Rem A.4 — the longest passage at `11/41` (`397,153` reflections) and the size of its coefficients | `sA_passage.py` |
| Figures 1–4 | `figures.py` (+ `partition_record.json`) |
| the census record | `export_record.py` (from the research repository's census run) |

⚠ **Scope.** §§2–4 and Appendix B are proofs: Theorems 4.11, 4.18, 4.24, Prop 4.19, Cor 4.20
and Lemmas 4.21–4.23 have no script. Each script checks a statement the paper proves, over the
range it names, as Appendix A.4 says; §A.4's enumeration of §5.2's congruence at `Q ≤ 60` is
elementary and is not repeated. The statements the s740 re-cut moved from this paper to the
necklace paper are checked in `neck/` (below).

---

## The necklace paper (`neck/`)

*The necklace of a rational right triangle: exact counting and complete periodicity.* Built on
`lib/` (`closure.py` walks and `necklace.py` readout for §§3–4 and 7; `partition.py` for branch
partitions; `flow.py`, the exact flow decomposition of Appendix A.2, for every branch count and
complete-periodicity verdict on the band `Q ≤ 60`). Each script's docstring lists the statements
it checks.

| Statement | Script |
|---|---|
| Lemma 3.3, Thms 3.1, 3.4, Cor 3.5, Cor 7.8 and the swapped-edge detector after it (`D = 8 = 2 + 6` at `8/15`), Cor 7.14 at even `Q` — every census class row (odd `Q ≤ 39`, even `Q ≤ 40`) | `s3_s7_identities.py` |
| Thm 4.1, Cor 4.2 — the interval model at every odd `Q ≤ 31` class row | `s4_interval_model.py` |
| Prop 5.3(ii) at the right angle (every `R`-graze boundary a fold, its flanking cells a mirror pair, neither the orphan); no fold at `O` or `A`; Thm 10.3's `A`-graze pattern on the row `P = Q − 2` — every centre with `Q ≤ 30` | `s5_1_folds.py` |
| Rem 9.5 — `R`-graze boundaries as many as mirror pairs, at every centre of the orphan paper's record, `8/15` included | `s9_5_adjacency.py` |
| Thms 10.2, 10.3, 10.5 — the lattice-locus counts at every `Q ≤ 60` | `s10_2_lattice_counts.py` |
| Thms 10.7, 10.11 — the two walks certified by the mechanical prover; their counts and Cor 10.8 (`n(3/Q) = 2 round(Q/3) − 1`, the class completely periodic) at every centre `Q ≤ 60`; the rows `n_H(3/7)`, `n(3/4)`, `n(5/11)`, `n(5/6)` | `s10_windows.py` (+ `window_prover.py`) |
| App A.3 — the printed conditions C1–C12c and D1–D13, root-free and positive; the remarks at `Q = 7` and `Q = 11`; the prover regenerating the printed lists (all but D11) | `sA3_conditions.py` |
| §11 — all `2202` class rows on `2 ≤ Q ≤ 60` decided, `2200` completely periodic; `8/15`'s `6` cylinders and `2` certified minimal components; `⊥H` at the `373` even-`Q` centres (`n_H = Q`, Cor 7.11) and the `212` odd-`Q ≤ 31` controls; the closure certificate's `424` rows; Prop 11.1 and its second witness; Rem 10.10 (`P = 3`, `Q ≤ 60`, and `3/385`); Rem 10.12's `307` even-`P` centres | `s11_cp_band.py` (+ `band_record.json`) |
| Rem 10.12, §13, §5.1 — the named counts `n(8/15)`, `n(5/22)`, `n(5/24)`, `n(17/22)`, `n(19/24)`, `n(2/3)`, by both exact engines | `named_counts.py` |
| Figures 1–4 | `figures.py` |
| Figures 5–6 | `figures_5_6.py` (+ `band_record.json`) |
| the band record | `export_band_record.py` (from the research repository's sweeps) |

⚠ **Scope.** Every other statement of the paper is a proof and has no script. The scripts check
proved statements over the finite ranges they name, and the certificates the paper uses — the
counts of §10, the verdicts of §11, the conditions of A.3 — exactly. They do not discharge complete
periodicity or hypothesis (OB) where a statement assumes them; each such statement carries its
scope on its face in the paper.

---

## The method paper (`method/`)

*No arrivals: complete periodicity and degenerate orbits in rational right triangles.* Built on
`lib/` alone (`triangle.py`, `tracer.py` for §6; `mpmath`, `sympy`, `scipy` for the appendices and
Theorem 6). One script per computation of the paper's *Code availability*. Each script's
docstring lists the statements it checks.

| Statement | Script |
|---|---|
| Prop 6.4, its setting — the directions met, the phase space and its area, the field `K` | `s6_4_field.py` |
| Prop 6.4, *The return map* — the first return to `Σ_H̄` is a three-interval exchange: words, exact translations, `λ₁, λ₂, λ₃` and coordinates | `s6_4_return_map.py` |
| Prop 6.4, *The return map* — seven domains tile `[0, 1]` exactly, so there is no eighth word | `s6_4_tiling.py` |
| Prop 6.4, *Minimality*, *Unique ergodicity* — rank `3`, the circle rotation, the roof | `s6_4_minimality.py` |
| Prop 6.4, *Nothing else* — `L1` meets only the three cylinders | `s6_4_cylinders.py` |
| Prop 6.4, *Nothing else* — the cylinder traces and areas, the Kac mass, their sum `Q = 15` | `s6_4_mass.py` |
| Prop 6.4, *Code availability* — the seven return words and the six cylinder half-words | `s6_4_words.py` |
| §6.3 — the connection `O → A` on the boundary of the minimal component | `s6_3_boundary.py` |
| §6.3 — the arrival at `T₀ = 8/15`, the swapped connection it is, the reversed orbit at `7/15` | `s6_3_arrival.py` |
| Theorem 6 — on each of `I₁`, `I₂`, `I₃`: the words and their exact tiling, every constraint certified on the interval, the symmetric three-interval exchange, the Galois step (`φ(d) ≤ 20 ⟹ d ≤ 66`, least denominators `92`, `242`, `223`), the periodic orbits of `282`, `118`, `126` bounces | `s9_2_theorem6.py` |
| Prop A.12 — the certificate, `1 672` cases | `sA_12_certificate.py` |
| Lemma A.15 — the finite check at the eight 3-smooth `80 < Q < 280`, `258` good classes | `sA_15_finite_check.py` |
| Prop A.23 — the census at `Q ≤ 80`, `95 394` cases | `sA_23_census.py` (+ `sA_23_record.json`) |
| §B.4 — the fourteen inequalities of Theorem 7.11's proof at every `m ≥ 3`, and the `R`-prongs at `m = 1, 2` | `sB_4_certificate.py` (+ `sB_4_record.json`) |

⚠ **Scope.** Theorems 2–5, Proposition 9.1 and the rest of the paper are proofs and have no
script. Remarks 6.3 and 6.6 report censuses the paper calls *found by computation*; they are not
deposited. Theorem 6's words are proposed by a floating-point tracer at one point of each
interval; what is certified is that those words tile the transversal on the whole interval.

---

## The mirror-direction paper (`mirror_A/`)

*Non-perpendicular periodic orbits in mirror directions of right triangles.* Built on `lib/`
alone (`numfield.py`, `mirror.py`). Each script's docstring lists the statements it checks.

| Statement | Script |
|---|---|
| §5.1 — Examples 5.1 and 5.2: words, periods, classes, the translation `4e(2a)`, launch intervals and the width `√7/56` exactly, smallest angles; controls | `s5_1_examples.py` |
| §5.2 — Table 1: the `14` cylinders at rational `cos 2a`, `q ≤ 20`, their classes and periods; Niven; the `1 : √(4m − 1)` rows | `s5_2_rational_table.py` (+ `table1_record.json`) |
| §5.3 — the triangle `cos 2a = (1 + √41)/8`: its four cylinders, one per class, exactly; controls | `s5_3_sqrt41.py` (+ `sqrt41_record.json`) |
| §5.3 — the family `y_n → y_c`: the members `n ≤ 8` (period `30n + 6`) and the period-`30` cylinder at `y_c`, exactly — what the paper claims; beyond the paper, the symbolic checks that the family continues for every `n` (irreducibility and `a_n/π ∉ ℚ`, the alignment identity in `m`, the `274`-function clearance certificate, formal non-perpendicularity) | `s5_3_family.py` |
| §6.3 — Proposition 6.6 and Table 2: the five tiles, their end polynomials, the cover, the leg swaps, the five `F_W` and their non-degeneracy; Lemmas 6.3 and 6.4 at one angle in each tile | `s6_3_tiles.py` |
| §6.4 — Remark 6.10: `cos 2a = (√7 − 1)/4` lies in `π/6 < a < π/4`, `a/π ∉ ℚ`; the period-`944` primitive non-perpendicular cylinder in `⊥OA`, exactly; controls (no closure at the neighbouring rational `−2/5` in the word's frame, no one-letter change certifies) | `s6_4_troubetzkoy.py` (+ `tro05_record.json`) |
| Figures 1–4 | `figures.py` |

⚠ **Scope.** A certificate proves that the cylinder it names exists. Table 1's blank cells are
searches that found nothing, not proofs of absence, and nothing here checks them. §§2–4,
§§6.1–6.2, §6.4 apart from Remark 6.10's instance, and §7 are proofs in the paper and have no script.

---

---

## The polygon note (`polygon/`)

*Singular perpendicular orbits and complete periodicity in rational triangles.* Built on `lib/`
(`flow.py`, `beams.py`, `slots.py`; `closure.py` and `necklace.py` for the halves of isosceles
triangles at odd `N`; `sympy` for Proposition 8.2). One script per item of §9, and one for
Proposition 8.2's computer-assisted step.

| Statement | Script |
|---|---|
| Theorem 4.2 (with Lemma 4.1), Proposition 5.1, Theorem 5.2 — on every class of the `456` scalene triangles with odd `N ≤ 21` or even `N ≤ 34` (`820` classes); the control `(7, 8, 15)`: `s′ = 6`, `p = 1`, `Σ n_σ = 6` | `s4_s5_slots_and_bands.py` |
| §9, odd `N` — `1578` scalene triangles with odd `N ≤ 51`: `p ≥ 1` on `18`, all among the `626` with some `gcd(a_i, N) ≥ 3`, all with `s′ = 0`; the four with `N ≤ 21` and `Σ n_σ = N + 1`; `p = 0` at prime `N` | `s9_odd_census.py` |
| Theorem 1.4, Propositions 8.1–8.2, Remark 8.3 — the families to `N ≤ 303`: completely periodic, `p = 1`, resp. `p = m` | `s8_families.py` |
| Proposition 8.2 — the containment step: the direction identity, the harmonic form of the side functions, the exact root counts and the fourteen sign conditions | `s8_2_containment.py` |
| Theorem 6.2 (1)–(2) — the leg and base beams of the `47` isosceles triangles with even `N ≤ 30` against their halves | `s6_isosceles_beams.py` |
| Remark 8.5 — the `158` isosceles triangles with odd `N ≤ 39`: completely periodic with `p = 0` (`157` by the half's certificate, all `158` by the triangle's own decomposition) | `s8_5_isosceles_odd.py` |
| Proposition 8.6 and §9 — the `91` isosceles triangles with even `N ≤ 60`, `b < 2a`: both classes completely periodic; the controls `(7, 7, 16)`, `(4, 4, 7)` | `s8_6_isosceles_even.py` |
| Figures 1–3 | `figures.py` |

⚠ **Scope.** Everything else in the note is proved by hand and has no script, except that the case of
Proposition 8.6 in which `N` has one odd prime factor imports the method paper's Corollary 8.1, part 1,
whose computer-assisted steps (its Appendix A.4–A.6) are in `method/` (`sA_12_certificate.py`,
`sA_15_finite_check.py`, `sA_23_census.py`). The classifier's
branch positions are 40-digit evaluations (counts and kinds are exact); the figures' paths are
floating-point drawings whose content is asserted against the exact classifier first.

## The prime-denominator paper (`triangles/`)

*Complete periodicity of perpendicular billiards in rational triangles of prime denominator.* The scripts are the
research keepers, copied (README); `run_all.py` runs them in order and checks each record against the paper's figures.
Theorems A and B and everything in §§2–5 and §7 are proved by hand and have no script.

| Statement | Script | Research name |
|---|---|---|
| Proposition 6.1 (and Appendix A) — the band word `W_{q,m}` and its `m` relatives are swapped prongs on `(KA, B_up)`: the exact symbolic identities (Laurent polynomials, `k`, `j` free), with 40-digit unfoldings and controls on a `(q, m)` grid | `s6_1_band_identities.py` | `s921_band_qm.py` |
| Proposition 6.2 — the length law `ℓ_j = R cos((2m−1−2j)A/2)`: the derivation's two root-of-unity sums, the closed form against the 40-digit unfolding, and the `102` census rows with `p ≥ 2` of §8 (*Bands*; input `data/s942_single_run.jsonl`) | `s6_2_length_law.py` | `s942_band_cos.py` |
| Theorem 6.4 (Theorem C), Appendix B, step 1 — every slot walk of `(3, 6m+2, 12m+4)` and `(3, 6m+1, 12m+5)`, `m = 4 … 30`: exactly `2m` end at a vertex, none capped (§8, *Theorem C*); the word families (`28`, `24` ending at a right angle), affine on `m = 7 … 19`, held out on `m = 20 … 30`; four transcendental boundaries each | `appB_1_families.py` | `s947_q3_families.py` |
| Proposition B.1 — the eight boundary functions: the four-term form (exact), Mann's theorem and the matching congruences, interval arithmetic at `m ∈ {2, 3, 17}` | `appB_2_boundaries.py` | `s947_q3_graze.py` |
| Appendix B, the case `m ≥ 100` — every crossing condition (`2 084`, `1 936`) and every perpendicular ending certified on its family's region; the control (`19` families extended one slot lose their certificate) | `appB_3_legality.py` (`F1`, `F2`, `control`) | `s948_q3_legality.py` |
| Appendix B, *Tiling* (every `m ≥ 7`) and the case `7 ≤ m ≤ 100` (`81 310` slots per triangle; `787 290`, `737 279` conditions) | `appB_4_lattice.py` | `s948_q3_lattice.py` |
| Appendix B, the case `m ≤ 6`, and the control at `m = 3, 5` (`1 159` perturbed words, none certified) | `appB_5_small.py` | `s948_q3_small.py` |
| Theorem 6.5 (Theorem D), Appendix C — the four families `(n, |c|) = (9, 576), (15, 712), (15, 756), (27, 1408)`: (i), (ii), (iv) exact, (iii) in ball arithmetic on the printed `J`; `W < 0` just outside; the `13` exact free-cylinder points of §8 (*Theorem D*) lie in their family's `J` (input `data/s944_window_search.jsonl`, the cores) | `appC_certificate.py` | `s946_family_cert.py` |
| Figures 1–3 (content asserted against exact data first) | `figures.py` | `s949_tri_figures.py` |

Helpers, imported by the scripts above: `poly_slots.py` (`s910_poly_slots.py`, the slot tracer), `slot_walk.py`
(`s929_asym_witness.py`), `asym_free.py` (`s929_asym_free.py`), `poly_thmP.py` (`s928_poly_thmP.py`), `word_classify.py`
(`s939_q5_families.py`), `band_shooter.py` (`s922_band_shooter.py`, the 30-digit developer), `laurent.py` (`s944_laurent.py`).

⚠ **Scope.** Step 1 is floating point and only proposes; the proof of Theorem C is steps 2–5 with Proposition 6.1 and the
counting argument of Appendix B. The §8 census bullets other than those named above are not scripted here.

## The odd-denominator polygon paper (`odd_polygons/`)

*Non-periodic perpendicular billiards in rational polygons of every odd denominator N ≥ 15.* The scripts are the research
keepers, copied (README); `run_all.py` runs them in order and checks each record against the paper's figures. Rows are those of
the paper's Table A.3 ("every computation in the text"). Everything else in the paper — §§2–3, Proposition 4.1, Theorem 5.1 and
its proof, Proposition 4.3, §6 — is proved by hand and has no script; rows 1 and 3 check two of those proofs.

| Statement | Script | Research name |
|---|---|---|
| Row 1, Appendix A.1 — the exact one-variable check of the proof of Theorem 5.1: the two cycles of visits, `126` hit conditions (`16` vanish, `110` positive) | `row01_ear_exact.py` | `s1076_ear_exact.py` |
| Row 2, Remark 4.2(b) — the rhombus `(3,2,3,2)π/5`, free fraction exactly `φ/5`; the free cylinders of `(2,4,5,7)π/9` and `(4,5,9,12)π/15` at isolated shapes (130 digits, Monte Carlo cross-check) | `row02_rhombus.py`, `row02_witnesses.py` (helper `asym_scan.py`) | `s930_rhombus_exact.py`, `s929_asym_witness.py` (`s929_asym_free.py`) |
| Row 3, Proposition 4.3, Problem 1 — the parallelogram `(5,2,5,2)π/7`: area test at `69` ratios, exact decomposition at all `555` ratios `p/q ≤ 30` and three irrationals; the rotation's closed forms against them | `row03_para_sweep.py`, `row03_para_rotation.py` | `s1079_para_field.py`, `s1079_para_rotation.py` |
| Row 4, Remark 5.3 — `54` ears, each completely periodic as a billiard table; `S₁(m; π/N)` at the `43` with `a = 1` not | `row04_ear_cp.py` | `s1078_ear_billiard_cp.py` |
| Row 5, Problem 2 — the onset census: `188` quadrilaterals `S₁(m; aπ/N)` below the edge, all completely periodic; the first admissible `N > 14ma` (`12` pairs), none | `row05_onset.py` (helpers `s1_family.py`, `pi_family.py`, `series_first_look.py`, `pi_n_torus.py`, `fold_survivors.py`) | `s954_onset_converse.py` |
| Row 6, Remark 5.6 — the kite `(119,45,45,45)π/127`: cylinders and `4` components with no periodic orbit (its parent's class from the recomputed catalogue) | `row06_kites.py`, `noncp_catalogue.py` | `s929_kite_noncp.py`, `s626_noncp_catalogue.py` |
| Row 7, Remark 6.9 — the `78` trapezoid angle vectors, `32` acyclic; (H1), (H3) for the five with `a₀ ≥ 2` (`3102` wall families for `(3,4,9,10)/13`) | `row07_census.py`, `row07_five.py` | `s932_transfer_census.py`, `s932_five_acyclic.py` |
| Row 8, Remark 6.10(a) — `a₀ = 1`, `N ≤ 13`: two wall families meet only when one is the reverse of the other | `row08_walls.py` | `s931_twist_walls.py` |
| Row 9, Remark 6.10(b) — the isosceles controls `(1,1,N−1,N−1)/N` | `row09_isosceles.py` | `s932_iso_test.py` |
| Row 10, Problem 3 — `(2,7,8,13)π/15`: free cylinders at the two shapes found by bisecting the change set | `row10_free_scan.py` | `s930_free_scan.py` (run tag `d`) |
| Row 11, Problem 1 — five trapezoid families with cyclic transfer graphs: the capped fraction falls like `1/L` | `row11_twist_survey.py` (helper `twist_walk.py`) | `s931_twist_survey.py` (`s931_twist_walk.py`) |
| Row 12, Problem 4 — `S₂(m)`, `m = 2, 3`: components with no periodic orbit exactly for `N ≥ 16m − 1`, odd `N ≤ 51` | `row12_apex_census.py` | `s946_apex_census.py` |
| Figures (`fig2`, `fig3` — `figures.py 2 3`, `fig_ear`, `fig_thmA`, `fig_cut`, `fig_omega`, `fig_slots`, `fig_transfer`, `fig_visits`) | `figures.py`, `fig_ear.py`, `fig_schematics.py`, `fig_slots.py`, `fig_transfer.py`, `fig_visits.py` | `s956_figures.py`, `s1076_fig_ear.py`, `s1077_fig_schematics.py`, `s1078_fig_{slots,transfer,visits}.py` |

Engines: `flow_decomp.py`, `flow_poly.py`, `poly_exact.py`, `numfield.py` (research `engine/`, same names). Other helpers keep
their research names without the `sNNN_` prefix.

⚠ **Scope.** Rows 2, 3 (area test), 10 and 11 are high-precision or floating-point measurements, as the paper labels them. Not
scripted here: row 5's analysis of the swapped pairs (the chord run at `182` rows, the six exceptions, the pair above the edge),
row 12 at `m = 4` and the genus of its components. The scripts of the earlier version (Theorem 5.4's certificates, the tori
of `Π_N`, the kite census, the fold obstruction) are in releases v1.3–v1.6; that material is not in this version of the paper.

## The irrational-angle papers (`irrational_beams/`)

Up to release v1.7 this directory served one paper, *Finite perpendicular-beam partitions at irrational angles*. That paper is now
two, which share the directory: the **Theorem A note** and the **correspondence paper** (hexagon:2612.01796); since v1.11 a third paper
of the series, the **gluing note** (hexagon:2612.02045), shares it too, with its own runner `run_glue.py`. One table per paper below.
The scripts are the research keepers, copied (README), except the ones marked *new*; `run_all.py` runs them in order and checks each
record against the papers' figures. The Theorem A note's and the correspondence paper's theorems are proved by hand (the gluing note's: all but one symbolic simplification, Corollary 5.2); the scripts marked *check* verify steps of hand proofs
and are not part of them. Statement numbers are those of the versions current at v1.10 (the Theorem A note's are unchanged since
v1.8). Releases v1.6 and v1.7 cite the earlier paper's numbering (releases up to v1.5 an earlier version still, in which the census
was §5): its Lemma 4.1, Proposition 4.3 and the census §9 are the note's Lemma 4.2, Proposition 4.6 and §5; its Theorem 6.2,
Proposition 6.3, Remark 6.4, Example 6.6, §9 *Near finite points of the limit*, Appendices B (*Effective thresholds*) and C and
Figure 2 are the correspondence paper's Theorem 4.4, Proposition 4.5, Remark 4.6, Example 4.9, §7, Appendices A and B and Figure 4
(v1.8 and v1.9 cite them as Theorem 4.2, Proposition 4.3, Remark 4.4, Example 4.6 and Figure 1, under the working title *Finite
perpendicular-beam partitions in large panels and the finite points of the limit map*). **Removed in v1.8**, because neither paper
uses them: `firr_J_even.py`, `firr_J_odd.py` (the computer-assisted proof of the former Lemma 4.1; Lemma 4.2 is now proved by hand)
and `st_count.py` (checks of the former proof of Theorem A(ST), replaced by the unimodality proof of Lemma 4.4); they remain in
releases up to v1.7. **Removed in v1.10:** nothing (every script is in the import closure of the scripts `run_all.py` runs).
**Removed in v1.11:** nothing (every script is in the import closure of the scripts `run_all.py` and `run_glue.py` run).

### The Theorem A note

*Irrational right triangles with finitely many perpendicular beams* (Hexagon, hexagon:2612.00961). The census and the other numerical statements
(§5, Remark 4.5(b), §6) are computations, and no proof uses them.

| Statement | Script | Research name |
|---|---|---|
| §5 and Appendix B, the census certificates — the `804` census points with `n(α) ≤ 6` re-certified from scratch (`802` certified; the seven rational points `x = 2/5, 2/3, 4/5, 2/7, 4/7, 6/7, 8/15`; `x = 0.2446654957, 0.6729409541` uncertified in the root isolation), every irrational point a unit, every count even | `census_exact.py` (*new*) over `census_sweep.exact_row` → `exact_partition.run_poly`; input `data/census_record.json`; the exact record `data/census_exact_all.json` (written by `--full`) | drivers `s978/exact_n4.py`, `s979/exact_n6.py`, `s979/retry_failed.py`; `s977_connection_census.py`, `s973_exact_partition.py` |
| §5, the sweep (`--sweep` only) — the grid `x ∈ [0.1, 0.9]`, step `2.5·10⁻⁵`, `5000` reflections, candidate `A`–`O` coincidences and the floating-point finiteness retest | `census_sweep.py sweep`, `census_retest.py` | `s977_connection_census.py`, `s977/retest.py` |
| Table 2, §5 *Where they lie*, §1 — the `794` certified irrational angles, each once, by panel, `n(α)` and half-panel (totals `5, 145, 39, 427, 178`); `349` in panel `1`, `180` of them in `(π/4, π/3)`, `37` with `G > ½` in panel `2`, `386` outside `G < ½` of the panels `m ≥ 2`; `G > ½` only in panels `1`, `2`; minimal polynomials of degrees `2` to `33`; `189` with `n ≤ 4` | `census_by_panel.py` over `data/census_exact_all.json` | `s1081_census_by_panel.py` |
| §5 — of the `44` members of Theorem A and Proposition 4.6 with `n(α) ≤ 6` in the census range, the census finds `36` (`13` of (F) with `J = 2, 3`, `5` with `J = 1`, `12` of (ST), `6` of (W); the other `758` angles have other shapes) and misses eight, which it names | `census_members.py` | `s1084_census_members.py` |
| §5, last paragraph — of the `192` certified angles with `n ≤ 4`, `6` have one fan, `184` a fan `(m, m)` and one palindromic fan, `2` a second fan of width `< 0.004` resolved only in part (floating point) | `shapes.py` | `s979/classify_n4.py` (counts rows; see its docstring) |
| §5, the second search; §1; Open problem 3 — the roots of `h_v = ½`, `h_v + h_w ∈ {0, 1}`, `h_v − h_w ∈ {0, ±1}` among the images `R_k` (`1 ≤ k ≤ 20`) and `A_{2k+1}` (`0 ≤ k ≤ 20`), traced in floating point; its four finite partitions with `G > ½` in panels `≥ 3`, certified exactly: panel `3` (`n = 16, 18`; `G = 0.8035, 0.8150`), panel `5` (`n = 12`; `0.7896`), panel `10` (`n = 32`; `0.7480`), at units | `second_search.py` (*new*, a thin driver) over `op_checks.py` mode B; inputs the searches' records (float-finite rows) and their exact certificates; the searches themselves (`--sweep`): `coincidence_census.py 20 2`, `census_ext.py 20 2`, `exact_partition.py census` | `s1084_op_checks.py` (B); `s973_coincidence_census.py`, `s976_census_ext.py`, `s973_exact_partition.py` (census mode, hardened) |
| Table 1 — the nine family members: `α/π` (eight digits, truncated), the minimal polynomial of `σ` (degree `12` at (F) `(4, 3)`), the inner fan ends; cross-checked against the census record | `examples_table.py` | `s1082_examples_table.py` |
| Remark 4.5(b) — the `18` roots of (ST) inside the window with `m < j ≤ 12` (among them `(j, m) = (5, 2), (7, 3), (9, 4)`): a floating-point trace leaves unresolved pieces of total width below `5·10⁻⁶`; control: the root at `m = j + 1` certified exactly, `n = 2j` | `op_checks.py A 12` | `s1084_op_checks.py` (A) |
| Open problem 1, *One gluing* — at every tested certified partition exactly one fan has an `A`-graze and an `O`-graze at its ends, and every condition that does not hold identically sits at an end of that fan and is one polynomial up to sign; the tested set: the census, the research list of named points (`data/two_legs.json`), the two points of the second search added last; up to `32` beams | `one_gluing.py` (default `census 0 20`, a sample; `--full`: `census`, `named`), `gluing_check.py` (*new*, a thin driver: the sample and the two points against the research records `data/one_gluing_*_record.*`, and the tally) | `s1083_one_gluing.py`; tally `data/scratch/s1083/gluing_tally.py`; the two points `data/scratch/s1084/gluing_*.json` |
| Open problem 2, *Which units are finite?* — the `1371` irrational angles at which `σ` is a unit with minimal polynomial of degree `≤ 3` and coefficients `\|c\| ≤ 6` (`0.05 < σ < 3.95`): a floating-point trace finds `n(α) < ∞` at `12`, all certified exactly, and leaves unresolved pieces at the other `1359` (`1187` capped at `ε = 10⁻⁶`, `172` at `10⁻⁹`) | `unit_certify.py` (*new*, a thin driver: the record's counts, and the `12` certified exactly here); the census itself (`--sweep`): `unit_census.py 3 6 2`, record `data/s976_unit_census_D3_H6.json` | `s976_unit_census.py`; the certificates `data/scratch/s976/unit_classify.py` → `data/s976_unit_census_D3_H6_certified.json` (compared) |
| Open problem 4 — with `(m − 2)^{2ℓ}` in place of `(m − 2)⁴`, the gluing equation has a root in the window at every `m = 3, …, 200`, `3 ≤ ℓ ≤ 6`, and there `B < 1` | `wf_L.py` | `data/scratch/s1056/r13_wf_L.py` |
| *Check* — Lemma 4.2 (hand proof): the closed forms, `Ψ(π − X) = Ψ(X)`, the bound `q ≥ 2m(J + 1) + 1` and that it is attained, the signs of `Ψ` below `π/(2m(J + 1))` in interval arithmetic; control: the weaker bound `q ≥ 2mJ + 2` leaves a sign change at every even `J` | `firr_hand.py` | `s1082_firr_hand.py` |
| *Check* — Lemma 4.4 and the proof of Theorem A(ST): the identities of (a)–(c), and at `1060` window roots (`j ≤ 40`, `j + 1 ≤ m ≤ 2j + 6`) the fall-then-rise of `η` (d) and every fan constraint at both ends of its interval; no root at `m = j` | `st_unimodal.py` | `s1083_st_unimodal.py` |
| *Check* — Proposition 4.6 at `m = 3`, Appendix A: the polynomial identities in `σ` and the rational values on `3.16 < σ < 3.17` | `prop_w_m3.py` (*new*) | — |
| Figures 1–5 (`fig1.pdf`: the polygon `P` with the one-hit frame; `fig_tiling.pdf`; `fig_zigzag.pdf`; `fig_eta.pdf`; `fig_staircase.pdf`) | `fig1_frame.py`, `fig_tiling.py`, `fig_zigzag.py`, `fig_eta.py`, `fig_staircase.py` (with `figures.py`'s drawing functions) | `s1082_fig1_frame.py`, `s1081_fig_tiling.py`, `s1081_fig_zigzag.py`, `s1084_fig_eta.py`, `s1082_fig_staircase.py` |

Helpers, imported by the scripts above: `beam_families.py` (`s959_beam_families.py`, the floating-point beam tracer, which
proposes), `launch_side.py` (`s960_launch_side.py`), `coincidence_census.py` (`s973_coincidence_census.py`, the retest and the
first half of the second search), `fan_identity.py` (`s977_fan_identity.py`, exact height polynomials of a word), `fan_trace.py`
(`s979/ftrace.py`, the floating-point fan scan in the polygon `P`), `exact_partition.py` (`s973_exact_partition.py`, the exact
certificate).

⚠ **Scope.** The census is a measurement: the sweep proposes in floating point, and the note says it is neither complete nor
saturated at `n = 6`. What is certified is each listed point, exactly. The same holds for the second search. Remark 4.5(b)'s
traces are floating point; *one gluing* tests the identity of height functions at three random points modulo a prime; `wf_L.py`
counts sign changes on a grid. Not scripted here: Remark 4.3's numerics (`Ψ` takes both signs at the points `2π/q` for `m, J ≤ 24`;
for even `J` a zero less than `9%` above `π/(2m(J + 1))`) — no research keeper checks them; and the formal limit `B → 3/(ℓ + 1)`
of Open problem 4.

### The correspondence paper (hexagon:2612.01796)

*Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams* (title since
v1.10; the working title was *Finite perpendicular-beam partitions in large panels and the finite points of the limit map*). Its
theorems are proved by hand; the computations (Appendix A, *Computations*) are not part of the proofs. Its Appendix A cites this
directory at release v1.10 (doi:10.5281/zenodo.25165753); drafts before v1.10 cited v1.6, whose manifest uses the earlier
paper's numbering (see above).

| Statement | Script | Research name |
|---|---|---|
| Theorem 4.4 at small denominators (Appendix A); the sentence after Remark 4.8 — at the twelve finite points of `T_G` with denominator `≤ 24` (`5/24`, `3/16`, `1/16`, `7/24`, (F) `J = 1, 2, 3`, (ST) `j = 2, …, 6`) the limit calculus in exact rational arithmetic: the cells tile `(0, 1)`, every constraint at both ends of every cell ((H1)–(H3), strict (H5)), `γ′(e*)` ((H4)); at `3/16`, `1/16` three tight constraints at each end of the gluing cell, the designated pair (`O`-graze, `A`-graze at hit `10`, resp. `14`; `γ′(e*) = −24`, `−40`), the third constraint slack at order `α²` (`73/512`, `23/512`); `e₂` symbolic and nonzero at all twelve; Example 4.9 (`e₂ = 45/128` at `3/8`, `κ = 0.434…`); the `κ` of §7 (`−0.0596`, `−0.218`, `0.152`, `0.0428`); controls (no limit tiling at any `e`) | `lift_check.py`, `lift_twelve.py` (*new*, the checks against the printed figures, and `γ′` at `3/16`, `1/16`) | `s979_lift.py` |
| §7, near finite points of the limit — `q ≤ 60`: `37` in-range finite points of `T_G`, the five not in range in `(1/4, 1/2)`; of the in-range degenerate ones three with two doubly tight cells, two with four tight constraints at each end of one cell; the upper strip of scale `1`, `q ≤ 240`: nine finite points staying at the scale, five non-degenerate with `κ ≠ 0` | `limit_census.py 60`, `limit_points.py` (*new*, a thin driver) | `s979_limit_census.py`; the upper-strip list from `data/scratch/s1004/step2/lift_strips.py` (room normal form; decided here by the exact splitting) |
| Table 2 and §7 — the `42` finite points with `q ≤ 60` (`37` in range ⊕ `5` with steps `m + 1`): `ℓ_max`, status (`L`, `L5`, `L⁺`, `F`, `G`, `D⁺`), `e₂` to four significant figures, the result proving non-degeneracy (`4.10`, `5.3`, `5.2`); `34` non-degenerate, `26` of them by Corollaries 4.10, 5.3 and Theorem 5.2 (`5 + 14 + 7`), the other eight (`1/16`, `3/16`, `5/24`, `13/60` and the four with steps `m + 1`) by exact computation; eight degenerate, all below `1/4` except `13/32`; the generated table is compared with the printed one row for row | `table_q60.py` → `data/tab_q60.tex` | `s1105_table_q60.py` |
| §7 — `e₂` exactly at the `28` strict non-degenerate in-range points with `q ≤ 60` (nonzero at `27`; `29/60` = (ST) `j = 15`, where Corollary 5.3 gives it); with Appendix A's `3/16`, `1/16` and the four `L⁺` points, "no finite point with `e₂ = 0` is known … at these `34` points"; control: the ten values with `q ≤ 24` equal `lift_check.py`'s | `e2_census.py` | `s1103_e2_census.py` |
| §7 — the five points with steps `m + 1`: `15/52`, `19/56`, `19/52`, `19/44` non-degenerate with `e₂ ≠ 0` and finite with their fans at the gluing root (floating point, `m = 24`), `13/32` degenerate; control `3/40` | `overstep_lift.py` | `s1104_overstep_lift.py` |
| §7 — at `13/32` an `A`-graze and two `O`-grazes tight at each end of the gluing cell; with the (H3) pair the third constraint's `α²`-coefficient is `−19769/10240`, so (H5) fails; control: `3/16`, `1/16` (Appendix A's `73/512`, `23/512`, doubled in the cleared form of an `A`-graze) | `h5_check.py`, `limcalc.py` | audit code `data/scratch/s1104/audit/h5_check.py`, `limcalc.py` |
| §6, the sets `F_L` for `L ≤ 20` (and the abstract's `L ≤ 17`) — the exact atlas of `T_G` scanned at every vertex abscissa: `F_2, …, F_20` as printed; the corners enter at `L = 2J`, the (ST) limits at `L = 4j − 2`; every point of `F_20` except `5/28` (cells with `2`, `14`, `18` hits) non-degenerate with `e₂ ≠ 0`; steps of size `m + 1` at `13/64`, `19/56`, `27/76`; controls: every known point with `≤ 20` hits found with its hit count, none above `1/2`, `4 ∣ q` | `FL_list.py 20` (over `tg_atlas.py`) | `s1105_FL_list.py`; `engine/tg_atlas.py` |
| Remark 7.1 and Figure 3(b), the gap at `5/28` — first-order gap `6705/5488 α²`, least at `(e − e*)/α² = −29325/76832`; the exact gap at the best angle for `m ≤ 40` decreasing to the first-order limit; the limit itinerary next to the middle cell never closes (period `4` from hit `13`) | `gap_5_28.py` | `s1104_gap_5_28.py` |
| §7, *On the class* — at the `307` points of the class with `q ≤ 1200`, `0 ≤ K ≤ 5`, every step of the proof of Theorem 5.2 (`19` checks), `e₂` in closed form (equal to the symbolic one at `q ≤ 110`), negative at `13`, all on the row `ξ = [5; 1, a, 2]`; the kink by exact second differences; controls (c1)–(c3); at `K = −1` the `190` class points with `q ≤ 300` (second differences, `e₂ ≠ 0`); §5's `e₂ = 45/128` at `ϑ* = 1/2` and `−12473/279936` at `ϑ* = 17/18` | `strip_lift.py` (`--full`; the default run checks its record `data/strip_lift.json`; input `data/lift_strips.json`, over `panels.py`, `below_sixth.py`, `two_room.py`), `strip_lift_km1.py` | `s1005_strip_lift.py` (input `data/scratch/s1004/step2/lift_strips.json`; helpers `s1004b_panels.py`, `s1004_below_sixth.py`, `s990_two_room.py`); `data/scratch/s1007/km1_lift.py` |
| Proposition 4.5, Remark 4.6 (Appendix A, *Effective thresholds*; Appendix B, the proof) — `M_eff` at the `59` non-degenerate points (ten of the twelve, `25` points of `(1/6, 1/4)`, `24` class points at `K = −1, …, 2`): the cleared constraints as exact combinations of `1`, `W_x`, `C_x`; (a)–(d) in rational arithmetic (condition (d), the hits before the last non-perpendicular, since v1.10; it changes no `M_eff`), `r ∈ {1/2, …, 1/64}` capped at `min(e*, 2 − e*)/2`; the assertion that the constraints omitted in (c) are exactly those named; the control (remainder bounds against the exact values at `50` digits in the panels `M_eff, M_eff + 4, …, M_eff + 40` and `m = 1000`; none exceeded); `M_eff / threshold` from `1.65` to `7.53`; `M_eff = 5` at `3/8` | `effective_M.py` (`--full`; record `data/effective_M_record.json`), `effective_M_sample.py` (*new*, the default run's sample of `19`) | `s1012_effective_M.py` |
| Remark 4.6, the numerical threshold (not part of any proof) — the least panel from which the partition at the true gluing root is finite with fans `Σ` (families: every `m ≤ 400` and `600`, …, `10⁴`; census: `m ≤ 150` and `300`, `1000`, `3000`); on the class it is `1 − min δ` at all `24` (also §8, Open problem 1); the second-order prediction within one panel at the `49` census points (`47` exact) | `lift_threshold.py` (families), `threshold_predict.py`; the census points' thresholds from the research record `data/lift_threshold_census.json` | `s1012_lift_threshold.py`, `s1012_lift_predict.py` |
| Figure 1 (the polygon `P`; `fig_P.pdf` in the paper, the Theorem A note's `fig1.pdf`) | `fig1_frame.py` | `s1082_fig1_frame.py` |
| Figure 2 (the dictionary on one trajectory; `fig_dictionary.pdf`) — steps `m, m − 1, m − 2, m − 2, m − 1, m`, closing at hit `6` | `fig_dictionary.py` | `s1103_fig_dictionary.py` |
| Figure 3 (`fig_kink.pdf`) — (a) six cells at `e* = 9/46`, the gluing cell from `9/23`; (b) `5/28` at `m = 12`, least gap `≈ 0.023` (control against `gap_5_28.py`) | `fig_kink.py` | `s1112_fig_kink.py` |
| Figure 4 (Example 4.9; `fig3.pdf`) | `figures.py` | `s987_beam2_figures.py` (its Figure 3) |
| Figure 5 (the four-beam family; `fig_fourbeam.pdf`) — lower-fan width `≈ 0.81/m²`, `(G(m) − 1/4)m² ≈ 0.43` | `fig_fourbeam.py` | `s1105_fig_fourbeam.py` |
| Figure 6 (the parameter line; `fig_paramline.pdf`) — the class with `q ≤ 120`, the `37` in-range points, `30` non-degenerate | `fig_paramline.py` | `s1103_fig_paramline.py` |

Helpers: `lift_shapes.py` (`s990_lift_check.py`, the cells of `T_G` at a rational `G`), `fancalc.py` (`s979_fancalc.py`, the fan
interval of a step list at an angle), `tg_atlas.py` (`engine/tg_atlas.py`, the exact atlas; also in `tg_limit_map/`), `panels.py`,
`below_sixth.py`, `two_room.py` (`s1004b_panels.py`, `s1004_below_sixth.py`, `s990_two_room.py`: the room normal form `nf_walk`
that `strip_lift.py` uses), `limcalc.py` (the audit's own limit calculus, for `h5_check.py`), and `fan_trace.py` (the floating-point
fan scan, shared with the note).

⚠ **Scope.** The numerical threshold of Remark 4.6 is a 40-digit check at finitely many panels, not part of any proof; the
census-mode thresholds (`49` points) are shipped as the research record and not recomputed here (`lift_threshold.py census` needs
research inputs not in the deposit). `overstep_lift.py`'s panel traces are floating point. Not scripted here: the panels in which
the four census families of §7 and the points `7/32`, `3/40` and the five `G` points were traced in floating point (the `F` / `G`
columns of Table 2 are the research verdicts, [NCYL-752], [NCYL-779]), and the measured `(G − G*)m²` values §7 compares `κ` with;
Open problem 2's `250` fans. The `%` comments' checks of Lemmas 2.2 and 3.5 (random words; `probes/s1113_perp_retrace.py`) print no
figure in the paper and are not in the deposit.

### The gluing note (hexagon:2612.02045)

*Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix products* (since v1.11). Its Appendix A cites this directory at release v1.11 (doi:10.5281/zenodo.25193866). Its theorems are proved by hand;
the computations (Appendix A, *Computations*) are not part of the proofs, except the symbolic simplification in the proof of
Corollary 5.2, which `glue_oneblock.py` reproduces. `run_glue.py` (*new*) runs the scripts below in order and checks every printed
figure, each control of Appendix A firing; `run_all.py` does not run them. Exact (Fractions, sympy) unless marked floating point.
Statement numbers are those of the note's version current at v1.11.

| Statement | Script | Research name |
|---|---|---|
| Lemma 3.3 against a direct simulation of the limit calculus (`169` launches at `7` values of `G`); Lemmas 3.1, 3.4, 3.5 on `400` starts each at two rational `z` (Lemma 3.4: random rational `θ ∈ (0, 1/3)`, both sides of `1/4`, `257` non-rung and `143` rung; the counters print `800`, `514` = `2 × 257`, `800` (start, `z`) pairs); Propositions 3.6 and 3.7 symbolically; controls: the flip with `I₋` in place of `I₊`, the Ralston step without the term `κ′` | `glue_proof.py` | `s1107_glue_proof.py` |
| Theorem 1, the word (1.5) against the alternating sum of the cells' pairs at every class point of scale `−1` with `Q ≤ 60` (`139` points), exactly at three rational `z`; control: the word without the shift `Z^m`; the roots of (1.6) against the zeros of the gluing gap `γ` at `α = 0.02`, `0.05` (floating point; max difference `3.1·10⁻¹¹`) | `glue_product.py 60` (over `gluing_profile.py`) | `s1106_gluing_product.py` (helper `s1106_gluing_profile.py`) |
| Theorem 4.2 at every class point of scales `0, 1, 2` with digit sum `≤ 15` (`357` points): the closed form against the direct alternating sum, every `k₁` and the number of cells; `Φ_K` symbolically; the per-cell formula at random launches; controls: without `Φ_K`, without `s_A`; the gluing roots in floating point | `glue_k.py 15` | `s1107_glue_k.py` |
| Remark 2.4 (the corners `J ≤ 7`: `V_J` in closed form, the identity with Theorem A(F) at random `(α, m)`, 40 digits) and Example 3.9 (the (ST) identity symbolically for every `j`, `m`; at random `(α, m)`, `j ≤ 8`); also the research census of the `154` finite points with `q ≤ 128` (not printed in the note; the run reports it) | `glue_census.py` (input `data/finite_atlas_Q128.json`, over `finite_atlas.py`) | `s1110_glue_census.py` (input `data/s1021_finite_atlas_Q128.json`) |
| Corollary 5.1 against the itinerary-sum `e₂` of the correspondence paper at every class point of scale `−1` with `Q ≤ 40` (`79`) and of scales `0, 1` with digit sum `≤ 13` (`124`); control: `Λ(x)` replaced by `x³/3`; Remark 3.8 symbolically, with its control | `glue_e2.py` | `s1115_glue_e2.py` |
| Corollary 5.2 symbolically in `c` and `m₁` (the symbolic simplification of its proof), against the itinerary sum at `16` points; the sign criterion at every `c ≤ 40`, `m₁ < 4c³ + 50`; `f(13) = 702`, `f(17) = −24946`; control: `BX*` frozen at `z = 1`; Remark 6.3 on every word with `n ≤ 2`, `c_{2i−1} ≤ 3`, `m_i ≤ 2` | `glue_oneblock.py` | `s1116_glue_oneblock.py` |
| Example 1.1 (`V = fZf(0) = (−2z(z + 2), z² + 4z + 1)` at `5/6`, `e → 7/12`) and the sentence after Corollary 5.1 (`Σ v_kl k = V₁(1) = 6`, `e₂ = 1279/10368` at `5/6`; the row `1/j` returns `(4j² − 1)(2j² + 1)/(48j³)`, `j ≤ 8`) | `run_glue.py` (*new*; recomputed in the runner from `glue_product.py`, `glue_e2.py`, `e2_digit_poly.py`) | — |
| Remark 6.1 (the group): `B⁻¹Z` parabolic, the Möbius actions and fixed points of `B` and `Z`, exact; the triangle `(0, p, 1)` with angles `(α, α, 0)` (floating point); control: a rotation about the wrong centre is not parabolic | `glue_bz_geometry.py` | `s1107_bz_geometry.py` |
| Figure 1 (`fig_tiling.pdf` in the note; `figs/glue_tiling.pdf`) — Lemma 2.3 at `ϑ* = 1/4`, `G* = 7/16`, at `e*` and `e* + 0.004`; asserted: the ends meet at `e*`, the drawn gap is `\|T\|` from the word | `glue_fig_tiling.py` | `s1115_fig_tiling.py` |
| Figure 2 (TikZ, no code) | — | — |
| Figure 3 (`fig_copy.pdf` in the note; `figs/glue_copy.pdf`) — `ϑ* = 13/16`, the rung and the copy of the leg of `ϑ″ = 1/3` under `s = ζs″`, `ζ = 3/16`, pairs times `BZ`; control: without `Z^{m₁}` | `glue_fig_copy.py` | `s1116_fig_block.py` |

Helpers (new in v1.11): `e2_digit_poly.py` (`s1106_e2_digit_poly.py`: `G_of`, and `e2_at`, the itinerary-sum `e₂` over
`strip_lift.e2_closed`), `gluing_profile.py` (`s1106_gluing_profile.py`: the gluing cell's word and the gap `γ`), `tower_lift.py`
(`s984_tower_lift.py`: `in_class`, `from_cf`), `selfsim_towers.py` (`s980_selfsim_towers.py`: `cf`) and `finite_atlas.py`
(`s1021_finite_atlas.py`: `cells_at`) — the last two are also in `tg_limit_map/`, copied because a script cannot import across
directories. Shared with the correspondence paper: `lift_check.py`, `lift_shapes.py`, `limit_census.py`, `strip_lift.py`,
`panels.py`, `below_sixth.py`, `two_room.py` (unchanged).

⚠ **Scope.** The floating-point root comparisons (Theorem 1, Theorem 4.2) agree to `3.1·10⁻¹¹`, resp. `9.5·10⁻¹⁴`,
within the note's "within `4·10⁻¹¹`", which the check enforces. `glue_census.py`'s parts (A), (C), (D) (door rows, the
room-1 closed forms, the over-step points) are research checks the note does not print; the run reports them and checks only
part (A)'s class-point count.

## The beam note (`beam_note/`)

*Infinitely many perpendicular beams in right triangles at all but countably many irrational angles.* The scripts are the research keepers, copied (README); `run_all.py` runs them in order and checks each record against the
figures the note prints. The note's theorem is proved by hand; these scripts support its computer-assisted statements.

| Statement | Script | Research name |
|---|---|---|
| Proposition A.1 — at the two angles, the exact certificates: every beam's word and exact end points in `ℚ(σ)`, the intervals tiling `[0, 1]` exactly (`8` and `10` beams) | `cert_lemma12.py` over `exact_partition.py`; input `data/lemma12_angles.json` → `data/certificates_lemma12.txt` | `s975_cert_export.py`, `s973_exact_partition.py` |
| Appendix A — the list of end points and words, generated from the certificates; re-checks the exact chain, the fan pairing `b_(2k−1) = (b_(2k−2) + b_(2k))/2`, the printed decimals, and every word by a 50-digit trace from its beam's midpoint | `appendix_codes.py` → `data/appendix_codes.tex` | `s1011_beam_codes_tex.py` |
| Remark 5.3 — the non-perpendicular cylinder of period `944` at `cos 2α = (1 − √7)/4` (heights `0.1007262`–`0.1017763`, angle `0.848062`), the adjacent perpendicular cylinder of period `7338` (heights `0.0982543`–`0.1007262`), both certified exactly, and their common boundary line | `c944_boundary.py` (with `lib/mirror.py`, `mirror_A/tro05_record.json`) → `data/c944_boundary.json`; words as text in `data/certificates_c944.txt` | `s963_c944_boundary.py` |

Helpers, imported by the scripts above: `exact_partition.py` (`s973_exact_partition.py`), `beam_families.py` (`s959_beam_families.py`, the
floating-point tracer, which proposes the words), `launch_side.py` (`s960_launch_side.py`) — the same files as in `irrational_beams/`.

⚠ **Scope.** Remark 5.3's 60-digit traces of the leaves across the boundary at the two angles of Proposition A.1 are numerical
observations in the note and are not in this directory.

## The panel papers (`beam_panels/`, since v1.13)

Two papers on the finite panels `π/(2m + 2) < α < π/(2m + 1)` share this directory: **CNT** *Perpendicular beams in right triangles:
for all but countably many acute angles between `π/(2m + 2)` and `π/(2m + 1)`, exactly `m` beams stay in the first pair of levels*
(Hexagon, hexagon:2612.07487) and **TGT** *Perpendicular beams in right triangles: above `G = ¼`, every staying cell of the limit map has a
closed-form region in each panel, non-empty exactly from a threshold panel on* (Hexagon, hexagon:2612.07489). Their proofs use no computation;
this directory draws their figures and reproduces their measurements. The scripts are the research keepers, copied under their
**research names** (the TGT scripts import each other by name), each with a `[Deposit]` paragraph and `import _setup` (this
directory on the path, outputs to `data/` and `figs/` here); the figure scripts write `figs/fig_*.pdf`, the file names of the
papers' sources. Statement numbers are those of the versions current at v1.13.

### CNT: exactly `m` beams stay in the first pair

`run_count.py` (*new*) runs the nine scripts below and checks each output against the paper: **ALL OK, about 2.5 minutes** on one
core (`s1173_countexc_recheck.py` 131 s, the rest ≤ 8 s each). Arithmetic: `mpmath` at 40 digits (two numbers equal within
`10⁻²⁵`), `sympy` for the exact certificate and the identity; the lower-half scan and the top check are floating point. Figures 1–5
reproduce the paper's PDFs byte for byte except `/CreationDate`.

| Statement | Script |
|---|---|
| Remark 4.8 and Section 6 item 1 — at `cos 2α = y_k`, `k = 1..12` (`m = 4`), both counts (backward cut orbits under `F`; runs of equal window sequences among `2000` launches) give `2` cells; the invariant set has period `6k + 2` and between `14%` and `16%` of `L × {O}`; control: at `(m, e) = (1, 1.41), (2, 1.6), (4, 1.4), (4, 1.6), (3, 1.37), (5, 1.21), (6, 1.83)` both counts give `m` and nothing is trapped. Also the library (`System`: the map `F` of Lemma 4.1, the cut count, the trapped set) of every other CNT script | `s1171_countexc.py 12` |
| Section 6 item 1, the exact certificate — `Q_k` irreducible over `ℚ`, `k ≤ 12`; every distance to a window end along the cut orbits reduces modulo `Q_k` to a non-zero polynomial (smallest `0.0101`), the orbits of `u_1` and `u_3` end on each other after `6k + 1` steps (difference `≡ 0`), the periodic displacement after `6k + 2` steps `≡ 0`, no step the return | `s1171_countexc_exact.py` |
| Table 1 and Section 6 item 2 — the four cells at `(m, e) = (4, 1.1)`: exact right ends (integer combinations of `u_0..u_4`), widths, reflections `4, 8, 10, 6`, labels | `s1171_cells_table.py` |
| Remark 4.8 and Section 6 items 3–4 — the sharpness scan: `275`, `132`, `74` distinct values of `cos 2α` (`m = 3, 4, 5`), drops at `3`, `2`, `0`; capped cut orbits continued from their state to `5·10⁵` (the two at `m = 5` reach `I` after `55 141` and `69 325` steps); per drop how each cut orbit ends and the trapped set (grid `1000`, `3000` steps; re-checked on a grid of `101` at `5·10⁴`); the `y_k` words `(O_1E_2O_1E_1O_0E_1)^k`, its reversal`^k`, `(E_1O_0E_1O_1E_2O_1)^kE_2O_1` up to rotation, block displacement `d`; `kd + u_1 − u_3 = −2(y + 1)(cubic)` symbolically; controls: `(4, 1.4)` (no collision, nothing trapped), the identity with a changed constant term | `s1173_countexc_recheck.py` |
| Section 1 (the lower half, measured) and Section 6 item 5 — `m = 2..8`, `e = 0.05..0.95`: grids `4000` and `16 000` agree at `69` of `70` points, the last (`m = 8`, `e = 0.65`) confirmed at `64 000`; between `2` and `m + 1` cells, exactly one leaking; at `m = 8`: `2` for `e < ½`, then `3, 8, 3, 4, 7` | `s1172_lowhalf_scan.py` |
| Lemma 5.2 (numerical check) and Section 6 item 6 — the common top on `18 240` generated systems, `0` failures; control: random gates, tops differ on `1137` of the `1138` kept (`1140` drawn) | `s1171_top_check.py` |
| Figure 1 (`fig_unfold.pdf`, also TGT's) — the unfolding and the windows of Section 2; Lemma 2.1 on `20 000` random hits; control: shifted windows fail | `s1169_fig_unfold.py` |
| Figure 2 (`fig_partitions.pdf`) — the two partitions of `L` at pair `0` and the four cells at `(4, 1.1)`; boundaries = Table 1's ends | `s1171_fig_partitions.py` |
| Figures 3–5 (`fig_chains.pdf`, `fig_beams.pdf`, `fig_exception.pdf`) — the backward cut chains; the four beams in `T` (hits on `L_1` = Table 1); the exception at `y_1` (four trapped pieces per stage, `u_1` runs into `u_3` after six steps) | `s1172_figs.py` |

Research history of items 3–5 (not needed to run them): the scan first ran as `s1171_lowdeg_scan.py` without de-duplication by
value, and the drops were classified by `s1172_countexc_classify.py` with two scratch re-checks; `s1173_countexc_recheck.py` replaces
all three. Its re-check grid is `101`, not `100`: at `(4 + 2√6)/11` the 100-point midpoint grid is resonant (every point "trapped" at
any cap, against `0.67` on grids of `101`, `300`, `500`, `1000`). `s1172_lowhalf_scan.py`'s `64 000` confirmation is part of the script
since v1.13 (it ran by hand before).

### TGT: closed-form regions of the staying cells in each panel

`run_tgt.py` (*new*) runs the 24 scripts below and checks each output against the paper (58 check lines): **ALL OK, about 14
minutes** on one core with the three long scripts read off their shipped records (check lines marked *record*); `run_tgt.py --full`
re-runs those too (about 1 h 40 min more). Floating point (double, closed forms and the billiard propagation, which cross-check each
other to `10⁻⁸`) except where marked. Figures 1–7 reproduce the paper's PDFs byte for byte except `/CreationDate`. Library modules
(29, research names, `numba` in several): the billiard propagation and its fans (`s659_*`, `s666_bridge`, `s676_n1`), the limit
calculus and lift (`s979_*`, `s990_*`, `s1004*`, `s1005_strip_lift`, `s1012_lift_threshold`), the word regions, trees and pair
systems (`s1125_*`–`s1141_lift_margins`, `s1140_partner_thresh`) and `tg_atlas` (the same file as in `tg_limit_map/`).

| Statement | Script |
|---|---|
| Figure 1 (`fig_unfold.pdf`, CNT's Figure 1) | `s1169_fig_unfold.py` |
| Figure 2 (`fig_stair.pdf`) — the staircase at `m = 8`, `e = 1.4`; the cap `g_4 = 0`, `f_3 > 0` | `s1168_fig_stair.py` |
| Figure 3 (`fig_atlas.pdf`) — the staying atlas cells `\|W\| ≤ 4`, partner cells `\|p\| ≤ 3` = predicted; parity-reversed control | `s1169_fig_atlas.py` |
| Figure 4 (`fig_rstep.pdf`) — the first return = the source exchange conjugated, `4000` points; control | `s1169_fig_rstep.py` |
| Figure 5 (`fig_regions.pdf`) — regions of `RT`, `RSRS` at `m = 6, 10, 15, 40` against the limit windows; closed form = propagation to `10⁻⁸` | `s1168_fig_regions.py` |
| Figure 6 (`fig_chain.pdf`) — `ξ = [1; 5, 2, 4]`, `w = RRTTR`, `m = 11`, `e_m = 0.85465` | `s1168_fig_chain.py` |
| Figure 7 (`fig_spine.pdf`) and Example 10.1's spine digits | `s1169_fig_spine.py` |
| Remark 3.5 — the cap leaks for gates not generated by `e`: `m = 3`, `e = 1.2`, gates `0`, `−0.1`, a window of label `3.9 > m + e/2`; control: the generated pairs at that angle never leak | `s1173_cap_leak.py` |
| The paragraph after Theorem 6.4 — the `USR^k` partner regions (`RS` at `m = 5` and `30`; `RSR`, `RRS`, `TTS`), propagation up to `2H + 8` | `s1170_sliver_witness.py` |
| Remark 8.2 (i)–(ii) and Example 10.1's share — tree-word cells cover `0.9956` (`m = 18`), `0.9992` (`m = 40`); slow orbits `> 10⁴` segments (*long*, ~27 min) | `s1137_pair_gen.py` |
| §1 (2) and Remark 8.2 (iii) — climbing cells: one `G`-interval on `6709/6709` rows (deep `1663/1663`), faces: `0/281 724` change sign twice, `666/193 365` scaled faces non-monotone | `s1173_climb_window.py` |
| §1 (3) — the first panel of a class point's partition grows like `√q` on `T`-heavy rows (*long*, ~35 min) | `s1142_lift_k.py` |
| §1 (4) — five zooms, `16` clean cell ends, no coarser `m′` to `o(α²)`; control at `α = 0` | `s1173_zoom_commute.py` |
| Corollary 9.2 — `2c = π²/(21ζ(3))` | `s1165_height_tail.py` |
| Corollary 9.2, Remark 9.3 (i) — `Ω ≈ 0.2395952584`, `2c* ≈ 0.26059`; the `+` solver returns `Σ_V (a_V + b_V)^{−3}` to `4·10⁻¹⁴` | `s1166_partner_tail.py` |
| Remark 9.3 (i) — the second, independent solver (`scipy`): agreement on `Ω` to `4·10⁻¹⁴` | `s1173_omega_audit.py` |
| Remark 9.6 — `13` tree words: `m²·`(largest end distance) between `4.2` and `67.4`, `m = 25 … 400`, `< 1%` change `200 → 400`; the bridge bound first certifies between `m = 16` and `281` | `s1149_mesh.py` |
| Remark 9.6 — `300` random cells, median constant `5.5`, largest `978` | `s1149_cell_rate.py` |
| Remark 9.6 — `RSRS`, `SSRSSR` wholly off the limit window up to `m = 15`, `RTRT` up to `21`; `(RS)^5` `0.0045` from a window `9.5·10⁻⁷` wide | `s1173_offwindow.py` |
| Remark 9.6 — `(RS)^5` at its threshold (*long*, ~40 min) | `s1129_tree_threshold.py` |
| Remark 9.11 — `59` class points × five panels, largest `12.7`, `74.7` (`12.3`, `71.1` at the last panel) | `s1143_lift_tg.py` |
| §§10–11 — Tables 2–5, Examples 10.1–10.4, the propagation cross-checks (`10⁻⁸`) and the `20` window ends (`e ± 3·10⁻⁵`) | `s1156_tgt_examples.py` |
| Example 10.1 — `RS`'s window at `m = 9`, the other five cells' length, the `(6, 1.7)` ratios | `s1173_tgt_digits.py` |
| Example 10.2 — `T` at `m = 4`: sufficient window `(1.377387, 1.509641)`, region `(1.377387, 1.523854)` | `s1173_exact_window.py` |

Six scripts were written for the deposit (`s1173_*`): five promote scratch runs of the research project, one checks digits that no
record held. Two reconstructions are disclosed in their docstrings: the research seeds of the climbing-cell sample were not recorded
and were recovered by matching the ledger's counts (the default seed gives `6717` and `1569` rows, also with no split row — the
paper prints no counts there); the clean-end tolerance of `s1173_zoom_commute.py` was set after reading the scratch output (a looser
one gives `19` ends). Some library modules still contain reads of research scratch files on code paths no script here executes.

---

## The limit-map papers (`tg_limit_map/`)

Four papers share this directory (and its census and engines): **I** *The limit map of perpendicular beams in right triangles I:
the integer atlas and the finite points*, **II** *… II: rooms and the Aaronson–Keane walk*, **III** *… III: one continued-fraction
rule for the staying finite points on the bottom strip of every scale* (I–III: hexagon:2612.01405, 2612.01406, 2612.01407) and, since
v1.12, **IV** *… IV: the staying cells, generated and counted by one Farey tree* (Hexagon, hexagon:2612.06574). Until v1.8 the directory served the one
paper they were split from (*… rooms, scales and finite points*); releases ≤ v1.8 cite its numbering. The papers' proofs use no
computation; this directory draws their figures and reproduces their measurements. Statement numbers are those of the current
versions. The scripts are the research keepers, copied (README), except the two marked *new*; `run_all.py` runs them in order,
grouped by paper, and checks each record against the paper's figures; IV's scripts run from `run_tree.py` (*new*, v1.12).

### I: the integer atlas and the finite points

| Statement | Script | Research name |
|---|---|---|
| Section 6, the census — rationals with even `q ≤ 128`, split exactly, cap `max(200, 12q)`: `154` finite points of `T_G`, `87` in `[1/4, 1/2)` (`29` not in range), `67` below `1/4`, none above `1/2`; highest level `7`; all `4 \| q`, the leg opens on both sides | `finite_atlas.py 128` | `s1021_finite_atlas.py` |
| Section 6, the census is complete (Lemma 6.1) — of the `435` rationals with `4 \| q ≤ 128` below `1/2`, the `281` that do not tile are certified non-finite by a position-shift return, within `1768` steps at two or more (an even number of) lattice intervals each | `census_nonfinite.py` | `s1093_census_nonfinite.py` |
| Section 6 — the gaps alternate, the total kink is an odd multiple of `q/2` (Theorems 5.1, 5.4 at the `154`); `χ = 1` at `99`, `χ ∈ {1, 3, 5, 7, 9, 11, 13, 17, 19, 33}`; kinked cells `1` at `134`, `2` at `18`, `3` at `2` | `gap_alternation.py` | `s1049_gap_alternation.py` |
| Remark 5.3 — `η = 1/(qA_*)` exact at `\|G − G*\| = η` at all `154`; first failure at `2η` at `98`, `4η` at `44`, `8η` at `8`, `16η` at `4` | `count_eta.py` (helper `class_k1.py`; also III, Corollary 3.7's count) | `s1055_count_eta.py` (`s1052_class_k1.py`) |
| Section 6 and Corollary 4.10 — above `1/2`, at even `q`, the launches of `(e − 1, 1)` that never close have length exactly `2/q` at all `144` values of `G` with `q ≤ 80` | `above_half.py` (helper `tg_class.py`) | `data/scratch/s993/audit/audit_above.py` (the audit of the `G > 1/2` theorem), `s983_tg_class.py` |
| Remark 5.5 (and Section 1) — `7/40` is a finite point: the four cells `(0, 7/10)`, `(7/10, 4/5)`, `(4/5, 9/10)`, `(9/10, 1)`, closing hits `2, 18, 22, 26`, their step words, and the table of constraint lines tight at their ends; kinks `20`, `40`, `χ = 3` | `cert_740.py` | `s1092_cert_740.py` |
| Figure 1 (`fig_atlas.pdf`) — the atlas near `7/40`, exactly | `fig_atlas.py` (engine `tg_atlas.py`) | `s1091_figsA_atlas.py` (`engine/tg_atlas.py`) |
| Figure 2 (`fig_fp.pdf`) — the leg near `7/40`, `η = 1/2960`, the tight lines and their slopes | `fig_fp.py` | `s1091_figsA_fp.py` |
| Figure 3 (`fig_above.pdf`) — the walk of Lemma 4.9 at `G = 9/16` | `fig_above.py` | `s1091_figsA_above.py` |

### II: rooms and the Aaronson–Keane walk

| Statement | Script | Research name |
|---|---|---|
| Figure 1 (`fig_rooms.pdf`) — the level against the step for one launch in each cell at `G = 3/68`, `s_K = 9/17` | `fig_rooms.py` | `s1091_figsA_rooms.py` |
| Figure 2 (`fig_room.pdf`) — one room: Lemma 3.1 at `G′ = 2/13`, `Ψ_{1/4}(11/12) = 7/12`; the arc removal, `θ′ = 1/2` | `fig_room.py` | `s1094_fig_room.py` |
| Figure 3 (`fig_pairs.pdf`) — Lemma 3.3 at `G = 3/68`, `j = 2`, `G_j = 15/68` | `fig_pairs.py` | `s1101_fig_pairs.py` |
| Figure 4 (`fig_blocks.pdf`) — the normal form of Theorem 4.2 at `3/68` (`B = 27/68`, `I_0 = (25/68, 27/68)`) and `7/108` (the walk of `s = 897/1009`: blocks `1, 0, 1`), against `T_G` at `1008` launches each | `fig_blocks.py` (helper `window_engine.py`, `tail_induced.py`) | `s1091_figsA_blocks.py` (`s1037_window_engine.py`, `s1035_tail_induced.py`) |
| Section 4, after Theorem 4.2 — climbs to level `K + 3` occur: at `G = 1/33` (middle strip of scale `2`), at `G = 1020/22931` (bottom strip of scale `1`); none at `3/68` | `climbs.py` | `data/scratch/s1094/r11_climb.py` |

### III: one continued-fraction rule for the staying finite points on the bottom strip of every scale

| Statement | Script | Research name |
|---|---|---|
| Table 1 — the `154` finite points with `q ≤ 128` by region: class points `57 + 7 + 2 + 1 = 67`, corners `7`, the door `38`, upper strips `10 + 1 + 1 + 1 = 13`, not in range `29`; `74` covered; none on a bottom strip off the rule (and the reconciliation with I, Section 6: `87` and `67`) | `census_coverage.py` | `s1075_census_coverage.py` |
| Section 5, beyond the bottom strips — one room up: `11`, `5`, `2` finite points for `K = 0, 1, 2` (`q ≤ 300, 400, 500`, step cap `3q + 40`) against `25`, `13`, `8` class points | `strip_census.py`, `recurring_tails.py` (*new*, a thin driver; helper `inrange_levels.py`) | `data/scratch/s1006/census.py`, `s1006_inrange_levels.py` |
| Section 5 and Problem 1 — finiteness one room up depends on the scale: `ξ = c_K + θ_0`, `K = 0, …, 5`, finite for `[0; 4, 3]` at `K ≤ 3` (`13/136`, `13/292`, `13/500`, `13/760`), `[0; 2, 1, 1, 2]` at `K ≤ 4`, `[0; 1, 2, 1, 3]` at `K ≤ 2`, `[0; 2, 7]` at `K = 0, 1, 3`, `[0; 2, 5]` at `K = 1, 4`, `[0; 2, 3]` at `K = 2`; every other scale certified non-finite (I, Lemma 6.1) | `oneroom.py 200000` | `data/scratch/s1093/oneroom.py` |
| Section 5, not in range, and Problem 2 — `q ≤ 60`: `15/52`, `19/56`, `19/52`, `13/32`, `19/44`; none of the `140` points of their predicted towers has the predicted cells within the step caps, cap-independent at `106` | `towers_overstep.py` (*new*, a thin driver) over `selfsim_towers.py` (whole run `--full`) | `s980_selfsim_towers.py` (stage T2) |
| Section 5 — the upper strips of `K = 1, 2, 3`: `21`, `12`, `8` finite points staying at the scale, `q ≤ 500` | `upper_census.py` (helpers `upper_lib.py`, `ak_lib.py`) | `data/scratch/s1004/audit_b/t2_census.py` (`lib_b.py`, `audit/lib.py`): the independent audit's census T2 |
| *Check* of Corollary 3.7 and the remark after it — at every class point with `q ≤ 600` (`621`) the listed cells (positions, lengths, closing times) are the exact leg's, the count `K + (3 + a_1 + a_3 + … + a_n)/2`, the closing times increasing to the gluing cell and all `< q − 2(K+1)(K+2)` | `classcells_list.py 600 --all` | `s1100_classcells_list.py` |
| *Check* of Proposition 3.3 — the corners fall freely, `J ≤ 10`; random `G`; controls | `corner_freefall.py` | `s1055_corner_freefall.py` |
| Figure 1 (`fig0.pdf`) — Theorem 1 on the parameter line, with the census points outside the theorems | `fig_scales_census.py` (helper `fig_scales.py`) | `s1091_figsB_scales.py` (`s1007_fig_scales.py`) |
| Figure 2 (`fig_window.pdf`) — the window test down Ralston's chain at `θ_0 = 5/17`, `7/23` (`G = 17/44`, `23/60`) | `fig_window.py` | `s1089_tg1_figs.py` |
| Figure 3 (`fig_uaxis.pdf`) — the phase axis at `17/384`, `17/316`, `17/248` | `fig_uaxis.py` | `s1091_figsB_uaxis.py` |
| Figure 4 (`fig_classpoint.pdf`) — the cells near `5/52`, `η = 1/2392`, the gluing cell's tight slopes `2, 28` and `18, 44`, kink `26` | `fig_classpoint.py` | `s1091_figsB_classpoint.py` |
| Figure 5 (`fig4.pdf`) — the self-similarity at `45/116`: hits `98, 62, 26, 6, 2`, the copy of `5/12` (`10, 6, 2`) | `fig_selfsim.py` | `s987_beam2_figures.py` (its `fig4`) |
| Figure 6 (`fig5.pdf`) — the leg coloured by the closing hit, from the stored floating-point zooms (`data/s993_zoom_{c4,c3}.npz`, shipped) | `fig_zoom.py` (helper `tg_picture.py`) | `s1091_figsB_zoom.py` (`s993_tg_picture.py`) |
| Figure 7 (`fig_block.pdf`) — one block of the renormalization, `ϑ = 13/29` | `fig_block.py` | `s1091_figsB_block.py` |

### IV: the staying cells, generated and counted by one Farey tree (since v1.12)

IV's proofs use no computation. Its Section 1 cites this directory at release v1.12 (doi:10.5281/zenodo.25568344). `run_tree.py` (*new*) runs the nine scripts below and checks each output against the paper; `run_all.py`
does not run them. Exact (Fractions) unless marked floating point. Statement numbers are those of IV's version current at v1.12.

| Statement | Script | Research name |
|---|---|---|
| Figure 1 (`fig_panel.pdf`; here `figs/tree_panel.pdf`) — every staying cell of the panel: the staying closed cells of the exact atlas with `ℓ ≤ 20` are exactly the cells of Theorems 1–2 with `ℓ ≤ 20` (`28`, `L_1` included); control: the window parity reversed (`10` cells differ) | `tree_fig_panel.py` (engine `tg_atlas.py`) | `s1162_tgIV_panel_fig.py` (`engine/tg_atlas.py`) |
| Figure 2 (`fig_circle.pdf`; `figs/tree_circle.pdf`) — the proof of Lemma 2.1 at `X = 2047/970`, `θ = 107/970`; at `171` launches of `Z` the arc visits are the Aaronson–Keane walk and `ℓ = 2N + 2 = 2p_X(u_0)` = the exact `T_G` closing hit; control: the wrong start `u_0 = v/2` (`171/171` break) | `tree_fig_circle.py` (engine `tg_atlas.py`) | `s1158_tgIV_circle_fig.py` |
| Figure 3 (`fig_tree.pdf`; `figs/tree_tree.pdf`) — the tree of Theorem 1: `Z = B ⊔ R(Z) ⊔ T(Z) ⊔ S(Z)` (areas `1/12, 1/12, 1/48, 1/16`), the cells `W(B)` to depth `3` with their Farey edges (labelled for the wide ones, the narrow ones' edges in the caption); the `39` drawn cells with `ℓ ≤ 60`, `X ≤ 6` are atlas cells with Theorem 2.6(iii)'s `ℓ`; panel (c), the rung `(0, 3/5)` and the rescaling between two fibres | `tree_fig_tree.py` (engine `tg_atlas.py`) | `s1069_tg2_tree_fig.py` (its atlas was a cached pickle of `tg_atlas.atlas(1, 2 − 1/6, Lmax = 60)`; the deposit script makes that call) |
| Figure 4 (`fig_window.pdf`; `figs/tree_window.pdf`) — the window of Theorem 2.6(iv): the `25` drawn cells are staying atlas cells with `ℓ = ℓ(W(B)) + 2`; control: the parity rule reversed (`15/15` words fail) | `tree_fig_window.py` (engine `tg_atlas.py`) | `s1158_tgIV_window_fig.py` |
| Figure 5 (`fig_farey.pdf`; `figs/tree_farey.pdf`) — Theorem 2.6(ii) and Remark 2.9 (the dual tree) on `0 < X − 1 < 3`: the `147` words ↔ the `147` odd–odd Farey edges with denominators `≤ 15`, each once; both dual vertices of each edge have even denominator | `tree_fig_farey.py` | `s1158_tgIV_farey_fig.py` |
| Figure 6 (`fig_defect.pdf`; `figs/tree_defect.pdf`) — the descent of Lemma 3.3(iii) for `SSTR(B)`: `(4, 19, 3) → (4, 11, 3) → (3, 4, 3) → (2, 3, 2) → (1, 2, 1)`; on all `3280` words of length `≤ 7`, Lemma 3.3(i) = the rules of Theorem 2.6(iii), the region rule recovers `W`, `δ = 1 + aΥ(a/b)`; control: `S`, `T` swapped (`3272` fail) | `tree_fig_defect.py` | `s1164_tgIV_defect_fig.py` |
| Lemma 3.3 (the window defect: the innermost-letter recursion against the cells of Theorem 2.6(iii), the bijection with the coprime `a < b`, `a + b` odd, `δ = 1 + aΥ(a/b)` in exact rationals), Lemma 3.4 (`∫Υ/(1 + z) = 1/2`, floating point; control: `80` unaccelerated steps miss), Proposition 3.5 and Theorem 4(ii) (`c_U` from exact sums; `c_Z = 0.29301…`) | `tree_ztail_constant.py` | `s1163_ztail_constant.py` |
| Remark 5.7 (*The rate, a measurement*) — `400` uniformly distributed `θ`, `L = 50, 200, 800, 3200`: `r log L` with median about `0.55` and interquartile range about `4` at every `L`, median `\|r\|` from `0.33` to `0.19`; control: the normalisation `12/π²` | `tree_count_rate.py` | `s1160_tg_count_rate.py` |
| Figure 7 (`fig_spikes.pdf`; `figs/tree_spikes.pdf`) — an illustration of Proposition 5.3(i): `N_A(e^{−L})/(L log L)` for three random `θ`, `L ≤ 3000`, by the digit formula of Remark 5.6; labelled blocks `m = 337, 387, 17847`; control: the formula's blocks = the exact rung map's (Lemma 5.1), `56` steps, and a parity-swapped formula differs. The formula reads each rung length off a truncated tail, so its count at one `L` can differ by a block whose length is within `2 %` of `e^{−L}` | `tree_fig_spikes.py` | `s1164_tgIV_spikes_fig.py` |

Not scripted: the proof checks named in IV's source comments (keepers of the research project) are not part of the deposit, and the
paper cites none of them; Section 1's count at `m = 9` is the companion's (cited there).

Helpers: `limit_census.py` (`s979_limit_census.py`, the exact splitting `split_fans` of the leg at a rational `G`) and
`lift_check.py` (`s979_lift.py`), the same files as in `irrational_beams/`; `finite_atlas.py` is also the library (`cells_at`,
`tight_lines`) of most of the figure scripts.

⚠ **Scope.** Every measurement here is labelled so in its paper: finitely many `G`, exact arithmetic at each, with a cap on the
number of steps (a point whose leg is still open at the cap counts as not finite; the census scripts report how many verdicts the cap
decided). I's census tests even `q` only (odd `q` is never finite, I, Lemma 4.3), and is complete for `q ≤ 128` by its non-finiteness
certificates; III's one-room-up counts are lower bounds. III's Figure 6 is floating point at generic `G` (the stored data, with an
exact spot check). Five of the research sources are scratch scripts (an audit's two, three scratch drivers), copied as they ran.
Not scripted: none of the four papers prints a computed statement without a script here; the proof checks named in the papers'
source comments for III's Appendix A (`data/scratch/s1088/block_check.py`, `chain_check.py`) and II's ledger checks are not part of
the deposit, and no paper cites them.
