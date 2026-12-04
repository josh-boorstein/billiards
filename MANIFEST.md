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

*Perpendicular billiards in rational polygons of odd denominator.* The scripts are the research keepers, copied (README);
`run_all.py` runs them in order and checks each record against the paper's figures. §§2–3, Theorem 6.2, Lemmas 6.3–6.7 and
Theorem 6.8 are proved by hand and have no script.

| Statement | Script | Research name |
|---|---|---|
| Remark 4.5 — the kite census: `134` kites, `89` with `p = 1`, `44` of the `45` with `p ≥ 3` free, all prongs finite; Example 4.6's four ratios | `s4_5_kite_census.py` (helper `area_test.py`, Lemma 4.1 along words) | `s928_kites.py` (`s928_poly_thmP.py`) |
| Proposition 4.4 — the rhombus `(3,2,3,2)π/5`: free fraction exactly `φ/5` | `s4_4_rhombus.py` | `s930_rhombus_exact.py` |
| Example 4.7 — the witnesses `(2,4,5,7)π/9`, `(4,5,9,12)π/15` (130 digits, Monte Carlo cross-check) and the scan of five families | `s4_7_witnesses.py`, `s4_7_scan.py` | `s929_asym_witness.py`, `s929_asym_free.py` |
| Remark 4.11 — the kite `(41,15,67,15)π/69`: `8` free components, two frontier connections each, `p = 19`; `(5,6,5,2)π/9`: one ι-invariant free component of four cylinders | `s4_11_counts.py` | `s958_free_counts.py` |
| Example 5.2 — the three non-periodic kites; their parents' classes re-certified from scratch (Appendix B.2) | `s5_2_kites.py`, `noncp_catalogue.py` | `s929_kite_noncp.py`, `s626_noncp_catalogue.py` |
| Proposition 5.3(b), Table 1 — the fold obstruction on the `28` catalogued triangles; the four octagons | `s5_3_fold.py` | `s933_reflection_tilings.py` |
| Theorem 5.4, steps (i)–(ii), Appendix B.0 — the template and the identities in `ℚ(i)(z, w)` | `thmC_identities.py` | `s951_series_first_look.py` |
| Theorem 5.4, step (iii), Appendix B.1 — `252` conditions, `16` formally zero and `2` more at `w = z^{2m}`; `m ≥ 4` in two variables, `m = 2, 3` per `m` (`402`, `570` pairs), controls | `thmC_cert.py` (machinery `thmC_cert_s951.py`) | `s952_s1_edge_cert.py` (`s951_s1_allm_cert.py`) |
| Theorem 5.4 at `m = 1` — `254` conditions, `236` certified on `(0, 0.2095]`, continued to `π/14` | `pi_n_torus.py`, `thmC_m1.py` | `s935_pi_n_torus.py`, `s952_pi_family.py` |
| Theorem 5.4 — the identities at real `x`; Lemma 5.5's fold check | `thmC_family.py` | `s952_s1_family.py` |
| Remark 5.6 — the onset census (`188` rows below the edge, all periodic; control) | `s5_6_onset.py` | `s954_onset_converse.py` |
| Remark 6.9 — the `78` trapezoid vectors, `32` acyclic; (B), (C) for chains `≤ 6` | `s6_9_census.py` | `s932_transfer_census.py` |
| Remark 6.9 — (B), (C) for the five acyclic vectors without a `π/N` corner (`3102` wall families for `(3,4,9,10)/13`) | `s6_9_five.py` | `s932_five_acyclic.py` |
| Remark 6.10 — `a₀ = 1`, `N ≤ 13`: families meet only as reverses; the isosceles controls | `s6_10_walls.py`, `s6_10_isosceles.py` | `s931_twist_walls.py`, `s932_iso_test.py` |
| Proposition A.1 — the tori of `Π_N`: identities symbolic in `n`; per-`m` certificates `m ≤ 6`; two-variable certificate `m ≥ 7` (`336` conditions) and distinctness | `appA_1_identities.py`, `appA_1_per_m.py`, `appA_1_all_m.py` | `s935_torus_ladder.py`, `s935_ladder_perm_cert.py`, `s937_ladder_allm_cert.py` |
| Proposition A.2 — the loop relation and its legality | `appA_2_identity.py`, `appA_2_legality.py` | `s938_pin_loop.py`, `s938_pin_legal.py` |
| Proposition A.3 — the frontier of the tori | `appA_3_frontier.py` | `s941_chain_frontier.py` |
| Appendix A, measured — for odd `15 ≤ N ≤ 63` the `2(M + 1)` tori are all the minimal components | `appA_chain_law.py` | `s940_pin_frontier.py` |
| Appendix A, measured — for odd `15 ≤ N ≤ 63` each free component has one boundary cycle, three corners, genus `2M + 2` (Gauss–Bonnet, exact) | `appA_corners.py` | `s945_corner_census.py` |
| Figures 1–4 (content asserted against exact data first) | `figures.py` | `s956_figures.py` |

Engines: `flow_decomp.py`, `flow_poly.py`, `poly_seps.py`, `poly_corners.py`, `poly_exact.py`, `signed_relation.py`,
`numfield.py` (research `engine/`, same names). Other helpers keep their research names without the `sNNN_` prefix.

⚠ **Scope.** The §4 statements are evaluations along words read off a floating-point walk (Lemma 4.1 at 50–60 digits), and
the paper labels them measurements; so are Remark 5.6 and the last paragraph of Appendix A. The README lists the measured
statements that are not scripted here.

## The irrational-angle paper (`irrational_beams/`)

*Finite perpendicular-beam partitions at irrational angles.* The scripts are the research keepers, copied (README), except the
ones marked *new*; `run_all.py` runs them in order and checks each record against the paper's figures. Theorems A and B and
everything in §§2–8 are proved by hand; the scripts marked *check* verify steps of those hand proofs and are not part of them.
Statement numbers are those of the current version of the paper (§9 is the census, Appendix B the computer-checked steps,
Appendix C the proof of Proposition 6.3); releases up to v1.5 cite an earlier version, in which the census was §5.

| Statement | Script | Research name |
|---|---|---|
| Lemma 4.1 (Appendix B), even `J` — the `201` admissible patterns of the six-term sum (Mann's theorem), their lattices in Hermite normal form (`191` with a constant `≤ 120`, `10` linear in `m`; the only vanishing form `4(m − 2)` at `m = 2`), and the `319` rationals `p′/Q`, `Q ≤ 120`, in the location windows excluded in interval arithmetic (`min |E| ≥ 2.5·10⁻⁵`) | `firr_J_even.py` | `s975_fmj_irrational.py` |
| Lemma 4.1 (Appendix B), odd `J ≥ 3` — the same, with the sign of the `±(m − 1)` terms changed (`254` rationals, `min |E| ≥ 1.7·10⁻⁴`) | `firr_J_odd.py` | `s976_fmJ_irrational.py` |
| Section 9, the table (Appendix B, the census) — the census points with `n(α) ≤ 6`: `193` found and certified with `n = 2, 4` (rational `x = 2/5, 2/3, 4/5`; `192` distinct angles), `611` found and `609` certified with `n = 6` (rational `x = 2/7, 4/7, 6/7, 8/15`; `x = 0.2446654957, 0.6729409541` uncertified in the root isolation), every irrational point a unit, every count even, minimal polynomials of degrees `1` to `33` | `census_exact.py` (*new*) over `census_sweep.exact_row` → `exact_partition.run_poly`; input `data/census_record.json` | drivers `s978/exact_n4.py`, `s979/exact_n6.py`, `s979/retry_failed.py`; `s977_connection_census.py`, `s973_exact_partition.py` |
| Section 9, the sweep (`--sweep` only) — the grid `x ∈ [0.1, 0.9]`, step `2.5·10⁻⁵`, `5000` reflections, candidate `A`–`O` coincidences and the floating-point finiteness retest | `census_sweep.py sweep`, `census_retest.py` | `s977_connection_census.py`, `s977/retest.py` |
| Section 9, second paragraph — of the `192` certified angles with `n ≤ 4`, `6` have one fan (five roots of (F) with `J = 1`, and `x = 2/3`), `184` a fan `(m, m)` and one palindromic fan, `2` a second fan of width `< 0.004` resolved only in part (floating point) | `shapes.py` | `s979/classify_n4.py` (counts rows; see its docstring) |
| *Check* — Theorem A(ST), Section 4.2: the closed form of `M_{2k}`, the identity for `M_{2j−2}` at the root, `R` increasing, one root per window, and the control at `m = 2j − 2` | `st_count.py` | `s1009_st_count.py` |
| *Check* — Proposition 4.3 at `m = 3`, Appendix A: the polynomial identities in `σ` and the rational values on `3.16 < σ < 3.17` | `prop_w_m3.py` (*new*) | — |
| Theorem 6.2 at small denominators (Appendix B) — at the twelve finite points of `T_G` with denominator `≤ 24` (`5/24`, `3/16`, `1/16`, `7/24`, (F) `J = 1, 2, 3`, (ST) `j = 2, …, 6`) the limit calculus in exact rational arithmetic: the cells tile `(0, 1)`, every constraint at both ends of every cell ((H1)–(H3), strict (H5)), `γ′(e*)` ((H4)); at `3/16`, `1/16` three tight constraints at each end of the gluing cell, the designated pair (`O`-graze, `A`-graze at hit `10`, resp. `14`; `γ′(e*) = −24`, `−40`), the third constraint slack at order `α²` (`73/512`, `23/512`); `e₂` symbolic and nonzero at all twelve; Example 6.6 (`e₂ = 45/128` at `3/8`); the `κ` of Section 9 (`−0.0596`, `−0.218`, `0.152`, `0.0428`); controls (no limit tiling at any `e`) | `lift_check.py`, `lift_twelve.py` (*new*, the checks against the printed figures, and `γ′` at `3/16`, `1/16`) | `s979_lift.py` |
| Section 9, near finite points of the limit — `q ≤ 60`: `37` in-range finite points of `T_G`, `30` non-degenerate (`28` strict ⊕ `3/16`, `1/16` through (H5)), the other `7` all below `1/4` (three with two doubly tight cells, two with four tight constraints at each end of one cell); the five not in range in `(1/4, 1/2)`; the upper strip of scale `1`, `q ≤ 240`: nine finite points staying at the scale, five non-degenerate with `κ ≠ 0` | `limit_census.py 60`, `limit_points.py` (*new*, a thin driver) | `s979_limit_census.py`; the upper-strip list from `data/scratch/s1004/step2/lift_strips.py` (room normal form; decided here by the exact splitting) |
| Proposition 6.3, Remark 6.4 (Appendix B, *Effective thresholds*; Appendix C) — `M_eff` at the `59` non-degenerate points (ten of the twelve, `25` points of `(1/6, 1/4)`, `24` class points at `K = −1, …, 2`): the cleared constraints as exact combinations of `1`, `W_x`, `C_x`; (a)–(c) in rational arithmetic, `r ∈ {1/2, …, 1/64}` capped at `min(e*, 2 − e*)/2`; the assertion that the constraints omitted in (c) are exactly those named; the control (remainder bounds against the exact values at `50` digits in the panels `M_eff, M_eff + 4, …, M_eff + 40` and `m = 1000`; none exceeded); `M_eff / threshold` from `1.6` to `7.5`; `M_eff = 5` at `3/8` | `effective_M.py` (`--full`; record `data/effective_M_record.json`), `effective_M_sample.py` (*new*, the default run's sample of `19`) | `s1012_effective_M.py` |
| Remark 6.4, the numerical threshold (not part of any proof) — the least panel from which the partition at the true gluing root is finite with fans `Σ` (families: every `m ≤ 400` and `600`, …, `10⁴`; census: `m ≤ 150` and `300`, `1000`, `3000`); on the class it is `1 − min δ` at all `24`; the second-order prediction within one panel at the `49` census points (`47` exact) | `lift_threshold.py` (families), `threshold_predict.py`; the census points' thresholds from the research record `data/lift_threshold_census.json` | `s1012_lift_threshold.py`, `s1012_lift_predict.py` |
| Figures 1 and 2 (the polygon `P`; Example 6.6) | `figures.py` | `s987_beam2_figures.py` (its Figures 1 and 3) |

Helpers, imported by the scripts above: `beam_families.py` (`s959_beam_families.py`, the floating-point beam tracer, which
proposes), `launch_side.py` (`s960_launch_side.py`), `coincidence_census.py` (`s973_coincidence_census.py`, the retest),
`fan_identity.py` (`s977_fan_identity.py`, exact height polynomials of a word), `fan_trace.py` (`s979/ftrace.py`, the
floating-point fan scan in the polygon `P`), `lift_shapes.py` (`s990_lift_check.py`, the cells of `T_G` at a rational `G`).

⚠ **Scope.** The census is a measurement: the sweep proposes in floating point, and the paper says it is neither complete nor
saturated at `n = 6`. What is certified is each listed point, exactly. The numerical threshold of Remark 6.4 is a 40-digit
check at finitely many panels, not part of any proof; the census-mode thresholds (`49` points) are shipped as the research record
and not recomputed here (`lift_threshold.py census` needs research inputs not in the deposit). Not scripted here: the panels in
which the four families of Section 9 and the points `7/32`, `3/40`, `5/28`, … were traced in floating point, and the measured
`(G − G*)m²` values Section 9 and Example 6.6 compare `κ` with.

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

## The limit-map paper (`tg_limit_map/`)

*The limit map of perpendicular beams in right triangles: rooms, scales and finite points.* The paper's proofs use no
computation; this directory reproduces its measurements (Section 9, the remark after Corollary 5.2) and Figure 1. The scripts are
the research keepers, copied (README), except the four marked *new*; `run_all.py` runs them in order and checks each record
against the paper's figures.

| Statement | Script | Research name |
|---|---|---|
| Section 9, the census — `q ≤ 128`: `154` finite points of `T_G` (`87` in `[1/4, 1/2)` (`86` in the open interval and `1/4`), `29` of them not in range; `67` below `1/4`; none above `1/2`); highest level `7`; all `4 \| q` | `finite_atlas.py 128` | `s1021_finite_atlas.py` |
| Section 9, the census — the gaps alternate, the total kink is an odd multiple of `q/2` (Theorems 5.1, 5.4 checked at the `154`); `𝒦 = 1` at `99`, `𝒦 ∈ {1, 3, 5, 7, 9, 11, 13, 17, 19, 33}`; kinked cells `1` at `134`, `2` at `18`, `3` at `2` | `gap_alternation.py` | `s1049_gap_alternation.py` |
| Remark after Corollary 5.2 — `η = 1/(qA_*)` exact at `\|G − G*\| = η` at all `154`, failing at `2η` at `98` (within a factor `16`); Corollary 7.6's cell count checked on the class | `count_eta.py` (helper `class_k1.py`) | `s1055_count_eta.py` (`s1052_class_k1.py`) |
| Section 9, not in range — `q ≤ 60`: `15/52`, `19/56`, `19/52`, `13/32`, `19/44`; none of the `140` points of their predicted towers has the predicted cells within the step caps (the mismatch is cap-independent at `106` of them) | `towers_overstep.py` (*new*, a thin driver) over `selfsim_towers.py` (whole run `--full`) | `s980_selfsim_towers.py` (stage T2) |
| Section 9, above `1/2` — at even `q` the launches of `(e − 1, 1)` that never close have measure exactly `2/q` (`144` values of `G`, `q ≤ 80`) | `above_half.py` (helper `tg_class.py`) | `data/scratch/s993/audit/audit_above.py` (the audit of the `G > 1/2` theorem), `s983_tg_class.py` |
| Section 9, beyond the bottom strips — the upper strips of `K = 1, 2, 3`: `21`, `12`, `8` finite points staying at the scale, `q ≤ 500` | `upper_census.py` (helpers `upper_lib.py`, `ak_lib.py`) | `data/scratch/s1004/audit_b/t2_census.py` (`lib_b.py`, `audit/lib.py`): the independent audit's census T2 |
| Section 9, beyond the bottom strips — one room up: `11`, `5`, `2` finite points for `K = 0, 1, 2` (`q ≤ 300, 400, 500`) against `25`, `13`, `8` class points; the recurring expansions `[c_K; 4, 3]` (`13/136`, `13/292`, `13/500`), `[c_K; 2, 7]`, `[c_K; 2, 1, 1, 2]`, `[c_K; 1, 2, 1, 3]`; `[11; 2, 5]`, `[19; 2, 3]` finite, `[5; 2, 5]`, `[5; 2, 3]`, `[11; 2, 3]`, `[19; 2, 7]` not | `strip_census.py`, `recurring_tails.py` (*new*, a thin driver; helper `inrange_levels.py`) | `data/scratch/s1006/census.py`, `s1006_inrange_levels.py` |
| Figure 1 | `fig_scales.py` | `s1007_fig_scales.py` |

Helpers: `limit_census.py` (`s979_limit_census.py`, the exact splitting `split_fans` of the leg at a rational `G`) and
`lift_check.py` (`s979_lift.py`), the same files as in `irrational_beams/`.

⚠ **Scope.** Every statement here is a measurement and the paper labels it so: finitely many `G`, exact arithmetic at each,
with a cap on the number of steps (a point whose leg is still open at the cap counts as not finite; the census scripts report
how many verdicts the cap decided). The census of Section 9 tests even `q` only (odd `q` is never finite, Lemma 4.3). Three of
the research sources are scratch scripts (an audit's census and two scratch drivers), copied as they ran.
