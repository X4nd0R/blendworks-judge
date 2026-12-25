# Oracle math review 2: the fixes for H1–H4 (PRs #8–#13)

**Reviewed:** what PRs #8–#13 changed: `judge/checks/fillet.py`, `blend_math.py`, `fillet_analysis.py`, `validity.py`, `judge/score/`, `judge/brep/model.py`, the new fixtures and tests, `corpus/visible/rv-*`, `atlas/`, and D-18, D-22, D-31, D-32 in `docs/judge-design.md`.
**At:** `b1e4b22` (head of PR #13, which stacks #2–#13). **Date:** 2026-12-21.
**Reviewer:** an independent session that wrote none of this code. Nothing was changed except this file.

Findings marked *measured* were reproduced by running the Judge at `b1e4b22` on shapes built for the purpose; §7 says how to rebuild each one. Findings marked *by inspection* come from reading the code and were not run. The suite at this head: 340 passed, 5 xfailed, 105 s.

This is a follow-up to `docs/oracle-review.md` ("review 1"). Its finding IDs (H1–H4, M1–M5, L1–L9) keep their meaning here. New findings are numbered N1–N10.

---

## Summary

The four fixes do what their PRs say. The review-1 exploits for H1 and H3 now fail, correct concave fillets pass F5, and F6 is a faithful implementation of the definition Xandor chose. Every new known-good fixture is exact by construction; I re-derived each one and checked it against closed forms.

One wrong result still passes a scored case, by a route review 1 missed and this stack does not close:

1. **A corner with no vertex blend passes everything (N1).** Round each edge on its own, let the cylinders run on until they cut each other, and add no corner patch. On the frozen visible case `rv-pyramid-apex-r1p5` that result passes all 15 checks, `case_passes` is true and the case is `scored`. Stock OCCT fails the same case. The corner is 0.69 mm off with 61° creases. This is the default Phase 3 class.
2. **The 9.4e-6 margin is a calibration problem, not a defect in F6 (N2).** The residual is stock OCCT's own approximation error: it falls in step with OCCT's approximation tolerance, down to 1.5e-8. But at today's tolerance the verdict on free-form blends is a coin flip (5 of 14 neighbouring cases fail), and one constant in the kernel moves all of them.

| Review-1 finding | Closed? | Evidence |
|---|---|---|
| H1 F1 leniency | **Yes**, as reported. The leniency is gone and eligibility now compares `(radius, convexity)` | Parabola case fails F1 and F6 in a `scored` case; convex + concave corner is `diagnostic` |
| H1's goal: no wrong blend passes a scored case | **No** | N1 |
| H2 F5 on concave end caps | **Yes** | Exact and stock L-bracket pass; oversized arc and chamfer fail. One inconsistency with F6, N7 |
| H3 vertex gaps | **Yes** for 3D curves. Pcurve ends still rest on V1 alone | N5 |
| H4 definition and tolerances | Definition: **implemented correctly**. Tolerances: **open**, as the stack says | N2 |

New findings, ranked:

| # | Severity | Check | Finding | Evidence |
|---|---|---|---|---|
| N1 | High | F6, F1, F2, eligibility | Mitred corner with no vertex blend passes a scored vertex-blend case | measured |
| N2 | High (decision) | F6, F3 | 1e-5 sits inside stock OCCT's approximation error; one kernel constant moves the verdicts | measured |
| N3 | Medium | F6 | Correct blend fails when it runs past the end of a free-form edge; the verdict depends on how the base stores the edge | measured |
| N4 | Medium | F2 (outside the diff) | False fail of 0.05 rad on closed free-form blend surfaces | measured |
| N5 | Low | V5, F3 | An open corner in the pcurves only is seen by V1 and nothing independent | measured |
| N6 | Low | V5, F6, F5 | Borrowed tolerance keys: calibrating one check moves another | by inspection |
| N7 | Low | F5 | The concave allowance is the rolling-ball gap; F6 also accepts the edge-normal blend | measured (sample level) |
| N8 | Low | F6 | The one-family rule is applied per face, and the result draws the faces | by inspection |
| N9 | Low | corpus | `rv-thin-box-touching-fillets-r4` can't be passed by any kernel until M1 is fixed | by inspection |
| N10 | Low | score | Nothing combines roles, eligibility and expected outcome yet | by inspection |

---

## 1. High

### N1. A corner with no vertex blend passes every check in a scored case

**The result.** For each requested edge, take the wedge between its two support planes, round it with the exact cylinder, and extend it to infinity in both directions along the edge. Intersect the base with all of these. Each edge's fillet is then exact along the edge, and at the shared vertex the cylinders simply run on until they cut each other. There is no corner patch.

**Measured.**

| Case | Result | Checks | Scored? | Error at the corner |
|---|---|---|---|---|
| Box 40 × 30 × 20, three edges at one corner, r = 4, `analytic: null` | 3 cylinders, no sphere | V1–V5, F1–F6 `pass`; A1 `n/a` | `scored` | Tip 0.90 mm outside the correct sphere; 3.98 mm³ of extra material; creases of 1.04 rad (60°) |
| Same, with `volume_removed` filled in (D-26) | same | everything `pass` except **A1 `fail`** | `scored` | same |
| `corpus/visible/rv-pyramid-apex-r1p5` as frozen | 4 cylinders, no cap | **all 15 `pass`** (V1–V5, F1–F6, M1–M3; A1 `n/a`); `case_passes` true | `scored` | Tip 0.69 mm outside the sphere that touches all four faces; creases of 1.07 rad (61°) |
| Same case, stock OCCT | B-spline apex patch | F6, F3, M1–M3 `fail` | `scored` | (Atlas finding A) |

For M1–M3 on the pyramid I built the same mitre in each variant's frame, as a consistent runner would. They pass at 4e-11 or better.

So a runner that returns the cruder shape scores a pass where stock OCCT scores a fail. The Atlas names this case as "the default Phase 3 class failing on its simplest 4-edge member". As the checks stand, the cheapest patch that turns it green is one that drops the vertex blend.

**Why it passes.**
- F1 and both F6 families measure the ball centre (or section circle) against the two supports' **untrimmed** surfaces. A cylinder continued past the end of its edge is still exactly `r` from both planes, so every sample fits. That is deliberate (D-17: the contact line can outrun the trimmed face near an edge's end), and it is what lets a fillet run out through an end face. It also means "is a blend of edge k" says nothing about where edge k's blend should stop.
- F2 does not score fillet–fillet seams (D-19, listed there as open). The 60° creases are reported in `fillet_fillet_seams` and ignored.
- F4 and F5 are satisfied: every edge is gone, kept faces are inside their base faces, and the far base is intact.
- Coverage is satisfied: each edge has a verified face.
- A1 catches it only for the equal-radius box corner, and only once the generator fills `volume_removed`. No other vertex family has a closed form.

**This is not new in #8–#13.** The box mitre also passes V1–V4 and F1–F5 at `deced08` (measured), and review 1 did not find it. Its §3 argument covered sphere pieces and did not consider a cylinder continued past its edge. I am reporting it here because it is exactly what the H1 fix set out to rule out (a wrong blend passing a scored case), because D-18 now states "the checks have no leniency", and because PR #13 freezes a case where it decides the score.

**Suggested fix.** This needs a decision, since D-19 left the question open.
- The geometric difference is tangency. Where **every** edge at a base vertex is requested with one kind, the correct corner is smooth across its fillet–fillet seams (`rounded_corner_box`: sphere against cylinders). The mitre is not. Scoring F2 on those seams separates the two.
- Where only some edges at a vertex are requested, a crease is legitimate (two edges of a box corner; D-24 records stock OCCT doing this). So "the ball must stay inside the base" would be wrong as a rule: it fails that correct two-edge result.
- Until a rule exists, treat "three or more requested edges of one kind at a vertex" the way D-18 treats mixed kinds: `diagnostic`. That takes the default Phase 3 class out of scoring, which is the honest state of things: nothing independent verifies a vertex blend today.

Fixtures to add: the two mitres above as known-bad (§7 has the recipe), `rounded_corner_box` as the known-good that must keep passing, and an exact 4-edge apex (four cylinders and a sphere cap, which exists by symmetry) as the known-good for the pyramid.

### N2. The 9.4e-6 margin: a calibration problem, and what it means for the gate

**The question.** On `rv-sliced-cylinder-r2` stock OCCT measures an F6 radius residual of 9.4e-6 mm against `radius_tol = 1e-5`. Is that F6 mis-measuring a correct surface, or the surface being that far off?

**Measured: it is the surface.** `BRepFilletAPI_MakeFillet.SetParams` exposes OCCT's approximation tolerances. Tightening the 3D one and changing nothing else:

| OCCT `TApp3d` | F6 radius residual (r = 2 / r = 1.5) | F6 normal angle (r = 2) | F3 gap (r = 2) | F1 (r = 2) |
|---|---|---|---|---|
| 1e-4 (default) | 9.4e-6 / 1.2e-5 | 5.3e-6 | 1.3e-5 | 1.2e-2 |
| 1e-5 | 2.2e-6 / 1.4e-6 | 1.2e-6 | 2.6e-6 | 1.2e-2 |
| 1e-6 | 3.2e-7 / 2.1e-7 | 1.5e-7 | 2.7e-7 | 1.2e-2 |
| 1e-7 | 1.5e-8 / 1.3e-8 | 8.5e-9 | 1.6e-8 | 1.2e-2 |

Three things follow.
- F6's own error on this geometry is below 1.5e-8, more than 600 times under the tolerance. The check is not the source of the 9.4e-6.
- The edge-normal definition is the surface OCCT is converging to. The agreement is to eight digits, not a rough match.
- F1 does not move. The 1.2e-2 is the difference between the two blend families, as review 1 said, and not approximation error.

**Measured: at 1e-5 the verdict is a coin flip.** Same family, stock defaults, one parameter changed at a time:

| | F6 radius residual | F6 | F3 gap |
|---|---|---|---|
| r = 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0 (tilt 0.5) | 8.4e-6, 5.8e-6, **1.17e-5**, 9.4e-6, **1.15e-5**, 6.9e-6, **1.06e-5** | 3 of 7 fail | 8.0e-6, 6.7e-6, **1.5e-5**, **1.3e-5**, 6.4e-6, 9.0e-6, **1.4e-5** |
| tilt = 0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8 (r = 2) | 5.5e-6, 8.4e-6, **1.37e-5**, 7.1e-6, 8.4e-6, **1.61e-5**, 4.2e-6 | 2 of 7 fail | 5.8e-6, 8.7e-6, **1.4e-5**, 8.6e-6, 7.6e-6, **1.9e-5**, 6.4e-6 |

Five of 14 fail F6 and five of 14 fail F3, with no pattern in `r` or tilt. In the failing cases 4 to 28 of 2,025 samples are over tolerance and the median residual is 2e-7 to 1e-6: the verdict is decided by the tail of the approximation error. The frozen case scaled by 0.5 fails F6 (1.02e-5); at 0.73, 1.37, 2.9 and 3.7 it passes.

**What this means.**
- For the check: nothing to fix. This is the calibration item the stack already lists (D-32, §7 follow-ups), now with a distribution behind it.
- For the gate: the pass rate on free-form families is noise at this tolerance, and "zero regressions" will trip on it. A kernel patch that changes the blend's knot placement in the sixth decimal flips cases both ways.
- For the threat model: a Kernel Lab patch that changes one default (`tolapp3d` in `ChFi3d_Builder`) from 1e-4 to 1e-5 turns every row above green without fixing a single failure. Whether that counts as an improvement or as gaming is Xandor's call, and it should be made before the baseline run.

**For the calibration task** (no change made here; `tolerances.toml` is untouched in #8–#13 and in this PR):
- Put this family in the known-good set. Stock's worst F6 value over 14 cases is 1.6e-5. What sits above it in the suite today: the resolution pin at 3.3e-5 (a radius error of 2e-5 relative, asserted to fail), then the 0.1 % radius error at 1.7e-3, then the difference between the two families at 1e-3 to 1e-2. The pin describes the current value and has no geometric meaning of its own; the nearest known-bad that does is two decades above stock's noise.
- Give F6, V5 and F5 their own keys before any shared key moves (N6).

---

## 2. Medium

### N3. F6 fails a correct blend that runs past the end of a free-form edge

D-32 lists this as open with no fixture. Here is one.

**What the code does.** `edge_stations` extends a line or a circle beyond its ends. Any other curve has no stations past its ends, so samples there fail the edge-normal test. They pass the rolling-ball test only where the two families coincide. Since every sample of a face must fit, the whole face fails.

**Measured.** `twisted_wedge` (exact, r = 2) with one end sawn off by a plane that leans forward over the sharp edge, so the blend reaches 0.6 mm past the edge's end. Base and result are cut by the same plane, so the result is still the exact edge-normal blend.

| Base | Base edge stored as | F6 | Detail |
|---|---|---|---|
| As built | line | `pass`, 3.8e-11 | 2,009 of 2,009 samples fit |
| Same solid through `as_nurbs` | B-spline | **`fail`** | 29 of 2,009 samples have no section |

V1–V5 and F2–F5 pass in both rows, and F1 fails in both, as it should on this surface. The geometry is identical; only the storage of the base differs. With the plane leaning the other way (the blend stops short of the edge's end) both rows pass.

This will show up in `boolean_then_fillet`, where edges are intersection curves and end faces are rarely normal to them. It fails every kernel alike, so it cannot produce a false regression, but it puts a floor under the failure rate of a family.

**Suggested fix.** Past the end of a free-form edge, continue the station line along the end tangent (the supports are already used untrimmed), or measure the section in the end plane. Add the pair above as known-good.

### N4. F2 reports 0.05 rad on closed free-form blend surfaces (outside the diff)

Found while measuring N2. F2 is not part of #8–#13, but it changes how the Atlas table reads.

**Measured.** Stock OCCT, sliced cylinder, r = 1.5: F2 `fail`, 0.0497 rad on the seam between the fillet and the cylinder. The other 63 samples on that seam measure 1.3e-5. The two bad samples are the ones nearest the point where the closed fillet surface starts and ends. For those, `SampledSurf.project` returns a foot 0.55 mm away at the far end of the `v` range (v = 68.06, where OCCT's own projection finds v = 1.297 at distance 5e-15). The surface is closed in `v` but not flagged periodic, so the nearest seed is on the wrong side and the clamped Newton step cannot cross over.

It hits 4 of the 14 cases in N2 (r = 1.5 and 3.0; tilt 0.6 and 0.8). The frozen `rv-sliced-cylinder-r2` escapes because its samples happen to fall elsewhere. This is review 1's M3 (no convergence flag on free-form projection) with a different trigger and a worse symptom: a silent wrong angle, where M3 reported an `error`.

**Suggested fix.** As M3: seed from both ends of a surface whose two edges coincide, and turn a foot that is far from the query point (these points lie on the face's own boundary, so the distance should be ~0) into `error`. Add this case as a fixture.

---

## 3. Low

- **N5. V5 measures the 3D curve only** *(measured)*. D-31 says V5 and F3 together bound every gap by numbers in `tolerances.toml`. That holds when an edge's pcurves have the same parameter range as its 3D curve. A B-rep stores a range per representation. On the exact filleted box I shortened only the two pcurves of the fillet's seam edge by 0.05 mm and left the 3D curve reaching its vertex. V5 measures 1e-14 and F3 4e-15, because both read the 3D range; F1, F2 and F4–F6 pass. The face as the Judge trims and samples it has an open corner (A1 is off by 6 %). **V1 fails** in all ten variants I tried: with the edge's `SameRange` and `SameParameter` flags left true OCCT reports the mismatch, and with either flag cleared it rejects the edge whatever the ranges and declared tolerances are. So I could not get this through as a whole. But the only thing that sees it is OCCT's verdict, which is the dependence H3 was about. Fix: compare each pcurve's own range with the 3D range, or evaluate each pcurve at its own ends against the vertex.
- **N6. Borrowed keys couple the checks** *(by inspection)*. V5 uses `seam_tol`, F6 uses `radius_tol` and `angle_tol`, F5 uses `meta_tol`. N2 shows `seam_tol` is likely to move for F3. V5 would loosen with it for no reason: stock OCCT measures at most 6e-13 on V5 (Atlas), eight decades under the tolerance. The named keys are already listed as follow-ups; they need to land before the shared values are calibrated, not after.
- **N7. F5's concave allowance uses the rolling-ball gap only** *(measured at sample level)*. H2's region is the gap between the edge and the ball envelope. F6 now also accepts the edge-normal blend, which is a different surface when the angle varies. On the twisted wedge at station x = 3 the exact edge-normal arc lies up to 1.0e-3 mm inside the ball, and `in_blend_gap` rejects 14 of 39 points that are inside the true edge-normal gap. A correct concave fillet of that family then has an end cap reaching up to 1e-3 mm past the allowed region. At 400 samples per face nothing will land in a band that thin, so I expect no visible effect. For the same reason F5 cannot see an overfill that small, which D-22 already says is F1's job. Fix when convenient: allow the gap of either family.
- **N8. One family per face, but the result draws the faces** *(by inspection)*. The rule holds within a face. The repo's own test shows the two sample sets pass when judged separately and fail only when put in one face. A result that splits the face along the curve where the two surfaces cross has two faces, each pure, and the crease between them is a fillet–fillet seam that F2 does not score. On the twisted wedge the two surfaces differ by −1e-3 to +3.5e-3 mm and do cross. I did not build this as a solid, and both halves are correct blends, so the harm is small. The rule costs nothing and causes no false fail that I could find. It should be described as a reporting rule and not as protection.
- **N9. A frozen case no kernel can pass** *(by inspection)*. `rv-thin-box-touching-fillets-r4` expects `success`, and the Atlas notes that the exact result fails F2 because of M1. Until M1 is fixed the case is red for every runner, in the visible pack, where a Kernel Lab session will spend time on it.
- **N10. The pieces are not joined yet** *(by inspection)*. `case_passes` knows roles but not `scoring_eligibility` or `expect.outcome`. D-18 and D-32 state what the scorer must do; nothing enforces it until J2. Also, the comment in `test_h3_gap_of_0_05_mm…` says only A1 noticed the gap before V5. On that fixture A1 passes, in memory and after a round trip through a `.brep` file. V5 is the only check that fails it.

---

## 4. The questions asked

**Is each of H1–H4 closed?** See the table in the summary. H1's leniency, H2 and H3's 3D gap are closed and I could not reopen them. H1's goal is not met (N1). H4's tolerance half is open by design (N2).

**V5: is the tolerance fixed and independent of anything the result declares?** Yes. The verdict is `gap <= ctx.tol.seam_tol`, from `tolerances.toml`. Declared vertex tolerances are read into `measured` and nowhere else. What V5 does take from the result is topology and parameters: which vertex sits at each end of an edge, the 3D curve's range, and the `Degenerated` flag. I went through each as a way out (by inspection, apart from the cases the suite already runs):
- A missing or wrongly oriented vertex gives a gap of `inf` and fails.
- Flagging a real edge as degenerate fails, because its pcurve image is then held to its vertex.
- Splitting a vertex in two to hide a gap changes V − E and fails V3.
- `NaN` fails (`not gap <= tol`).

The remaining weakness is N5 (pcurve ranges). N6 is about what the borrowed key will do later.

**F6: derived from the definition, not fitted to OCCT?** The math, yes. I re-derived the six equations: each tangency point on its support, both in the section plane, and the two centres `x_i − s·r·m_i` equal. `section_circle` solves exactly those. The finite-difference Jacobian cannot change the answer, because acceptance is on the residual (< 1e-10), and a section that does not converge is a fail, never a pass. No constant was tuned and `tolerances.toml` is unchanged. The exact fixture owes nothing to OCCT, and F6 measures 5e-11 on it. Two things to keep in view:
- The edge-normal family *is* OCCT's construction. A circle in the plane normal to the edge, tangent to the supports' traces, is how I remember `BlendFunc_ConstRad` (not checked against source in this session), and N2 shows the agreement to 1.5e-8. So F6 is independent of OCCT in how it computes, not in what it accepts as correct. That was Xandor's decision in H4, and the design note should say it in those words. A kernel that takes its sections in some third plane fails F6.
- Accepting either family, on untrimmed supports, with fillet–fillet seams unscored, is what N1 goes through.

*One family per face:* implemented as described and tested at sample level. See N8 for what it does and does not guarantee.

*The 9.4e-6 margin:* a calibration problem. See N2.

**Are F1's role and eligibility decided from the case and base only?** Yes.
- `scoring_eligibility(case, base, locator_tol)` takes no result. It uses the locator and `analyse_edge`, both on the base.
- F1's role is a constant in `judge/score/roles.py`. `case_passes` raises if a scored check is missing and counts `error` as not-pass.
- Every `n/a` in the F-checks comes from `case.expect.outcome`.
- What the result does decide: which requested edges a new face is tested against (proximity), which family each face is tested as (by design), and where the faces are (N8). None of these can turn a fail into a pass for a face that fits no blend.

The gap is in what eligibility covers, not in what it reads: a same-kind corner is `scored`, and the checks cannot tell a vertex blend from a mitre there (N1).

**Are the new known-good fixtures correct by construction?** Yes, all of them. None uses a fillet algorithm.

| Fixture | Why it is exact | Independent check I ran |
|---|---|---|
| `parallel_mixed_box()` | Two tangent arcs in an extruded profile: centres `(r_top, H − r_top)` and `(r_bottom, r_bottom)` | Volume removed equals the sum of two closed forms to 2e-15 |
| `l_bracket(concave_r)` | Arc centre `(T + r, T + r)`, tangent to `z = T` and `y = T` | Volume equals minus the closed form to 2e-14 |
| `twisted_wedge(r)` | In each plane x = const the two traces are straight lines at angle `t`, `tan(t/2) = h`. The tangent circle has centre `(r/h, r)` and contacts `(r/h, 0)` and `(r/h)(cos t, sin t)`. With middle control point on the sharp edge the weights satisfy `w₁² / (w₀·w₂) = h²/(1 + h²) = sin²(t/2)`, which is the condition for a circular arc. Every row is a polynomial of degree ≤ 4 in x, so the degree-5 patch is exact | Blend samples on the closed-form circle to 2e-15, in-plane normal radial to 1e-15, support samples on the ruled face to 4e-15, volume against `r² ∫ (1/h − (π − 2·atan h)/2) dx` to 7e-9 relative |
| `half_round_bar(r)` | Centre `(√((Rc − r)² − r²), r)`: `r` above the flat and `Rc − r` from the axis, so tangent to both | Volume against a loop integral over the three exact arcs, to 9e-12 (the limit of my quadrature) |
| `end_on_support_box()` | Intersection of two exact rounded prisms whose fillets don't meet (W = 8.5 > 2r) | Volume equals two closed forms to 6e-15; every edge is a line or a circle |
| `as_nurbs(...)` | Exact rational conversion of exact shapes | Volume unchanged |

Two notes.
- `twisted_wedge` is closed by `BRepBuilderAPI_Sewing(1e-6)`. The surfaces come from formulas, but the topology comes from OCCT's sewing. Atlas finding A (`rv-twisted-wedge-r2`: stock OCCT returns an invalid solid) already carries a caveat about unusual input. I did not investigate whether the sewn base is the cause, and it should be ruled out before that case is counted as kernel work.
- The known-bad for the one-family rule exists at sample level only (D-32 says so). No known-bad exists for a wrong vertex blend. N1 supplies two.

---

## 5. What I checked and found correct

By inspection unless a measurement is cited above.

- **H1.** F1 has no path that moves a failing face out of `failed`. `near_mixed_kinds` is a label. Eligibility compares `(radius, convexity)` from `analyse_edge`. I looked for other ways a face could pass as another edge's blend (parallel edges with swapped radii; a face near two edges): it has to lie on that edge's blend surface, which is then correct geometry.
- **H2.** The five conditions define the gap in the normal plane of the ball-centre curve, bounded by the two supports, the ball and the contact directions. A point that does not converge is not forgiven. I tried to use the allowance for material that should not be there. A fin past the end face needs a cap, which is a new face and fails F6. Kept faces can only lie on base surfaces, and in the region the only such surfaces are the supports and the face the fillet ends on.
- **H3.** V5 reads vertices orientation-free (`TopExp::FirstVertex(e, False)`), so a reversed edge is compared with the right ends. Degenerate edges are measured through their pcurves. With V3 (vertex count) and F3 (pcurves against the 3D curve, ends included) the 3D boundary is bounded as D-31 claims.
- **F6 sample tests.** The radius residual is a pure distance in the section plane. The normal test uses only the in-plane part, which is right: a blend whose centre moves along the edge has a normal component along the edge. A surface whose samples all lie on the section circles is the blend surface, so its normal cannot be chosen freely.
- **`analyse_edge` change** (probe must land on the surface). Loosens nothing: it turns an `error` on a valid base into an answer.
- **Rules.** `tolerances.toml` and `corpus/hidden/` are untouched across #8–#13. Nothing outside `judge/brep/` imports OCP. The frozen cases are visible and hand-built, and the recipes rebuild them.

Review-1 items not re-examined: M1–M5 and L1–L9 are unchanged by this stack. M1–M3 are now pinned by strict xfails, which is the right way to carry them.

---

## 6. Suggested order of work

1. **N1.** Decide the rule for same-kind corners (score fillet–fillet tangency there, or mark them `diagnostic`). Add the two mitres as known-bad. Do this before the baseline run: it changes which class Phase 3 targets.
2. **N2 and N6.** Named keys for V5, F6 and F5 first. Then calibrate with the sliced-cylinder family in the known-good set, and decide whether a tighter kernel approximation constant counts as improvement.
3. **N3, N4** together with review 1's M3: all three are the free-form path.
4. **N5**, then the rest as convenient.

---

## 7. How to rebuild the shapes

All from `tests/fixtures/builders.py` and stock OCP calls. Nothing here uses a hidden case.

- **N1, mitre.** For each requested straight edge between planes with outward normals `n₁`, `n₂` and unit tangent `T = n₁ × n₂ / |n₁ × n₂|`, at an edge point `p`: centre `c = p + x` with `n₁·x = n₂·x = −r`, `T·x = 0`. Contact points `c + r·nᵢ`; `uᵢ` is the unit vector from contact `i` to `p`. The rounded wedge is the union of the half-spaces `{(q − c)·u₁ ≤ 0}` and `{(q − c)·u₂ ≤ 0}` and the cylinder of radius `r` about the line through `c` along `T`, long enough to pass through the whole part. The result is the base intersected with every edge's rounded wedge (`BRepAlgoAPI_Fuse` and `Common`). For the box corner use `corner_locators()`; for the pyramid load the frozen case.
- **N2.** `sliced_cylinder(tilt=…)` and `sliced_cylinder_locator(tilt=…)`, `BRepFilletAPI_MakeFillet` with `SetParams(Tang, Tesp, T2d, TApp3d, TolApp2d, Fleche)`. `(1e-2, 1e-4, 1e-5, 1e-4, 1e-5, 5e-5)` reproduces the default residuals to three digits. The rows of the first table use `TApp3d = TolApp2d` = 1e-5 and 1e-6 with the rest as default, and `(1e-3, 1e-6, 1e-7, 1e-7, 1e-7, 5e-7)` for the last. The scale rows multiply `R`, `h`, `z` and `r` by `k`.
- **N3.** `cut_by_plane(twisted_wedge(), (22, 0, 0), (1, −0.35, −0.5))` as base and the same cut of `twisted_wedge(2.0)` as result; locator midpoint `(11, 0, 0)`, tangent `(1, 0, 0)`. Second row: the base through `as_nurbs`. The leaning-back variant uses normal `(1, 0.35, 0.5)`.
- **N4.** N2's stock result at r = 1.5, tilt 0.5; look at the first and last F2 sample on the fillet–cylinder seam.
- **N5.** On a copy of `filleted_box(4)`: for the 40 mm seam edge at y = 4, z = 20 and each of its two faces `f`, `BRep_Builder().Range(e, f, t0, t1 − 0.05)`, then `BRep_Builder().Range(e, t0, t1, True)` to restore the 3D range. Vary `SameRange`, `SameParameter` and the declared vertex and edge tolerances.
- **N7.** Twisted wedge, r = 2, station x = 3: 39 points on the circle of radius `r + 1e-4` about `(r/h, r)`, on the arc facing the sharp edge; call `in_blend_gap` with `tol = 1e-5`.
