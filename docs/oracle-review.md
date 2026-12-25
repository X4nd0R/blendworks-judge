# Oracle math review: checks, oracles, eligibility

**Reviewed:** `judge/checks/`, `judge/oracles/`, `judge/score/eligibility.py`, plus the geometry they rest on (`judge/geom/`, `judge/brep/model.py`) and the fixtures in `tests/fixtures/`.
**At:** `deced08` (head of PR #6, which stacks #2–#6). **Date:** 2026-12-21.
**Reviewer:** an independent session that wrote none of this code. Nothing was changed except this file.

Every finding marked *measured* was reproduced by running the Judge at `deced08` on a shape I built for the purpose. The shapes are described precisely enough to rebuild as fixtures. Findings marked *by inspection* come from reading the code and were not run.

---

## Summary

The core math is right. The rolling-ball formulation in F1, the closed forms in `oracles/analytic.py`, the Euler–Poincaré count in V3 and the volume integrator all check out, and every known-good fixture is correct by construction.

The problems are at the edges of that math, and four of them matter before calibration:

1. **A wrong result can pass every check in a scored case.** F1's "mixed-radius corner" leniency is triggered by the result, and it is wider than the eligibility rule that is supposed to keep such cases out of scoring.
2. **A correct result fails F5 on every concave fillet that runs out through an end face.** That is the plainest concave case there is (the inner edge of an L-bracket).
3. **Nothing independent checks that edges meet at vertices.** V1 measures against tolerances the runner writes into its own result, so a runner can declare a gap acceptable.
4. **Stock OCCT's fillet is not a true rolling-ball surface when the wedge angle varies along the edge.** F1 is right about that, and it means most non-trivial families will fail at baseline for a reason no robustness patch can fix. The 1e-5 tolerances also sit at or below stock OCCT's own approximation noise on free-form blends. Both need a decision from Xandor before calibration.

Ranked list:

| # | Severity | Check | Finding | Evidence |
|---|---|---|---|---|
| H1 | High | F1, eligibility | Wrong blend passes all checks in a `scored` case | measured |
| H2 | High | F5 | Correct concave straight-edge fillet fails | measured |
| H3 | High | V1, F3 | Vertex gaps are bounded only by runner-written tolerances | measured |
| H4 | High (decision) | F1, F3, M1–M3 | Definition and tolerances vs what stock OCCT produces on free-form blends | measured |
| M1 | Medium | F2 | Correct result fails when one fillet ends on another requested edge's support | measured |
| M2 | Medium | F5, F4 | Flat-wedge contact estimate fails correct fillets on curved supports, depending on where samples land | measured |
| M3 | Medium | F2, distances | Free-form projection sticks at degenerate patch corners; F2 errors on a stock OCCT vertex blend | measured |
| M4 | Medium | F1, F2 | Face-consumption cases cannot pass as designed | by inspection |
| M5 | Medium | M1–M3 | Variants are identifiable to the runner; requirement on the pipeline | by inspection |
| L1–L9 | Low | various | See §4 | mixed |

---

## 1. High

### H1. F1 excuses faces based on the result, and more widely than eligibility allows

**What the code does.** In `f1_rolling_ball`, a new face that fails the rolling-ball test is moved from `failed` to `unverified_mixed` when the requested edges it is "near" have more than one `(radius, convexity)` pair. F1 then passes as long as each edge has some other verified face. D-18 accepts this because `scoring_eligibility` is meant to keep such cases out of scoring.

The two rules do not match:

| | F1's excuse | Eligibility's `diagnostic` |
|---|---|---|
| Decided from | **the result** (which result faces have a sample within 1.25 × contact distance of which edges) | case and base |
| Edges must share a vertex | no | yes |
| Convexity counts as a difference | yes | **no** (radii only) |

So there are scored cases where the excuse is live, and in those the runner chooses which faces get it. This breaks the rule in D-11 and D-18 that leniency is decided from the case, never from the result.

**Measured, gap A (different radii, no shared vertex).** Box 40 × 30 × 5. Front-top edge at r = 2.9, front-bottom edge at r = 2.0, as two radius groups. The edges are parallel and share no vertex, so the case is `scored`.

Wrong result, built by construction: the bottom edge is filleted exactly. The top edge has the exact arc only for the last 1 mm of its 40 mm. The other 39 mm is a parabolic blend (quadratic Bézier through the same two contact lines, tangent to both faces there).

| | |
|---|---|
| V1–V4, F1–F5 | all `pass` |
| A1 | `n/a` (no closed form for mixed radii) |
| M1–M3 | `pass` (a consistent runner passes trivially) |
| Deviation of the junk surface from the true fillet | 0.176 mm (17,600 × `radius_tol`) |
| Volume error | 15.7 mm³ |
| F1 detail | both junk faces in `unverified_mixed`, `failed` empty |

The 1 mm of true fillet satisfies coverage. The parabola is tangent, so F2 passes. F4 only needs half the ideal gap. F5 has nothing to say about new faces.

**Measured, gap B (same radius, convex + concave at a shared vertex).** L-bracket (legs 30 × 20, thickness 8, length 40). Requested: the concave inner edge and the convex edge on the end face that meets it at a vertex, both r = 2, one group. One radius, so eligibility returns `scored` without looking further. Stock OCCT's result has a B-spline patch at the shared vertex with F1 residual 1.92 mm, reported as `unverified_mixed`, and F1 passes. That patch is exactly the kind D-18 says nothing checks, in a case that counts.

**Suggested fix.** Take the leniency out of F1. A failing new face is `fail`, always. Whether a case's F1 verdict counts is then decided in one place, `scoring_eligibility`, from the case and base only. Eligibility must cover every configuration where a non-rolling-ball patch is legitimate: at minimum, compare `(radius, convexity)` rather than radius alone. If per-face reporting is still wanted for diagnostics, keep `unverified_mixed` as a label inside a failing result.

The missing fixture is a known-bad for the excuse itself: a junk face in a mixed case must not pass a scored case.

### H2. F5 fails every correct concave fillet that ends on a face

**What the code does.** F5 part (b) requires every "kept" result face to lie inside the trimmed base face it sits on. A concave fillet *adds* material. Where it runs out through an end face, that end face grows by the fillet's cross-section. The grown part is correct and lies outside the base face.

**Measured.** L-bracket as above, single concave inner edge, r = 2.

| Result | V1–V4 | F1–F4 | A1 | F5 |
|---|---|---|---|---|
| Exact by construction (tangent arc in the profile, extruded) | pass | pass | pass (closed form, negative) | **fail**, 0.18 mm |
| Stock OCCT | pass | pass | pass | **fail**, 0.18 mm |

Both end caps are reported as `kept_faces_outside_base`. The existing suite misses this because its only concave fixture is a closed circular edge, which has no end faces.

Every open concave edge is affected, for every kernel. It can't cause a regression signal, but it zeroes the pass rate of a whole population and would mislead the Failure Atlas.

**Suggested fix.** In (b), a kept-face sample outside its base face is acceptable only if it lies in material a concave requested fillet adds: on the base surface, and at least `r` from that edge's ball-centre curve. Everything else stays strict. Add the L-bracket as a known-good fixture for F1–F5 and A1.

### H3. No independent bound on vertex gaps; V1's threshold is set by the runner

**What the code does.** `BRepCheck_Analyzer` (V1) accepts a shape when its geometry agrees to within the tolerances stored *in that shape*. Those are written by the runner. V2 and V3 are purely topological: they count shared edges, not whether the edges' curves meet. F3 compares each edge's 3D curve with its own pcurves, which catches gaps along an edge but not gaps between consecutive edges at a vertex. Nothing checks that trimming loops close.

**Measured.** Exact filleted box (40 × 30 × 20, r = 4). The seam edge between the fillet and the top face is shortened so it stops short of its vertex.

| Gap | Vertex tolerance in the result | V1 | V2–V4, F1–F5 | A1 |
|---|---|---|---|---|
| 0.001 mm | 1e-7 | fail | pass | fail |
| 0.001 mm | 2e-3 | **pass** | pass | fail |
| 0.05 mm | 0.1 | **pass** | pass | fail |

A1 notices because the open loop changes the volume integral, but A1 exists only for closed-form families. For every other case a 0.05 mm hole (5,000 × `seam_tol`) passes everything.

This matters for the threat model in `04_JUDGE_PROTOCOL.md`. A kernel patch that makes a fillet "succeed" by inflating tolerances is the classic way to fake robustness in OCCT, and the program overview names "a solid that's almost watertight" as the failure it exists to catch. Stock OCCT results in this review carried vertex tolerances up to 1.8e-3.

The comment on `UV_SNAP` in `brep/model.py` says real gaps are "F3 territory". They are not: F3 never looks at loop closure.

**Suggested fix.** Add an independent closure measurement, in F3 or as its own check. At each vertex, the stored point, the end of every incident edge curve, and the end of every incident pcurve mapped through its surface must agree within `seam_tol`. Also record the largest stored tolerance in `measured`, so inflated tolerances are visible in the Atlas even where the geometry happens to agree. Known-bad fixture: the shortened edge above with tolerance 2e-3.

### H4. What stock OCCT produces vs what F1, F3 and M1–M3 demand (needs a decision)

This is not a math error. F1 does what the spec says. The numbers below are what calibration will run into, and they change what the Phase 3 gate measures.

**Measured on stock OCCT (cadquery-ocp 8.0.1), all cases `scored`:**

| Case | Blend surface | F1 residual | F2 angle | F3 gap | M1 / M2 | OCCT edge tol |
|---|---|---|---|---|---|---|
| Box edge, turned part, 3-edge box corner | cylinder / torus / sphere | ~1e-15 | ~1e-15 | ~1e-15 | ~1e-14 | 1e-7 |
| Quarter-ellipse prism, edge between elliptic side and end cap, r = 1 | B-spline | 3.1e-6 | 2.7e-7 | 1.5e-7 | ~1e-13 | 7e-6 |
| Cylinder R = 10 cut by a plane tilted 0.5 rad, elliptical edge, r = 2 | B-spline | **1.2e-2** | 1.5e-5 | **1.3e-5** | 5e-13 / 6.1e-6 | 3e-5 |
| Two fused cylinders (R = 6 and R = 4, axes crossing at 90°), both intersection edges, r = 1 | B-spline | **1.3e-3** | 4.5e-5 | 5.2e-6 | 9.6e-6 / **1.2e-5** | 5e-5 |
| Square pyramid, 4 edges at the apex, r = 1.5 | B-spline | **3.2e-2** | 1.5e-15 | **1.6e-4** | **6.8e-4** / **2.5e-4** | 1.8e-3 |
| L-bracket, convex + concave at a vertex, r = 2 | B-spline patch | (excused, H1) | error (M3) | **2.7e-5** | not run | 1e-4 |

Bold values fail at the current tolerances (1e-5 mm, 1e-4 rad).

**Point 1: stock OCCT's blend is not a ball envelope when the wedge angle varies.** On the tilted-cylinder case I checked this a second way that uses no normals and none of F1's code. The true ball-centre curve is the intersection of the offset cylinder (radius R − r) and the offset plane. Every point of a true rolling-ball fillet is exactly `r` from that curve. Stock OCCT's surface is off by up to **2.9e-3 mm**, and its normals differ from the true radial direction by up to 6.5e-3 rad. The surface's own normals agree with finite differences to 1e-7 rad, so this is the surface's shape, not evaluation noise.

My understanding, from memory of OCCT's `BlendFunc_ConstRad` and not verified against source in this session, is that OCCT builds circular sections in planes normal to the *edge*, which coincides with a ball envelope only where the wedge angle is constant along the edge (prisms, parts of revolution). Whatever the mechanism, the measurement stands. The result is tangent to both supports (F2 passes) and has circular sections, but it is not the surface F1 defines.

Consequence: on every family where the wedge angle varies, stock OCCT fails F1 by two to three orders of magnitude, and so will any patched OCCT that keeps OCCT's blend definition. The hidden-set pass rate on those families cannot move, so the "≥ 15 points" gate would be measuring only the constant-angle families.

Per CLAUDE.md this is a finding for the Failure Atlas, and F1 must not be loosened to hide it. The decision for Xandor is what "correct" means for scoring:
- **(a) True rolling ball** (today). Honest, but OCCT fails by definition on most of the corpus. Those families then need to be reported separately from robustness failures.
- **(b) Constant-radius tangent blend**, checked independently some other way (for example: tangent to both supports, every section normal to the base edge is a circle of radius `r` within tolerance). This matches what OCCT, and to my knowledge most kernels' "constant radius" fillets, aim for on these edges. It would be a new check with its own fixtures, not a looser F1.

**Point 2: F1's residual is not a pure distance.** `c = p − s·r·n` adds the surface's position error and `r ×` its normal error. On the tilted-cylinder case that is 1.2e-2 reported against 2.9e-3 of actual position error. `radius_tol` is documented in mm, but for an approximated surface the normal term dominates and scales with `r`. If F1 stays as is, the calibration notes should say so. A cleaner split is a position test against the independently computed centre curve, plus a normal test in radians.

**Point 3: 1e-5 is at stock OCCT's noise floor for approximated blends.** Where OCCT approximates a blend it stores edge tolerances of 1e-5 to 1e-3 (table), and F3, M1 and M2 land between 5e-6 and 7e-4. On the fused-cylinder case M1 passes at 9.6e-6 and M2 fails at 1.2e-5: a coin flip around `meta_tol`. The spec says to calibrate on stock OCCT single-edge cases. Those are all analytic (residuals ~1e-15), so calibrating on them alone would lock in tolerances that no free-form blend meets. Calibration needs free-form stock cases in the known-good and known-bad sets.

For comparison, double precision and `Precision::Confusion()` are not the constraint anywhere: exact fixtures measure 1e-15 to 1e-12, the same geometry stored as NURBS measures ~1e-14, and a boolean base's own edges agree to 1.8e-7.

**Point 4: genuine stock OCCT observations for the Atlas.** The pyramid apex result changes by 6.8e-4 mm under rotation and 2.5e-4 under scaling. Those are real inconsistencies at any plausible tolerance. Stock OCCT also refuses a box 40 × 8 × 20 with r = 4 on the front-top and right-back vertical edges (the two fillets exactly touch), and the lip case in M4. None of these are frozen into `corpus/` here, since this review changes no other files; the parameters above are enough to rebuild them.

---

## 2. Medium

### M1. F2 fails a correct result when a fillet ends on another requested edge's support

F2 scores any seam between a new face and a kept face that lies on "a support of an edge the new face is near". A fillet's end cap is not a tangent seam. But if the face it ends on is a support of a *different* requested edge, and the fillet is within 1.25 × contact distance of that edge, the end-cap seam is scored and fails at 90°.

**Measured.** Box 40 × 8.5 × 20, r = 4, front-top edge and right-back vertical edge (no shared vertex, `scored`). Exact by construction (intersection of two exact filleted prisms) and stock OCCT both give V1–V4, F1, F3–F5 `pass` and **F2 `fail`** with two seams at π/2. With width 30 the same pair passes. The window is narrow (here 2r < W < 2.25r), but "near-infeasible radii" sweeps aim straight at it.

**Suggested fix.** A new–kept seam is a contact seam for edge `k` only if the new face is a verified fillet face *of edge k* (some samples fit `k` in F1), not merely near it.

### M2. Contact distance is estimated from a flat wedge

`contact_distance = r / tan(α/2)` and `gaps = r / sin(α/2) − r` are exact for two planes. They drive F5's "far" zone (1.5 ×), F1's attribution (1.25 ×) and F4's threshold. On a support that curves across the fillet's cross-section the true footprint is larger.

**Measured.** Half-round bar (radius 6, length 40), fillet where the flat meets the round, exact tangent arc by construction:

| r | True contact on the round (chord from edge) | 1.5 × flat estimate | F5 |
|---|---|---|---|
| 1.0 | 1.21 | 1.50 | pass |
| 2.0 | 3.11 | 3.00 | pass (no sample in the band) |
| 2.1 | 3.37 | 3.15 | **fail**, 2.0e-3 |
| 2.2 | 3.65 | 3.30 | pass (no sample in the band) |
| 2.5 | 4.65 | 3.75 | **fail**, 3.3e-2 |

Everything else passes in all five rows. The verdict flips with where the 20 × 20 sample grid happens to fall, which is worse than a consistent failure: the same kernel can pass and fail neighbouring cases for no geometric reason.

**Suggested fix.** Compute the footprint from the base instead of estimating it. At stations along the edge, solve for the ball centre (signed distance `−s·r` to both untrimmed supports, in the plane normal to the edge), project it onto each support, and take the contact distance from that. It is the same independent math F1 already uses.

### M3. Free-form projection sticks at degenerate patch corners

`SampledSurf.project` is undamped Gauss–Newton from the nearest of 41 × 41 seeds. If an iterate lands where `S_u × S_v = 0`, the determinant is zero, the step is forced to zero and the point stays there. There is no convergence flag, so callers cannot tell.

**Measured.** Stock OCCT's vertex patch in the L-bracket case is a triangular B-spline with one collapsed side (its standard corner form). For a point lying on the patch's own boundary at 99.2% of the way to the collapsed corner, the projection returns the corner itself, 3.7e-2 mm away. F2 then raises `singular normal` and reports `error`, which counts as not-pass.

Other effects, by inspection: every distance through this path is an upper bound, not "exact" as the docstrings in `geom/distance.py` say. Overestimates push F5 and M1–M3 towards false fails and F4 towards false passes. `signed_distance_to_surface` on a free-form *support* is clamped to the face's UV window + 5%, which is not the untrimmed surface F1 assumes.

The reassuring part: I converted the exact filleted box and the base box to NURBS and re-ran everything. All checks pass with residuals ~1e-14, A1 to 1e-14 relative. The free-form path is sound on well-behaved patches. It is the degenerate corner, exactly where vertex blends live, that breaks.

**Suggested fix.** Damp the iteration and step off singular points; return a convergence mask and turn non-convergence into `error` with a clear message rather than a silent wrong distance; add fixtures (NURBS-converted exact shapes as known-good, and a triangular patch).

### M4. Face-consumption cases cannot pass F1 or F2 as designed (by inspection)

F1 measures the ball centre against the two supports of the *located base edge*. F2 requires a tangent seam on *both* of those supports. In a `face_consumption` case the ball leaves a support and rolls on its neighbour, or a support disappears entirely. A correct result then has fillet faces that fit neither original support pair (F1 `fail`) and no kept face on the consumed support (F2 `fail`, "lack a tangent seam on a support face").

Not demonstrated: on the probe I tried (a 3 mm lip, r = 4) stock OCCT refuses. With r = 2 it succeeds and all checks pass. Until the checks know which faces the ball may legitimately touch, this family should be `diagnostic`, or its expected outcome reviewed case by case. As it stands it would score ~0% for every kernel and look like the obvious Phase 3 target for the wrong reason.

### M5. M1–M3 depend on the runner not recognising a variant (by inspection)

The checks themselves are correct: the transform bookkeeping, the back-mapping and the "judge in the larger frame" rule for M2 are right. Two things they rely on are outside this PR and need to be requirements on J2:

- **Variants are labelled.** The variant's `case.json` carries `id = <original>-m1|-m2|-m3`, and the runner reads `case.json`. The docstring says variants "are not derivable from anything the runner sees"; the id says otherwise. If the runner can also reach the original case's inputs or outputs (all cases are mounted in one execute container, and `/out` is one tree), it can return a transformed copy of the original result and pass M1–M3 regardless of the kernel. Variant ids should be opaque, and each run should see only its own case and its own output directory.
- **A consistent wrong answer passes.** That is inherent in metamorphic testing and fine, as long as scoring never lets M-checks stand in for F-checks.

Smaller point, *measured*: the Hausdorff sample set includes stored vertex points. A result compared with an exact rotated copy of itself fails M1 at 2e-5 if one vertex point sits 2e-5 off its surface, which OCCT allows within the vertex's tolerance. Stock results in this review had vertex points on-surface to ~1e-14, so this hasn't bitten yet. Sampling edge-curve ends instead, and bounding vertex points in the H3 check, removes it.

---

## 3. What I checked and found correct

**Oracle (`oracles/analytic.py`).** Re-derived by hand:
- Spandrel area `r²(cot(α/2) − (π − α)/2)`: kite of two right triangles with legs `r` and `r·cot(α/2)`, minus a sector of angle `π − α`. Correct.
- Spandrel centroid: kite and sector centroids along the bisector, combined by area. Correct, and it matches the textbook value at 90°.
- Box corner `r²(1 − π/4)(L₁ + L₂ + L₃ − 3r) + r³(1 − π/6)`: three prismatic runs of length `Lᵢ − r` plus the corner cube minus a ball octant. Correct for equal radii, every `Lᵢ ≥ r`, far ends sharp.
- Pappus for circular edges: correct. See L3 for its guard.
- A1's sign convention (negative for concave) is correct and tested.

**F1.** The construction is the right one: `c = p − s·r·n` with `c` at signed distance `−s·r` from both supports. The only surfaces that satisfy it are pieces of the ball envelope or of a sphere centred on the centre curve, and a sphere piece can't close a solid against kept faces without other new faces that F1 would also test. Convexity and wedge angle are derived correctly from the base (`α = π − ∠(n₁, n₂)` holds for both convex and concave edges). Wrong radius, wrong edge, chamfer, token fillet and unfilleted results are all caught.

**F2, F3, F4.** The angle uses the `atan2` form, accurate near zero. F3's same-parameter comparison is independent of stored tolerances, which is the right design and is why H3 is limited to vertices. F4(b) is sound: removing more material only increases the measured distance.

**V2, V3, V4.** Orientation composition through `TopExp_Explorer` is right. The V3 formula gives the correct genus on cylinder, sphere and torus by hand count. The volume integrator's Green's-theorem reduction and its orientation handling are correct.

**M1–M3.** Rotation sampling is uniform, the scale avoids exact binary factors, and the M3 permutation bookkeeping is right.

**Known-good fixtures: all correct by construction.** I re-derived each one:

| Fixture | Why it is exact |
|---|---|
| `filleted_box` | Arc centre `(r, H − r)`, radius `r`: tangent to the top at `y = r` and the front at `z = H − r` |
| `wedge_prism` | Arc centre at `r / sin(α/2)` along the bisector, contacts at `r / tan(α/2)` on each face; checked for α < 90° and > 90° |
| `turned_part` | Concave arc centre `(R + r, tp + r)`, convex arc centre `(R − r, h − r)`; revolved, so the faces are exact tori |
| `rounded_corner_box` | The box intersected with (inset solid grown by a ball of `r`): three slabs, three cylinders, one sphere. The over-long slabs are cut back by the intersection. No cylinder–cylinder intersection curve lands on the final boundary, so every edge is a line or circle |

None of them uses OCCT's fillet. `rounded_corner_box` relies on OCCT booleans, which is acceptable here: the result is cross-checked by the closed form (pure math) through our own integrator to 1e-12, and that agreement does not depend on OCCT's opinion of the shape.

**What the fixture set is missing** (each would have caught a finding above):

| Missing fixture | Would have caught |
|---|---|
| Known-good: open concave straight edge | H2 |
| Known-bad: junk face in a mixed-`(r, s)` case | H1 |
| Known-bad: vertex gap with inflated tolerance | H3 |
| Known-good: fillet ending on another requested edge's support | M1 |
| Known-good: support curved across the section | M2 |
| Known-good: exact shapes stored as NURBS; a degenerate triangular patch | M3 |

**Eligibility: can a runner influence it?** No, taken literally. `scoring_eligibility(case, base, locator_tol)` takes no result and reads none; its answer depends only on the case, the base and the locked tolerance. But its purpose is to guarantee that scored cases contain no unchecked patch, and it does not achieve that, because F1's leniency is result-driven and wider (H1). Two further gaps: nothing calls it yet (the scorer doesn't exist), and it raises `LocatorError` on an unlocatable case, which the scorer must treat as a case error rather than as `scored`.

---

## 4. Low

- **L1. A1 has a round-off floor** *(measured)*. The tolerance is relative to the removed volume, but the measurement is a difference of two whole-solid volumes. On exact results it passes at ΔV / V = 5e-10 with relative error 3.8e-7 (under half the tolerance) and fails at 2e-11 (1000 mm cube, r = 0.01: relative error 5.9e-6). The generator should keep ΔV / V above about 1e-8 for cases that carry `volume_removed`, or A1 should add a floor of a few ulps of the base volume.
- **L2. F1 coverage uses arg-min** *(by inspection)*. An edge counts as covered only if it is the *best* fit for some sample. Where several edges fit equally (a sphere patch), ties go to the lowest index or to rounding noise. If an edge's only verified face is a shared corner patch, coverage is decided by noise. Use "fits within tolerance" instead.
- **L3. `revolved_edge_volume` guards the wrong thing** *(by inspection)*. It rejects a centroid on the wrong side of the axis. Pappus needs the whole cross-section on one side. A rim fillet whose contact point crosses the axis is accepted with a wrong value. The guard should test the corner and both contact points.
- **L4. V3 sums genus over shells** *(by inspection)*. A solid with an extra void shell has the same total and passes V3. F1 and F5 would catch the void's faces in a `success` case; V3 should still compare the shell count with the base.
- **L5. Eligibility details** *(by inspection)*. Radii are compared with float `==`, so 4.0 and 4.0000001 count as mixed. `infeasible` cases are marked `diagnostic` although F1 is `n/a` for them and only the refusal is scored.
- **L6. Sampling** *(by inspection)*. `FaceView.sample` silently returns fewer than the 2,000 points the spec requires once the grid reaches 400 × 400, and a thin face lying diagonally in UV can get none, which turns F1, F2, F4 and F5 into `error`. F1 samples cell centres only, so it reads about 2% low at the tolerance boundary (D-17 already notes this).
- **L7. F4 probes 10%–90% of the edge** *(by inspection)*. Sharp remnants in the outer 10% are left to F1, which does catch them once H1 is fixed.
- **L8. `run_check`** *(by inspection)*. The status assertion sits outside the `try`, so a malformed check result crashes the scorer instead of becoming `error`, and `python -O` removes it.
- **L9. Tangent chains** *(by inspection)*. OCCT's `MakeFillet.Add` propagates along tangent-continuous edges. The Judge treats faces from unrequested edges as junk. Cases must list every edge of a chain, or the runner contract must say that propagation is off. This is a contract point for `04_JUDGE_PROTOCOL.md`, not a math issue.

---

## 5. Suggested order of work

1. **H1** and **H2**: small, local changes with clear fixtures. H2 unblocks every concave case; H1 closes the one path found where a wrong result scores as a pass.
2. **H3**: one new independent measurement.
3. **H4**: Xandor's decision on the definition of "correct", then calibration that includes free-form stock cases. Do this before locking `tolerances.toml`. I did not edit that file.
4. **M1–M3**, then **M4** (mark `face_consumption` diagnostic until designed) and **M5** (as J2 requirements).
5. Low items as convenient.

The stock OCCT observations in H4 point 4 belong in `atlas/` and `corpus/` once the calibration task picks them up.
