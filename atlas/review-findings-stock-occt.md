# Stock OCCT findings from the oracle review

**Status:** pre-Atlas. Failure Atlas v1 (J3) is built from a baseline run over the generated corpus. This file records what turned up by hand during the oracle review (`docs/oracle-review.md`) and the fixes that followed, so nothing is lost before the generator exists.

**Stock kernel:** cadquery-ocp 8.0.1.1.0, `BRepFilletAPI_MakeFillet`, in-process.
**Judge:** the commit this file is in. Checks V1–V5, F1–F7, A1, M1–M3; F1 is diagnostic, F6 requires each blend face to fit one family throughout (`docs/judge-design.md` D-32), and F2 scores the seams between blends at full corners, where every sharp edge of a base vertex is requested with one radius and convexity (D-33). F7 limits how fast the normal may turn inside a blend face (D-36).
**Tolerances:** `judge/tolerances.toml` as locked (1e-5 mm, 1e-4 rad). Nothing here was tuned to make a result pass or fail.
**Numbers:** `atlas/review-stock-occt.json`, written by `python tools/freeze_review_cases.py --measure`. `pytest -m corpus tests/test_corpus_review_cases.py` re-runs stock OCCT and compares every status.

All seven cases are frozen in `corpus/visible/rv-*`. They were built by hand, so there is no generator seed: `tools/freeze_review_cases.py` is the recipe (deterministic builders, parameters in the script and in each `case.json`). All expect `success`. None is a hidden case.

M1–M3 numbers differ from the review's table because a variant's rotation and scale are derived from the case id, and these ids are new.

## Summary

| Case | Class | Eligibility | Stock OCCT | Scored checks that fail | F1 (diagnostic) |
|---|---|---|---|---|---|
| `rv-pyramid-apex-r1p5` | vertex_blend | scored | returns a solid | **F6**, **F7** 4.6e-2 rad, **F2** 2.9e-3 rad, **F3** 1.7e-4, **M1** 7.1e-5, **M2** 3.3e-4, **M3** 1.2e-4 | fail, 3.2e-2 |
| `rv-twisted-wedge-r2` | single_edge | scored | returns an **invalid** solid | **V1**, **V2**, **V4** (negative volume), and F2, F6, M2 as a consequence | fail |
| `rv-thin-box-touching-fillets-r4` | face_consumption | scored | **refuses** (`IsDone()` false) | (no result) | |
| `rv-lbracket-oblique-end-r2` | single_edge | scored | returns a solid | **F3** 4.8e-5 | pass, 0 |
| `rv-sliced-cylinder-r2` | single_edge | scored | returns a solid | **F3** 1.3e-5 | fail, 1.2e-2 |
| `rv-fused-cylinders-r1` | boolean_then_fillet | scored | returns a solid | **M2** 2.1e-5 | fail, 1.3e-3 |
| `rv-lbracket-convex-concave-r2` | vertex_blend | diagnostic | returns a solid | F3 2.7e-5, F6, F7, M1 4.6e-2, M2 1.5e-3; F2 **errors** (Judge, review M3) | fail, 1.9 |

V5 (edge ends on vertices) passes everywhere a solid comes back, worst 6e-13, while the same files declare vertex tolerances up to 1.7e-3.

## Three kinds of finding

### A. Wrong or missing results (kernel work)

**`rv-pyramid-apex-r1p5`: four edges meeting at an apex.** Square pyramid, base 20, height 15, all four apex edges at r = 1.5. Same radius and convexity on every edge, so the case is scored. The four edge fillets are exact cylinders and pass. The apex patch is a B-spline that fits neither blend family: 3.2e-2 mm by the rolling-ball measure. It isn't tangent to the four cylinders either: the seams kink by up to 2.9e-3 rad (tolerance 1e-4), over tolerance on half their length (F2; every sharp edge at the apex is requested alike, so the blends must be smooth there). Inside, the patch turns by up to 0.74 rad/mm, where the ball turns by 1/r = 0.667 (F7). A ball of radius 1.5 touching all four faces exists by symmetry, so a clean answer exists: four cylinders and a sphere cap. Built exactly, it passes every check. The result also moves when nothing meaningful changes: 7.1e-5 mm under rotation, 3.3e-4 under scaling, 1.2e-4 when the edges are listed in another order (sampled values, so lower bounds). And its seams gap by 1.7e-4, in a file that declares vertex tolerances up to 1.7e-3. This is the default Phase 3 class (vertex blends with 3+ edges) failing on its simplest 4-edge member.

**`rv-twisted-wedge-r2`: a valid base, an invalid result.** The base is the review's twisted wedge: a straight edge between a plane and a twisted ruled face, wedge angle 62° to 113° (`tests/fixtures/builders.py::twisted_wedge`). It passes V1–V5. Stock OCCT's blend *surface* is right: within 4.2e-6 mm of the exact edge-normal blend. But the solid it is delivered in fails OCCT's own `BRepCheck_Analyzer` (V1), has 4 edges not shared properly (V2) and integrates to a negative volume (V4). Same outcome at r = 0.5, 1 and 3, after `ShapeFix_Shape` on the base, and with the base converted to NURBS. Caveat: the base is sewn from hand-written Bézier patches, which is unusual input; it is nevertheless valid by every check we have, OCCT's included.

**`rv-thin-box-touching-fillets-r4`: a feasible case refused.** Box 40 × 8 × 20, r = 4 on the front-top edge and on the right-back vertical edge. The two fillets meet in exactly one point on the top-right edge, which is consumed entirely. A valid result exists: built exactly (intersection of two rounded prisms), it passes V1–V5, F1 and F3–F6 (F2 trips on review finding M1, a Judge issue). Stock OCCT reports not done. At width 8.5 stock OCCT succeeds. It is a boundary case, and the expected outcome is settled: **`success`** (Xandor, 2026-12-21), because a valid result exists. The lip case below is a different question and stays open.

### B. Accuracy at the tolerance (calibration input, not yet kernel bugs)

Where OCCT approximates (B-spline blends, intersection edges) the tolerances it declares in the result are 7e-5 to 1.4e-4, and the Judge's 1e-5 tolerances land just under that band.

| Case | Measure | Value | Tolerance | Largest vertex tolerance OCCT declares |
|---|---|---|---|---|
| `rv-lbracket-oblique-end-r2` | F3 seam gap, fillet against the slanted end face | 4.8e-5 | 1e-5 | 7.1e-5 |
| `rv-sliced-cylinder-r2` | F3 seam gap | 1.3e-5 | 1e-5 | 9.6e-5 |
| `rv-sliced-cylinder-r2` | F6 radius residual | 9.4e-6 (pass) | 1e-5 | |
| `rv-fused-cylinders-r1` | M2, scaled variant vs original | 2.1e-5 | 1e-5 | 1.4e-4 |
| `rv-fused-cylinders-r1` | M1, rotated variant vs original | 9.6e-6 (pass) | 1e-5 | |
| `rv-fused-cylinders-r1` | F6 radius residual | 5.9e-6 (pass) | 1e-5 | |

`rv-lbracket-oblique-end-r2` is the cleanest of these: both surfaces are exact (F1 and F6 measure 0), and the only defect is one edge whose 3D curve and pcurves disagree by 4.8e-5. The others sit within a factor of two of the tolerance on either side. Per CLAUDE.md the checks stay as they are; whether 1e-5 is the right number for approximated geometry is for the Phase 1 calibration task, and these four cases belong in its known-good/known-bad evidence.

### C. Diagnostic

**`rv-lbracket-convex-concave-r2`.** A convex and a concave edge meeting at a vertex, same radius. `diagnostic` by D-18: the vertex patch has no rolling-ball definition, so F1 and F6 failing on it is expected and not scored. Still worth recording: the result differs from its rotated variant by 4.6e-2 mm and from its scaled variant by 1.5e-3, while reordering the edges changes nothing (5e-10). An OCCT-based cross-check of the rotation number gives 4.5e-2; both measures can overestimate at this patch's collapsed corner (review M3), so treat it as likely real and unconfirmed. F2 reports `error` here; that is the Judge's own M3 and is pinned by a strict xfail in `tests/test_review_fixtures.py`.

## Stock OCCT builds edge-normal blends, not ball envelopes

Not a failure, but it decides how the others are read. On every edge where the angle between the supports varies, stock OCCT fails F1 (the true rolling-ball envelope) by 1e-3 to 1e-2 mm and passes F6, whose edge-normal family was derived from the definition and checked against a blend written down from formulas. On the twisted wedge its surface is within 4.2e-6 mm of that exact blend. See D-32.

## Seen in the review and not frozen

| What | Why not |
|---|---|
| Lip case: profile (0,0)-(30,0)-(30,18)-(3,18)-(3,20)-(0,20) extruded 40, r = 4 on the lip's outer top edge. Stock OCCT refuses; r = 2 passes everything. | The fillet would consume the lip's top face. Whether the expected outcome is `success` or `infeasible` is undecided (review M4), and a case can't be frozen without an expected outcome. |
| Box corner with radii (4, 3, 2) and (4, 4, 2). Stock OCCT passes everything except F1/F6 on the corner patch. | Diagnostic by D-18, nothing fails that is scored, and it is already a test (`tests/test_fillet.py`). |
| Box 40 × 8.5 × 20, the pair of edges above with the fillets 0.5 mm apart. Stock OCCT fails only F2. | That is the Judge's false fail (review M1), not a stock failure. Pinned in `tests/test_review_fixtures.py`. |

## Judge limits that colour these numbers

- Hausdorff (M1–M3) is sampled, 200 points per face. On the pyramid's apex patch 300 interior samples give 9.7e-5 where the check reports 7.1e-5. Reported values are lower bounds.
- Projection onto free-form patches is Gauss–Newton from a seed grid with no convergence flag (review M3). It overestimates rather than underestimates; on the pyramid it agrees with OCCT's extrema to 1e-14 on the check's own samples and is the tighter of the two elsewhere.
- F2's false fail on end caps (M1) and F5's on curved supports (M2) are open.
