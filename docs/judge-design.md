# Judge design notes and open decisions

Living record of how the Judge is built and the choices that still need Xandor's call. Each decision has an ID so PRs and reviews can point at it. **Status** is `open` (needs a call), `proposed` (implemented as described; reversible), or `settled`.

Read with `02_JUDGE_SPEC.md` (what) and `04_JUDGE_PROTOCOL.md` (contract). This file is the *how* and the *why*.

---

## 1. Architecture

```
judge/brep/     ONLY place that imports OCP. Reads topology, evaluates surfaces/curves/pcurves.
judge/geom/     Our math, numpy only: analytic surfaces, projections, trimmed distances,
                quadrature, arc length.
judge/cases/    Case schema, loader, geometric edge locator.
judge/checks/   V/F/A/M checks. Consume judge/brep views + judge/geom math.
judge/oracles/  Closed-form answers (A1 formulas). SDF oracle (O1) later.
tests/fixtures/ Known-good shapes built by construction, known-bad variants.
```

### D-01 OCCT is a reader, not a referee (settled)

CLAUDE.md: *don't trust OCCT to check OCCT*. Enforced structurally:

- `judge/brep/` is the only package importing OCP. `tests/test_independence.py` fails the build if anything else does.
- From OCCT we take: topology (which faces, edges, vertices, how they connect, orientations), analytic surface parameters (plane/cylinder/cone/sphere/torus frames and radii), and point/derivative evaluation of curves, pcurves and free-form surfaces.
- Everything that *decides* is ours: closest-point projection, trimming (inside/outside a face), distances to trimmed faces and edges, arc length, volume (PR3), rolling-ball distances (PR4), Hausdorff (PR5).
- Our numpy surface evaluation is cross-checked against OCCT's `D1` to 1e-12 on identity, rotated and **mirrored** (left-handed `gp_Ax3`) frames (`tests/test_geom.py`).

Exception: **V1** is defined by the spec as "`BRepCheck_Analyzer` reports valid". It lives in its own module in `judge/brep/` so it's easy to audit, and V2–V4 back it with independent checks.

### D-02 Python version (open)

The spec says Python 3.12. The `bw-judge` cloud environment resolved **3.13.18** with `cadquery-ocp 8.0.1.1.0`. `requirements.txt` pins what actually ran. **Decision needed:** pin `bw-judge` (the scoring image) to 3.13 to match, or pin the cloud env to 3.12. Either works; they must match, or a scoring-only numeric difference becomes possible.

### D-03 Edge locator algorithm (proposed; must be mirrored by the runner)

`judge/cases/locator.py`. For each non-degenerate edge:

1. **Reference point.** Open edge: **arc-length** midpoint (geometry only; a parametric midpoint differs across kernels for B-splines and ellipses). Closed edge (first vertex == last vertex, e.g. a full circle at a cylinder/plate junction): the **closest point on the curve** to the locator midpoint, because a closed edge's midpoint depends on where the kernel put its seam vertex.
2. **Candidates.** Reference point within `locator_tol` of the locator midpoint.
3. **Tie-break.** Smallest angle between the edge tangent at the reference point and the locator tangent, direction-agnostic (`|dot|`).
4. **Errors, never guesses.** No candidate; best tangent more than `TANGENT_ANGLE_TOL = 1e-3 rad` off; or a second candidate whose tangent also agrees (ambiguous). Two locators naming the same edge is also an error.

Open points:
- The runner (Kernel Lab) must implement exactly this, but the Kernel side only sees docs 00/01/03/04. **Proposal:** copy steps 1–4 into `04_JUDGE_PROTOCOL.md` §4 under runner contract 1.
- `TANGENT_ANGLE_TOL` is a case-authoring sanity check, not a scoring tolerance, so it lives in code. See D-06.

### D-04 Case schema strictness and additions (proposed)

`judge/cases/schema.py` follows §2 of the spec, strictly:
- Unknown keys anywhere are errors, because a typo must not silently switch something off.
- `id` is a lowercase slug (`vb-0042`) and must equal its directory name.
- Locator tangents must be unit length to 1e-9 (rejected, not normalised).
- **Optional additions:** `expect.genus` (defaults to the base solid's genus), `expect.solids` (default 1), `seed`, `timeout_s`. The runner must ignore keys it doesn't use. **Decision needed:** OK to add these without bumping the runner contract?

### D-05 Multiple ops per case (settled 2026-12-21: radius groups, no contract bump)

**Decision:** `ops` are **radius groups of one simultaneous fillet operation**, not a sequence of operations. Every edge in every op is located on the base solid and filleted in the same operation, with its op's radius. This matches OCCT's `MakeFillet` (per-edge radii in one call). An edge named in two groups is a case error, and the F-checks report it as `error` ("two locators resolve to the same edge"). The contract stays at 1.

What changed in the Judge:
- `fillet_analysis.fillet_groups()` replaces the single-op guard. Requested edges are `case.all_edges` in case order, each carrying its own radius.
- M3 shuffles the order of the groups *and* the edges within each group. Each edge stays in its own group. `Variant.permutation` maps variant edge *j* (in `all_edges` order) to original edge `permutation[j]`.
- Tests cover:
  - equal radii split across groups giving the same fillet as one group;
  - stock OCCT mixed-radius corners at (4, 3, 2) and (4, 4, 2): everything passes except F1 on the corner patch, and the case is `diagnostic` (D-18);
  - a wrong radius in one group, which fails F1;
  - M1–M3 on a three-group case, with stock OCCT run on the materialized variants.

This makes the "mixed radii at a corner" family generatable. It also makes **D-18 live**; see there.

### D-06 Constants that aren't in `tolerances.toml` (open)

`tolerances.toml` holds exactly the seven spec values, copied verbatim. A few numbers in code also affect verdicts:

| Constant | Where | Value | Role |
|---|---|---|---|
| `TANGENT_ANGLE_TOL` | `cases/locator.py` | 1e-3 rad | case authoring sanity |
| `TANGENT_NORM_TOL` | `cases/schema.py` | 1e-9 | case authoring sanity |
| `UV_POLY_TOL` | `brep/model.py` | 1e-7 mm | trimming polygon 3D sagitta |
| `UV_SNAP` | `brep/model.py` | 1e-6 (UV units) | closes float gaps in trimming loops |
| check-specific constants | `checks/*` (later PRs) | | documented per check below |

These are numerical-method parameters, deliberately 1–2 orders of magnitude tighter than the scoring tolerances, so they can't move a verdict by a measurable amount. **Decision needed:** whether any should move into the locked file (and the server's hash) during calibration. My recommendation: move check-specific *scoring* constants there, leave numerical-method ones in code.

### D-07 Variable-radius laws (open, blocks the `variable_radius` family)

Contract 1 has no syntax for a radius law, so the schema rejects `radius: {...}`. Before J2 generates `variable_radius` cases we need: the law form (linear only?), the parameter (arc length from which end of the edge?), and how multi-edge chains share a law. Needs a contract bump (§6 of the protocol).

### D-08 Trimming test (proposed)

"Is this (u, v) inside the face?" is our own crossing-number test against the face's pcurves, polygonised adaptively to a **3D sagitta ≤ 1e-7 mm** (pcurves that are lines in UV use their two endpoints). Pcurve endpoints that coincide within 1e-6 in UV are snapped together. Without this, a 1e-15 float gap at a circle's start/end lets a test ray slip through. That bug was found and fixed while writing the tests, on mirrored cylinder caps.

Trimmed distance = surface distance if the foot is inside, else distance to the face's boundary edges (polyline seed + Newton on the 3D curve). Surface distance is a lower bound, used to prune faces.

### D-09 Free-form surfaces (proposed; risk)

Plane, cylinder, cone, sphere and torus are projected in closed form. Anything else (B-spline, offset, revolution) uses Gauss–Newton from the nearest point of a 41×41 seed grid over the face's UV window (+5%). This can converge to a local minimum on wild surfaces. The supports of a requested edge are also projected onto past the face's window (D-34). A closed surface that isn't flagged periodic is searched from both ends of its window (D-35). Phase 1 families produce mostly analytic faces, but OCCT corner blends are often B-splines. **Mitigation to consider in calibration:** compare the Newton result against a dense brute-force sample on every free-form face in the baseline run and flag disagreements.

### D-10 Hidden cases (settled)

`LoadedCase.hidden` is true for anything under `corpus/hidden/`. Scorecard code (J2) must use it to strip ids, params and logs. Nothing in `judge/checks` prints case ids.

---

## 2. Check plumbing

### D-11 Result statuses (proposed)

The spec gives `pass | fail | error`. We add **`n/a`** for checks that don't apply to a case (A1 without a closed form, F-checks on an `infeasible` case). `n/a` is decided **from the case only, never from the result**, so a bad result can't make a check disappear. `error` (the Judge couldn't evaluate, including any exception inside a check) counts as not-pass. A Judge crash is never a pass (`judge/checks/base.py:run_check`).

## 3. Validity (V1–V5)

### D-12 V1 is OCCT's own verdict (settled by spec)

`BRepCheck_Analyzer(shape).IsValid()`, in `judge/brep/occ_validity.py`. It's the only OCCT verdict in the Judge. Known-bad fixture: a vertex moved 1 µm off its edges (tolerance 1e-7). It fails V1 and passes V2–V4, which shows V1 catches something the independent checks don't.

### D-13 V2: closed *and consistently oriented* (proposed; stricter than the spec's wording)

Spec: "every edge shared by exactly 2 faces". We require every non-degenerate edge to be used exactly twice, **once FORWARD and once REVERSED**. A shell with one face flipped passes the literal wording but isn't a valid solid boundary, so it fails V2 here. Seam edges (cylinder, torus) are two uses of the same face and count as two. Degenerated edges (sphere poles) are excluded. They have no 3D extent.

### D-14 V3: Euler–Poincaré for B-reps (proposed)

Per shell: `V − E + F − (L − F) = 2(1 − g)`, with `L` = number of wires (inner loops count) and degenerated edges excluded from `E`. Verified on box (g=0), sphere (poles), cylinder, torus (g=1), and a box with a through-hole (g=1). A non-integer or negative per-shell genus is a fail, never rounded. Expected genus = `expect.genus` if the case sets it, else the base solid's genus (a fillet never changes genus).

### D-15 V4: volume by our own integrator (settled for now; follow-up below)

- Solid count must equal `expect.solids` (default 1).
- Volume comes from `judge/geom/integrals.py`: the divergence theorem, with each trimmed face's integral turned into a pcurve boundary integral by Green's theorem. Exact to ≤ 5e-16 relative on box, cylinder, cone, sphere, torus, constructed fillet and holed box, plain and rotated. No tessellation, no `BRepGProp`.
- "Positive volume" is implemented as `V > volume_rel_tol × V_base` rather than `V > 0`, so a sliver of a result can't pass. That reuses the spec's `volume_rel_tol` for a second purpose.
- **Decision (2026-12-21):** the borrowed tolerance is accepted for now. **Follow-up:** give the V4 floor its own named key in `tolerances.toml`, so it can be pinned separately from A1's `volume_rel_tol`. Per CLAUDE.md, that edit belongs to the Phase 1 calibration task. It goes on its own branch with measured justification and needs Xandor's approval, so it isn't done here. Until then the value equals `volume_rel_tol`.

### D-31 V5: edges end on their vertices, by our tolerance (proposed; added after the oracle review, H3)

**Problem.** A B-rep stores a tolerance on every vertex and edge, and OCCT's validity check (V1) accepts an edge that stops short of its vertex as long as the gap is within the vertex's stored tolerance. The runner writes the result file, so the runner picks that number. Measured: a fillet seam edge stopping 0.05 mm short of its vertex, with vertex tolerance declared as 0.1 mm, passed V1–V4 and F1–F5. Only A1 noticed, and A1 exists for a minority of cases.

**Check.** For every non-degenerate edge, `|C(t0) − V_start|` and `|C(t1) − V_end|` must be ≤ `seam_tol`, where `C` is the edge's 3D curve and `V_start`, `V_end` are the vertices stored at its two ends (read orientation-free, so a reversed edge is compared with the right ends). For a degenerate edge (pole, apex), the image of its pcurve on its face must stay within `seam_tol` of its vertex. A missing vertex fails. OCCT is used to read the vertex point and to evaluate the curve, nothing else; no stored tolerance takes part. The largest declared vertex tolerance is reported in `measured` as information.

Two edges meeting at a vertex are then within `2 × seam_tol` of each other. Together with F3 (each edge's two pcurves agree with its 3D curve along its length) this bounds every gap in the boundary by numbers in `tolerances.toml`.

**Tolerance.** The spec has no key for this. We borrow `seam_tol` (1e-5 mm): it's the same quantity as F3, a gap in the boundary. Exact fixtures measure ≤ 1e-9; stock OCCT measures ≤ 2e-7 on every case tried so far, including the free-form ones where it declares vertex tolerances up to 1.8e-3. **Follow-up:** a named key, in the calibration task, as for D-15 and D-22.

**Fixtures.** Known-good: 14 shapes including NURBS-converted, poles, an apex, and two stock OCCT results. Known-bad: the 0.05 mm / 0.1 mm case; gaps of 1e-3 and 2e-5 under any declared tolerance; a vertex moved 1e-3 under a declared 1e-2; a moved pole. A 5e-6 gap passes whatever the file declares.

**Spec.** `02_JUDGE_SPEC.md` §3A lists V1–V4. V5 needs a row there; that document is Xandor's.

## 4. Fillet geometry (F1–F7)

Shared set-up lives in `judge/checks/fillet_analysis.py`; the checks are in `judge/checks/fillet.py`.

### D-16 What the F-checks know, and from where (proposed)

Everything about a requested edge comes from the **base** solid and the case, never from the result:

- **Supports:** the two faces of the located base edge (an edge with ≠ 2 distinct faces is an `error`).
- **Convexity** `s`: at 9 points along the edge (arc-length fractions 0.1–0.9), step a hair (`1e-3·r`) into support 1 along `n1 × T`, using our own trimming test to pick the side, and check where support 2's outward normal points. Convex: the ball centre is inside the solid (`c = p − r·n`). Concave: outside (`c = p + r·n`). If convexity changes along the edge, that's an `error`.
- **Wedge angle** `α = π − ∠(n1, n2)` at each of those points. The contact distance is `r / tan(α/2)` and the gap from the old edge to the ideal fillet is `r / sin(α/2) − r`.

Result faces are classified as **kept** (all ≈200 samples lie within `max(10·meta_tol, 1e-3·r)` of some base face's *untrimmed* surface, normals within `acos 0.999`) or **new**. Classification only routes faces to the right strict test. It never passes anything by itself: kept faces are measured strictly by F5, new faces by F1.

A new face is attributed to every requested edge that has at least one sample within `1.25 ×` its contact distance.

### D-17 F1 rolling ball (diagnostic since D-32; still runs on every case)

For each new face, sample ≥ 2,000 interior points (UV grid cell centres, trimmed by our polygon test). For each sample `p` with outward normal `n`, and each attributed edge, compute the centre `c = p − s·r·n` and its signed distances to the edge's two **untrimmed** support surfaces. Both must equal `−s·r` within `radius_tol`. A sample is OK if some attributed edge fits. The face passes if every sample is OK. There is no other way for a new face to pass (D-18).

F1 also fails if:
- a new face is near **no** requested edge (junk geometry, or the wrong edge was filleted), or
- some requested edge has **no** verified face (nothing was filleted there).

Resolution: an exact arc of radius `R + dr` checked against `R` has worst residual `dr`, so F1 flips between `dr = 5e-6` (pass) and `2e-5` (fail) (`tests/test_fillet.py`). The worst point is at the arc's end and the samples are interior, so a defect just over `radius_tol` can measure ~2% low. **Open:** whether to add samples on the face boundary.

Untrimmed supports are used because the ball touches the support's *surface*. Near the ends of an edge, the trimmed support face may end before the contact line does.

### D-18 Mixed-kind corners are diagnostic; the checks have no leniency (settled 2026-12-21, revised after the oracle review, H1)

Where requested edges of different **kind** meet at a vertex, the patch at that vertex is not a constant-radius blend of any of them. An edge's kind is `(radius, convexity)`. Stock OCCT's patch there is a B-spline, and nothing independent can check it until the SDF oracle (O1).

**Decision:** such cases are **kept out of scoring** until O1. They still run every check and their results are reported for diagnostics.

**Rule** (`judge/score/eligibility.py::scoring_eligibility`): a case is `diagnostic` when two requested edges of **different kind share a vertex** of the base solid. Otherwise it's `scored`.
- Decided from the case and the base only (locator + `analyse_edge` for convexity), never from a result. The function's signature takes no result.
- Convexity counts. A convex and a concave edge of one radius meeting at a vertex need the same kind of transition patch as two radii do.
- Mixed kinds on edges that don't share a vertex stay scored, however close they are: a correct result there has no patch that needs excusing.
- It's slightly broader than the vertex-blend family by name. A tangent chain whose radius changes at a shared vertex is excluded for the same reason.

**What changed after the review (H1).** F1 used to move a failing face into `unverified_mixed` when the *result* put it near edges of different kind, and then pass. That let the runner choose which faces were excused, in cases eligibility still scored: a parabolic blend 0.18 mm off passed every check. Now:
- F1 has no leniency. A new face that doesn't fit is `fail`, always. `near_mixed_kinds` on a failed face is a label for the reader and never changes the verdict.
- Eligibility is the only place a legitimately unverifiable patch is allowed to matter.
- So in a `diagnostic` case, F1 fails on a correct result (the patch). That is expected and is why the case doesn't count.

Fixtures: `parallel_mixed_box(junk_until=39)` is the known-bad from the review and fails F1 in a `scored` case; `parallel_mixed_box()` is its exact counterpart and passes. The L-bracket convex + concave pair is `diagnostic`.

The scorer (J2/J3) must call `scoring_eligibility`, and must treat a `LocatorError` / `AnalysisError` from it as a case error, not as `scored`.

**Follow-up:** promote mixed-kind corners to scored once O1 lands (see §7).

### D-19 F2: which seams are scored (settled 2026-12-21)

- **Scored (contact seams):** a seam between a new face and a kept face that lies on a support surface of an edge the new face is attributed to. The angle between oriented outward normals (`atan2(|n1×n2|, n1·n2)`, at 65 interior points, each side's normal from *our* projection of the seam point onto that face) must be ≤ `angle_tol`. Every requested edge needs a checked tangent contact seam on **both** supports, otherwise F2 fails.
- **Not scored:** a new face against a kept face that isn't a support, such as a fillet ending against an end face. Those seams aren't supposed to be tangent.
- **Fillet–fillet seams:** scored at full corners (D-33) and where the blends exactly use up a support (D-37), reported everywhere else. D-33 replaces the original decision here (reported, never scored).

Resolution: a kink of `θ` at the front seam flips between `5e-5` (pass) and `2e-4` (fail).

### D-33 F2 scores fillet–fillet seams at full corners (decided by Xandor 2026-12-25; oracle review 2, N1)

**Problem.** Round each edge of a corner on its own, let the cylinders run on until they cut each other, and leave out the vertex blend. Every face of that is an exact blend of a requested edge, so F1 and F6 pass; every contact seam is tangent, so F2 passed; and the case was `scored`. The creases between the blends (60° on a box corner) were reported and ignored. This is the default Phase 3 class.

**Definition.** A base vertex is a **full corner** if every sharp edge that ends there is requested, all with the same radius and the same convexity. A base edge is *sharp* if the outward normals of its two sides are more than `angle_tol` apart somewhere along it (`corners.edge_crease`; each side goes through its own pcurve, so a cylinder's seam measures as smooth and doesn't count).

**Why the correct result is smooth there.** Take the convex case (concave is the same with inside and outside swapped). With every sharp edge at the vertex requested alike, the correct result near it is the set a ball of radius `r` can reach from inside the base. Every boundary point of that set is touched by a ball of radius `r` lying wholly in it, so it can't have an outward crease. An inward crease would need a concave edge in the base there, and one convexity rules that out. If one sharp edge isn't requested it has to stay sharp up to the corner, and its neighbours' blends correctly end on each other in a crease. So a crease is wrong at a full corner and can be right at any other.

**Where it is decided.** `judge/checks/corners.py::base_corners(base, edges, angle_tol)`. `edges` come from the case and the base (`analyse_edge`). No function in that module takes a result, and a test holds it to that.

**Which corner a seam belongs to.** Whether a corner is full never depends on the result. Which corner a given seam sits at has to: the seam is the result's. At each of the 65 samples we ask which requested edges each face is a blend of (either family of F6, at the coarse routing tolerance of D-16). The blends of two *different* edges can only meet at a vertex both edges end at, so that vertex is the corner, however far from it the seam runs. We don't use a distance cut-off: a runner could move a crease past one, and on a thin face a correct crease at the far end can be nearer to this vertex than to its own. If a face is no edge's blend at that sample (a free-form patch), any corner of the other face's edges qualifies. If two vertices remain, the nearer one is taken. Samples at a full corner must be within `angle_tol`.

**Not scored, reported:** seams at corners that aren't full, seams between two pieces of one edge's blend (review 2, N8), seams between blends of edges that share no vertex.

This can only turn a pass into a fail. Eligibility (D-18) is unchanged: mixed-kind corners were and are `diagnostic`, and they are never full.

**Fixtures** (`tests/test_full_corners.py`), exact by construction:
- Known-bad: box corner and pyramid apex without the vertex blend, also rotated and stored as NURBS. F2 is the only check that fails.
- Known-good: `rounded_corner_box`; `rounded_pyramid_apex` (four cylinders and a sphere cap, new); the box corner with two of three edges, all three choices, checked against its closed-form volume. Creases measure 1e-14 on the first two. On the last the 90° crease is reported and doesn't score.
- One result with a full corner next to three partial ones: 3 seams scored, 3 creases reported.

The known-bad construction stays in `tests/` and in this file. `corpus/visible`, `atlas/` and docs 00, 01, 03 and 04 can be read from kernel sessions; a test greps them.

**Effect on the frozen stock cases.** One verdict moves: F2 on `rv-pyramid-apex-r1p5`, `pass` → `fail`. Stock's free-form apex patch meets the four cylinders at up to 2.9e-3 rad (29 × `angle_tol`), over tolerance on half the samples. The same angle comes out of the faces' pcurves with no projection involved, so it's in the surface. The case already failed F6 and F3.

**A crease inside one face** (closed by F7, D-36). F2 looks at edges of the result. A B-spline surface can have a crease along an interior knot line (C0), and then there's no edge to look at. I stitched two edge blends and their crease into one such face; F1 and F6 pass it. F2 doesn't pass it, but only because our projection gets stuck at the knot, which it now reports as `error` (D-35). Hiding *every* crease that way takes three stitched faces; that shape passed everything until F7.

### D-20 F3: all edges, at a shared parameter (proposed; stricter than "seams")

For **every** non-degenerate edge of the result, at 65 parameters including the ends, compare the 3D curve `C(t)` with `S_f(pc_f(t))` for every pcurve of that edge (seam edges have two on one face). The maximum pairwise distance must be ≤ `seam_tol`.

- Measuring at the *same* `t` is what a BREP edge means (same-parameter). An edge whose pcurve is parametrised differently shows as a gap and fails.
- All edges, not just fillet seams: the kernel rebuilds the faces next to a fillet too, and a gap anywhere is a gap.
- F3 doesn't depend on the case, so it still runs (and can pass) when the case can't be analysed.

The known-bad fixture slides the fillet cylinder by 1e-3 mm along its own axis. The point set is unchanged, so F1, F2 and F5 pass and only F3 (and V1) fail. It flips between 5e-6 and 2e-5.

**Robustness finding:** a face whose surface was swapped loses its pcurves (OCCT keys them by surface), and constructing `BRepAdaptor_Curve2d` on that face **segfaults the process**. `BrepModel` now checks for a 3D curve, a surface and every pcurve first, and raises `MalformedShapeError`. The scorer should still run each result in its own process, because one hostile `result.brep` shouldn't be able to take down the scoring of others (J3 / `pipeline/`).

### D-21 F4: the sharp edge is gone (proposed)

Both parts must hold:

- **(a)** The case's locator doesn't resolve on the result: no result edge within `locator_tol` with a matching tangent.
- **(b)** The base edge's points (arc-length 0.1–0.9) are at least **half the ideal gap** (`0.5·(r/sin(α/2) − r)`) from the result. Distance is measured only to new faces and kept faces on this edge's supports, so a nearby end face can't make a short edge look sharp.

(b) is the one that matters. It catches a token fillet (1e-3 where 4 was asked) that (a) misses, and a sharp edge that was split into pieces. For a convex fillet the true distance is exactly the gap. Any extra material removed nearby only increases it, so 0.5 is a margin against false fails, not a precision test (F1 does precision).

### D-22 F5: nothing else changed (settled for now; follow-up below)

- **(b)** Every kept result face must lie inside the trimmed base face(s) it sits on, **except inside material a concave requested fillet adds** (below).
- **(c)** Every base-face sample farther than `1.5 ×` the contact distance from all requested edges must lie on the result.

Both use our trimmed distances, ≈400 samples per face, and must be ≤ `meta_tol`. Resolution: moving the far bottom face flips between 5e-6 and 2e-5.

**Concave fillets that end on a face (oracle review H2, 2026-12-21).** A concave fillet adds material. Where it runs out through a face (an end cap), that face correctly grows by the fillet's cross-section, so (b) as first written failed every correct open concave fillet, exact or stock (L-bracket inner edge: 0.18 mm "outside"). (b) now ignores a kept-face sample that lies outside its base face only if it is inside the *ideal* added material of a concave requested edge, computed from the case and the base alone (`judge/checks/blend_math.py`):

1. find the point `c` of the edge's ball-centre curve whose normal plane contains the sample `q` (Newton on `sd1(c) = sd2(c) = r`, `(q − c)·(n1 × n2) = 0`, with our own projections onto the untrimmed supports);
2. `q` is on the air side of both supports;
3. `|q − c| ≥ r` (outside the ball, so not past the fillet surface);
4. `q − c` lies between the two contact directions from `c` (so not past a contact line);
5. `q` is within `1.5 ×` the contact distance of the trimmed base edge, the same zone outside which (c) demands an unchanged base.

All with `meta_tol` slack. Nothing here reads the result beyond the sample's position, so a runner can't widen the region. It is not a second precision test of the fillet: at ≈400 samples per face only a handful land in a spandrel, so a slightly wrong radius is F1's job. What it must do, and is tested to do: pass exact and stock concave fillets on square and oblique end faces; still fail an oversized arc or a chamfer (0.64 mm past the region); give no allowance at a convex edge.

The spec gives F5 no tolerance. We use `meta_tol` (1e-5, "geometric sameness" in M1–M3). **Decision (2026-12-21):** accepted for now. **Follow-up:** add a named F5 key to `tolerances.toml` so it can be pinned separately from `meta_tol`. As with D-15, that belongs to the calibration task on its own branch, with justification, approved by Xandor.

### D-32 F6: constant-radius tangent blend is the scored radius check; F1 is diagnostic (decided by Xandor after the oracle review, H4; family rule settled 2026-12-21)

**Why.** The spec's F1 is the true rolling-ball envelope. The review measured that stock OCCT's blend is not that surface wherever the angle between the supports varies along the edge (tilted cylinder: 1.2e-2 mm by F1's measure), although it is tangent to both supports and has circular sections. With F1 scored, every such family fails by definition and the hidden-set pass rate there cannot move. Decision: score "constant-radius tangent blend", keep F1 running and reported.

**The definition, and nothing else.** A constant-radius tangent blend is a surface made of circular cross-sections of radius `r`, each tangent to both support faces. A cross-section needs a plane. Two choices satisfy the definition. F6 accepts either, and **each blend face must fit one of them throughout** (below):

1. **Edge-normal sections.** Take the plane `Π` through the sample normal to the base edge (the station). `Π` cuts the two untrimmed supports in two planar curves, the traces. The section is the circle of radius `r` in `Π` tangent to both traces, on the solid's side for a convex edge and the air side for a concave one. With `x_i` the tangency point on trace `i` and `m_i` the trace's outward unit normal in `Π` (the support normal with its along-edge component removed):

   `x_i` on support `i`, `(x_i − E)·T = 0`, `x_1 − s·r·m_1 = x_2 − s·r·m_2 = C`

   Six equations for `x_1, x_2`, solved by Newton from a start that uses the base only (`blend_math.section_circle`). The sample `p` passes if `| |p − C| − r | ≤ radius_tol` **and** the angle between the surface normal's in-plane part and the radial direction `s·(p − C)` is `≤ angle_tol`. The first is a pure distance in mm; the second is in radians. (F1's single residual mixes the two, review H4 point 2.)
2. **Rolling ball.** F1's test on the sample: the ball centre `p − s·r·n` is `r` from both supports. Its sections are circles in planes normal to the ball-centre curve. It is also what a ball trapped in a corner leaves behind, so the sphere patch where three equal fillets meet passes here and only here.

**One family per face (Xandor, 2026-12-21).** A new face passes if *all* of its ≥ 2,000 samples pass the rolling-ball test, or *all* of them pass the edge-normal test (each against one of the face's nearby requested edges). A face whose samples each fit some family, but not all the same one, fails and is reported with `mixed: true`: two correct surfaces stitched together inside one face are not one blend. Different faces of the same result may use different families, which is what edge-normal fillets meeting in a corner sphere look like. The decision is made in `fillet.blend_face_fit`; the rolling-ball test runs first and the section test only if it doesn't pass the whole face, so a rolling-ball face reports its section fit as not measured.

As in F1, a new face near no requested edge fails, and every requested edge needs a verified face. Where the supports' angle is constant along the edge the two families are the same surface, so every F1 known-good is an F6 known-good.

A swept family of such circles is automatically tangent to both supports along its contact curves (its tangent plane there is spanned by the circle's tangent and the contact curve's tangent, both in the support's tangent plane). F2 checks that on the result's actual seams; F6 does not repeat it. Example: an arc tilted 1e-3 rad is 2e-6 mm from the ideal surface and passes F6; its kink fails F2.

**Not tuned to OCCT.** The check was written from the definition and tested on shapes built from formulas. Its tolerances are the existing `radius_tol` and `angle_tol`; `tolerances.toml` is unchanged. What stock OCCT then measured is recorded below and in the Atlas, and was not fed back.

**Fixtures.**
- Known-good, all exact by construction: the F1 set (box edge, rotated, turned part concave and convex, 3-edge corner, 60° and 120° wedges, concave L-bracket, parallel mixed radii), plus **`twisted_wedge`**: a straight edge between the plane `z = 0` and a twisted ruled face, wedge angle from 62° to 113°. With `h = tan(angle/2)` linear along the edge, the edge-normal blend (centre `(r/h, r)` in each section) is an exact rational Bézier patch, written down and sewn into a solid with no fillet algorithm. F6 passes at 5e-11 mm / 3e-11 rad; F2 at 1e-15; **F1 fails at 2e-2 mm**, as it must: this surface is not a ball envelope. The solver's centre matches the closed form to 5e-11.
- Known-bad: radius off by 0.1 % (box and twisted wedge), half radius, arc tilted 0.01 rad, chamfer, sharp edge left, the H1 parabola. Resolution: radius error 2e-6 relative passes, 2e-5 fails.
- Known-bad for the one-family rule: on the twisted wedge base, samples of the exact edge-normal blend together with samples of the true ball envelope (ball centres on the centre curve from `blend_math.ball_centre_near`, points on the arc between the contacts, radial normals). Each set alone passes as its own family; the envelope set misses the edge-normal sections by ~1e-2 mm and vice versa; the two together, every sample correct for some family, fail as `mixed`. This is tested at the sample level (`blend_face_fit`). There is no B-rep fixture of a mixed face: it would need the ball envelope on a varying-angle edge as an exact surface, and it isn't one.

**What stock OCCT measures (cadquery-ocp 8.0.1; reported, not tuned to).**

| Case | F1 (ball) | F6 radius / angle | F6 |
|---|---|---|---|
| Analytic cases (box edge, turned part, 3-edge corner, concave L-bracket) | ~1e-15 | ~1e-15 | pass |
| Cylinder cut by a tilted plane, elliptical edge, r = 2 | 1.2e-2 fail | 9.4e-6 mm / 5.3e-6 rad | pass |
| Two fused cylinders, both intersection edges, r = 1 | 1.3e-3 fail | 5.9e-6 mm / 7.2e-6 rad | pass |
| Square pyramid, 4 edges at the apex, r = 1.5 | 3.2e-2 fail | apex patch fits neither family (0.48 mm) | fail |
| `twisted_wedge` base, r = 2 | n/a | surface is within 4.2e-6 mm of the exact edge-normal blend, **but the solid comes back invalid** (V1, V2 fail, negative volume) | fail |

So stock OCCT builds the edge-normal family, to about 1e-5 mm where it approximates. Its blend faces fit that family throughout (every sample), so the one-family rule changes none of these verdicts. Two consequences for calibration: `radius_tol = 1e-5` sits right at stock OCCT's approximation error on free-form blends (9.4e-6 against 1e-5 is a coin flip, review H4 point 3), and the free-form cases belong in the calibration set.

**F1 diagnostic.** `judge/score/roles.py` holds the table: `DIAGNOSTIC_CHECKS = {"F1"}`, everything else scored. `case_passes(results)` ignores diagnostic checks and raises if a scored check is missing. F1 stays in `SPEC_IDS`, so `all_checks()` still runs it and its verdict tells the reader which family a kernel builds. The table is code, not case data: a case or a runner can't change a check's role.

**Open, for Xandor.**
- *Past the end of a free-form edge.* Settled: D-34.
- *Cost.* F6 needs about 40 projections per face and edge against F1's 2: 3.5 s for a face on a B-spline support, 10 ms on planes. The solver is capped at 25 iterations (legitimate cases need ≤ 5) so junk can't run it up.
- *Spec.* `02_JUDGE_SPEC.md` §3B needs an F6 row and a note on F1's role.

**Found on the way: an edge on a patch's natural boundary.** `analyse_edge` asks which side of the edge a support is on by stepping off the edge and using our trimming test. When the edge is the natural boundary of a B-spline patch, the step that leaves the surface projects back onto the boundary and tested as "inside", so the analysis raised and every F-check errored on a valid base. The probe now also has to land on the surface (within half the step). This fixes an error on valid input; it loosens nothing.

### D-34 Past the end of an edge: continue the geometry, not the stored curve (2026-12-25; oracle review 2, N3)

**Problem.** A blend can run past the end of its edge, for example where it leaves through an end face that leans out over the edge. F6's edge-normal sections need a station on the edge there. Lines and circles were extended as themselves and any other curve wasn't extended at all, so the same correct solid passed with its base edge stored as a line and failed with it stored as a B-spline.

**Rule.** An edge is where its two supports meet, and that is what continues it. Between its ends a station is on the edge's curve. Past an end it is on the **intersection of the two untrimmed supports**: the point `E` with `sd1(E) = sd2(E) = 0` and `(p − E)·T = 0`, `T = n1 × n2`. That is the ball-centre equation at `r = 0`, so it uses the same solver (`blend_math.edge_stations`, `_continue_edge`). All curve types take this path, lines and circles too. For two planes it gives the same line and for a plane across a cylinder the same circle, so nothing changes for them (checked to 1e-11).

We didn't use review 2's suggestion of going on along the end tangent. It's right for a line, but an arc stored as a B-spline would go on straight while the same arc stored as a circle goes round, so the verdict would still depend on storage.

**Untrimmed supports.** The same dependence existed one level down. A plane or cylinder stored as a B-spline patch was only projected onto inside the face's own parameter window. A blend that runs past the edge touches its support beyond that window, and an exact torus blend on such a base failed F6 and F1 by 5.6e-4 mm. `Surface.project_extended` goes on past the window: first the underlying surface, then the continuation of its last polynomial piece, which for an exact conversion is the same plane or cylinder (signed distances agree to 1e-9 up to 15 % outside the patch, tested). It's limited to one window width, must end square to the surface, and otherwise keeps the ordinary foot. Only the supports of a requested edge are projected onto this way (F1, F6, the concave allowance in F5, and routing seams to corners in F2). Trimmed distances and result faces are as before.

**What it accepts.** Samples past the end of a free-form edge used to fail automatically. Now they are measured, against the same circle and the same tolerances as any other sample. Known-bad: a radius off by 0.1 %, and a blend that is exact up to the edge's end and 1e-4 mm off beyond it. Both fail in both storages. A blend that runs on where it should have stopped at a vertex blend is F2's to catch (D-33); that is tested on a B-spline base too.

**Fixtures** (`tests/test_edge_ends.py`), each as built and as B-splines: `oblique_end_wedge` (the review's; edge-normal blend, 0.6 mm past the end) and `oblique_end_turned_part` (an arc edge with a torus blend past both ends). F6 runs in the fast suite, all other checks under `-m corpus`.

**Projection cost.** The free-form Newton loop stopped at an absolute parameter step of 1e-15, which rounding never reaches at parameters around 20, so every point ran all 40 iterations. A point now drops out once it stops moving. Feet agree with the old loop to 2e-13 mm on about 12,000 points; it needs 3 to 6 times fewer evaluations.

**Effect on the frozen stock cases.** No verdict moves.

**Seen on the way, not changed.** If the sawn-off part leaves nothing of a support but what the blend covers, the correct result has no contact seam on that support and F2 fails it ("lack a tangent seam"), in either storage. That is face consumption, open since review 1 (M4); settled in D-37.

### D-35 Closed free-form surfaces: search from both ends, and refuse a normal from the wrong place (2026-12-25; oracle review 2, N4)

**Problem.** A blend that goes all the way round can be stored as an ordinary B-spline patch whose two ends lie on each other, without the periodic flag. For a point near that closure the nearest seed can sit at the wrong end of the parameter window. The search then runs into the end, is held there, and returns the closure curve instead of the point's own foot. F2 read the normal there and reported about 0.05 rad on blends that are tangent to 2e-5.

**Rule.** If the two ends of a window are the same curve in space, a foot held at one end is searched for again from the other end, and the **nearer foot is kept** (`SampledSurf.project`). "The same curve" is measured on the seed grid (ends closer than half a seed step), not read from a flag. That test only decides whether to spend a second search. Taking the nearer of two feet can't make a projection worse, whatever the test says.

**Guard.** The points F2 samples are on the seam, so their feet must come back to them. `normals_at` raises if a foot is farther away than `classify_dist` (the coarse routing tolerance of D-16), and F2 then reports `error`. `error` is never a pass, so this can't let anything through. It replaces an angle measured at the wrong place with a statement that we couldn't measure it.

**Fixtures** (`tests/test_closed_surfaces.py`):
- Known-good: the turned part with its exact junction blend, stored as B-splines with every periodic flag removed. All V and F checks pass, F2 below 1e-9 rad. Before the fix F2 failed it at 2.9e-3.
- Known-bad: the same storage with the blend meeting the boss at 1e-3 rad all the way round. F2 fails it and measures 1e-3 to six digits. Before the fix it read 2.9e-3.
- A whole torus closed both ways, against the closed-form projection, at points around both closures and where they cross.
- Stock OCCT on the sliced cylinder: F2's angle against the angle taken through the faces' own pcurves, with no projection. The review's r = 1.5 case runs in the fast suite, 13 more under `-m corpus`. Four of the 14 used to fail falsely.

**Effect on the frozen stock cases.** No verdict moves.

**Still open.** Review 1's M3 (a patch with one side collapsed to a point) is a different failure of the same projection. Its strict xfail stays.

### D-36 F7: no hidden creases (rule by Xandor, `02_JUDGE_SPEC.md`; method proposed 2026-12-25)

**Problem.** F2 looks at the edges of the result. A crease inside a face has no edge. D-33 left this open, and it was worse than noted there: the exact box corner with its vertex blend missing, cut up so that all three creases lie inside faces and every edge is tangent, **passed every check we had**, F2 included. (F2's projection error only stops the version with one stitched face.)

**What F7 measures.** Lines of constant u and constant v across each blend face. Along a line, over any stretch of it:

`excess = Σ turning of the normal − Σ limit · length`, and the largest excess must stay within `angle_tol`.

A sharp crease of angle *a* contributes *a* over no length. Smoothed over a band *w* it contributes *a* − limit·*w*. The sum doesn't care how many samples fall into the band, or whether any does.

**Where the lines go** comes from the surface, not from a grid: each polynomial piece gets its own lines and points however narrow it is, the normal is taken on both sides of every knot line, every knot line is crossed all along its run inside the trimmed face, and the lines run up to the boundary. We evaluate B-splines ourselves (`judge/geom/bspline.py`, tested against OCCT). Where a face closes on itself, its two sides are compared along the closure; no other check looks there. A surface type whose pieces we can't read is an `error`.

**The limit** is the larger principal curvature of the *ideal* blend at that place (`blend_math.blend_turning_rate`): 1/r across the blend, and whatever the bend of the edge asks for along it. It takes the edge, its supports, the radius and the position. The result's curvature isn't an input. On a boss of radius 0.25 with an r = 2 blend it rises to 4/mm, eight times 1/r, and the correct blend passes with an excess of 1e-7; against 1/r alone it would fail by more than a radian.
- The limit is first taken as 1/r_max. Only stretches that fail that are measured against the real one, at every 8th point and in between by interpolation. A face only fails on points where the limit was computed, not interpolated.
- A patch near no ideal edge blend (the ball in a corner) gets 1/r.
- Points where rounding could tilt the normal by 1e-7 rad (a side collapsed to a point, pieces a few nm long) have no normal to offer. The walk steps over them, and what the normal does across them still counts.

**F6 now samples every piece too.** F7 lets a band go once it is wider than about *a*/limit, so *a*·r on a straight edge. From there it's F6's job: a band in between two blends fits neither. But F6 used one uniform grid, about 0.8 mm apart on the test part, and passed bands that fell between its samples. It now adds points in each piece its grid steps over. This can only fail more. No frozen case moves.

**Which bands are caught** (face-level fixture with a band of constant width, r = 2; crease angle at its steepest):

| Crease | F7 | F6, uniform grid only | F6 now | Caught by neither |
|---|---|---|---|---|
| 90° | 0 to 6 mm (widest tried) | from 0.5 mm | from 1e-9 mm | none |
| 0.5 rad | 0 to 6 mm (widest tried) | from 0.7 mm | from 1e-9 mm | none |
| 0.02 rad | 0 to 0.03 mm (lets go at *a*·r = 0.04) | from 0.7 mm | from 0.01 mm | none |
| 0.003 rad | 0 to 0.003 mm (0.006) | from 0.7 mm | from 0.03 mm | around 0.01 mm |
| 0.0005 rad | 0 to 0.0003 mm (0.001) | from 1 mm | from 0.2 mm | 0.001 to 0.1 mm |

- F6 never sees a sharp crease (band 0). That is F7's alone.
- On the whole box corner (r = 4) F7 fails every band tried, 0 and 1e-12 to 5 mm. Those bands narrow to nothing at the tip, so that fixture says little about the wide end.

**Open: very flat creases.** Below *a* ≈ √(8·`radius_tol`/r), 6 mrad at r = 2, there's a range of bands neither check fails. Such a result is within `radius_tol` of a correct blend everywhere and turns no faster than the ball, so by our tolerances it *is* one; the normal can still be off by *a*/2. The cause is that F6's rolling-ball family doesn't measure the normal's tilt *along* the edge (it enters F1's residual squared). Requiring the whole normal to be radial within `angle_tol` would close it. That changes what F6 demands of approximated blends, so it belongs with calibration.

**What it doesn't excuse.** At a corner that isn't full (D-33), a crease between two blends can be right. Stored on an edge it is reported and not scored, as before. Stored inside a face it fails, because the spec says so without exception: a crease must be an edge.

**Fixtures** (`tests/test_creases.py`, `tests/fixtures/one_face.py`, all written down from formulas):
- Known-good: a correct corner with two blends and the ball patch in one face, tangent but only C0 as stored; a correct face with knots added up to full multiplicity; a blend closed on itself; the thin boss; a rim blend with r = 4.9 on a radius of 5; a free-form support.
- Known-bad: the corner above with every crease hidden, sharp and smoothed; a single creased face with no solid around it (no F2 in play); a face with a crease at its own closure.
- F2 still reports `error` on the correct one-face corner. That's review 1's M3 (projection next to a side collapsed to a point), unchanged.

**Effect on the frozen stock cases.** `rv-pyramid-apex-r1p5` gets a new failure: its apex patch turns 0.74 rad/mm where the ball that belongs there turns 1/r = 0.667, excess 0.046 rad. It already failed F6, F2 and F3. The diagnostic `rv-lbracket-convex-concave-r2` fails F7 as well (1.54 rad within 0.065 mm). The rest pass; the closest is `rv-sliced-cylinder-r2`, 4.8e-5 rad against 1e-4. No other status moves.

**Calibration note.** F7 borrows `angle_tol`. The excess adds up over a stretch, so an approximated blend that ripples uses up more of it than F2's pointwise angle does.

### D-37 Used-up support faces (rule by Xandor, `02_JUDGE_SPEC.md`; method proposed 2026-12-25; oracle review 1, M4)

**Problem.** F2 asked every requested edge for a tangent seam on both supports. If the correct fillets leave nothing of a support, there's no such seam, and F2 failed the correct result.

**What decides** (`judge/checks/used_up.py`, from the case and the base only): the ideal blend's **contact line** on the support, computed at stations along the edge, abreast of every corner of the support, and past open ends where the blend runs on (D-34).

| The contact line | F2 |
|---|---|
| runs over something that's left of the support, anywhere, by more than `seam_tol` | contact seam required, as before |
| **coincides** with another blend's contact line facing it | exactly used up: no contact seam, and the seam between the blends is scored at `angle_tol` |
| lies inside the strip another blend takes off | past it: the seam between the blends is reported, not scored |
| lies beyond a sharp convex border of the support | nothing to ask for: the blend runs out through the face behind the border |

- *Coincides* means apart by at most `seam_tol`, or overlapping by *g* with *g*/√(r₁r₂) ≤ `angle_tol`. That ratio is the angle at which the two ideal arcs then cross, so what lands on this side has a crease of at most `angle_tol` if it's correct. It must also hold a little further along the edge: contact lines that merely cross in a point (a box corner, a taper) don't count.
- Where the seam is scored is decided by the contact lines abreast of it, not by where on the blends it runs. A runner can't move a crease out of the scored zone.
- An exactly used-up support also needs the result to pass through the contact line. If the blends are one face there, F7 looks inside it.
- An edge can use up a support alone, by coming back round: a boss of radius 5 rounded with r = 5 is a half ball.

**When in doubt, the seam stays required.** It's only waived if the *whole* contact line is accounted for. A line we can't compute, a border that is smooth, or a wall rising from the support (the ball doesn't fit there) waives nothing. Where the wedge varies and the two blend families of F6 disagree, the contact seam is only waived if neither family has one short of it, and the blend seam is scored. Full corners (D-33) are scored as before; this only adds seams to score there.

**Fixtures** (`tests/test_used_up.py`, `tests/fixtures/used_up.py`; arcs written down from centre and radius):

| | Exactly used up | Past it | Something left |
|---|---|---|---|
| Known-good | rib of width 2r as two faces and as one; radii 2 and 6 on a width of 8; a step whose convex and concave blends share the riser; the half ball | rib of width 7 with r = 4, ridge of 0.25 rad reported; the rim cut by (1, .3, .4); a top as wide as r, and narrower | rib of width 8.5; the rim cut further out; the boss with r = 4.9 |
| Known-bad | radii 2 and 6 with one blend 9e-6 mm low: a crease of 2.4e-3 rad that only F2 sees | (nothing is scored there) | the top lost on the rib with 0.5 mm of it left, and with 1.6e-5 mm left, which only F2 sees; the rim with its top lost |

The decision itself is also tested on bases alone: a taper, a 0.05 mm tab that just reaches the contact line, a wall, a box corner, and under `-m corpus` a top with round ends and B-spline bases.

**Effect on the frozen stock cases.** No verdict moves. None of them uses up a whole support; the thin box, where two fillets touch in one point, still gets no result from stock OCCT.

**Limits.**
- `have` in F2 credits a contact seam to every requested edge near the blend face, so on a rib the loss of *one* of the two seams on the top goes unnoticed by F2 (D-19, unchanged).
- What the blend does after it leaves the support (roll on over the border, or run out) is still judged by F6 against the two original supports. Whether such a case should be `success` at all is the case author's call (the lip in the Atlas).
- Cost: nothing unless a contact seam is missing or two blends meet; then under 1 s on analytic bases and up to about 10 s on a B-spline base.

### D-23 Constants added in this PR (open, see D-06)

| Constant | Where | Value | Role |
|---|---|---|---|
| `CLASSIFY_ABS`, `CLASSIFY_REL`, `CLASSIFY_COS` | `fillet_analysis.py` | 10·meta_tol, 1e-3·r, 0.999 | routing only |
| `PROXIMITY` | `fillet_analysis.py` | 1.25 × contact distance | attributes new faces to edges |
| `F1_SAMPLES` | `fillet.py` | 2000 | spec minimum |
| `SEAM_SAMPLES` | `fillet.py` | 65 | per edge, F2/F3 |
| `F4_GAP_FRACTION` | `fillet.py` | 0.5 | margin, see D-21 |
| `F5_FAR` | `fillet.py` | 1.5 × contact distance | where "unchanged" starts |

### D-24 Stock OCCT results so far (informational)

Stock OCCT (cadquery-ocp 8.0.1) passes V1–V4 and F1–F5 on every case tried, with residuals around 1e-15:
- a box edge;
- concave and convex circular edges on a turned part (torus fillets);
- a 3-edge box corner (sphere patch);
- two edges meeting at a corner (mitre).

That was the picture before the oracle review. Its free-form and vertex cases did turn up stock failures: they are frozen in `corpus/visible/rv-*` and written up in `atlas/review-findings-stock-occt.md`. More will come from the J2 generator's sweeps (near-infeasible radii, face consumption). On mixed-radius corners at (4, 3, 2) and (4, 4, 2) stock OCCT passes everything except F1 on the corner patch; those cases are `diagnostic` (D-18).

### D-25 Faster exact geometry (settled)

Two changes to the geometry code, both giving the same answers as before:
- The point-in-polygon test buckets segments by v-range, and the point-to-polyline distance prunes blocks of segments with bounding boxes. Both are exact and are tested equal to brute force (bit-for-bit).
- Line and circle curves and pcurves are evaluated in numpy from the parameters OCCT reports, tested against the OCCT adaptors to 1e-12 on rotated and mirrored parts.

Together these took a turned part from ≈11 s to ≈0.5 s.


## 5. Analytic (A1)

### D-26 `volume_removed` is signed; A1 compares our integrator with the closed form (proposed)

`expect.analytic.volume_removed = V_base − V_result`. It is positive for convex edges (material removed) and **negative for concave edges** (material added). A1 passes when `|ΔV − expected| ≤ volume_rel_tol · |expected|`, with both volumes from `judge/geom/integrals.py`.
- `n/a`: the case has no closed form, or its expected outcome isn't `success`.
- `error`: the expected value is 0 (the relative tolerance is undefined).

Closed forms (`judge/oracles/analytic.py`, pure math). With α the wedge angle on the ball's side:

| Family | Formula |
|---|---|
| Straight edge, faces cut square at its ends | `r²(cot(α/2) − (π−α)/2) · L`, which is `r²(1 − π/4)·L` at 90° (spec) |
| Equal-radius 3-edge box corner, far ends sharp | `r²(1 − π/4)(L₁ + L₂ + L₃ − 3r) + r³(1 − π/6)` |
| Circular edge between faces of revolution | Pappus: `2π (ρ_edge + c(r, α)·b_ρ) · A(r, α)`, with `c` the spandrel centroid along the bisector |

Each one is tested three ways that must agree:
- the formula;
- our integrator on a solid built **by construction**;
- the same integrator on the **stock OCCT** fillet.

The cases are wedges at 60°, 90° and 120°, the 3-edge corner, and concave and convex circles. All agree to ≤ 2e-13 relative.

**Decision (2026-12-21):** the generator (J2) fills `analytic.volume_removed` for the **equal-radius 3-edge box corner** using `box_corner_volume_removed`. This applies when all three edges are in one radius group (or groups with equal radii), each edge is at least `r` long, and each edge's far end is a sharp box corner. Mixed-radius corners stay `analytic: null`. The spec's §2 example (3-edge corner with `null`) is left as written; it's an example, not a rule.

**Done (2026-12-25; oracle review 2, N1).** `judge/generate/box_corner.py::box_corner_case` is the first family of the generator. Equal radii always get the closed form; there is no switch to leave it out. Unequal radii get `null`.
- The formula's conditions hold by construction (a plain box, those three edges and no others), so nothing has to recognise them from a base.
- **Radii at or above the smallest box dimension are refused** with an error, although the formula still holds at equality. A face is used up there and the expected outcome is undecided (review 1, M4). A case can't be generated without one.
- Tested at all eight corners against stock OCCT, against the exact corner, and against a corner with its vertex blend missing, which A1 fails by more than 1 %. That shape now fails twice, for independent reasons: A1 by volume, F2 by tangency (D-33).
- The base box comes from `judge/brep/build.py`, because only `judge/brep` may import OCP.

J2 still owns the sweeps, the visible/hidden split and the other families. None of the frozen `rv-*` cases is of this family, so none gains an A1 value.

**Finding:** on prism-like families, A1 is the sharper radius test. A radius error of 1e-6·r changes the volume by 2e-6 relative, which fails A1, while F1 still passes it (4e-6 < `radius_tol` at r = 4). That's the checks complementing each other as intended. It isn't a reason to loosen or tighten either one.

### D-27 A2 not implemented yet (settled 2026-12-21)

The schema accepts `analytic.area_delta`, but there is no A2 check in this series (the task listed A1 only). **Decision: the generator must not emit `area_delta` until A2 exists.** J2 should enforce this with a test over every generated case. The schema still accepts the key (it's in the spec), so A2 can land without a schema change. `judge/geom/integrals.surface_area` already exists for it.

## 6. Metamorphic (M1–M3)

### D-28 Variants (proposed)

`make_variants(case)` (`judge/checks/metamorphic.py`) is deterministic in `case.id`: the RNG is seeded from `sha256("blendworks-judge/<M>/<id>")`.
- **M1:** a uniformly random rotation about the origin. It's rejected if any matrix entry has `|·| > 0.95` (nearly axis-aligned) or the angle is < 0.3 rad.
- **M2:** a uniform scale factor `k ∈ [0.5, 4]`, rejected within 0.1 of a power of two in `log₂`. A dyadic `k` is exact in floating point and would hide scale bugs.
- **M3:** a non-identity permutation of the locators. `n/a` for single-edge cases.

The variant case transforms the locators (midpoint by the full map, tangent by the rotation) and scales the radius and the analytic expectations (`k³` for volume, `k²` for area). Its id gets a suffix (`-m1`, …). `materialize()` writes the variant's `case.json` and transformed `base.brep` for the runner.

**Open:**
- M1 is a pure rotation about the origin. Adding a translation would also test translation invariance cheaply.
- M3 could also flip locator tangents (the locator ignores their sign).
- Variants of hidden cases are hidden too (D-10). The pipeline must treat the `-mN` ids accordingly.

### D-29 Comparison (proposed)

Two-way Hausdorff distance between the original result and the variant result **mapped back into the original frame** (`judge/geom/hausdorff.py`). We sample:
- every vertex;
- ≈200 points per face (UV grid inside our trimming polygon);
- 64 points per edge, evaluated on the curve.

The distances are our exact trimmed distances. Pass if `h ≤ meta_tol`.
- **M2 frame rule:** a defect of `e` in a variant that's `k` times larger shows up as `e/k` in the original frame, so M2 judges `h · max(1, k)`. In effect it measures in the larger frame.
- **Outcome:**
  - both runs produced no result → pass (consistent);
  - exactly one did → fail;
  - the variant wasn't run, or its transform doesn't match `make_variants(case)` → error.

Resolution: a 2e-5 difference fails and 5e-6 passes, for M1 and for M2 (judged in the larger frame).

Hausdorff by sampling is a lower bound on the true distance. Samples are ~1–2 mm apart on the test parts, so a defect narrower than that can slip between samples. F1–F5 cover each result individually; M1–M3 ask whether the runner is *consistent*, and a localized inconsistency the sampling misses would still have to pass F1–F5 in both runs. **Open:** density vs. runtime at calibration.

### D-30 Pipeline contract for M-checks (deferred to J2, which owns the pipeline time caps)

The pipeline must, per case:
1. `materialize` each variant;
2. run the runner on it in the same sandbox as the original;
3. load the variant result (or `None` if the runner reported `failed` or produced nothing);
4. pass the results to `Context.variants`.

That's 3 extra runner invocations per multi-edge case (2 per single-edge case), so the corpus run costs roughly 3–4× the plain run. **Deferred to J2**, which owns the time caps in `06_SERVER_PIPELINE.md`.

## 7. Follow-ups

| Item | From | Owner / when |
|---|---|---|
| Named V4 volume-floor key in `tolerances.toml` (now borrows `volume_rel_tol`) | D-15 | Phase 1 calibration task, own branch, measured justification, Xandor approves |
| Named F5 key in `tolerances.toml` (now borrows `meta_tol`) | D-22 | Same as above |
| Named V5 key in `tolerances.toml` (now borrows `seam_tol`) | D-31 | Same as above |
| Add F6 and F1's diagnostic role to `02_JUDGE_SPEC.md` §3B | D-32 | Xandor |
| Free-form stock cases in the calibration set; `radius_tol` vs stock OCCT's ~1e-5 approximation error | D-32, review H4 | Phase 1 calibration task |
| Scorer uses `judge.score.roles.case_passes` (F1 reported, not scored) | D-32 | J2/J3 |
| Add V5 to `02_JUDGE_SPEC.md` §3A | D-31 | Xandor |
| **Promote mixed-kind corners to scored once O1 lands** (O1 must cover the patch before the D-18 eligibility rule is dropped) | D-18 | When O1 is implemented |
| Generator never emits `area_delta` until A2 exists (tested for `box_corner_3edge`; J2 extends it to every family) | D-27 | J2 |
| Named F7 key in `tolerances.toml` (now borrows `angle_tol`) | D-36 | Phase 1 calibration task |
| F6: should the whole normal be radial within `angle_tol`, not only its part across the blend? | D-36 | Xandor, with calibration |
| Budget M1–M3 variant runs in the pipeline time caps | D-30 | J2 |
| Scorer calls `scoring_eligibility` and reports diagnostic cases separately | D-18 | J2/J3 |

