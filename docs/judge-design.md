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

### D-05 Multiple ops per case (open)

The schema accepts a list of ops (spec shape). The Phase 1 checks support **exactly one fillet op** and return `error` otherwise: a second op's edges would be located on the first op's result, which the Judge doesn't have. Options: keep cases single-op, or have the runner emit intermediate results. Recommend single-op for Phase 1.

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

Plane, cylinder, cone, sphere and torus are projected in closed form. Anything else (B-spline, offset, revolution) uses Gauss–Newton from the nearest point of a 41×41 seed grid over the face's UV window (+5%). This can converge to a local minimum on wild surfaces. Phase 1 families produce mostly analytic faces, but OCCT corner blends are often B-splines. **Mitigation to consider in calibration:** compare the Newton result against a dense brute-force sample on every free-form face in the baseline run and flag disagreements.

### D-10 Hidden cases (settled)

`LoadedCase.hidden` is true for anything under `corpus/hidden/`. Scorecard code (J2) must use it to strip ids, params and logs. Nothing in `judge/checks` prints case ids.

---

## 2. Check plumbing

### D-11 Result statuses (proposed)

The spec gives `pass | fail | error`. We add **`n/a`** for checks that don't apply to a case (A1 without a closed form, F-checks on an `infeasible` case). `n/a` is decided **from the case only, never from the result**, so a bad result can't make a check disappear. `error` (the Judge couldn't evaluate, including any exception inside a check) counts as not-pass. A Judge crash is never a pass (`judge/checks/base.py:run_check`).

## 3. Validity (V1–V4)

### D-12 V1 is OCCT's own verdict (settled by spec)

`BRepCheck_Analyzer(shape).IsValid()`, in `judge/brep/occ_validity.py`. It's the only OCCT verdict in the Judge. Known-bad fixture: a vertex moved 1 µm off its edges (tolerance 1e-7). It fails V1 and passes V2–V4, which shows V1 catches something the independent checks don't.

### D-13 V2: closed *and consistently oriented* (proposed; stricter than the spec's wording)

Spec: "every edge shared by exactly 2 faces". We require every non-degenerate edge to be used exactly twice, **once FORWARD and once REVERSED**. A shell with one face flipped passes the literal wording but isn't a valid solid boundary, so it fails V2 here. Seam edges (cylinder, torus) are two uses of the same face and count as two. Degenerated edges (sphere poles) are excluded. They have no 3D extent.

### D-14 V3: Euler–Poincaré for B-reps (proposed)

Per shell: `V − E + F − (L − F) = 2(1 − g)`, with `L` = number of wires (inner loops count) and degenerated edges excluded from `E`. Verified on box (g=0), sphere (poles), cylinder, torus (g=1), and a box with a through-hole (g=1). A non-integer or negative per-shell genus is a fail, never rounded. Expected genus = `expect.genus` if the case sets it, else the base solid's genus (a fillet never changes genus).

### D-15 V4: volume by our own integrator (proposed; floor is open)

- Solid count must equal `expect.solids` (default 1).
- Volume comes from `judge/geom/integrals.py`: the divergence theorem, with each trimmed face's integral turned into a pcurve boundary integral by Green's theorem. Exact to ≤ 5e-16 relative on box, cylinder, cone, sphere, torus, constructed fillet and holed box, plain and rotated. No tessellation, no `BRepGProp`.
- **Open:** "positive volume" is implemented as `V > volume_rel_tol × V_base` rather than `V > 0`, so a sliver of a result can't pass. That reuses the spec's `volume_rel_tol` for a second purpose. Confirm, or give V4 its own constant.
