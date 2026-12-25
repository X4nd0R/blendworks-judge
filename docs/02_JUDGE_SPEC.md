# Judge Spec (`blendworks-judge`)

**Purpose:** a locked, independent test harness that tells us, with numbers we trust, whether a fillet result is correct. It is the program's most valuable asset. It outlives any patch and is useful even if the kernel work fails.

**Stack:** Python 3.12, `cadquery-ocp` (stock OCCT bindings, for *reading and measuring* results only), `numpy`, `trimesh` + `manifold3d` (independent mesh math), `libfive` or a small NumPy SDF module (SDF oracle), `pytest`, `hypothesis` (property-based fuzzing), Docker (sandbox).

---

## 1. Repo layout

```
blendworks-judge/
├── CLAUDE.md
├── judge/
│   ├── cases/           # case schema, loader, edge locator
│   ├── checks/          # validity, fillet geometry, analytic, metamorphic
│   ├── oracles/         # analytic formulas, SDF oracle, external reference
│   ├── generate/        # fuzzer + case families
│   ├── sandbox/         # runs an untrusted runner binary in Docker
│   ├── score/           # scorecard build + GitHub posting
│   └── tolerances.toml  # LOCKED, see section 6
├── corpus/
│   ├── visible/         # published to the Kernel Lab as a case pack
│   ├── hidden/          # NEVER leaves this repo
│   └── seeds/           # Xandor's real broken parts, converted to cases
├── baselines/           # stock-OCCT results per corpus version
├── atlas/               # Failure Atlas reports
└── pipeline/          # server pipeline (see 06_SERVER_PIPELINE.md)
    ├── images/          # bw-builder, bw-exec, bw-judge Dockerfiles
    ├── build.sh         # THE build recipe for judged runners
    ├── bin/bw           # jobs: sync, run, baseline, build-cache, visible-pack, gc, atlas
    ├── systemd/         # blendworks.service + blendworks.timer
    └── install.sh       # run by Xandor on the server
```

## 2. Case format

One case is a directory:

```
corpus/visible/vb-0042/
├── case.json
└── base.brep          # input solid, OCCT BREP text format
```

`case.json`:

```json
{
  "id": "vb-0042",
  "class": "vertex_blend",
  "family": "box_corner_3edge",
  "params": { "box": [40, 30, 20], "radius": 4.0 },
  "ops": [
    {
      "op": "fillet",
      "radius": 4.0,
      "edges": [
        { "midpoint": [20, 0, 20], "tangent": [1, 0, 0] },
        { "midpoint": [40, 15, 20], "tangent": [0, 1, 0] },
        { "midpoint": [40, 0, 10], "tangent": [0, 0, 1] }
      ]
    }
  ],
  "expect": {
    "outcome": "success",
    "analytic": null
  },
  "provenance": "generated",
  "corpus_version": "0.1.0"
}
```

`analytic` is `null` when the family has no closed-form answer (as here: a 3-edge corner blend). Single-edge families fill it in, such as `{ "volume_removed": <r²(1 − π/4)·L> }`.

**Edges are located by geometry, not by index.** A locator is a midpoint (plus tangent to break ties), matched to the closest edge within `locator_tol`. This sidesteps topological naming entirely, and it means cases work across kernels.

`expect.outcome` is `success` (a fillet is geometrically possible and should be produced) or `infeasible` (the radius is too large and *any* correct kernel must refuse it). An `infeasible` case passes only if the runner reports failure cleanly. Silently returning garbage is a fail.

## 3. Checks (run on every result)

Every check returns `pass | fail | error` plus measured values. A case passes only if **all** applicable checks pass.

### A. Validity
| ID | Check |
|---|---|
| V1 | `BRepCheck_Analyzer` reports the solid valid |
| V2 | Closed shell: every edge shared by exactly 2 faces |
| V3 | Euler characteristic matches the expected genus (V − E + F = 2 − 2g per shell) |
| V4 | Positive volume, single solid (unless the case says otherwise) |
| V5 | **Vertex coincidence:** every edge's endpoints meet their vertices within a fixed tolerance from `tolerances.toml`. Tolerances declared in the result are reported, never trusted |

### B. Fillet geometry (sample ≥ 2,000 points per fillet face)
| ID | Check |
|---|---|
| F1 | **Rolling ball (diagnostic, not scored):** for each sample point *p* on a constant-radius fillet face, step inward along the surface normal by *r* to get ball center *c*. Then *c* must be exactly *r* from **both** support faces of the original solid (within `radius_tol`). This checks the defining property of a fillet without trusting the kernel's own spine |
| F2 | **Tangency (G1):** along each seam, the fillet normal matches the neighbor face normal within `angle_tol`. **Fillet-to-fillet seams** are scored too, but only at *full corners*: base vertices where every sharp edge is requested with the same radius and the same convexity. At other corners a crease can be correct, so those seams are reported, not scored. Full corners are decided from the case and base only, never from the result |
| F3 | **No gaps/overlaps:** seam curves on both sides coincide within `seam_tol` |
| F4 | **Fillet exists:** each requested edge is replaced. No sharp edge remains at a locator position |
| F5 | **Nothing else changed:** faces far from filleted edges are geometrically unchanged versus the base |
| F6 | **Constant-radius tangent blend (scored):** cross-sections are circular arcs of radius *r*, tangent to both support faces, within tolerance (1e-5 mm until calibrated). Rolling-ball and edge-normal sections are both accepted, but each blend face must fit one family throughout |
| F7 | **No hidden creases (scored):** the surface normal is continuous inside every blend face, within `angle_tol`. A crease buried in a single face fails, and so does one smoothed over a band too narrow for a correct blend of that radius on that base. The limit comes from the case and base only, never from the result |

**Used-up support faces:** when the correct fillets exactly use up a support face, no contact seam is left on it. The fillets must then meet each other tangentially where the face was, and F2 scores that seam. If the fillets would overlap past that point, that seam is reported, not scored, for now. Which situation applies is decided from the case and base only.

**Scoring eligibility:** whether a case is scored or diagnostic is decided from the case and base only. Corners with mixed radii or mixed convexity stay diagnostic until O1 can verify them.

### C. Analytic (only for families with closed-form answers)
| ID | Check |
|---|---|
| A1 | Volume removed matches the formula. Single straight edge between perpendicular faces: `r²(1 − π/4)·L` |
| A2 | Surface area delta matches the formula, where one exists |

### D. Metamorphic (the case is re-run transformed)
| ID | Check |
|---|---|
| M1 | **Rotation:** rotate the input by a random non-axis-aligned rotation, fillet, rotate back. The result must match the untransformed result (Hausdorff distance ≤ `meta_tol`) |
| M2 | **Scale:** scale input and radius by *k*; the result must equal the original scaled by *k* |
| M3 | **Edge order:** shuffle the edge list; the result must be identical |

### E. Oracles (independent "truth")
| ID | Check |
|---|---|
| O1 | **SDF oracle:** build the same filleted shape as a signed distance field (a rolling-ball fillet is exact for SDF offsets on supported families). Sample points on the B-rep result; their SDF distance must be ≈ 0 (≤ `sdf_tol`) |
| O2 | **External reference (optional, later):** compare to the same case modeled in a Parasolid-based tool (exported STEP) for families where O1 doesn't apply |

O1 applies only to families where the SDF construction is exact (convex box/prism edges and corners). Families without an oracle rely on A–D.

## 4. Case families (Phase 1)

| Class | Families | Why |
|---|---|---|
| `single_edge` | box edge, cylinder-to-plane edge | Sanity baseline; should be ~100% |
| `edge_chain` | tangent edge chains, closed loops | Common in real parts |
| `vertex_blend` | 3-edge box corner, 4-edge pyramid apex, mixed radii at a corner | Known pain point |
| `face_consumption` | radius ≥ adjacent face width (fillet must eat a face) | Classic failure |
| `variable_radius` | linear radius law along an edge | Harder math |
| `boolean_then_fillet` | fillet edges created by booleans | Where real parts break |
| `seeds` | Xandor's real broken parts | Ground truth from real use |

The generator (`hypothesis`-driven) sweeps sizes, radii (including near-infeasible), angles and rotations per family. **Every failure found is frozen into the corpus as a regression case.**

## 5. Visible vs hidden

- The generator emits each batch with a fixed seed; **every 5th case** (by deterministic hash) goes to `hidden/`.
- `hidden/` also holds a hand-picked set of nasty cases that are *never* mirrored in `visible/`.
- Visible packs are versioned (`pack-v0.1.0.zip`) and published as GitHub Releases on the **kernel** repo. See protocol.
- The hidden set is rotated (new seeds) each minor corpus version so it can't be learned by repeated probing.

## 6. Tolerances (`tolerances.toml`, LOCKED)

```toml
locator_tol = 1e-4   # mm, edge matching
radius_tol  = 1e-5   # mm, F1
angle_tol   = 1e-4   # radians, F2 (≈ 0.006°)
seam_tol    = 1e-5   # mm, F3
meta_tol    = 1e-5   # mm, M1–M3 (Hausdorff)
sdf_tol     = 1e-4   # mm, O1 (SDF sampling noise is higher)
volume_rel_tol = 1e-6
```

Starting values. Phase 1 calibrates them **on stock OCCT single-edge cases**: tolerances must be tight enough that known-good results pass with margin and known-bad ones fail. After calibration, the file is protected by CODEOWNERS. Any change needs Xandor's approval and bumps the corpus major version.

Calibration also gives V5 and F6 their own keys (until then V5 uses `seam_tol`). F6's value must sit above stock OCCT's approximation noise and well below the known-bad fixtures, so that tightening an OCCT accuracy setting alone doesn't move the score.

## 7. Sandbox (evaluating untrusted runners)

Every runner binary is treated as hostile. Runs happen on the server (`06_SERVER_PIPELINE.md` §3) in two separate containers:
- **Execute** (`bw-exec`): `--network none --read-only --cpus 2 --memory 3g --pids-limit 256`. Runner + case files read-only, one writable `/out` dir per case
- **Score** (`bw-judge`): `--network none --read-only`. Reads cases + outputs, **never executes the runner**
- **No secrets** in the container's environment
- Per-case wall clock limit: 30 s (configurable per family). Timeout = fail
- The runner's stdout/stderr are captured but **hidden-case logs are never posted**

## 8. Scorecard

Posted as a PR comment on the kernel repo plus two commit statuses: `judge/visible` and `judge/hidden`.

```
Blendworks Judge — corpus 0.3.0 — judge@<sha> — runner@<sha>
                  baseline   this PR   Δ
vertex_blend       41.2%     63.8%   +22.6  (hidden: 40.0% → 61.0%)
face_consumption   55.0%     55.0%     0.0
single_edge       100.0%    100.0%     0.0
REGRESSIONS: 0 visible, 0 hidden
NEW FAILURES (visible): none
Per-case detail (visible only): <artifact link>
```

Hidden cases contribute **only** per-class totals and the regression count. No IDs, parameters or logs.

## 9. Phase 1 deliverables (definition of done)

1. Case loader + geometric edge locator, unit-tested
2. Checks V1–V5, F1–F7, A1, M1–M3, O1 implemented, each with known-good and known-bad fixtures
3. Generator for all Phase 1 families; ≥ 2,000 cases total
4. Tolerances calibrated and locked
5. Baseline run against the stock runner (from the Kernel Lab's `baseline` tag)
6. **Failure Atlas v1:** pass rate per class/family, top failure modes with example case IDs (visible only), recommendation for the Phase 3 target class
7. Server pipeline (`pipeline/`) working end to end against a test PR, per `06_SERVER_PIPELINE.md`
