# Kernel Lab Spec (`blendworks-occt`)

**Purpose:** a private copy of OCCT where agents diagnose and patch fillet/blend failures, and every patch is graded by a Judge the Lab can't see or touch.

**Base:** a **snapshot import** (not a GitHub fork) of `Open-Cascade-SAS/OCCT` at the latest **8.0.x release tag**, imported without upstream history. Two branches at import: `main` and `baseline` (identical). The server pins `BASELINE_REF` to that commit. GitHub doesn't allow private forks of public repos, which is why it's a snapshot.

---

## 1. Repo layout (additions to the OCCT tree)

```
blendworks-occt/
├── CLAUDE.md
├── blendworks/
│   ├── docs/               # program docs 00, 01, 03, 04
│   ├── runner/             # fillet_runner CLI (C++)
│   ├── scripts/
│   │   ├── build.sh        # incremental local build with ccache (cloud sessions)
│   │   ├── fetch_cache.sh  # pulls prebuilt build dir + ccache from Releases
│   │   └── run_pack.sh     # runs the visible case pack locally
│   ├── diagnoses/          # one markdown file per root-cause investigation
│   └── packs/              # visible case pack (downloaded, gitignored)
└── .claude/
    ├── settings.json       # default model: sonnet; SessionStart hook → fetch_cache.sh
    └── agents/
        ├── diagnostician.md  # model: fable
        └── auditor.md        # model: opus
```

OCCT's own `.github/workflows/` are **deleted** in the import commit. No GitHub Actions run on this repo.

## 2. `fillet_runner` (the only thing the Judge runs)

A small C++ CLI linked against this repo's OCCT. Contract in `04_JUDGE_PROTOCOL.md` §4:

```
fillet_runner --case <dir>/case.json --base <dir>/base.brep --out <outdir>
```

- Resolves edge locators (nearest edge midpoint within tolerance, tangent tie-break, same algorithm as the Judge)
- Applies ops with `BRepFilletAPI_MakeFillet`
- Writes `result.brep` with the **BREP format version pinned** to one the Judge's `cadquery-ocp` reads (verified in Phase 2)
- Writes `result.json`; exit 0 even on geometric failure
- No network, no reads/writes outside its arguments (the server enforces this anyway)

**The runner contains no fillet logic.** All fixes go into OCCT source.

**How it's built for judging is not this repo's call.** The server builds it with the recipe in the Judge repo (`pipeline/`). This repo provides source. Your local `build.sh` should mirror that recipe so local results match, but changing `build.sh` doesn't change judging.

## 3. Local builds in cloud sessions (4 vCPU / 16 GB)

**Trimmed build.** Only what the runner needs:
```
-DBUILD_MODULE_FoundationClasses=ON
-DBUILD_MODULE_ModelingData=ON
-DBUILD_MODULE_ModelingAlgorithms=ON
-DBUILD_MODULE_Visualization=OFF
-DBUILD_MODULE_ApplicationFramework=OFF
-DBUILD_MODULE_DataExchange=OFF
-DBUILD_MODULE_Draw=OFF        # ON only in the upstream phase (DRAW tests)
-DCMAKE_BUILD_TYPE=RelWithDebInfo
-DCMAKE_CXX_COMPILER_LAUNCHER=ccache
```
(Verify option names against the baseline tag's `CMakeLists.txt` in Phase 2; they've changed across OCCT versions.)

**Prebuilt cache.** The server publishes Release `build-cache-<baseline>` on this repo. A SessionStart hook runs `fetch_cache.sh` in the background (setup scripts are only cached if they finish in about 5 minutes, so the download can't live there). After that, touching one file in `TKFillet` rebuilds in minutes.

**Timeouts.** `BASH_DEFAULT_TIMEOUT_MS=600000` and `BASH_MAX_TIMEOUT_MS=1800000` are set in the `bw-kernel` environment.

## 4. Patch workflow (one investigation)

```
1. PICK      A failing visible case (or class) from the latest scorecard
2. MINIMIZE  Shrink to the smallest failing input → blendworks/diagnoses/<id>.md  [Sonnet]
3. DIAGNOSE  Trace into ChFi3d / BRepBlend / Blend* / BRepFilletAPI.             [Fable: diagnostician]
             Write the ROOT CAUSE before any code changes:
               - what the algorithm assumes
               - which input breaks the assumption
               - why the output is wrong (not just that it is)
4. PATCH     Smallest change that fixes the stated root cause.                    [Opus]
5. LOCAL     build.sh → run_pack.sh on the visible pack. No visible regressions.
6. AUDIT     Auditor reviews diff + diagnosis (checklist in 01_MODEL_PLAYBOOK.md). [Fable or Opus, not the author]
             Verdict recorded in the diagnosis doc.
7. SUBMIT    Open PR against `baseline`, add label `judge-me` (REST).
8. WAIT      Server posts scorecard within ~10–30 min (longer if a build queue).
9. ITERATE   Hidden regression? The root cause is probably wrong → back to 3, not 4.
```

One investigation per branch: `fix/<class>-<short-name>`. Diagnosis docs stay in the repo even when the patch fails. A dead end is data.

## 5. Branch rules

- PRs target `baseline`. The Judge always compares a PR's head against the server-pinned `BASELINE_REF`, so what's on `main` doesn't affect scoring
- `main` is where Xandor collects patches that passed the gate (he merges)
- Agents don't merge, don't force-push, don't delete branches (CLAUDE.md rule + `.claude/settings.json` deny rules; the cloud proxy also blocks branch deletion and tag pushes)

## 6. Kernel Lab v0 (Phase 2) definition of done

1. `fillet_runner` builds against `baseline` and passes its own unit tests
2. BREP output round-trips through the Judge's reader
3. Build cache Release published by the server; a fresh cloud session goes from start to runnable binary in < 10 min
4. A no-op PR (comment-only change) with `judge-me` gets a scorecard that **exactly matches baseline**. This proves the pipeline is honest before any real patch

## 7. Upstream (Phase 5)

The snapshot shares no git history with OCCT, so patches get carried over:
1. Fork `Open-Cascade-SAS/OCCT` publicly (normal GitHub fork) and branch from current `master`
2. Export the patch from this repo: `git format-patch baseline..fix/<branch>`
3. Apply in the public fork with `git am` (fix up any drift since the baseline tag)
4. Add a **DRAW test** reproducing the minimized failure (OCCT requires one, or equivalent C++ in the PR description); build with `Draw=ON` for this step
5. Sign the OCCT Contributor License Agreement once (read it first; it grants Open Cascade broad rights to the contribution)
6. Open a Draft PR to `Open-Cascade-SAS/OCCT`. PR description = the diagnosis doc, trimmed

Only gate-passing patches ever go public. Everything else stays private.
