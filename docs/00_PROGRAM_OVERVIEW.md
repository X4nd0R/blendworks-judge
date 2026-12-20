# Blendworks: Program Overview

**Goal:** find out whether AI-driven development can meaningfully fix fillet/blend failures in the OpenCascade (OCCT) kernel. If it can, scale it up. If it can't, stop cheaply and pivot to the hybrid SDF track.

**Owner:** Xandor · **Status:** Spec v2 (2026-12-20): private repos, server pipeline, no GitHub Actions · **Working name:** Blendworks

---

## 1. Why this is shaped the way it is

The hard part of kernel work isn't writing code, it's **knowing when the code is right**. Kernel bugs don't crash. They return a surface that's slightly off, a solid that's almost watertight, or a fillet that picked the wrong valid solution.

So the program is built around one rule:

> **The thing that judges the work is never controlled by the thing doing the work.**

That splits it into three pieces:

| | **Judge** (`blendworks-judge`) | **Kernel Lab** (`blendworks-occt`) | **Server pipeline** (droplet) |
|---|---|---|---|
| Job | Cases, checks, scoring code, pipeline code | Diagnose and patch OCCT fillet code | Build, execute, score, post results |
| Lives | Private GitHub repo | Private GitHub repo (snapshot of OCCT) | Xandor's DigitalOcean droplet |
| Changed by | Judge agent sessions (PRs) | Kernel agent sessions (PRs) | **Only Xandor, over SSH** |
| Can see | n/a | Only its own repo + scorecards | Both repos (via two scoped tokens) |
| Secrets | None | None | The two GitHub tokens |

The server **pins** which Judge commit, which baseline and which tolerance file are trusted. Agents can propose anything; nothing changes in scoring until Xandor bumps a pin. That's what makes this work without paid GitHub branch protection.

## 2. How they talk

```
 KERNEL LAB (private repo)             SERVER (Xandor only)                  JUDGE (private repo)
 ┌──────────────────────┐            ┌──────────────────────────┐          ┌───────────────────┐
 │ Agent patches OCCT    │            │ every 10 min:            │◀─pinned──│ cases (vis+hidden)│
 │  → PR + "judge-me"    │──source───▶│  build   (no network)    │  commit  │ checks, oracles   │
 │                       │            │  execute (no network)    │          │ pipeline code     │
 │ reads scorecard       │◀─comment───│  score   (no network)    │          └───────────────────┘
 │ downloads releases    │◀─releases──│  post results            │
 │  (visible pack, cache)│            └──────────────────────────┘
 └──────────────────────┘
```

- The Kernel side only ever sees: its own repo, the visible case pack, the build cache, and scorecards (full detail for visible cases, totals only for hidden ones).
- No repo pushes anything anywhere. The server pulls from both and posts back.

Full contract: `04_JUDGE_PROTOCOL.md`. Server details: `06_SERVER_PIPELINE.md`.

## 3. Phases and gates

| Phase | What | Exit gate |
|---|---|---|
| **0. Setup** | Repos, server user + token, cloud environments | Runbook checklist complete (`05_SETUP_RUNBOOK.md`) |
| **1. Judge v0** | Case format, checks, oracles, generator, pipeline code | Checks pass their known-good/known-bad fixtures |
| **2. Kernel Lab v0 + pipeline live** | `fillet_runner`, trimmed build, server pipeline deployed, baseline run | **Failure Atlas v1** + a no-op PR scores exactly baseline |
| **3. Weekend experiment** | One failure class, one weekend, patch attempts | See gate below |
| **4. Decide** | Go / pivot / stop | Section 4 |
| **5. Upstream** | Public fork, carry patches over, OCCT PRs with DRAW tests | First PR merged or under active review |

**Phase 3 target class:** picked from the Failure Atlas. Default if undecided: *vertex blends, where 3+ filleted edges meet at a corner.* Xandor's real broken parts go in as seed cases in Phase 1.

## 4. The "does AI change the game" gate (end of Phase 3)

**GO** if **all** hold:
- Target class hidden-set pass rate improves **≥ 15 percentage points** over baseline
- **Zero regressions** (visible or hidden)
- Independent auditor finds **no test-gaming**
- The patch is small enough for a human to understand, with a written root cause

**PIVOT** to the hybrid SDF track if patches are real but tiny or regress elsewhere. **STOP** if nothing moves after the weekend budget.

## 5. Budget and cost notes

- Cloud sessions count against plan usage. **Fable can bill to usage credits** depending on plan, so treat it as the scarce resource (see `01_MODEL_PLAYBOOK.md`).
- Cloud VM per session: 4 vCPU / 16 GB / 30 GB, used for local builds while an agent works.
- Server: 4 vCPU / 8 GB / 160 GB. Pipeline builds are capped at 3 cores / 6 GB so your live sites keep breathing.
- **No GitHub Actions minutes used. No paid GitHub plan needed.**

## 6. File map

| File | Purpose |
|---|---|
| `00_PROGRAM_OVERVIEW.md` | This file |
| `01_MODEL_PLAYBOOK.md` | Which model does what, and why |
| `02_JUDGE_SPEC.md` | The test harness: cases, checks, oracles, scorecards |
| `03_KERNEL_LAB_SPEC.md` | The OCCT snapshot repo: runner, build, patch workflow |
| `04_JUDGE_PROTOCOL.md` | The contract between the pieces, plus the security model |
| `05_SETUP_RUNBOOK.md` | Step-by-step setup and first-session prompts |
| `06_SERVER_PIPELINE.md` | The build/execute/score pipeline on the droplet |
| `judge/CLAUDE.md` | Drop into the Judge repo root |
| `kernel/CLAUDE.md` | Drop into the Kernel repo root |
