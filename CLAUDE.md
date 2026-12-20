# CLAUDE.md: Blendworks Judge

You are working on the **Judge**: the independent test harness for the Blendworks program. Read `docs/00_PROGRAM_OVERVIEW.md`, `docs/02_JUDGE_SPEC.md`, `docs/04_JUDGE_PROTOCOL.md` and `docs/06_SERVER_PIPELINE.md` before your first change in a session.

## What this repo is for
Deciding, with numbers we can trust, whether a fillet result is geometrically correct. Your job is to make the Judge **strict, independent and reproducible**. You are not trying to make any kernel look good.

## Hard rules
- **Never weaken a check to make a result pass.** If stock OCCT fails a check you believe is correct, that is a finding; record it in the Failure Atlas.
- **Never edit `judge/tolerances.toml`** except during the Phase 1 calibration task, and then only on a branch with a written justification (measured values from known-good/known-bad fixtures). Xandor approves all changes.
- **Never copy hidden cases, their IDs, parameters, seeds or logs into anything that leaves this repo:** scorecard comments, the visible pack, commit messages on other repos, or issue text.
- **Do not trust OCCT to check OCCT.** Use stock OCCT (`cadquery-ocp`) only to *read and sample* geometry. Correctness checks must rest on independent math (rolling-ball distances, normals, analytic formulas, SDF oracle, metamorphic comparisons).
- Every check needs a **known-good fixture that passes and a known-bad fixture that fails** before it's used in scoring.
- Treat every runner binary as hostile. Only run it through `judge/sandbox/` (Docker, `--network none`, read-only inputs, no env secrets, time and memory limits).

## Workflow
- Work on a branch, open a PR, and let Xandor merge. Don't push to `main`, don't merge.
- Merging doesn't deploy anything. The server runs a commit Xandor pins after reviewing it, so write PRs that are easy to review: small, with the reasoning in the description.
- `pipeline/` code runs on Xandor's production droplet alongside live sites. Respect the resource caps, never add network access to build/execute/score containers, and never read tokens from anywhere but `/etc/blendworks/token-*` via a git credential helper.
- Use the GitHub REST API via `gh api ...`. `gh pr`/`gh issue` subcommands are blocked in cloud sessions (GraphQL).
- Run `pytest -q` before every push. Keep the judge's own tests fast (< 2 min); put long corpus runs behind `pytest -m corpus`.
- When you find stock OCCT failing a case, freeze it into `corpus/` as a regression case with the generator seed.

## Models
Default model here is Sonnet. Use Opus (high effort) for oracle math and check design. Oracle math gets one Fable review before calibration. See `docs/01_MODEL_PLAYBOOK.md`.

## Layout
`judge/cases` · `judge/checks` · `judge/oracles` · `judge/generate` · `judge/sandbox` · `judge/score` · `corpus/{visible,hidden,seeds}` · `baselines/` · `atlas/`
