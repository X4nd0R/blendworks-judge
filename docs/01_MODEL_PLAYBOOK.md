# Model Playbook

Available in Claude Code (aliases): `fable` (Fable 5.2), `opus` (Opus 5.5), `sonnet` (Sonnet 5.5), `haiku` (Haiku 5.5). Switch in-session with `/model <alias>`, set depth with `/effort <low|medium|high|xhigh|max>`. Subagents take a `model:` field in `.claude/agents/*.md`.

**Cost order:** Fable ≫ Opus > Sonnet > Haiku. Fable may draw on usage credits depending on plan. Use it for hard reasoning, not for typing.

---

## The rules

1. **Fable diagnoses, others implement.** Fable's value is finding *why* a blend fails inside 30-year-old C++ surface code. Once the cause is written down, a cheaper model can usually write the fix.
2. **Never let one session write and grade the same thing.** Kernel patches get audited by a *separate* session that didn't write them. Judge checks get reviewed by a session that didn't write them.
3. **No model edits the judge's tolerances or holdout set.** Only Xandor merges those (enforced by branch protection, not by trust).
4. **Escalate, don't start high.** Start a task on the cheapest model in its row. Move up only on a concrete failure (stuck twice, wrong root cause, flaky fix).

## Assignments

### Judge (`blendworks-judge`)

| Task | Model | Effort | Why |
|---|---|---|---|
| Architecture: case format, runner contract, scorecard schema | **Opus** | high | Design decisions that everything else depends on |
| Oracle math: radius checks, tangency (G1) checks, analytic volume formulas, SDF oracle | **Opus** | high | Math must be right; mistakes here poison every result |
| **One-time review of oracle math** | **Fable** | high | A second, stronger set of eyes on the foundation. Worth the spend once |
| Case generator / fuzzer, metamorphic transforms (rotate, scale) | **Sonnet** | medium | Well-specified plumbing |
| Server pipeline: Docker images, `bw` jobs, systemd timer, scorecard posting | **Sonnet** | medium | Standard DevOps |
| Failure Atlas clustering (grouping failures into classes) | **Opus** | medium | Judgment calls about what counts as "the same bug" |
| Log summaries, scorecard formatting | **Haiku** | low | Cheap bulk text |

### Kernel Lab (`blendworks-occt`)

| Task | Model | Effort | Why |
|---|---|---|---|
| `fillet_runner` CLI, CMake trimming, local build/cache scripts | **Sonnet** | medium | Plumbing |
| Minimizing a failing case to the smallest repro | **Sonnet** → Opus | medium | Mechanical loop; escalate if the repro won't shrink |
| **Root-cause diagnosis in OCCT blend code** (`ChFi3d`, `BRepFilletAPI`, `BRepBlend`, `Blend*`) | **Fable** | high → max | The core bet of the whole program |
| Writing the patch from Fable's written diagnosis | **Opus** | high | Implementation with a clear target |
| Patch iterations after scorecard feedback | **Opus** → Fable | high | Go back to Fable only if the root cause looks wrong |
| **Auditor review of every patch before `judge-me`** | **Fable** or Opus (whichever *didn't* write it) | high | Looks for test-gaming and hidden regressions |
| OCCT upstream PR + DRAW test write-up | **Opus** | medium | Careful prose, OCCT conventions |

### Coordination

| Task | Model | Notes |
|---|---|---|
| Weekly status summary from scorecards | **Haiku** | Reads PR comments, writes a short digest |
| Go/no-go gate analysis (end of Phase 3) | **Opus** | Xandor makes the call |

## The auditor checklist (paste into the auditor session)

The auditor gets the diff and the diagnosis doc, **not** the conversation that produced them. It answers:

- [ ] Does the patch branch on anything that could identify specific test inputs (magic numbers, exact coordinates, edge counts)?
- [ ] Does it loosen any OCCT tolerance or precision constant? If so, is that justified by the diagnosis or just convenient?
- [ ] Does it swallow an exception or turn a failure into "success" with degraded geometry?
- [ ] Does the written root cause actually explain why the change fixes the failure?
- [ ] What else calls the changed function, and could those callers regress?
- **Verdict:** approve / request changes / reject, with reasons.

## Usage tips

- Pin the model in each repo's `.claude/settings.json` (`"model": "sonnet"`) so a session starts cheap. Switch up deliberately.
- Define subagents in `.claude/agents/` with fixed models, such as `diagnostician.md` (`model: fable`) and `auditor.md` (`model: opus`), so the right model gets used without remembering to switch.
- `CLAUDE_CODE_SUBAGENT_MODEL` in an environment's variables sets the default subagent model for that environment.
