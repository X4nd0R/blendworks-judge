# Setup Runbook

Steps marked 👤 are Xandor's (repos, tokens, the server, pins: things agents never touch). Everything else is done by agent sessions using the kickoff prompts at the bottom.

**What you need:** GitHub (Free plan is fine), a Claude plan with Claude Code cloud sessions, SSH to the droplet. About 1–1.5 hours for Phase 0.

---

## Phase 0: Repos, server and environments (👤 all of it)

### A. Kernel repo: private OCCT snapshot
1. On GitHub, create an **empty private** repo `blendworks-occt` (no README).
2. Find the latest 8.0.x release tag on `github.com/Open-Cascade-SAS/OCCT/tags`, then on your Ubuntu box (swap in the real tag for `V8_0_x` and your username):

```
git clone --depth 1 --branch V8_0_x https://github.com/Open-Cascade-SAS/OCCT.git blendworks-occt
```
```
cd blendworks-occt
```
```
rm -rf .git .github/workflows
```
```
git init -b main
```
```
git add .
```
```
git commit -m "Import OCCT V8_0_x snapshot"
```
```
git branch baseline
```
```
git remote add origin git@github.com:YOURNAME/blendworks-occt.git
```
```
git push -u origin main baseline
```
```
git rev-parse HEAD
```
Save that last SHA. It's your `BASELINE_REF`.

3. In the repo: **Issues → Labels → New label** → `judge-me`.

### B. Judge repo
4. Create **private** repo `blendworks-judge` with a README.

### C. Seed the docs
5. **Judge repo:** upload all seven spec files to `docs/`, and `judge/CLAUDE.md` to the repo root as `CLAUDE.md`.
6. **Kernel repo:** upload `00`, `01`, `03`, `04` to `blendworks/docs/`, and `kernel/CLAUDE.md` to the root as `CLAUDE.md`. (The Kernel side gets the rules, not the answer key.)

### D. Claude GitHub App
7. `github.com/apps/claude` → **Configure** → *Only select repositories* → both repos. Connect cloud sessions through the **GitHub App, not `/web-setup`**, so sessions use the app's scoped access instead of your full `gh` token.

### E. Tokens (two fine-grained tokens: `github.com/settings/personal-access-tokens`)
8. **`bw-kernel-pipeline`** · 90 days · *Only select repositories →* `blendworks-occt`
   Contents **Read and write** · Pull requests **Read and write** · Commit statuses **Read and write**
9. **`bw-judge-pipeline`** · 90 days · *Only select repositories →* `blendworks-judge`
   Contents **Read-only**
10. Calendar reminder for expiry. Don't paste either token anywhere except the server files below.

### F. Server prep (SSH to the droplet)
11. Service user (no login shell), Docker access, config dir:
```
sudo adduser --system --group --home /opt/blendworks blendworks
```
```
sudo usermod -aG docker blendworks
```
```
sudo mkdir -p /etc/blendworks
```
12. Token files: create them empty with the right permissions first, then paste in each token with an editor:
```
sudo install -m 600 -o blendworks -g blendworks /dev/null /etc/blendworks/token-kernel
```
```
sudo install -m 600 -o blendworks -g blendworks /dev/null /etc/blendworks/token-judge
```
```
sudo nano /etc/blendworks/token-kernel
```
```
sudo nano /etc/blendworks/token-judge
```
13. Swap safety net for big link steps. Check first:
```
swapon --show
```
If that prints nothing, add 4 GB:
```
sudo fallocate -l 4G /swapfile
```
```
sudo chmod 600 /swapfile
```
```
sudo mkswap /swapfile
```
```
sudo swapon /swapfile
```
```
echo '/swapfile none swap sw 0 0' | sudo tee -a /etc/fstab
```

The pipeline itself (images, scripts, systemd timer) gets written by the Judge agent in J2 and installed by you in **Phase 2 deploy** below.

### G. Cloud environments (claude.ai/code → environment selector → **Add environment**)
14. **`bw-judge`**: Network **Limited**, ✅ Allow package managers
    - Variables:
      ```
      BASH_DEFAULT_TIMEOUT_MS=600000
      BASH_MAX_TIMEOUT_MS=1800000
      ```
    - Setup script:
      ```bash
      #!/bin/bash
      set -e
      pip install --break-system-packages cadquery-ocp numpy trimesh manifold3d hypothesis pytest
      ```
15. **`bw-kernel`**: Network **Limited**, ✅ Allow package managers
    - Variables: same two lines
    - Setup script:
      ```bash
      #!/bin/bash
      set -e
      apt-get update
      apt-get install -y build-essential cmake ninja-build ccache
      ```
    - **No tokens or secrets in either environment.**

### Phase 0 checklist
- [ ] `blendworks-occt` private snapshot with `main` + `baseline`, workflows removed, `judge-me` label, `BASELINE_REF` saved
- [ ] `blendworks-judge` private
- [ ] Docs + CLAUDE.md seeded in both
- [ ] Claude GitHub App on both
- [ ] Two tokens created, saved only on the server
- [ ] `blendworks` user, token files, swap
- [ ] `bw-judge` + `bw-kernel` environments

---

## Phase 2 deploy: turning the pipeline on (👤, after J2 and K1 are merged)

1. **Read the diff** of everything under `pipeline/`, `judge/checks/` and `judge/tolerances.toml` in the Judge repo.
2. Note the Judge commit SHA you reviewed. That's your `JUDGE_REF`.
3. On the server, run the install script J2 wrote. It clones the Judge repo using `token-judge`, builds the three Docker images from that exact commit, installs the systemd timer, and creates `/etc/blendworks/pipeline.env`.
4. Fill in the pins in `/etc/blendworks/pipeline.env`:
```
sudo nano /etc/blendworks/pipeline.env
```
   - `JUDGE_REF=<sha you reviewed>`
   - `BASELINE_REF=<sha from Phase 0 step 2>`
   - `TOLERANCES_SHA256=<output of the next command>`
```
sha256sum /opt/blendworks/judge/judge/tolerances.toml
```
5. First runs (one at a time; the baseline build is the slow one):
```
sudo -u blendworks /opt/blendworks/judge/pipeline/bin/bw baseline
```
```
sudo -u blendworks /opt/blendworks/judge/pipeline/bin/bw build-cache
```
```
sudo -u blendworks /opt/blendworks/judge/pipeline/bin/bw visible-pack
```
```
sudo systemctl enable --now blendworks.timer
```

**Bumping the Judge later:** review the diff → update `JUDGE_REF` (and `TOLERANCES_SHA256` if tolerances changed) → `bw sync`. Until you do, merged Judge changes have no effect.

---

## Session rules (every session)
- **One repo per session.** Judge sessions use `bw-judge`; Kernel sessions use `bw-kernel`. Never both.
- Agents open PRs. You merge, and you pin.
- Start on the playbook's model for the task (`/model sonnet` etc.) and escalate deliberately.

---

## Kickoff prompts (drafts, to talk through before running)

### J1: Judge foundations (Judge repo · `bw-judge` · `/model opus` · `/effort high`)
```
Read CLAUDE.md and docs/00–06. Build Judge Phase 1 foundations from
docs/02_JUDGE_SPEC.md: case schema + loader, geometric edge locator, and checks
V1–V4, F1–F5, A1, M1–M3, each with known-good and known-bad fixtures and tests.
Skip the SDF oracle (O1) for now. Record open design decisions in
docs/judge-design.md. Add .claude/settings.json defaulting to sonnet, with deny
rules for merging PRs or deleting branches via gh api. One PR per logical
chunk; don't merge.
```

### J1b: Oracle math review (Judge repo · `bw-judge` · `/model fable` · `/effort high`)
```
Review the math in judge/checks/ and judge/oracles/ as an independent reviewer.
You did not write this code. For each check: is the math correct, can it pass a
wrong result, can it fail a correct one, and are tolerances sensible relative to
double precision and OCCT's Precision::Confusion()? Write findings to
docs/oracle-review.md ranked by severity. Don't change code.
```

### K1: Runner and local build (Kernel repo · `bw-kernel` · `/model sonnet`)
```
Read CLAUDE.md and blendworks/docs/. Build Kernel Lab Phase 2 from
03_KERNEL_LAB_SPEC.md: fillet_runner per the contract in 04_JUDGE_PROTOCOL.md §4,
the trimmed CMake configuration (verify module option names against this tag),
build.sh / fetch_cache.sh / run_pack.sh, the SessionStart hook for
fetch_cache.sh, and .claude/agents diagnostician (fable) and auditor (opus).
Test whether `gh release download` works for this private repo from this
session and report the result. Branch from baseline; open PRs; don't merge.
Write down anything in the spec that turned out wrong for this OCCT version.
```

### J2: Generator, calibration, server pipeline (Judge repo · `bw-judge` · `/model sonnet`, Opus for calibration)
```
Build the rest of Judge Phase 1 plus the server pipeline in
docs/06_SERVER_PIPELINE.md: case generator for all Phase 1 families (≥2,000
cases, deterministic seeds, every 5th to hidden/), tolerance calibration on
single_edge cases (propose values with evidence in a PR), pipeline/images
(bw-builder, bw-exec, bw-judge), pipeline/build.sh matching the runner build in
the Kernel spec, pipeline/bin/bw with jobs sync/run/baseline/build-cache/
visible-pack/gc/atlas, systemd service + timer, and pipeline/install.sh. The
server has 4 vCPU / 8 GB and hosts other sites: respect the resource caps.
Git must read tokens through a credential helper from /etc/blendworks/token-*,
never from a URL or env var in a container. Don't merge.
```

### J3: Failure Atlas (Judge repo · `bw-judge` · `/model opus`)
Run after the first baseline. Upload the baseline results from the server to `baselines/` in the Judge repo first.
```
Using baselines/<corpus>.json, write atlas/failure-atlas-v1.md: pass rate per
class and family, top failure modes with example visible case IDs, and a
recommended Phase 3 target class with reasoning. Never mention hidden case
IDs or parameters.
```

### K2: Pipeline honesty test (Kernel repo · `bw-kernel` · `/model sonnet`)
```
Open a PR against baseline with a comment-only change, add the judge-me label
via gh api, and confirm the scorecard matches baseline exactly. If anything
differs, investigate the pipeline, not OCCT, and report.
```

### K3: The weekend experiment (Kernel repo · `bw-kernel` · `/model opus`)
```
Target class: <from Failure Atlas>. Follow 03_KERNEL_LAB_SPEC.md §4 exactly.
Pick the 3 most common visible failure modes in this class. For each: minimize,
then hand the minimized case to the diagnostician subagent for root cause,
written to blendworks/diagnoses/ before any code changes. Implement the patch
from the diagnosis, run the visible pack, get an auditor verdict, then open a
judge-me PR against baseline. Iterate on scorecards. Stop when the budget is
spent or the gate in 00_PROGRAM_OVERVIEW.md §4 is met, and write
blendworks/diagnoses/WEEKEND_REPORT.md.
```

---

## If something breaks

| Symptom | Likely cause | Fix |
|---|---|---|
| Session setup hangs | Setup script > ~5 min or blocked host | Move slow steps to a SessionStart hook; check network level |
| `GitHub access to ... is not enabled for this session` | Repo not attached | Expected if it's the *other* repo. That's the isolation working |
| `gh pr ...` returns 403 GraphQL | Cloud proxy blocks GraphQL | Use `gh api repos/...` REST calls |
| Cache download fails in a Kernel session | Private release download blocked | Serve the tarball from the droplet over HTTPS; add the host to `bw-kernel` allowed domains |
| No scorecard after 30 min | Timer stopped, token expired, label missing, build queue | `systemctl status blendworks.timer`, then `journalctl -u blendworks -n 100` |
| Pipeline logs "tolerance hash mismatch" | Judge tolerances changed without a pin update | Review the change; update `TOLERANCES_SHA256` only if you approve it |
| Your sites get slow during builds | Build caps too high | Lower `--cpus`/`--memory` in `pipeline.env`, or move the pipeline to the desktop |
| No-op PR scorecard ≠ baseline | Nondeterminism | Stop all patch work until fixed. Nothing else is trustworthy until this passes |
