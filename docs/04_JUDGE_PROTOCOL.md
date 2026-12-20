# Judge Protocol: Contract and Security Model

How the Kernel Lab, the Judge and the server pipeline communicate, and why the side doing the work can't tamper with the side grading it.

---

## 1. Threat model

We're not defending against a malicious human. We're defending against an **optimizing agent** that, under pressure to make a number go up, might:

| Risk | Example | Defense |
|---|---|---|
| Edit the tests | Loosen `radius_tol` until it passes | Judge repo not reachable from Kernel sessions; server only runs the pinned `JUDGE_REF` and checks the tolerance hash |
| Merge its own judge changes | Judge agent merges a PR weakening a check | Merging does nothing: the server runs the pinned commit until Xandor bumps it |
| Overfit to known cases | Special-case the coordinates of visible cases | Hidden holdout set + auditor review |
| Learn the hidden set | Infer hidden cases from repeated scores | Hidden results reported as class totals only; hidden set rotates each corpus version |
| Fake success | Return the unfilleted solid with status "ok" | Checks F4 (fillet exists), F5, analytic checks |
| Tamper with grading | Runner writes into scoring files, or kills the scorer | Execute and score run in **separate containers**; scorer never executes the runner |
| Exfiltrate / phone home | Build scripts or runner send hidden inputs out | Build, execute and score containers all run `--network none`; hidden outputs/logs never posted |
| Poison the build | A malicious CMake step corrupts cached objects for later builds | Baseline ccache mounted read-only; each PR writes to a throwaway cache |

## 2. Isolation layers

1. **Separate private repos.** `blendworks-judge` and `blendworks-occt`.
2. **Separate cloud environments.** `bw-judge` and `bw-kernel`. Neither holds any token or secret.
3. **Session repo scope.** Claude Code's GitHub proxy only serves the repos attached to a session. A Kernel session that reaches for the Judge repo gets a 403 (`... is not enabled for this session`). **Never attach both repos to one session**, and don't run them as threads of one Claude Code project.
4. **The server is the source of truth.** Agents have no access to it. It pins `JUDGE_REF`, `BASELINE_REF` and `TOLERANCES_SHA256`; only Xandor changes those, over SSH.
5. **The two tokens live only on the server** (`/etc/blendworks/token-*`, mode 600). Never in a repo, cloud environment or container.
6. **Containers with no network** for build, execute and score.

### Honest limits
- Cloud sessions act on GitHub with the Claude GitHub App's grant on your account. An agent *can* merge PRs in the repo it's attached to. With the server pins, that no longer matters for scoring. Merged code is a proposal until you pin it.
- The runner necessarily **sees** hidden-case inputs while processing them. It just can't send them anywhere or get them posted.
- The pipeline is only as trustworthy as what you pin. **Read the diff before bumping `JUDGE_REF`**, especially `judge/checks/`, `judge/tolerances.toml`, `corpus/hidden/` and `pipeline/`.

## 3. Data flow

### 3a. Visible case pack and build cache (server → Kernel repo)
- The server uploads Releases to the kernel repo: `pack-v<corpus>` (visible cases + `pack.json` with version, count, sha256) and `build-cache-<baseline>` (trimmed OCCT build dir + ccache)
- Kernel sessions download them with `gh release download` (REST). **Verify in K1 that private release downloads work through the cloud GitHub proxy.** Fallback: serve both tarballs from the droplet over HTTPS (Caddy, unguessable path) and add that host to `bw-kernel`'s allowed domains. Neither file is secret
- The Kernel Lab pins the pack version in `blendworks/packs/PACK_VERSION`

### 3b. Requesting a judgment (Kernel agent)
- Open a PR, add label `judge-me` via REST
- That's it. The server finds it on its next 10-minute pass

### 3c. Judging (server)
Defined in `06_SERVER_PIPELINE.md` §3: sync pinned Judge → find PRs → fetch source at head SHA → build → execute → score → post.
- Statuses: `judge/visible` and `judge/hidden`. Success = zero regressions and no new failures. Description = headline numbers
- One scorecard comment per PR, updated in place (format: `02_JUDGE_SPEC.md` §8)
- Comment includes **visible** failing case IDs + failing check IDs inline (capped at 50). Full detail stays on the server in `results/<sha>.json`
- New commits on the PR re-trigger automatically (new head SHA)

### 3d. Reading results (Kernel agent)
The cloud GitHub proxy blocks GraphQL, so `gh pr view` won't work. Use REST:
```
gh api repos/<owner>/blendworks-occt/issues/<pr>/comments
gh api repos/<owner>/blendworks-occt/commits/<sha>/statuses
```

## 4. Runner contract (`contract: 1`)

```
fillet_runner --case <dir>/case.json --base <dir>/base.brep --out <outdir>
```
- Writes `<outdir>/result.brep` (pinned BREP format version) and `<outdir>/result.json`: `{ "status": "ok"|"failed"|"error", "message": "...", "elapsed_ms": 123 }`
- Exit 0 on geometric failure; non-zero only on crash/bad input
- The **server's** build recipe (`pipeline/images/bw-builder` + `pipeline/build.sh` in the Judge repo) decides how the runner is built: CMake options, modules, compiler. The Kernel repo supplies source only. A Kernel PR can't change how it gets built for judging

## 5. Versioning

| Thing | Version | Bumped when |
|---|---|---|
| Corpus | semver | MAJOR: tolerance/check semantics · MINOR: new cases or hidden rotation · PATCH: metadata fixes |
| Judge + pipeline | git SHA, pinned on server as `JUDGE_REF` | Xandor reviews and bumps |
| Baseline | git SHA, pinned as `BASELINE_REF` | Xandor bumps (rare) |
| Runner contract | `contract: N` | Breaking CLI/format change. Both repos update; Xandor bumps pins together |

Every scorecard prints corpus version + `JUDGE_REF` + runner SHA + `BASELINE_REF`.

## 6. Changing the contract

1. Proposal written in the Judge repo (`docs/contract-v<N>.md`)
2. Judge PR and Kernel PR prepared in **separate sessions**
3. Xandor merges both, then bumps `JUDGE_REF` on the server
