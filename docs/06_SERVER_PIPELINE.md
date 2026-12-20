# Server Pipeline (replaces GitHub Actions)

All building and judging runs on Xandor's DigitalOcean droplet (Basic, 4 vCPU / 8 GB / 160 GB, Ubuntu, Docker already installed). No GitHub Actions anywhere.

**Why the server and not the PC:** it's always on, it already runs Docker, and **agents can't reach it.** Cloud sessions never get SSH access or credentials for it. That makes it the one place in the system that only Xandor controls, so it's where the "locks" live.

---

## 1. The big idea: the server pins what's trusted

GitHub branch protection on private repos needs a paid GitHub plan. We don't need it, because the server decides what code it trusts:

| Setting (in `/etc/blendworks/pipeline.env`) | Meaning | Changed by |
|---|---|---|
| `JUDGE_REF` | Judge commit SHA the server runs | Xandor over SSH, after reviewing it |
| `BASELINE_REF` | Kernel commit treated as stock OCCT | Xandor over SSH |
| `TOLERANCES_SHA256` | Hash the judge's `tolerances.toml` must match | Xandor over SSH |

An agent can merge whatever it wants on GitHub. **Nothing changes in scoring until Xandor bumps a pin on the server.** The Judge repo becomes a *proposal* queue, and the server is the source of truth.

## 2. Layout on the server

```
/etc/blendworks/
├── pipeline.env          # pins + settings (root:blendworks 640)
├── token-kernel          # fine-grained token, kernel repo (blendworks 600)
└── token-judge           # fine-grained token, judge repo, read-only (blendworks 600)
/srv/blendworks/
├── judge/                # git checkout of blendworks-judge at JUDGE_REF (incl. corpus/hidden)
├── ccache-seed/          # ccache from the BASELINE build (read-only to PR builds)
├── work/<sha>/           # per-PR: source, build, runner bundle, outputs (deleted after 7 days)
├── results/<sha>.json    # full scorecards (kept)
└── releases/             # build-cache + visible-pack tarballs before upload
```

- Unix user `blendworks` (no login shell, in the `docker` group) owns everything and runs the timer
- Pipeline code lives in the Judge repo under `pipeline/` and is deployed by checking out `JUDGE_REF`, so **the Kernel side has no say over how it's built or judged**

## 3. The loop (systemd timer, every 10 min, `flock` so only one run at a time)

```
1. SYNC      git -C judge fetch && checkout $JUDGE_REF
             verify sha256(judge/tolerances.toml) == $TOLERANCES_SHA256, else stop and log
2. FIND      REST: open PRs on blendworks-occt with label judge-me
             skip head SHAs that already have results/<sha>.json
3. FETCH     REST tarball of the kernel repo at <sha>  → work/<sha>/src
4. BUILD     docker run bw-builder  --network none --cpus 3 --memory 6g
               src mounted read-only, ccache-seed read-only, scratch ccache rw (throwaway)
             → work/<sha>/runner/  (fillet_runner + bundled libs)
             build failure → status "error: build failed" + log tail in PR comment
5. EXECUTE   docker run bw-exec  --network none --read-only --cpus 2 --memory 3g --pids-limit 256
               runner mounted read-only, ALL cases (visible + hidden) read-only, /out rw
             per-case wall clock limit from the case family (default 30 s)
             → work/<sha>/out/<case>/result.brep + result.json
6. SCORE     docker run bw-judge  --network none --read-only
               judge code + case files + outputs, all read-only. Never executes the runner
             → results/<sha>.json
7. POST      REST: commit statuses judge/visible + judge/hidden, upsert scorecard comment
```

**Execute and score are separate containers on purpose.** The runner (agent-written code) never shares a process space or filesystem with the scoring code, so it can't tamper with grading. It can see hidden inputs, which is unavoidable since it has to process them, but it has no network and its hidden-case outputs and logs are never posted.

## 4. Other jobs

| Job | Trigger | What it does |
|---|---|---|
| `baseline` | When `BASELINE_REF` or corpus version changes | Builds the stock runner, runs the full corpus → `judge/baselines/<corpus>.json` stays authoritative on the server (and is proposed back to the Judge repo for the record) |
| `build-cache` | Weekly, or manual | Builds the trimmed tree at `BASELINE_REF`, packs build dir + ccache → uploads as Release `build-cache-<ref>` on the kernel repo (for cloud sessions) |
| `visible-pack` | When corpus version changes | Packs `corpus/visible/` → uploads as Release `pack-v<corpus>` on the kernel repo |
| `gc` | Daily | Deletes `work/` dirs older than 7 days; prunes Docker images |

All jobs: `bin/bw <job>` for manual runs over SSH.

## 5. Not starving your live sites

The droplet also runs Caddy and your app containers. So:
- Build containers: `--cpus 3 --memory 6g`, process niceness 10. That leaves about a core and 2 GB for everything else
- Only one pipeline run at a time (`flock`)
- First full baseline build will take a while (estimate: under an hour on 3 cores for the trimmed modules; measured in Phase 2). After that, PR builds are incremental via the ccache seed
- Add 4 GB of swap as a safety net for link steps if it isn't there already
- If builds ever get in the way, the same `bin/bw` scripts can run on the Ubuntu desktop instead. Run it on **one** machine only, never both

## 6. The tokens

A fine-grained token applies the same permissions to every repo it covers, so use **two**, both stored only on the server:

| File | Repo | Permissions |
|---|---|---|
| `/etc/blendworks/token-kernel` | `blendworks-occt` only | Contents **read & write** (source tarballs + uploading Releases), Pull requests **read & write**, Commit statuses **read & write** |
| `/etc/blendworks/token-judge` | `blendworks-judge` only | Contents **read** |

Both are owned by `blendworks`, mode 600. They never go into a cloud environment, a repo, or a container (containers get no env vars from the host). Git reads them through a credential helper, never by putting the token in a URL.

## 7. Images

Dockerfiles live in the Judge repo under `pipeline/images/`:
- `bw-builder`: `ubuntu:24.04` + build-essential, cmake, ninja, ccache. No network at runtime
- `bw-exec`: `ubuntu:24.04` minimal + a tiny case-loop script (no Python needed). Same glibc as the builder
- `bw-judge`: Python 3.12 + the Judge's pinned requirements

Images are built on the server from the pinned `JUDGE_REF`, never pulled from anywhere the agents control.
