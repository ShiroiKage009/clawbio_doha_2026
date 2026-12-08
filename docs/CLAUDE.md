@AGENTS.md

## Monogenic variant prioritization project

This repository adds skills for ranking candidate genes in monogenic disease from trio WGS, blood RNA-seq and a medical report, and later a workflow that chains them. `PLAN.md` is the plan of record and `BUILD_STATUS.md` says where the build stands. Read both before any work. Update the plan when a decision changes and the board when a skill changes state.

### Sequence

- Stage 0, then stage 1: build the skills one at a time, in the order of PLAN.md section 11.2. Each must work alone (section 5.1) and pass gate 1 before it is merged and gate 2 before it is called released (section 11.3).
- Do not build `monogenic-case-orchestrator`, and do not make one skill import or call another, until the user says to start stage 2.
- The working branch never carries a test failure beyond the baseline recorded in step 0.3. Unfinished work stays on its `skill/<name>` branch.
- Move to the next skill without waiting for approval, and report each merge and release in a few lines.
- When the user says pause: park the current step on its branch, write the next action for each open skill in `BUILD_STATUS.md`, and list any detached jobs with their state files.

### Ground rules

- Public and synthetic data only. The user approved a cloud model for report parsing in this proof of concept (5 December 2026). Stop if any other data appears.
- Numbers come from code. Do not override a threshold, invent an association, or type an identifier, citation or column name from memory.
- Evidence without a resolvable source and a matching quote scores zero. Not assessable is never negative.
- The ClawBio rules in `AGENTS.md` apply to every new skill: tests first, synthetic demo data, reproducibility bundle, conformance checklist.
- Fixtures in the repository are synthetic rows in a real layout. Take the layout from a real run of the tool; keep real upstream outputs outside the repository. Exception (user, 6 December 2026): a lookup skill may commit trimmed recorded responses from a public service whose licence permits it, with source and capture date.
- Keep `model` and `effort` out of `SKILL.md` frontmatter; they live in `.claude/`.
- Work on one branch per skill. Never push to upstream ClawBio. Push only to the backup remote the user named in step 0.3, and only the clean export (below).

### Version control

Follow PLAN.md section 10.9.

- Track everything that is code, configuration or a decision. Never commit anything from `/data`, `.env` files, credentials, or any file over 5 MB.
- Builders commit on `skill/<name>` each time the tests go green, never only on the worktree's own branch.
- Merge skills into `monogenic` with `--no-ff`. Tag releases `<name>-v<version>`. Commit plan, board and contract changes when they are made, saying why.
- Leave no uncommitted work at a pause or at the end of a session.
- The backup remote holds a clean export, not the fork (user, 6 December 2026). After each merge, release and pause, run `uv run python scripts/export_clean_repo.py --dest /data/work/clean-repo --verify-into /data/scratch/clean-verify`, tag releases in the export too, and push its `main` and tags (PLAN.md 10.9). Skill branches stay local. Never handle the credential.
- Take upstream ClawBio changes only on a `sync/upstream-<date>` branch, after the full suite passes.

### Models

- This session runs on Opus 5.5 at high effort (`.claude/settings.json`).
- Delegate to the subagents in `.claude/agents/`; each has its own model and effort.
- Pass `model: fable` on an Agent call when: the gene has no established human disease link; two evidence lines conflict; a result still contradicts expectation after one investigation; the scoring logic or a contract is being designed or changed; a ranking is about to be reported.
- Do not use Fable for routine coding, file handling, pipeline monitoring or abstract screening. Do not use Sonnet for steps that read biomedical text. Do not use `max` effort.
- Record the model and effort in every agent-produced evidence row.
- When the Fable weekly limit is used up, pause all Fable work until it resets: park each Fable step on its branch and record it in `BUILD_STATUS.md`. Never fall back to paid usage credits without asking the user first (user, 6 December 2026). Non-Fable work may run on usage credits; Fable on credits still needs the user's approval (user, 7 December 2026). Check every limit with the usage tool, not only Fable's. Do not substitute another model for a step this section assigns to Fable.

### Spawning

- Subagents are the default. Build each skill with `skill-builder` in its own worktree, at most three at a time. Heavy validation runs go one at a time.
- Worktrees start from the local HEAD (`worktree.baseRef` in settings). Commit contracts and merged skills before spawning a builder, and keep the main checkout on the working branch.
- A builder returns a branch. Review it, run gate 1, then merge one skill at a time.
- Use a dynamic workflow for fan-out with cross-checking (many papers, many genes). Try three items before thirty.
- Do not start agent teams.

### Windows VM and WSL

- This session is a WSL session in the Claude desktop app on a Windows 11 VM. Everything runs inside the Ubuntu distribution, as the user `bio`, who has passwordless `sudo` (PLAN.md section 10.10).
- A setup session prepared this machine. `SETUP_REPORT.md` records what it installed and changed; read it before the machine survey.
- Use the set-up's layout: `/data/refs`, `/data/inputs`, `/data/runs`, `/data/work`, `/data/containers`, `/data/scratch`. Never put data or work under `/mnt/c` or another Windows drive (the 9P mount is slow).
- Storage split (user, 8 December 2026; PLAN.md 10.10): work in progress lives on an ext4 virtual disk on C: (`C:\WSL-fast\fast.vhdx`, mounted at `/fast`), and its folders are bind-mounted onto their usual paths: the repository and worktrees (`/home/bio/src`), `~/.cache`, `/data/work`, `/data/scratch` (also `TMPDIR`), Docker's data root, and uv's cache (`/home/bio/src/.uv-cache`). X: (the HDD) holds `/data/refs`, `/data/inputs` and `/data/runs`; the clean export (`/data/work/clean-repo`) is on C: with `/data/work`, and its copy of record is the backup remote. A job writes in `/data/work/<run>`; when it finishes, copy what is worth keeping to `/data/runs/<run>` in one pass, verify, and delete the work folder. Do not run many small reads and writes on X:. If `/fast` is not mounted, the usual paths refuse writes: stop and tell the user.
- Never run `wsl --shutdown`, and never change Windows settings or `.wslconfig`. Propose the change and let the user apply it.
- Plugins are not available in this session. Read skills from `skills/` directly.

### Long jobs

- Launch pipelines detached (`tmux` or `setsid nohup`) with a fixed work directory under `/data/work`, and write `/data/runs/<run>/state.json` (stage, command, PID, log path, start time).
- Poll with `/loop` or Monitor; give log reading to `pipeline-monitor`.
- A new session must be able to continue from `state.json` alone. Resume pipelines with `-resume`; never restart from scratch without saying why.

### Machine

- Before stage 0 work and before each heavy run, survey the machine as PLAN.md section 10.5 describes, and update `machine_profile.json` and `conf/machine.config`.
- State the time and disk estimate before a heavy launch. If a run does not fit, take a reduced route explicitly and record it. Never truncate data silently. Ask before anything that costs money.

### Downloads

- Nothing waits on a big download. Right after the machine survey, in step 0.2, write `conf/downloads.tsv` and start the queue, as PLAN.md section 10.6 describes. State the total size and time first; do not wait for approval to start.
- Take addresses from the tools' own documentation and configuration files or the provider's metadata, never from memory. Pin every item to the release the plan names.
- Run the queue detached, with resumable transfers and progress in `/data/runs/prefetch/state.json`. Verify checksums, then make the files read-only under `/data/refs` or `/data/inputs`.
- Start slow preparation (aligner indices, RNA cohort alignment) as soon as its inputs land.
- If a skill's downloads are not verified when its turn comes, build the next skill and record the reorder. Never sit idle on a transfer.
- Never sign in, accept a licence or request access to get a file. List it for the user.

### When to stop and ask

A run cannot fit even on a reduced route; a WSL or Windows setting needs changing; the downloads do not fit the disk; a file needs a sign-in, licence acceptance or access request; a licence blocks a tool; a contract has to change after a skill was released; anything would delete data that existed before the session; an open item in PLAN.md section 13 turns out differently from what the plan assumes; stage 1 is complete and stage 2 has not been requested.
