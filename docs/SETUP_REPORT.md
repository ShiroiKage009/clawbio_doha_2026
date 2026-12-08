# Monogenic build machine: setup report

Date: 2026-12-05. Host: Windows 11 Pro VM (QEMU/KVM). State log: `C:\monogenic-setup\STATE.md`. Scripts: `C:\monogenic-setup\scripts\` (copies in `~/setup/` inside WSL).

## Tier: Minimum

| | Minimum | This machine |
|---|---|---|
| vCPUs | 16 | 16 (AMD EPYC 7773X, 16 logical processors) |
| RAM | 64 GB | 64 GB (65,516 MB) |
| Data volume | 1.5 TB | 8 TB NTFS (X:), 8191.6 GB free |

CPU and RAM sit exactly at the minimum. The disk would qualify for the Comfortable tier. Nested virtualization works: the Windows hypervisor and VBS are running, and WSL 2 boots. WSL prints "Nested virtualization is not supported on this machine", but that refers to running VMs *inside* WSL, which this project does not need. The guest reports the disk's media type as "Unspecified", so SSD backing can't be confirmed from inside the VM.

## Given to WSL

- CPU: 14 vCPUs (Windows keeps 2)
- RAM: 56 GB in `.wslconfig` (Linux sees 54 GiB). Windows keeps 8 GB.
- Swap: 32 GB at `X:\WSL\swap.vhdx`
- Disk: `X:\WSL\Ubuntu-24.04\ext4.vhdx`, dynamic, max 7300 GB (the root filesystem shows 7.1T)
- Idle: `[general] instanceIdleTimeout=-1` (no distro auto-shutdown). `vmIdleTimeout=2147483647`, because Microsoft documents no "never" value for it.
- Networking: NAT (default)

## Versions

| Component | Version |
|---|---|
| WSL | 3.0.5.0 (kernel 6.18.58.1-microsoft-standard-WSL2) |
| Ubuntu | 24.04.5 LTS |
| Docker Engine | 29.10.1 (Docker apt repo; data-root `/data/containers/docker`; enabled under systemd) |
| Java | OpenJDK 21.0.13.1 (Ubuntu openjdk-21-jdk) |
| Nextflow | 26.10.7 build 15252 (≥ 25.10.4 required) |
| uv | 0.13.13 |
| Python | 3.12.16 (via `uv python install 3.12`) |
| nf-core tools | 4.2.2 (`uv tool install nf-core`) |
| git / git-lfs | 2.43.0 / 3.4.1 |
| Claude Code | 2.1.337 (native installer; `claude doctor`: "No installation issues found"; not signed in) |
| GitHub CLI | 2.106.1 (GitHub apt repo; not signed in) |
| Miniforge | conda 26.9.4 in `~/miniforge3`; base auto-activation off; not hooked into `.bashrc` |
| samtools / bcftools / htslib | 1.19.2 / 1.19 / 1.19 |

## Linux setup

- User `bio`: no password, passwordless sudo (`/etc/sudoers.d/bio`), member of `sudo` and `docker`.
- `/etc/wsl.conf`: `[boot] systemd=true`, `[user] default=bio`, `[interop] appendWindowsPath=false`. Checked: PID 1 is systemd, `whoami` returns bio.
- `~/.bashrc` sets `NXF_HOME=/data/containers/nextflow`, `NXF_WORK=/data/work`, `NXF_TEMP=/data/scratch`, `TMPDIR=/data/scratch` and adds `~/bin` and `~/.local/bin` to PATH. The block sits at the top of the file, above Ubuntu's non-interactive guard, so `bash -lc` and agent shells also get it.

## Directory layout (distro ext4 disk, owned by bio)

```
/data/refs  /data/inputs  /data/runs  /data/work  /data/containers  /data/scratch  ~/src  ~/setup
```

## Network check (from WSL, HTTPS, 15 s timeout)

All 35 hosts were reachable, with no failures. "Reachable" means any HTTP response came back; some roots return 403, 404 or 405 to a HEAD request, which still proves TLS and routing work. Full results: `/data/runs/netcheck-20261205-211205.tsv`.

## Changes to Windows

- WSL: `wsl --install --no-distribution` succeeded; `wsl --update` found nothing newer. VirtualMachinePlatform was already enabled. The WSL1 component stays disabled because WSL 2 doesn't need it. No reboot was needed.
- Power: High performance plan active. Sleep, hibernate and disk spin-down are set to never on AC and DC, the monitor never turns off on AC, and `powercfg /hibernate off` was run. The firmware offers no S1–S3 or hibernate states anyway.
- `%UserProfile%\.wslconfig` was replaced. The previous version, written by "ClawPrep" (48GB/14 CPUs/16GB swap), is backed up as `%UserProfile%\.wslconfig.pre-monogenic.bak` and `C:\monogenic-setup\wslconfig.pre-monogenic.bak`.
- Created `X:\WSL`. No disk was formatted, partitioned or deleted.

## Skipped or failed

1. **Windows Update policy: not applied.** Claude Code's permission classifier blocked the change.
2. **Defender exclusion for `X:\WSL`: not applied.** Blocked the same way.
   Both commands are in `C:\monogenic-setup\pending-admin-step3.ps1`; review it and run it yourself in an elevated PowerShell.
3. **Step 11 (repository): skipped at your request.** Nothing was cloned, the starter zip wasn't unpacked, `.git/info/exclude` wasn't edited and `uv sync` wasn't run. Because `~/src/ClawBio` doesn't exist, this report was copied to `~/SETUP_REPORT.md` in WSL rather than into the repo root.

## What you still need to do

1. Run `C:\monogenic-setup\pending-admin-step3.ps1` as Administrator: Windows Update notify-only with no auto-restart, plus the Defender exclusion.
2. Set up the repository. Clone your fork (or `https://github.com/ClawBio/ClawBio`) into `~/src/ClawBio`; for a fork cloned from upstream, use `git remote add fork <url>`. Unzip `monogenic-workflow-starter.zip` at the repo root, add `.claude/worktrees/` to `.git/info/exclude`, run `uv sync` and `uv run python clawbio.py list`, and finally `cp ~/SETUP_REPORT.md ~/src/ClawBio/`.
3. Sign in to Claude Code inside WSL: open the Ubuntu terminal, `cd ~/src/ClawBio`, run `tmux new -s monogenic` and then `claude`, and follow the sign-in link in a Windows browser.
4. Set `git config --global user.name` and `user.email`, and run `gh auth login` if the fork is on GitHub.
5. Take a hypervisor snapshot of the VM before the build starts.
6. Start the build with the first prompt from the plan.

## Changed after set-up: storage split (8 December 2026)

At the user's request, work in progress moved off X: (a hard drive) to an ext4 virtual disk on C:, `C:\WSL-fast\fast.vhdx` (dynamic, at most 150 GB), mounted at `/fast`. The user created the disk, attached it with `wsl --mount --vhd C:\WSL-fast\fast.vhdx --bare`, registered the logon task "WSL fast disk" that re-attaches it, and added a Defender exclusion for `C:\WSL-fast`. `/etc/fstab` mounts it by label `clawfast` and bind-mounts `/fast/src`, `/fast/cache`, `/fast/work`, `/fast/scratch` and `/fast/docker` onto `/home/bio/src`, `/home/bio/.cache`, `/data/work`, `/data/scratch` and `/data/containers/docker`. The original folders are kept on X: as `<path>.on-x`; the empty mount points under them are immutable. uv's cache is `/home/bio/src/.uv-cache` (`~/.config/uv/uv.toml`). Script and logs: `/data/runs/tools/fast_disk.sh`, `fast_disk_cutover.log`, `fast_disk_verify2.log`. See PLAN.md 10.10.
