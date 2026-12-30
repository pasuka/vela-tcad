# Remote compute VM workflow

Use `scripts/Invoke-VelaVm.ps1` for SSH file transfer, isolated Vela/Sentaurus
environments and detached tasks. All examples below use placeholders. Real
addresses, ports, usernames, installation paths and validation job records stay
outside the repository.

## Private configuration

Keep connection details in the user's `~/.ssh/config` (on Windows,
`$env:USERPROFILE\.ssh\config`). Replace the example fields locally:

```sshconfig
Host vela-vm
    HostName HOST_ADDRESS
    Port SSH_PORT
    User REMOTE_USER
    IdentityFile ~/.ssh/PRIVATE_KEY_FILENAME
    IdentitiesOnly yes
    BatchMode yes
    StrictHostKeyChecking yes
    ConnectTimeout 15
    ServerAliveInterval 30
    ServerAliveCountMax 3
```

Store machine-specific paths in
`$env:USERPROFILE\.config\vela-vm\config.json`, outside the repository. Start
with [the example](../scripts/remote-vm/config.example.json), replacing its
placeholders. Its fields are `SshHost`, `RemoteBase` (an absolute writable remote
workspace) and `SentaurusRoot` (the directory containing the vendor `bin`).
Use `-ConfigFile` for an alternate private profile. Explicit `-RemoteBase` and
`-SentaurusRoot` override those paths. An explicit SSH alias must match the loaded
profile to avoid applying another machine's paths.

Do not copy the private JSON, SSH files, raw remote logs or connection transcripts
into public documentation. Keep detailed job IDs/source paths in user-local notes
such as `~/.config/vela-vm/validation-*.md`; build logs may also stay in the ignored
`build/` directory. Ignored files must not be force-added to Git.

## Environment behavior

The SSH command transport works with csh or Bash login shells. It clears the
inherited vendor library path before starting Bash, and skips shell startup files.
It does not alter the remote login shell, system profiles or vendor installation.

- **Vela**: `~/.local/bin/micromamba`, root `~/micromamba`, environment
  `vela-gcc16`. `Probe` checks the actual compiler and dependency versions.
  Installing MKL does not select a solver. The optional Linux PARDISO backend
  uses `VELA_LINEAR_SOLVER=pardiso_mkl` (or an explicit elimination variant)
  and an absolute `VELA_MKL_RT_LIBRARY` path. Verify it with the linear-solver
  tests before a numerical run; no silent fallback is provided.
- **Sentaurus**: uses privately configured `SentaurusRoot`, inherited license
  variables and optional `~/.config/vela-vm/sentaurus.env` (Bash syntax). No
  micromamba activation. Help output alone does not validate license checkout.
- **Plain**: basic system paths with conflicting library/Python variables cleared.

## Upload and build

Run from the current repository checkout in PowerShell:

```powershell
./scripts/Invoke-VelaVm.ps1 -Action Probe
./scripts/Invoke-VelaVm.ps1 -Action Probe -Environment Sentaurus
./scripts/Invoke-VelaVm.ps1 -Action Sync
```

`Sync` returns `REMOTE_DIR=<private-workspace>/sources/<unique-id>`. It includes
current contents of tracked files and non-ignored untracked files, omits deleted
files, ignored outputs and `.git`, and rejects symlinks/submodules requiring manual
review. Review `git status` first. Every snapshot uses a new directory and cannot
overwrite an active job's source. Snapshots are not Git checkouts.

```powershell
$remote = '<REMOTE_DIR returned by Sync>'
./scripts/Invoke-VelaVm.ps1 -Action Configure -RemoteDir $remote
./scripts/Invoke-VelaVm.ps1 -Action Build -RemoteDir $remote -Jobs 8
./scripts/Invoke-VelaVm.ps1 -Action Test -RemoteDir $remote -Jobs 4
```

Stop after a failed step. Configuration verifies UMFPACK, SPQR, METIS and
HDF5/HighFive state support. Build directory: `build-mamba-gcc16-eigen5-release`.
GCC 16 is required. Check actual Eigen discovery when changing dependencies.
Choose build/test concurrency according to the host allocation; example job
counts do not imply exclusive ownership of a machine's CPUs.

## Release qualification

Run the package action on a fresh synchronized source snapshot with the
Vela environment. It uses a separate `build-mamba-gcc16-eigen5-release-full`
directory and [release configuration](../cmake/CTestFull.cmake). Provide
the pinned Gmsh Python API, library and executable, oneMKL and the
[RHEL packaging inputs](sdevice_packaging.md#rhel-8-x86_64). The committed
SLOT, STI and TrenchGate NMOS fixtures travel with the snapshot.

```powershell
./scripts/Invoke-VelaVm.ps1 -Action Start -RemoteDir $remote `
    -Command 'bash scripts/remote-vm/build.sh package 4'
```

The second argument sets build and test parallelism. Optional packager
arguments such as `--patchelf` and `--license-root` follow it. This action
builds all targets and runs [all three tiers](../tests/regression/README.md#ctest-tiers)
before creating a package. It stops if configuration, build, inventory or
test verification fails. The GitHub time limit does not apply here. Check
the job exit code, `ctest-coverage.json` and the resulting `packages/` directory
in this build. Validate the extracted distribution separately.

## Detached tasks and file transfer

`Run` is synchronous and propagates failures. `Start` detaches a task with
`nohup`/`setsid` and returns `JOB_ID` and `JOB_DIR`, storing output and exit status.
It survives ordinary SSH disconnection, not VM reboot. Avoid `&` inside
`-Command`: the wrapper must wait for the real simulation process.

```powershell
./scripts/Invoke-VelaVm.ps1 -Action Start -RemoteDir $remote `
  -Command 'bash scripts/remote-vm/build.sh build 8'
./scripts/Invoke-VelaVm.ps1 -Action Status -JobId '<returned-job-id>'

# Use an existing writable parent and a fresh case directory.
$cases = '<absolute-remote-cases-directory>'
./scripts/Invoke-VelaVm.ps1 -Action Upload -LocalPath ./build/my-case `
  -RemotePath $cases
./scripts/Invoke-VelaVm.ps1 -Action Start -Environment Sentaurus `
  -RemoteDir "$cases/my-case" -Command 'sdevice device.cmd'
./scripts/Invoke-VelaVm.ps1 -Action Status -JobId '<returned-job-id>'
./scripts/Invoke-VelaVm.ps1 -Action Fetch -RemotePath "$cases/my-case" `
  -LocalPath ./build/vm-results
```

Use a standalone prepared deck with all mesh/parameter inputs present.
Workbench templates with `@...@` placeholders require preprocessing. Check
license availability and actual scientific outputs before claiming success.
`Status` reports FINISHED plus EXIT_CODE, RUNNING, or UNKNOWN_OR_INTERRUPTED;
the last state is not success.

Remote paths must be absolute ASCII paths without spaces or `..`. Upload/Fetch
use recursive SCP and may overwrite files at the selected destination. Source
snapshots and job outputs remain until explicitly cleaned up. `-DryRun` prints
resolved commands and can expose local/private paths; do not publish its output.

## Grouped Sentaurus Workbench validation

Use [the grouped runner](../scripts/run_sentaurus_workbench_validation.py) on
the Vela VM to replay the archived 41-case device campaign in eight Workbench
2024 projects. Provide a prepared case archive directory containing
`cases/<group>/<case>/attempts/`, a working Bash-tool Workbench project template,
and a relocatable RHEL 8 sd-sim package with HDF5 TDR support. Run the following
in the Sentaurus environment with Python 3.12 or later, using absolute paths.
The source snapshot provides the Vela readers used for comparison.

```bash
runner=/path/to/vela/scripts/run_sentaurus_workbench_validation.py
run_root=/path/to/new/campaign
python3 "$runner" prepare "$run_root" /path/to/case-archive \
  /path/to/template /path/to/vela-rhel8.tar.gz /path/to/vela-source \
  "$(command -v gsub)" /path/to/pilot-job
python3 "$runner" submit "$run_root" --wait-for-pilot
python3 "$runner" summary "$run_root"
```

`--wait-for-pilot` requires a passing `exit-code` in the supplied pilot job
directory. Use `submit --groups GROUP` to select a project and
`submit --remaining` to replay unfinished nodes after a submission has stopped.
The runner compares PLT curves and final VTU fields against the recorded
baseline, reads back the final HDF5 TDR, and writes `summary.json`. Open a
directory under `projects/` in Workbench. Each node records its result path
in `n<N>_sd_sim_results.txt`, including the logs and per-case comparison.

## Future chats and verification

Use the configured SSH alias and private profile; do not print their contents in
public artifacts. Do not substitute another host's paths or license settings.
Reuse installed tools, upload a fresh snapshot as needed, and record source path,
job ID, environment, input deck and results in private notes. Only submit requested
jobs, checking exit codes and scientific output.

Verify changes with PowerShell/Bash syntax checks, the snapshot regression
`tests/regression/test_remote_vm_snapshot.py`, remote environment probes, an
upload/download round-trip, and detached success/failure jobs. Build changes also
need project compilation and relevant CTest coverage. Store identifying evidence
outside tracked files.
