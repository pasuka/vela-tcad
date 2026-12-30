# TrenchGate NMOS regression data

The [opt-in suite](../../../docs/validation/trenchgate_nmos_fields.md)
uses one shared archive and one archive per case. To enable it on Windows
with the UCRT64 toolchain on PATH, run from the repository root.

```powershell
cmake --preset windows-ucrt64-release-sentaurus2022 -C reference_tcad/trenchgate_nmos_sentaurus2024/ci_v2024_03/EnableTrenchGateNmosFixtures.cmake
cmake --build --preset windows-ucrt64-release-sentaurus2022 --target sd-sim
ctest --test-dir build-release/sentaurus2022 -L '^trenchgate-nmos$' --no-tests=error --output-on-failure
```

The initial cache file enables `VELA_ENABLE_TRENCHGATE_NMOS_CI`. Leave
`VELA_TRENCHGATE_NMOS_DATA` empty in both cache and environment for this set.

| Archive | Contents | Points |
| --- | --- | ---: |
| shared-v1.tar.gz | MOS and diode GRD/DAT pairs and one material PAR | 0 |
| idvg-v1.tar.gz | Gate sweep | 41 |
| idvd-v1.tar.gz | Drain sweep | 41 |
| diode-v1.tar.gz | Body diode IV | 51 |
| bvds-v1.tar.gz | Off-state breakdown and circuit inputs | 47 |

Each case retains its command files, reference metadata and original NPZ
bytes. The loader checks the shared files against each `command.json` and
restores the original PAR names. The reconstructed tree has 213 files.
The original single archive has SHA-256
`4d4e985b49b127de61071e82a0d8e2eb0593f14ad4ac5d9827921d63e392dae5`.

`fixture.sha256` covers all five archives and `manifest.json`. The manifest
records the SHA-256 of sorted file checksums in `<hash>  ./<relative path>`
format with LF endings, relative to the data directory. CMake uses a
checksum-specific build directory. Configuration rechecks an existing
tree and fails on changes. For a damaged cache, move the affected generated
data directory aside and configure again.

## Rebuilding from a qualified directory

Use fresh output directories. Compare the manifest with the approved
baseline before replacing any files. Keep raw exports and simulation
outputs outside the source tree.

```sh
python scripts/trenchgate_nmos_inputs.py --data "$TG_PACK" --pack build/new-fixtures
python scripts/trenchgate_nmos_inputs.py --fixtures build/new-fixtures --data build/restored-data
```
