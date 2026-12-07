# SLOT LDMOS DF-ISE regression inputs

This fixture provides the preprocessed BVDS, IdVg, IdVd and IDSAT decks.
All four use one TDX export, `mesh/slot_msh.grd` and `mesh/slot_msh.dat`.
The decks retain their original PAR inputs and bias and solver settings.
BVDS and IdVg also use rebuilt IALMob geometry and transport tables, with
reference decks whose binding paths are relative to the extracted fixture.

## Run the numerical regressions

Configure a Release build with HDF5 state support and an extended80-capable
toolchain. Load the fixture cache initializer on a fresh build directory.
It verifies the archive and configures the four existing SLOT CTest entries.

```bash
cmake -S . -B build-slot -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -C reference_tcad/slot_ldmos_sentaurus2022/ci_u2022_12/EnableSlotFixtures.cmake
cmake --build build-slot --target sd-sim --parallel
ctest --test-dir build-slot -R '^slot_ldmos_(bvds|idvg|idvd|idsat)_sdevice$' \
  --output-on-failure --no-tests=error
```

CTest uses a separate working directory for each case. These runs use Vela
and its build dependencies. TDX is needed only to reproduce the export.

## Input provenance

TDX U-2022.12 exported the native input TDR with
`tdx -dd grid.tdr slot_msh`. The source TDR and GRD/DAT identities are
recorded in `migration.json`. The source TDR is identified by its hash.
The archive contains the exported GRD/DAT pair.

TDX preserved node IDs, regional triangle connectivity, the six material
interfaces and contact edges. For `gate` and `SLOT` the TDR boundary
metadata lists a different owner from the GRD. Vela resolves the same
physical contact owners for both inputs, PolySilicon and Oxide respectively.
The maximum coordinate delta from the native TDR was
`8.881784197001252e-16 um`. The IdVd and IDSAT arithmetic checks confirmed
extended80 input decoding. The difference in effective donor or acceptor
concentration, normalized with a scale floor of `1 cm^-3`, was below
`5e-16`.
Unsupported contact-level TDR datasets omitted by TDX are outside the
nodal doping input used here.

The BVDS and IdVg bound reference mesh uses the exported coordinates and
the original ordered connectivity. The transport geometry, avalanche
geometry and transport coefficients were rebuilt from that mesh. The
geometry audit covers 13,881 nodes, 27,275 bulk triangles and 37,579
transport edges. `migration.json` records the new hashes and the input
preflight status. The IALMob binding keeps its exact coordinate gate.

## Numerical validation

The Vela VM ran the four full sweeps in extended80 and compared them with
the archived TDR-input runs. IdVd and IDSAT passed CTest directly. BVDS and
IdVg reached their accepted endpoints and then failed publication with
E602 because the bound solver mesh lacked source boundary metadata.
The fixed exporter regenerated and verified both final HDF5 TDRs using
the preserved accepted VTU files. The original CTest results record those
two publication failures. Separate zero-bias sd-sim runs with the fixed
frontend verified BVDS Ogawa export and IdVg HDF5 export.

| Case | Accepted endpoint | Difference from the TDR-input baseline |
| --- | --- | --- |
| BVDS | 75 points and drain-current stop | Inner breakdown voltage at `1e-7 A/um` changed by `2.03e-8 V` |
| IdVg | 76 points and gate at 5 V | Final drain current changed by `6.10e-20 A/um` |
| IdVd | 110 points and drain at 60 V | Final drain current changed by `1.02e-8 A/um` (about `0.00172%`) |
| IDSAT | 29 drain points and 75 gate points, ending at 20 V and 5 V | Final drain current changed by `3.15e-16 A/um`. The extended80 state words matched exactly across Save and Load. |
