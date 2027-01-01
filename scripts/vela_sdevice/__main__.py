"""Run SDevice command files with Vela via sd-sim or vela device (stdlib only)."""
from __future__ import annotations
import argparse
import json
from decimal import InvalidOperation
from pathlib import Path
import shutil
import sys
from .log_levels import FILE_LOG_LEVELS
from .materials import default_models_par_path
from .numerical_profiles import PROFILES
from .orchestrator import DeviceRun, version_info
from .orchestrator.support import RunError


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, f"E202: Option is not supported by {self.prog}: {message}\n")


# These spellings are recognized, but never silently ignored or simulated.
RESERVED_OPTIONS = {
    "-d": "Jacobian/RHS debug export",
    "-n": "Newton log suppression (use --check for input validation)",
    "-L": "Per-material parameter library export",
    "-M": "Mole-fraction-dependent regional parameter export",
    "-S": "SiC parameter export",
    "-r": "Material-library-backed parameter export",
    "-ver": "Installed simulator version selection",
    "-rel": "Installed simulator release selection",
    "-versions": "Installed simulator version listing",
    "--max_threads": "Solver/assembly thread cap (use --threads to set a count)",
    "--tcl": "Tcl command evaluation",
    "--xml": "Additional XML log",
    "--field-names": "Field names and PMI indices",
    "--parameter-names": "Rampable parameter listing",
    "--compiler-version": "Compiler version reporting",
    "-P:All": "Material-selected model parameter export (-P:<material>[:x[:y]])",
    "-L:All": "Material-selected library export (-L:<material>[:x[:y]])",
}


class ReservedOption(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        pending = list(getattr(namespace, self.dest, None) or [])
        pending.append((option_string, self.const))
        setattr(namespace, self.dest, pending)


def reserved_options(parser, argv):
    group = parser.add_argument_group("Reserved options (not implemented; exit code 2)")
    for flag, description in RESERVED_OPTIONS.items():
        group.add_argument(flag, action=ReservedOption, const=description,
                           nargs="?" if flag in ("-ver", "-rel", "--max_threads") else 0,
                           dest="reserved", metavar="VALUE", help=description)
    # Material/interface selectors are a family, not a finite list of flags.
    seen = set(RESERVED_OPTIONS)
    for token in argv:
        if token == "--":
            break
        if token.startswith(("-P:", "-L:")) and token not in seen:
            group.add_argument(token, action="append_const",
                               const=(token, "Material-selected parameter export"),
                               dest="reserved", help=argparse.SUPPRESS)
            seen.add(token)


def resolve_cmd(name):
    path = Path(name)
    for candidate in (path, Path(str(path) + ".cmd"), Path(str(path) + "_des.cmd")):
        if candidate.is_file():
            return candidate.resolve()
    raise RunError("E305", f"Command file '{name}' not found")


def main(argv=None):
    # Windows' default code page also encodes localized OS error details.
    # Keep captured CLI output in the same UTF-8 encoding as the run log.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="backslashreplace")
    argv = list(sys.argv[1:] if argv is None else argv)
    direct = bool(argv and argv[0] == "sd-sim")
    if direct:
        argv.pop(0)
    parser = Parser(prog="sd-sim" if direct else "vela", description=__doc__, allow_abbrev=False)
    if direct:
        device = parser
    else:
        commands = parser.add_subparsers(dest="command", required=True)
        device = commands.add_parser("device", help="Run a preprocessed SDevice command file", allow_abbrev=False)
    device.add_argument("cmd", nargs="?")
    device.add_argument("-v", "--version", action="store_true", dest="version")
    device.add_argument("-P", action="store_true", dest="parameters",
                        help="Export Vela's bundled models.par (deck/material selection not implemented)")
    device.add_argument("-q", action="store_true", dest="quiet")
    reserved_options(device, argv)
    device.add_argument("--check", action="store_true", dest="check")
    device.add_argument("--default-par", type=Path, metavar="PAR",
                        help="Use this material defaults library beneath File{Parameter}")
    metal = device.add_mutually_exclusive_group()
    metal.add_argument("--ideal-metal", type=Path, metavar="JSON",
                        help="Replace explicitly listed metal materials with equipotential boundaries")
    metal.add_argument("--finite-metal", type=Path, metavar="JSON",
                       help="Qualify the original metal regions and interfaces for finite DC conductivity")
    device.add_argument("--equilibrium-seed", type=Path, metavar="H5",
                        help="Warm-start the first binary64 coupled equilibrium from a mesh-matched Vela state")
    device.add_argument("--check-arithmetic-input", action="store_true",
                        help="Check DF-ISE or TDR numeric input in the extended80 runner without solving")
    device.add_argument("--doping-mode", choices=("auto", "net-only", "reported"), default="auto",
                        help="Resolve Sentaurus doping, explicitly split net doping, or use legacy reported fields")
    device.add_argument("--datexcodes", type=Path, action="append", default=[], metavar="FILE",
                        help="Load Sentaurus species definitions (base before overrides, repeatable)")
    device.add_argument("--check-slot-ialmob", type=Path, metavar="REFERENCE_DECK",
                        help="Check the SLOT IALMob coefficients and geometry against a prepared Vela deck")
    device.add_argument("--slot-dfise-grid", type=Path, metavar="GRD",
                        help="DF-ISE export corresponding to the native SLOT grid")
    controls = device.add_mutually_exclusive_group()
    controls.add_argument("--numerics-profile", choices=sorted(PROFILES),
                          help="Select versioned numerical controls used by a qualified case")
    controls.add_argument("--vela-config", type=Path, metavar="FILE",
                          help="Explicit numerical overrides for development (v1 schema)")
    controls.add_argument("--bipolar-population", action="store_true",
                          help="Select the three-terminal Boltzmann population controls from the voltage/current goals")
    nmos = device.add_mutually_exclusive_group()
    nmos.add_argument("--trenchgate-nmos-dc", action="store_true",
                      help="Use material-local recombination and box VTU fields in the TrenchGate DC profile")
    nmos.add_argument("--trenchgate-nmos-bv", type=Path, metavar="SCHEDULE",
                      help="Run the TrenchGate extended80 resistor sweep with a process-coordinate schedule")
    controls.add_argument("--mos-box-transport", action="store_true",
                          help="Choose four-terminal MOS box transport from the CMD equations and voltage goals")
    controls.add_argument("--coupled-operator", choices=("tri3_qf",),
                          help="Select the qualified Tri3 operator with quasi-Fermi currents")
    device.add_argument("--basic-state-plot", action="store_true",
                        help="Limit Tri3 output to potential, carrier densities, space charge and doping")
    device.add_argument("--population-linear-defect", choices=("eft", "mp100"),
                        help="Evaluate the linear defect for legacy Unit population Newton stages")
    device.add_argument("--field-snapshot", metavar="STAGE:VOLTAGES", action="append", default=[],
                        help="Select comma-separated VTU biases for a zero-based stage; STAGE: selects none")
    device.add_argument("--dg-interface", nargs=3, type=float, metavar=("OFFSET", "SI_WEIGHT", "POLY_WEIGHT"),
                        help="Insulator half-jump and reaction weights for Boltzmann MOS box DG branches")
    device.add_argument("--dg-coupling", choices=("outer", "monolithic_box"),
                        help="Explicitly select the coupling for a density-gradient numerical profile")
    device.add_argument("--slot-reference-deck", type=Path, metavar="FILE",
                        help="Bind a qualified SLOT IALMob reference deck before mesh import")
    device.add_argument("--slot-parameter-sha256", metavar="SHA256",
                        help="Pin the native SLOT parameter file")
    device.add_argument("--slot-poly-parameters", nargs=2, metavar=("FILE", "SHA256"),
                        help="Bind optional poly-Si parameters and their SHA-256 for SLOT")
    device.add_argument("--slot-load-state", nargs=2, action="append", default=[], metavar=("PREFIX", "H5"),
                        help="Bind a native SLOT Load prefix to a qualified Vela restart state")
    population = device.add_mutually_exclusive_group()
    population.add_argument("--two-terminal-population", action="store_true",
                            help="Unit density Newton and voltage stepping for Si with two ohmic contacts")
    population.add_argument("--pn2d-population", action="store_true",
                            help="Use the historical PN2D controls, including mixed precision on extended inputs")
    device.add_argument("--allow-mixed-extended80", action="store_true",
                        help="Use mixed ExtendedPrecision(80) with regional QF or compensated two-terminal transport")
    device.add_argument("--adaptive-population", action="store_true",
                        help="Retry a Unit density voltage chain with compensation on continuity or Newton failure")
    device.add_argument("--compensated-population", action="store_true",
                        help="Compensate two-terminal density states or a classical MOS box gate sweep")
    device.add_argument("-i", action="store_true", dest="initial_only",
                        help="Vela limitation: run only the first emitted stage; native initial-save semantics not verified")
    device.add_argument("--exit-on-failure", action="store_true")
    device.add_argument("--threads", type=int)
    device.add_argument("--linear-solver", choices=("cmd", "sparselu", "umfpack", "pardiso_mkl"),
                        help="Override VELA_LINEAR_SOLVER for double precision. "
                             "cmd requires a standalone Math Method=Pardiso")
    device.add_argument("--verbose", action="store_true")
    device.add_argument("--log-level", choices=FILE_LOG_LEVELS, default="debug",
                        help="Minimum severity in the SDevice output log (default: debug)")
    device.add_argument("--population-rhs-controls", action="store_true",
                        help="Use mapped Math RHS controls for compatible 300 K Unit DC population stages")
    device.add_argument("--diagnostic", choices=("terminal-balance", "continuity-balance", "transport", "solver-history", "newton-history"),
                        action="append", default=[], help="Write an additional diagnostic report (repeatable)")
    device.add_argument("--allow-lossy", action="store_true")
    device.add_argument("--physical-constants-profile", choices=("codata2018", "sentaurus_u2022_12"),
                        help="must match the solver build; defaults to sentaurus_u2022_12; codata2018 remains an explicit rollback")
    keep = device.add_mutually_exclusive_group()
    keep.add_argument("--keep-intermediate", action="store_true", dest="keep_intermediate", default=True)
    keep.add_argument("--no-keep-intermediate", action="store_false", dest="keep_intermediate")
    vtu = device.add_mutually_exclusive_group()
    vtu.add_argument("--vtu-binary", action="store_true", help="write inline binary VTU arrays (default)")
    vtu.add_argument("--vtu-ascii", action="store_false", dest="vtu_binary", help="write ASCII VTU arrays")
    device.set_defaults(vtu_binary=True)
    device.add_argument("--plot-final-only", action="store_true")
    device.add_argument("--tdr-format", choices=("hdf5", "ogawa"),
                        help="also write the final accepted snapshot as a Sentaurus HDF5 v16 or Ogawa v17 TDR")
    # parse_known_args allows reserved options with version/count operands to
    # report their actual unsupported capability before ordinary usage errors.
    options, unknown = parser.parse_known_args(argv)
    pending = list(options.reserved or [])
    if options.parameters and options.cmd:
        pending.append(("-P <commandfile>", "Deck-selected model parameter export"))
    if pending:
        for flag, description in pending:
            print(f"E202: {flag} {description} is not implemented yet; "
                  "reserved for future development. No simulation was started.", file=sys.stderr)
        return 2
    if unknown:
        parser.error("unrecognized arguments: " + " ".join(unknown))
    if options.version:
        version = version_info()
        print(f"Vela {version['version']} ({version['commit']}); SDevice syntax T-2022.03")
        return 0
    if options.parameters:
        try:
            shutil.copyfile(default_models_par_path(), Path.cwd() / "models.par")
        except OSError as error:
            print(f"E601: Cannot write output file 'models.par': {error}", file=sys.stderr)
            return 6
        return 0
    if not options.cmd:
        parser.error("No command file given (reading from stdin is not supported)")
    if options.threads is not None and options.threads < 1:
        parser.error("--threads must be positive")
    if (options.mos_box_transport or options.bipolar_population) and (
            options.pn2d_population or options.two_terminal_population):
        parser.error("MOS or bipolar controls cannot be combined with two-terminal population controls")
    if options.allow_mixed_extended80 and options.check_arithmetic_input:
        parser.error("--allow-mixed-extended80 cannot be combined with --check-arithmetic-input")
    if options.compensated_population and not (
            options.pn2d_population or options.two_terminal_population or options.mos_box_transport):
        parser.error("--compensated-population requires a two-terminal or MOS box population strategy")
    if options.check_arithmetic_input:
        if options.initial_only:
            parser.error("--check-arithmetic-input cannot be combined with -i")
        options.check = True
    if bool(options.check_slot_ialmob or options.slot_reference_deck) != bool(options.slot_dfise_grid):
        parser.error("--slot-dfise-grid requires --check-slot-ialmob or --slot-reference-deck")
    if bool(options.slot_reference_deck) != bool(options.slot_parameter_sha256):
        parser.error("--slot-reference-deck and --slot-parameter-sha256 must be used together")
    if (options.slot_poly_parameters or options.slot_load_state) and not options.slot_reference_deck:
        parser.error("SLOT poly-Si and restart bindings require --slot-reference-deck")
    if options.check_slot_ialmob and options.slot_reference_deck:
        parser.error("--check-slot-ialmob and --slot-reference-deck are mutually exclusive")
    if options.check_slot_ialmob and (options.initial_only or options.check_arithmetic_input
                                     or options.dg_interface is not None):
        parser.error("--check-slot-ialmob is an independent input check")
    try:
        cmd = resolve_cmd(options.cmd)
        if options.check_slot_ialmob:
            from .cmd_parser import parse_cmd_file
            from .mesh_import import MeshImportError
            from .orchestrator.slot_ialmob import check_slot_ialmob
            try:
                report = check_slot_ialmob(parse_cmd_file(cmd), cmd, options.slot_dfise_grid.resolve(strict=True),
                                           options.check_slot_ialmob.resolve(strict=True))
            except (KeyError, TypeError, ValueError, InvalidOperation, MeshImportError) as error:
                raise RunError("E407", f"Invalid SLOT IALMob inputs: {error}") from error
            print(json.dumps(report, indent=2))
            return 0
        options.invocation_arguments = argv
        return DeviceRun(cmd, options).run()
    except RunError as error:
        print(str(error), file=sys.stderr)
        return error.exit_code
    except OSError as error:
        print(f"E601: Cannot read/write frontend files: {error}", file=sys.stderr)
        return 6


if __name__ == "__main__":
    raise SystemExit(main())
