"""Explicit native backend selection for ordinary double-precision sd-sim stages."""
from __future__ import annotations


def resolve_linear_solver(ir, sources, requested, environment, *, fixed=False):
    """A standalone Method=Pardiso is translatable only by explicit opt-in.

    Do not infer a backend from the name of the device, a block preconditioner
    or the presence of a library. The runner must actually dispatch the solve.
    """
    if fixed:
        if requested:
            raise ValueError("the TrenchGate BV profile fixes its own linear solver")
        return {"source": "fixed_profile", "backend": "sparse_lu", "environment": environment}
    if requested and ir["math"].get("arithmetic_precision", "double") != "double":
        raise ValueError("--linear-solver requires a double-precision deck")
    if not requested:
        return {"source": "environment" if environment else "runner_default",
                "backend": environment, "environment": environment}
    if requested != "cmd":
        return {"source": "cli", "backend": requested, "environment": environment}

    methods = [s for s in sources if s["keyword"].lower() in ("method", "submethod")]
    scoped = [w for w in ir["warnings"] if w["id"] == "W103"
              and w["text"].partition("=")[0].strip().lower() in ("method", "submethod")]
    if (len(methods) != 1 or methods[0]["keyword"].lower() != "method"
            or methods[0]["argument"].lower() != "pardiso" or scoped):
        raise ValueError("--linear-solver cmd requires one Math Method=Pardiso, without "
                         "SubMethod or stage-specific methods. Blocked has no direct equivalent")
    # The standalone parser conservatively reports W102. Resolve only this
    # particular occurrence, keeping unrelated findings and the source intact.
    line = methods[0]["line"]
    ir["warnings"] = [w for w in ir["warnings"] if not (
        w["id"] == "W102" and w["line"] == line and w["section"] == "Math"
        and w["text"].partition("=")[0].lower() == "method")]
    ir["math"]["ignored"] = [item for item in ir["math"]["ignored"] if not (
        item["line"] == line and item["keyword"].lower() == "method")]
    return {"source": "cmd", "backend": "pardiso_mkl", "environment": environment, "line": line}
