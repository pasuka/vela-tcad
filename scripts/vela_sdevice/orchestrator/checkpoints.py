"""Identity of accepted runner outputs used by subsequent Solve stages."""
from __future__ import annotations

from hashlib import sha256

from .support import RunError


def file_sha256(path):
    digest = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def accepted_checkpoint(work, stage, extended):
    name = stage["output_state"]
    path = work / name
    try:
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            raise ValueError("expected a nonempty state file")
        digest = extended.record["archive_sha256"] if extended else file_sha256(path)
    except (OSError, ValueError) as error:
        raise RunError("E503", f"Invalid accepted state '{name}': {error}") from error
    return {"archive": name, "archive_sha256": digest}


def verify_parent(work, index, name, completed):
    """Always follow the producing stage, including Load across another branch."""
    try:
        checkpoint = completed[index]["checkpoint"]
        if (completed[index]["index"] != index or checkpoint["archive"] != name
                or (work / name).is_symlink()
                or file_sha256(work / name) != checkpoint["archive_sha256"]):
            raise ValueError("parent archive changed after acceptance")
    except (IndexError, KeyError, OSError, ValueError) as error:
        raise RunError("E503", f"Cannot restore stage {index} checkpoint '{name}': {error}") from error


def verify_secant(work, name, completed):
    try:
        source = next(s["checkpoint"] for s in completed
                      if s.get("checkpoint", {}).get("secant") == name)
        if (work / name).is_symlink() or file_sha256(work / name) != source["secant_sha256"]:
            raise ValueError("predecessor archive changed after acceptance")
    except (StopIteration, OSError, KeyError, ValueError) as error:
        raise RunError("E503", f"Cannot restore accepted secant '{name}': {error}") from error


def terminal_currents(last, contacts):
    """Retain measured currents for Set mode changes, including after a Load."""
    result = {}
    for contact in contacts:
        current = last.get(f"contact_{contact}_total_A_per_um")
        if current in (None, "") and contact == last.get("current_contact"):
            current = last.get("current_total_A_per_um")
        if current not in (None, ""):
            result[contact] = float(current)
    return result


def termination_reason(status, records, reached, stopped):
    if status == 2:
        return "invalid_deck"
    if status not in (0, 1):
        return "runner_error"
    if not records:
        return "no_accepted_state"
    if status:
        return "solver_failure"
    return stopped or ("goal" if reached else "incomplete")
