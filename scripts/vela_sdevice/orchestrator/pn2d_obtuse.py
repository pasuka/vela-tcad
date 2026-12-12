"""Input identities for the two qualified obtuse PN2D BV controls."""

from hashlib import sha256


_CMD = "468254f22f32deebc2ea804c06119b5044c5e10f8bb72964b7d2211840519deb"
_DAT = "ffa6267dc88b6561256d9e42ac805ddd7f452ef06139c55b52e4d735833ae1ea"
_PAR = "b4b3ebfdefba530f756f3855d43d7d587720689771d8badc747b61439ed42742"
_DEFAULT_PAR = "7399cbd4e3df62f1fe3ef4fe7842f88cdb83c6d97c5ff7e399bcd3bac7765983"
_MESHES = {
    "05f38b6bc8811c6cc50d3070860aa4ec493f3edc119a7a72046ec476502afe85": "obtuse_delaunay",
    "120e71360cf891b80cb0920752e1cbd5c6246258365f630d5d72a65a3076e87d": "obtuse_non_delaunay",
}


def _checksum(path, imported_sha=None):
    data = path.read_bytes()
    if imported_sha is not None and sha256(data).hexdigest() != imported_sha:
        return None
    return sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def allow_obtuse_reference(precision, constants_profile, default_par, mode, registry, sidecar):
    """Only field output controls may accompany the two pinned reference meshes."""
    return (precision == "double" and constants_profile == "sentaurus_u2022_12"
            and default_par is None and mode == "auto" and not registry
            and (sidecar is None or (isinstance(sidecar, dict)
                 and set(sidecar) <= {"schema", "description", "stage_vtk_bias_points"})))


def classify(cmd_sha, grid, parameter, defaults, mesh, *, allow_reference):
    """Return whether this is the reference CMD and its qualified mesh ID."""
    if mesh["qualification"]["non_obtuse"] or cmd_sha != _CMD:
        return False, None
    source = mesh["source"]
    if not allow_reference or source["format"] != "dfise" or "companion_sha256" not in source:
        return True, None
    case = _MESHES.get(_checksum(grid, source["sha256"]))
    if (case and _checksum(grid.with_suffix(".dat"), source["companion_sha256"]) == _DAT
            and _checksum(parameter) == _PAR and _checksum(defaults) == _DEFAULT_PAR):
        return True, case
    return True, None
