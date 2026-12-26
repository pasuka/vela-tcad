"""Common parameter extraction and qualification for audited IALMob bindings."""

from copy import deepcopy
from decimal import Decimal

from sentaurus_parameter_ir import active_blocks, parameter_number_lexemes

from .support import RunError


def _require(condition, message):
    if not condition:
        raise RunError("E407", message)


def _blocks(par, name, material, section, variant=None):
    entries = [block for block in active_blocks(par) if block["section"] == section
               and block["scope"] == {"kind": "material", "name": material}
               and block.get("variant") == variant]
    label = f'{section} "{variant}"' if variant is not None else f"base {section}"
    _require(len(entries) == 1, f"{name} requires one {material}.{label} block")
    return {entry["raw_name"]: parameter_number_lexemes(entry) for entry in entries[0]["parameters"]}


def ialmob_family_coefficients(par, auto_orientation):
    """Read exact Si IALMob literals for the orientation selected by the deck."""
    families = ("100", "110", "111")
    result = {"electron": {}, "hole": {}}
    for family in families:
        low = _blocks(par, "IALMob check", "Silicon", "IALMob", family if auto_orientation else None)
        _require([Decimal(x) for x in low.get("EnormMinimum", [])] == [0],
                 "IALMob requires zero EnormMinimum")
        masses = [low.get(key, []) for key in ("me_over_m0", "mh_over_m0")]
        _require(all(len(mass) == 1 for mass in masses), "IALMob requires both scalar carrier masses")
        fields = sorted(set(low) - {"me_over_m0", "mh_over_m0", "EnormMinimum"})
        _require(all(len(low[key]) == 2 for key in fields), "IALMob requires electron/hole parameter pairs")
        for index, carrier in enumerate(result):
            result[carrier][family] = {
                **{key: low[key][index] for key in fields},
                "mass": masses[index][0], "other_mass": masses[1 - index][0],
            }
    return result


def require_native_ialmob(ir, message):
    fatal = [e for e in ir["errors"] if e["severity"] == "fatal"]
    _require(not ir["preprocessor_findings"] and len(fatal) == 1 and
             fatal[0]["id"] == "E106" and fatal[0]["text"] == "Enormal(IALMob)", message)


def qualify_ialmob(ir):
    """Consume only the native finding after all profile-specific checks have succeeded."""
    require_native_ialmob(ir, "Only the native Enormal(IALMob) finding may be resolved")
    qualified = deepcopy(ir)
    models = [m for m in qualified["physics"]["effective"] if m["key"] == "Mobility.Enormal"]
    _require(len(models) == 1, "Expected one effective Enormal model")
    models[0].update(status="supported", vela="solver.mobility.model=ialmob")
    models[0].pop("finding_id", None)
    qualified["errors"] = [e for e in qualified["errors"] if not (
        e["id"] == "E106" and e["severity"] == "fatal" and e["text"] == "Enormal(IALMob)")]
    qualified["verdict"] = {"accepted": True, "exit_code": 0, "fatal_ids": []}
    return qualified
