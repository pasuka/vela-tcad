"""Evaluate isothermal material properties once, before deck unit conversion."""
import math
from decimal import Decimal, localcontext
from typing import Any, Dict, Optional, Tuple

REFERENCE_K = 300.0


def temperature_ratio(temperature_K):
    if not math.isfinite(temperature_K) or temperature_K <= 0:
        raise ValueError("Temperature must be finite and positive")
    return temperature_K / REFERENCE_K


def auger_value(a, b, c, temperature_K):
    ratio = temperature_ratio(temperature_K)
    return a + b * ratio + c * ratio ** 2


def lattice_mobility(reference, powers, temperature_K):
    """Return the two lattice mobilities in the input units."""
    ratio = temperature_ratio(temperature_K)
    if len(reference) != 2 or len(powers) != 2 or not all(map(math.isfinite, powers)):
        raise ValueError("Expected two lattice mobilities and two finite exponents")
    try:
        values = [mu * ratio ** (-exponent) for mu, exponent in zip(reference, powers)]
    except OverflowError as exc:
        raise ValueError("Mobility overflow") from exc
    if not all(math.isfinite(x) and x > 0 for x in values):
        raise ValueError("Invalid temperature-adjusted mobility")
    return reference if ratio == 1 else values


def decimal_mobility(reference, powers, temperature_literal):
    """Preserve source precision for the extended runner."""
    with localcontext() as ctx:
        ctx.prec = 50
        ratio = Decimal(temperature_literal) / Decimal(300)
        if ratio == 1:
            return reference
        return [str(Decimal(mu) * ratio ** (-Decimal(power)))
                for mu, power in zip(reference, powers, strict=True)]


#: CODATA 2018, byte-for-byte the values of include/vela/core/PhysicalConstants.h.
CONSTANTS = {
    "kb_J_per_K": 1.380649e-23,
    "q_C": 1.602176634e-19,
    "h_J_s": 6.62607015e-34,
    "m0_kg": 9.1093837015e-31,
}
KB_EV_PER_K = CONSTANTS["kb_J_per_K"] / CONSTANTS["q_C"]
CONSTANTS_PROFILES = {
    "codata2018": {**CONSTANTS, "eps0_F_per_m": 8.8541878128e-12, "dos_pi": math.pi},
    "sentaurus_u2022_12": {"kb_J_per_K": 1.380662e-23, "q_C": 1.602192e-19,
        "h_J_s": 6.626176e-34, "m0_kg": 9.109534e-31,
        "eps0_F_per_m": 8.8542e-12, "dos_pi": 3.141592654},
}
# Public default references follow the default emission/build profile. Keep the
# original CODATA dictionary inside CONSTANTS_PROFILES for explicit rollback.
CONSTANTS = {k: CONSTANTS_PROFILES["sentaurus_u2022_12"][k] for k in CONSTANTS}
KB_EV_PER_K = CONSTANTS["kb_J_per_K"] / CONSTANTS["q_C"]


def physical_constants(profile: str = "sentaurus_u2022_12") -> dict:
    """Return a copy; selecting one emission never changes another emission."""
    if profile not in CONSTANTS_PROFILES:
        raise ValueError(f"Unknown physical constants profile: {profile}")
    return dict(CONSTANTS_PROFILES[profile])


def varshni_gap(eg0: float, alpha: float, beta: float, tpar: float, temperature_K: float) -> Tuple[float, float]:
    """Return ``(Eg(T), Eg(0))`` for Sentaurus' ``Bandgap`` law.

    ``Eg(T) = Eg0 + alpha Tpar^2/(beta+Tpar) - alpha T^2/(beta+T)``; ``Eg0`` is
    defined at ``Tpar`` and ``Eg(0)`` is the zero-temperature gap the electron
    mass law refers to.
    """
    if alpha == 0.0:
        return eg0, eg0
    if beta + tpar <= 0.0 or beta + temperature_K <= 0.0:
        raise ValueError("Varshni denominators must be positive")
    eg_zero = eg0 + alpha * tpar * tpar / (beta + tpar)
    eg_T = eg_zero - alpha * temperature_K * temperature_K / (beta + temperature_K)
    return eg_T, eg_zero


def dos_prefactor_cm3(temperature_K: float, mass_ratio: float = 1.0, *, constants_profile: str = "sentaurus_u2022_12") -> float:
    """``2 (2 pi m kB T / h^2)^{3/2}`` in cm^-3 for ``m = mass_ratio * m0``."""
    c = physical_constants(constants_profile)
    m = mass_ratio * c["m0_kg"]
    value_m3 = 2.0 * (2.0 * c["dos_pi"] * m * c["kb_J_per_K"] * temperature_K / c["h_J_s"] ** 2) ** 1.5
    return value_m3 / 1.0e6


def electron_dos_mass(a: float, ml: float, mm: float, eg_zero: float, eg_T: float,
                      bandgap_offset_eV: float = 0.0) -> float:
    """Formula 1 with the active BGN constant offset in both reference gaps.

    ``me/m0 = [(6 mt)^2 ml]^{1/3} + mm`` where
    ``mt = a (Eg(0)+dEg0)/(Eg(T)+dEg0)``. The offset is zero without BGN.
    Doping-dependent narrowing is not part of this material-level mass law.
    """
    effective_zero = eg_zero + bandgap_offset_eV
    effective_T = eg_T + bandgap_offset_eV
    if effective_T <= 0.0 or effective_zero <= 0.0:
        raise ValueError("effective reference gaps must be positive for the electron mass law")
    mt = a * effective_zero / effective_T
    return ((6.0 * mt) ** 2 * ml) ** (1.0 / 3.0) + mm


def hole_dos_mass(coefficients: Dict[str, float], temperature_K: float) -> float:
    """Formula 1: ``mh/m0 = [(a+bT+cT^2+dT^3+eT^4)/(1+fT+gT^2+hT^3+iT^4)]^{2/3} + mm``."""
    T = temperature_K
    numerator = sum(coefficients.get(k, 0.0) * T ** i for i, k in enumerate(("a", "b", "c", "d", "e")))
    denominator = 1.0 + sum(coefficients.get(k, 0.0) * T ** (i + 1) for i, k in enumerate(("f", "g", "h", "i")))
    if denominator <= 0.0 or numerator < 0.0:
        raise ValueError("hole mass law ratio must be non-negative")
    return (numerator / denominator) ** (2.0 / 3.0) + coefficients.get("mm", 0.0)


def intrinsic_density_cm3(nc_cm3: float, nv_cm3: float, effective_gap_eV: float, temperature_K: float, *, constants_profile: str = "sentaurus_u2022_12") -> float:
    c = physical_constants(constants_profile)
    kT = c["kb_J_per_K"] / c["q_C"] * temperature_K
    return math.sqrt(nc_cm3 * nv_cm3) * math.exp(-effective_gap_eV / (2.0 * kT))


def evaluate_semiconductor(sections: Dict[str, Dict[str, Any]], temperature_K: float,
                           fold_old_slotboom: bool, *, fold_bennett: bool = False,
                           constants_profile: str = "sentaurus_u2022_12") -> Dict[str, Any]:
    """Evaluate the frozen material scalars from merged section parameter maps.

    ``sections[section][name]`` is a list of numbers (``dEg0`` variants are
    keyed as ``dEg0(<variant>)``).  Returns the C3 fields in cm/eV units plus
    a ``derivation`` block with every intermediate value.
    """
    temperature_ratio(temperature_K)
    bandgap = sections.get("Bandgap", {})
    e_dos = sections.get("eDOSMass", {})
    h_dos = sections.get("hDOSMass", {})
    for name in ("Eg0", "alpha", "beta", "Tpar", "Chi0"):
        if name not in bandgap:
            raise KeyError(f"Bandgap.{name}")
    eg_T, eg_zero = varshni_gap(bandgap["Eg0"][0], bandgap["alpha"][0], bandgap["beta"][0],
                                bandgap["Tpar"][0], temperature_K)
    if _formula(e_dos) != 1 or _formula(h_dos) != 1:
        raise ValueError("DOS Formula 1 required")
    for name in ("a", "ml", "mm"):
        if name not in e_dos:
            raise KeyError(f"eDOSMass.{name}")
    old_slotboom_offset = bandgap.get("dEg0(OldSlotboom)", [0.0])[0] if fold_old_slotboom else 0.0
    bennett_offset = bandgap.get("dEg0(Bennett)", [0.0])[0] if fold_bennett else 0.0
    d_eg0 = old_slotboom_offset + bennett_offset
    me = electron_dos_mass(e_dos["a"][0], e_dos["ml"][0], e_dos["mm"][0],
                           eg_zero, eg_T, bandgap_offset_eV=d_eg0)
    h_coeff = {k: v[0] for k, v in h_dos.items() if k in ("a", "b", "c", "d", "e", "f", "g", "h", "i", "mm")}
    if "a" not in h_coeff:
        raise KeyError("hDOSMass.a")
    mh = hole_dos_mass(h_coeff, temperature_K)
    c = physical_constants(constants_profile)
    nc = dos_prefactor_cm3(temperature_K, me, constants_profile=constants_profile)
    nv = dos_prefactor_cm3(temperature_K, mh, constants_profile=constants_profile)
    effective_gap = eg_T + d_eg0
    ni = intrinsic_density_cm3(nc, nv, effective_gap, temperature_K, constants_profile=constants_profile)
    result: Dict[str, Any] = {
        "bandgap_eV": eg_T,
        "electron_affinity_eV": bandgap["Chi0"][0],
        "conduction_band_density_of_states_cm3": nc,
        "valence_band_density_of_states_cm3": nv,
        "intrinsic_carrier_density_cm3": ni,
        "temperature_K": temperature_K,
        "derivation": {
            "Eg_T_eV": eg_T, "Eg_0_eV": eg_zero, "dEg0_OldSlotboom_folded_eV": old_slotboom_offset,
            **({"dEg0_Bennett_folded_eV": bennett_offset} if fold_bennett else {}),
            "electron_dos_gap_T_eV": effective_gap, "electron_dos_gap_0_eV": eg_zero + d_eg0,
            "effective_gap_eV": effective_gap, "electron_dos_mass_ratio": me, "hole_dos_mass_ratio": mh,
            "kT_eV": c["kb_J_per_K"] / c["q_C"] * temperature_K,
            "dos_prefactor_cm3": dos_prefactor_cm3(temperature_K, constants_profile=constants_profile),
            "law": "ni = sqrt(Nc*Nv)*exp(-(Eg(T)+dEg0)/(2kT)); Nc,v = 2(2 pi m kB T/h^2)^1.5; Formula 1 masses",
        },
    }
    mobility = sections.get("ConstantMobility", {}).get("mumax")
    if mobility is not None:
        if len(mobility) != 2:
            raise ValueError("ConstantMobility.mumax must be an electron/hole pair")
        powers = sections["ConstantMobility"].get("Exponent", [2.2, 2.2])
        mobility = lattice_mobility(mobility, powers, temperature_K)
        result["electron_mobility_cm2_per_V_s"] = mobility[0]
        result["hole_mobility_cm2_per_V_s"] = mobility[1]
    return result


def _formula(section: Dict[str, Any]) -> Optional[int]:
    for key in ("Formula", "formula"):
        if key in section and section[key]:
            return int(round(section[key][0]))
    return None
