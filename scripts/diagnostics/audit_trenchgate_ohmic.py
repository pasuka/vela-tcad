"""Resolve ohmic SG imbalances into boundary, band and writeback contributions.

Inputs are a 300 K, thermal-voltage-scaled Boltzmann checkpoint, a node-order
conduction,narrowing CSV and the original neutral-contact trace. All results
except the explicitly named voltage and concentration fields are dimensionless.
"""
import argparse
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path
import sys


def d(x):
    return Decimal.from_float(float(x))


def components(psi, density, intrinsic, neutral, boundary, qf, band, electron):
    """Inputs are Decimals. Return an additive decomposition of the signed SG potential."""
    sign = 1 if electron else -1
    u, du = psi
    n, dn = density
    conduction, narrowing = band
    if min(n, n+dn, neutral, intrinsic) <= 0:
        raise ValueError("requires positive contact densities")
    offset = conduction - narrowing/2
    reference = qf + sign * (narrowing/2 - intrinsic.ln())
    target = boundary - qf - sign * (neutral/intrinsic).ln()
    written = u - boundary - sign * (n/neutral).ln()
    tail = du - sign * ((n+dn)/n).ln()
    value = u + du + conduction - (0 if electron else narrowing) - sign*(n+dn).ln()
    if abs(reference + offset + target + written + tail - value) > Decimal("1e-60"):
        raise ArithmeticError("decomposition failed")
    return [value, reference, offset, target, written, tail, value-offset]


def audit(archive, offsets, contacts, contact):
    import h5py
    with offsets.open() as stream:
        bands = [tuple(map(d, r)) for r in csv.reader(stream)]
    with h5py.File(archive) as h, localcontext() as ctx:
        ctx.prec = 80
        meta = json.loads(h.attrs["metadata_json"])
        scale = d(meta["population_potential_scale_V"])
        if (meta["normalized_population_low_schema"] != "vela.normalized-population-low.v1"
                or meta["population_concentration_m3_per_internal"] != 1e6
                or scale != d(1.380662e-23 * 300 / 1.602192e-19)):
            raise ValueError("requires U-2022 normalized TCAD coordinates at 300 K")
        names = ["population_psi_normalized", "population_electrons_internal",
                 "population_holes_internal", "population_psi_low_normalized",
                 "population_electrons_low_internal", "population_holes_low_internal"]
        if meta["authoritative_fields"] != names:
            raise ValueError("unexpected checkpoint layout")
        fields = [h["fields"][k][:] for k in names]
        if any(len(x) != len(bands) for x in fields):
            raise ValueError("band and field dimensions differ")
        bias = d(meta["contact_biases_V"][contact])
        seen = set()
        with contacts.open() as stream:
            for row in csv.reader(stream):
                if row[0] != contact or d(row[2]) != bias:
                    continue
                i = int(row[1])
                if i < 0 or i >= len(bands) or i in seen:
                    raise ValueError("invalid or duplicate contact node")
                seen.add(i)
                net, ni, ne, pe, potential, builtin, boundary, v0, vt = map(d, row[3:])
                if vt != scale or v0 != vt or builtin != potential:
                    raise ValueError("requires thermal scaling and zero intrinsic reference")
                u, n, p, du, dn, dp = (d(x[i]) for x in fields)
                for electron, density, neutral in [(True, (n, dn), ne), (False, (p, dp), pe)]:
                    terms = components((u, du), density, ni, neutral, boundary, bias/vt, bands[i], electron)
                    yield i, 'electron' if electron else 'hole', terms, [ne-pe-net, n+dn-p-dp-net, u+du-boundary]
        if not seen:
            raise ValueError("no neutral trace matches this contact and bias")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("offsets", type=Path)
    parser.add_argument("contacts", type=Path)
    parser.add_argument("--contact", default="source")
    args = parser.parse_args()
    rows = list(audit(args.archive, args.offsets, args.contacts, args.contact))
    out = csv.writer(sys.stdout)
    out.writerow("node carrier sg reference band boundary written tail centered neutral_error_cm3 state_error_cm3 psi_error".split())
    for carrier in ("electron", "hole"):
        subset = [(i, terms, extra) for i, c, terms, extra in rows if c == carrier]
        origin = subset[0][1]
        for i, terms, extra in subset:
            out.writerow([i, carrier, *[float(x-y) for x, y in zip(terms, origin)], *map(float, extra)])


if __name__ == "__main__":
    main()
