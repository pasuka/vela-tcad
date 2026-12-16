"""Apply the folded OldSlotboom gap only to projected blocking contacts in a study pyz."""
from pathlib import Path
import argparse
import zipfile

OLD = '"work_function_eV": row["work_function_eV"] - _reference_phi(report)'
NEW = '''"work_function_eV": row["work_function_eV"] - _reference_phi(report)
                             - 0.5 * next(material["derivation"]["dEg0_OldSlotboom_folded_eV"]
                                          for material in report["materials"] if material["name"] == "Si")'''


def prepare(source, target):
    with zipfile.ZipFile(source) as inp:
        key = "vela_sdevice/deck_emit/__init__.py"
        code = inp.read(key).decode("utf-8")
        if code.count(OLD) != 1:
            raise ValueError("unexpected ideal metal emission")
        code = code.replace(OLD, NEW)
        compile(code, key, "exec")
        with zipfile.ZipFile(target, "x") as out:
            for item in inp.infolist():
                out.writestr(item, code.encode() if item.filename == key else inp.read(item))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    prepare(args.source, args.target)
