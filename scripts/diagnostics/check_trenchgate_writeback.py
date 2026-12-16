"""Independently check carrier protection from consecutive labeled BV Newton frames."""
import argparse
import csv
from pathlib import Path
import re
import numpy as np


def check(path, output):
    offsets = [int(line.split(":")[0]) for line in Path(str(path)+".idx").read_text().splitlines()]
    offsets.append(path.stat().st_size)
    with path.open("rb") as stream, output.open("w", newline="") as target:
        writer = csv.writer(target)
        writer.writerow("frame loop damping n p nonpositive_outputs matched001 matched050 p01 median p99 max_error_unprotected".split())
        for index in range(7, len(offsets)-1):
            stream.seek(offsets[index])
            text = stream.read(offsets[index+1]-offsets[index])
            loop = int(text.split(b"\n", 1)[0].split()[-1])
            names = re.findall(rb"VAR:Variable (\w+):", text)
            if names != [b"ElectrostaticPotential", b"QuasiFermiPotential", b"eDensity", b"hDensity"]:
                raise ValueError("unexpected variable order")
            blocks = text.split(b"VAR:Variable ")[1:]
            if [b.count(b"VAR:#") for b in blocks] != [9587, 93, 6822, 6822]:
                raise ValueError("expected the unprojected TrenchGate BV device")
            var, sol = [np.fromiter((float(x) for x in re.findall(prefix+rb":#\d+\s*[=:]\s+(\S+)", text)), float)
                        for prefix in (b"VAR", b"SOL")]
            if len(sol) != len(var) or not np.isfinite(sol).all() or not np.isfinite(var).all():
                raise ValueError("incomplete debug frame")
            if loop:
                if index == 7 or loop != previous_loop+1:
                    raise ValueError("nonconsecutive Newton iterations")
                # Estimate damping from the potential block independently of carrier protection.
                step = delta[:9587]
                if not np.dot(step, step):
                    raise ValueError("cannot estimate damping from a zero potential step")
                alpha = np.dot(step, var[:9587]-previous[:9587])/np.dot(step, step)
                y, p = var[9680:], previous[9680:]
                pred = p+alpha*delta[9680:]
                bad = pred <= 0
                ratio = y[bad]/p[bad]
                error = np.max(abs(pred[~bad]-y[~bad])/np.maximum(y[~bad], p[~bad]))
                matches = [np.count_nonzero(np.isclose(ratio, x, rtol=1e-8, atol=0)) for x in (.01, .5)]
                quantiles = np.percentile(ratio, [1, 50, 99]) if len(ratio) else [""]*3
                writer.writerow([index, loop, alpha, sum(bad[:6822]), sum(bad[6822:]), sum(y <= 0),
                                 *matches, *quantiles, error])
            previous, delta, previous_loop = var, sol, loop


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("debug", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check(args.debug, args.output)
