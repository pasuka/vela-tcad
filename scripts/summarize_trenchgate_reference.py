"""Summarise TrenchGateNMOS reference PLTs and native nonlinear solver logs."""
import argparse
import json
import re
from pathlib import Path

import numpy as np

from vela_sdevice.plt import read_plt_document


def native_history(path):
    log = path.read_text(errors="replace")
    attempts = []
    for m in re.finditer(r"Iteration\s+\|Rhs\|.*?\n-+\n(.*?)Finished, because\.\.\.\n([^\n]+)", log, re.S):
        indices = re.findall(r"^ +(\d+)\s+[\d.+-]+[eE][+-]?\d+", m[1], re.M)
        if not indices:
            raise ValueError(f"unrecognised Newton table in {path}")
        attempts.append({"updates": int(indices[-1]), "reason": m[2],
                         "accepted": "smaller than" in m[2]})
    if not attempts or len(attempts) != len(re.findall(r"Iteration\s+\|Rhs\|", log)):
        raise ValueError(f"incomplete Newton tables in {path}")
    times = {k: round(sum(map(float, re.findall(k + r" time:\s+([\d.]+) s", log))), 3)
             for k in ("Solve", "Assembly")}
    steps = re.findall(r"Computing step from t=(\S+) to t=(\S+)", log)
    return dict(wall_s=float(re.findall(r"wallclock:\s+([\d.]+)", log)[-1]),
                summed_s=times, initial_tables=len(attempts)-len(steps),
                attempted_steps=len(steps), failed_tables=sum(not a["accepted"] for a in attempts),
                successful_updates=sum(a["updates"] for a in attempts if a["accepted"]),
                failed_updates=sum(a["updates"] for a in attempts if not a["accepted"]),
                tables=attempts, step_t=steps)


def first_crossing(x, y, target):
    i = int(np.flatnonzero(y >= target)[0])
    if i == 0:
        raise ValueError("crossing is not bracketed")
    return float(np.interp(target, y[i-1:i+1], x[i-1:i+1]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("native", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
    stats = {}
    for (case, number, bias), ax in zip([("IdVg", 44, "gate"), ("IdVd", 53, "drain"),
                                        ("IV", 25, "anode"), ("BV", 59, "drain")], axes.flat):
        pltfile = args.native / f"{case}_n{number}_des.plt"
        names, rows = read_plt_document(pltfile.read_text())
        terminal = "anode" if number == 25 else "drain"
        outer, inner, current, kcl = np.array([
            [r[bias]["outer_voltage_V"], r[bias]["inner_voltage_V"],
             r[terminal]["total_current_A_per_um"], sum(r[n]["total_current_A_per_um"] for n in names)]
            for r in rows]).T
        unit = "A/um" if case == "IV" else "A"
        np.savetxt(args.output / f"{case}.csv", np.c_[outer, inner, current, kcl], delimiter=",",
                   header=f"{bias}_outer_V,{bias}_inner_V,{terminal}_{unit},KCL_{unit}", comments="")
        stats[case] = info = dict(samples=len(rows), unit=unit, end_outer=outer[-1],
                                  end_inner=inner[-1], end_I=current[-1], max_abs_kcl=max(abs(kcl)),
                                  history=native_history(args.native / f"n{number}_des.out"))
        if case == "IdVg":
            info.update(Vth_30mA=first_crossing(outer, current, .03),
                        max_gm_S=max(np.gradient(current, outer)))
        if case == "IdVd":
            info["Ron_0p3_ohm"] = (outer[1]-outer[0]) / (current[1]-current[0])
        if case == "IV":
            info["Vf_100uA_per_um"] = first_crossing(outer, current, 1e-4)
        if case == "BV":
            crossing = int(np.flatnonzero(current >= 1e-4)[0])
            info.update(BV_1uA=first_crossing(inner, current, 1e-6),
                        stop_index=crossing, prev_A=current[crossing-1],
                        max_load_error_V=max(abs(outer-inner-2e7*current)))
            ax.set_yscale("log")
        ax.plot(inner, current, ".-", color="#12667a")
        ax.set(title=case, xlabel=f"{bias} inner voltage (V)", ylabel=f"{terminal} current ({unit})")
        ax.grid(alpha=.2)
        h = info["history"]
        print(case, {k: v for k, v in info.items() if k != "history"},
              {k: v for k, v in h.items() if k not in ("tables", "step_t")})
    fig.suptitle("TrenchGateNMOS  |  Sentaurus V-2024.03  |  300 K")
    fig.savefig(args.output / "native.png", dpi=160)
    (args.output / "summary.json").write_text(json.dumps(stats, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
