"""Per-occurrence Math controls. Keep requested settings distinct from observations."""
from __future__ import annotations


def solve_observation(trace, override):
    """A stage can use multiple policies, including a reduced inner solve."""
    if not isinstance(trace, dict) or not isinstance(trace.get("completed"), dict) or any(
            not name or type(count) is not int or count <= 0 for name, count in trace["completed"].items()):
        return {"status": "unreported"}
    completed = trace["completed"]
    if not completed:
        status = "no_dispatch"
    elif not override:
        status = "observed"
    elif override not in completed:
        status = "override_not_observed"
    elif len(completed) > 1:
        status = "multiple_policies"
    else:
        status = "matches_override"
    return {**trace, "status": status}


CONTROLS = {"method", "submethod", "transient", "numberofthreads",
            "numberofsolverthreads", "wallclock", "plotexplicit", "printlinearsolver"}


def control_name(keyword):
    return keyword.lower().lstrip("-").replace("_", "")


def math_keywords(sources, ir, manifest, plan=None, cli_threads=None):
    """Report only the controls for which we track resolution. Preserve duplicates."""
    rows = []
    last = {}
    stages = manifest.get("stages", [])
    selection = manifest.get("linear_solver", {})
    for source in sources:
        key = control_name(source["keyword"])
        if key not in CONTROLS:
            continue
        line = source["line"]
        row = dict(source, control=key, status="parsed", evidence="math_resolution.json/source")
        rows.append(row)
        if not ir["verdict"]["accepted"]:
            error = next((e for e in ir["errors"] if e["line"] == line and e["section"] == "Math"
                          and e["text"] == source["text"]), None)
            row.update(status="blocked", evidence="fail_report.json")
            if error:
                row["finding"] = error["id"]
            elif any(w["id"] == "W102" and w["line"] == line and w["section"] == "Math"
                     and control_name(w["text"].split("=")[0].strip()) == key for w in ir["warnings"]):
                row.update(finding="W102", parsed=source.get("parsed", source.get("argument")))
            continue
        if key == "method" and selection.get("source") == "cmd":
            row.update(parsed=source["argument"], origin="cmd", effective=selection["backend"],
                       status="configured", evidence="linear_solver")
            if stages:
                observations = [s.get("linear_solve_trace", {}).get("status") for s in stages]
                row["evidence"] = "stages/*/linear_solve_trace"
                row["status"] = ("observed" if all(s in ("matches_override", "multiple_policies")
                                                   for s in observations) else "limited")
            continue
        if key in ("method", "submethod", "transient"):
            row.update(status="not_applicable" if key == "transient" else "ignored",
                       parsed=source["argument"], finding="W102", evidence="input_warnings")
            continue
        if key in last:
            previous = last[key]
            previous.update(status="superseded", replaced_at=line)
        last[key] = row
        if key in ("wallclock", "plotexplicit", "printlinearsolver"):
            row["parsed"] = not source["keyword"].startswith("-")
        if key == "numberofsolverthreads" and row["parsed"] not in (1, 2, 4):
            row.update(status="unsupported", finding="W102", evidence="input_warnings")

    if plan is None:
        return rows
    for key, row in last.items():
        if row["status"] == "unsupported":
            continue
        row["status"] = "configured"
        if key == "numberofthreads":
            row.update(effective=plan["threads"], origin="cli" if cli_threads is not None else "cmd",
                       evidence="stage_plan.json/threads")
            if cli_threads is not None:
                row["status"] = "overridden"
        elif key == "numberofsolverthreads":
            binding = manifest.get("solver_threads", {})
            origin = binding.get("source")
            row.update(effective=binding.get("VELA_LINEAR_THREADS"), origin=origin,
                       evidence="solver_threads")
            if origin != "cmd":
                row["status"] = "overridden" if origin in ("environment", "cli_cap") else "limited"
        elif key == "printlinearsolver":
            row.update(effective=ir["math"]["print_linear_solver"], evidence="execution_ir.json/math")
            if stages:
                verified = all(("linear_solver_report" in s) == row["effective"]
                               and (not row["effective"] or
                                    s.get("linear_solve_trace", {}).get("status") != "unreported")
                               for s in stages)
                row.update(status="observed" if verified else "limited",
                           evidence="stages/*/linear_solver_report")
        elif key == "wallclock":
            row.update(effective=ir["math"].get("wall_clock", False), evidence="math_resolution.json/math")
            if stages:
                row.update(status="observed" if all(("wall_time_s" in s) == row["effective"]
                                                    for s in stages) else "limited",
                           evidence="stages/*/wall_time_s")
        elif key == "plotexplicit":
            row.update(effective=ir["plot"]["explicit"], evidence="execution_ir.json/plot/explicit")
            if manifest.get("final_plot_fields"):
                row["evidence"] = "final_plot_fields"
    return rows
