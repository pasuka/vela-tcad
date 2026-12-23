"""SDevice command-file parser producing the execution IR v2 (contract C1).

Entry points::

    from vela_sdevice.cmd_parser import parse_cmd_file, parse_cmd_text
    ir = parse_cmd_file(Path("pn2d_iv_sdevice.cmd"))

The parser never reads the file system beyond the command file itself: mesh,
parameter-file and existence checks belong to the orchestrator gates.
"""

from __future__ import annotations

from hashlib import sha256
import os
from pathlib import Path
from typing import List, Optional, Union

from . import catalogue
from .lexer import LexError, Source, decode_bytes, normalise_text
from .sections import (PhysicsScope, combine_physics, default_math, parse_current_plot_block,
                       parse_electrode_block, parse_file_block, parse_math_block, parse_physics_block,
                       parse_plot_block, skeleton_files)
from .solve import (active_bank_rose_threshold, build_analysis, build_stages,
                    electron_initialization_stage, parse_solve_block)
from .syntax import ParseContext, SyntaxIssue, TokenStream, group_blocks, is_number, parse_number

SCHEMA_ID = "vela.sentaurus_execution_ir.v2"
SYNTAX_VERSION = "T-2022.03"
_UNSUPPORTED_SECTIONS = {"system", "device", "optics", "transient", "acsource", "accoupled",
                         "montecarlo", "ldp", "plugin"}

__all__ = ["parse_cmd_file", "parse_cmd_text", "SCHEMA_ID", "SYNTAX_VERSION"]


def parse_cmd_file(path: Union[str, "os.PathLike[str]"], *, arithmetic_input: Optional[dict] = None,
                   native_sti_avalanche: bool = False, math_sources: Optional[list] = None,
                   population_rhs_controls: bool = False, record_unmapped_rhs: bool = False) -> dict:
    path = Path(path)
    data = path.read_bytes()
    if arithmetic_input is not None:
        arithmetic_input["raw_sha256"] = sha256(data).hexdigest()
    try:
        text = decode_bytes(data)
    except UnicodeDecodeError:
        return _undecodable_ir(path.name)
    return parse_cmd_text(text, path_name=path.name, arithmetic_input=arithmetic_input,
                          native_sti_avalanche=native_sti_avalanche, math_sources=math_sources,
                          population_rhs_controls=population_rhs_controls, record_unmapped_rhs=record_unmapped_rhs)


def parse_cmd_text(text: str, *, path_name: str, arithmetic_input: Optional[dict] = None,
                   native_sti_avalanche: bool = False, math_sources: Optional[list] = None,
                   population_rhs_controls: bool = False, record_unmapped_rhs: bool = False) -> dict:
    source = Source(normalise_text(text), path_name)
    if not source.text.strip():
        return _undecodable_ir(path_name, source)
    ctx = ParseContext(source, native_sti_avalanche=native_sti_avalanche,
                       population_rhs_controls=population_rhs_controls, record_unmapped_rhs=record_unmapped_rhs)
    files = None
    electrodes: List[dict] = []
    physics_scopes: List[PhysicsScope] = []
    plot = {"explicit": False, "fields": []}
    current_plot = {"entries": []}
    math = default_math()
    statements: List[dict] = []
    seen_sections = set()

    if not source.preprocessor_findings:
        try:
            tokens = source.tokens()
        except LexError as error:
            ctx.error("E104", error.line, None, error.text, detail=error.detail)
            tokens = []
        if arithmetic_input is not None:
            arithmetic_input["numbers"] = {f"{token.line}:{token.start}": token.value for token in tokens
                                           if token.kind == "word" and is_number(token.value)}
        blocks, issue = group_blocks(tokens, source)
        for block in blocks:
            name = block.name.value.lower()
            header = source.line_text(block.name.line)
            if name == "file":
                files = parse_file_block(block, ctx, path_name)
            elif name == "electrode":
                electrodes.extend(parse_electrode_block(block, ctx))
            elif name == "physics":
                physics_scopes.append(parse_physics_block(block, ctx))
            elif name == "plot":
                plot = parse_plot_block(block, ctx)
            elif name == "currentplot":
                current_plot["entries"].extend(parse_current_plot_block(block, ctx)["entries"])
            elif name == "math":
                parse_math_block(block, ctx, math, math_sources)
            elif name == "solve":
                statements.extend(parse_solve_block(block, ctx))
            elif name == "thermode":
                _record_isothermal_thermode(block, ctx)
            elif name in _UNSUPPORTED_SECTIONS:
                ctx.error("E105", block.name.line, None, header, name=block.name.value)
            else:
                ctx.error("E104", block.name.line, None, header, detail=f"unknown section '{block.name.value}'")
            seen_sections.add(name)
        if issue is not None:
            ctx.syntax_error(issue, None)
        for required in ("file", "electrode", "solve"):
            if required not in seen_sections:
                ctx.error("E104", None, None, "", detail=f"missing {required.capitalize()} section")

    if files is None:
        files = skeleton_files(path_name)
    plot["explicit"] = math.pop("plot_explicit", False)
    physics = combine_physics(physics_scopes, ctx)
    if arithmetic_input is not None:
        arithmetic_input["temperature_K"] = next(
            (s.temperature_literal for s in reversed(physics_scopes)
             if s.scope is None and s.temperature_literal is not None), "300")
    stages = build_stages(statements, files["current"]["resolved"])
    # The emitter qualifies candidate paths against the actual mesh and physics.
    schottky_candidate = (len(electrodes) == 2
                          and sum(bool(e["attributes"].get("schottky")) for e in electrodes) == 1)
    electron_initialization = electron_initialization_stage(stages, electrodes)
    for stage in stages:
        threshold = active_bank_rose_threshold(stage, math)
        if threshold is not None and not schottky_candidate and stage is not electron_initialization:
            line = statements[stage["statement_index"]]["line"]
            ctx.error("E120", line, "Solve", source.line_text(line),
                      value=threshold, iterations=stage["iterations"] or math["iterations"] or 100)
    rejected_at_gate1 = bool(source.preprocessor_findings)
    analysis = build_analysis(stages, physics, math, rejected_at_gate1=rejected_at_gate1)
    verdict = _verdict(source.preprocessor_findings, ctx.errors)
    return {
        "schema": SCHEMA_ID,
        "source": {"path": path_name, "sha256": source.sha256, "line_count": source.line_count,
                   "syntax_version": SYNTAX_VERSION},
        "verdict": verdict,
        "preprocessor_findings": source.preprocessor_findings,
        "errors": ctx.errors,
        "warnings": ctx.warnings,
        "files": files,
        "electrodes": electrodes,
        "physics": physics,
        "plot": plot,
        "current_plot": current_plot,
        "math": math,
        "solve": {"statements": statements},
        "stages": stages,
        "analysis": analysis,
    }


def _record_isothermal_thermode(block, ctx: ParseContext) -> None:
    # Active heat equations and thermodynamic transport are rejected by Solve
    # and Physics independently of whether a boundary block is present.
    stream = TokenStream(block.body, ctx.source)
    try:
        while not stream.at_end():
            _, body, _ = stream.take_group()
            boundary = TokenStream(body, ctx.source)
            values = {}
            while not boundary.at_end():
                key = boundary.next()
                name = key.value.lower()
                boundary.expect_punct("=")
                value = boundary.take_value()
                if name not in ("name", "temperature", "surfaceresistance") or name in values:
                    raise SyntaxIssue("unsupported or duplicate Thermode attribute", key.line, key.value)
                values[name] = value.value if name == "name" else parse_number(value, key.value)
            if (not values.get("name") or not 0.0 < values.get("temperature", 0.0) < float("inf")
                    or not 0.0 <= values.get("surfaceresistance", 0.0) < float("inf")):
                raise SyntaxIssue("Thermode requires a name, positive temperature and nonnegative resistance",
                                  block.name.line, block.name.value)
    except SyntaxIssue as issue:
        ctx.syntax_error(issue, "Thermode")
        return
    ctx.warn("W116", block.name.line, "Thermode", block.name.value)


def _verdict(preprocessor_findings: List[dict], errors: List[dict]) -> dict:
    fatal_ids: List[str] = []
    for finding in list(preprocessor_findings) + list(errors):
        if finding["id"] not in fatal_ids:
            fatal_ids.append(finding["id"])
    exit_code = 0 if not fatal_ids else min(catalogue.exit_code_of(i) for i in fatal_ids)
    return {"accepted": not fatal_ids, "exit_code": exit_code, "fatal_ids": fatal_ids}


def _undecodable_ir(path_name: str, source: Optional[Source] = None) -> dict:
    error = catalogue.finding("E115", None, None, "")
    text = source.text if source is not None else ""
    sha = Source(text, path_name).sha256
    return {
        "schema": SCHEMA_ID,
        "source": {"path": path_name, "sha256": sha, "line_count": max(1, len(text.splitlines())),
                   "syntax_version": SYNTAX_VERSION},
        "verdict": {"accepted": False, "exit_code": 1, "fatal_ids": ["E115"]},
        "preprocessor_findings": [],
        "errors": [error],
        "warnings": [],
        "files": skeleton_files(path_name),
        "electrodes": [],
        "physics": combine_physics([], ParseContext(Source("", path_name))),
        "plot": {"explicit": False, "fields": []},
        "current_plot": {"entries": []},
        "math": default_math(),
        "solve": {"statements": []},
        "stages": [],
        "analysis": build_analysis([], {"effective": []}, default_math(), rejected_at_gate1=True),
    }
