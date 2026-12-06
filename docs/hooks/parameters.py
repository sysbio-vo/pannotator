"""MkDocs hook: render the parameter reference from schema.json.

`docs/parameters.md` contains the placeholder `{{ schema_parameters }}`; at build time it is
replaced with one table per parameter group in `schema.json`, the same file that drives
`pannotator --help`. Parameters set in `nextflow.config` but missing from `schema.json` are
reported in the build log so the two files can be kept in sync.
"""

import json
import logging
import re
from pathlib import Path

log = logging.getLogger("mkdocs.hooks.parameters")

PLACEHOLDER = "{{ schema_parameters }}"

# Set in nextflow.config but internal, not meant to be passed by users.
INTERNAL_PARAMS = {"generic_config_base", "generic_config_version", "generic_config_url", "bakta_db_dir"}


def _repo_root(config):
    return Path(config.config_file_path).resolve().parent


def _format_default(param):
    if "default" not in param:
        return "&mdash;"
    value = param["default"]
    if value == "":
        return '`""`'
    return f"`{value}`"


FLAG = re.compile(r"(?<![\w`-])(--\w[\w-]*)")


def _cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


def _describe(text):
    """Format a help text for a table cell, putting `--flag` references in code spans."""
    return _cell(FLAG.sub(r"`\1`", text))


def render_schema(schema):
    out = []
    for group, params in schema["params"].items():
        out.append(f"## {group}\n")
        out.append("| Parameter | Default | Description |")
        out.append("| --------- | ------- | ----------- |")
        for name, param in params.items():
            out.append(f"| `--{name}` | {_cell(_format_default(param))} | {_describe(param.get('help_text', ''))} |")
        out.append("")
    return "\n".join(out)


def config_params(nextflow_config):
    """Names assigned at the top level of every `params { ... }` block."""
    names = set()
    text = re.sub(r"//.*", "", nextflow_config)
    for match in re.finditer(r"^params\s*\{", text, re.MULTILINE):
        depth, i = 1, match.end()
        start = i
        while depth and i < len(text):
            depth += {"{": 1, "}": -1}.get(text[i], 0)
            i += 1
        names.update(re.findall(r"^\s*(\w+)\s*=", text[start:i], re.MULTILINE))
    return names


def on_page_markdown(markdown, page, config, files):
    if page.file.src_uri != "parameters.md":
        return markdown
    root = _repo_root(config)
    schema = json.loads((root / "schema.json").read_text())

    documented = {name for group in schema["params"].values() for name in group}
    undocumented = config_params((root / "nextflow.config").read_text()) - documented - INTERNAL_PARAMS
    if undocumented:
        log.info("Parameters in nextflow.config but not in schema.json: %s", ", ".join(sorted(undocumented)))

    return markdown.replace(PLACEHOLDER, render_schema(schema))
