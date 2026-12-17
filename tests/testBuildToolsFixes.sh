#!/bin/bash

# Regression checks for parameter_example.yml, task_plots scripts, and CI scripts.
set -euo pipefail

script_dir="$(dirname "$0")"
top_srcdir="$(cd "${script_dir}/.." && pwd)"

# 1. Verify CI shell scripts are syntactically valid.
for script in \
  "${top_srcdir}/ci/setup.sh" \
  "${top_srcdir}/ci/swift-checks-parallel.sh" \
  "${top_srcdir}/ci/swift-checks-distribution.sh"; do
  bash -n "${script}"
done

# 2. Verify examples/parameter_example.yml respects PARSER_MAX_LINE_SIZE (< 255 bytes)
#    and has no duplicate keys within any YAML section, and verify task_plots scripts
#    avoid bare eval() and undefined SUBCOLOURS references.
python3 - "${top_srcdir}" <<'PY'
import ast
import os
import re
import sys

top_srcdir = sys.argv[1]

# Check examples/parameter_example.yml line lengths and per-section duplicate keys.
param_path = os.path.join(top_srcdir, "examples", "parameter_example.yml")
section = None
seen_keys = {}
with open(param_path, "rb") as f:
    for lineno, raw in enumerate(f, 1):
        line_no_nl = raw.rstrip(b"\r\n")
        if len(line_no_nl) >= 255:
            sys.exit(
                f"{param_path}:{lineno}: line length {len(line_no_nl)} >= 255 (PARSER_MAX_LINE_SIZE)"
            )
        text = line_no_nl.decode("utf-8")
        stripped = text.split("#", 1)[0].rstrip()
        if not stripped:
            continue
        if not text[0].isspace() and stripped.endswith(":"):
            section = stripped[:-1].strip()
            seen_keys.setdefault(section, set())
            continue
        m = re.match(r"^\s+([A-Za-z0-9_]+)\s*:", stripped)
        if m and section is not None:
            key = m.group(1)
            if key in seen_keys[section]:
                sys.exit(
                    f"{param_path}:{lineno}: duplicate key '{key}' in section '{section}'"
                )
            seen_keys[section].add(key)

# Check task_plots scripts parse cleanly, avoid bare eval(), and do not reference SUBCOLOURS.
plot_scripts = [
    os.path.join(top_srcdir, "tools", "task_plots", name)
    for name in (
        "analyse_threadpool_tasks.py",
        "iplot_threadpool.py",
        "plot_threadpool.py",
    )
]
for path in plot_scripts:
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=path)
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "eval"
        ):
            sys.exit(f"{path}:{node.lineno}: disallowed bare eval() call")
        if isinstance(node, ast.Name) and node.id == "SUBCOLOURS":
            sys.exit(f"{path}:{node.lineno}: undefined SUBCOLOURS reference")

print("All build/tools/examples regression checks passed.")
PY
