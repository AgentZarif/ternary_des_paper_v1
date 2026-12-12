#!/usr/bin/env python3
"""Validate manuscript metadata and catch raw math-delimiter regressions."""
from pathlib import Path
import sys

path = Path(sys.argv[1] if len(sys.argv) > 1 else "manuscript.md")
text = path.read_text(encoding="utf-8")
errors = []
if r"\(" in text or r"\)" in text:
    errors.append(r"raw \( or \) delimiter found; use dollar math delimiters")
if r"\[" in text or r"\]" in text:
    errors.append(r"raw \[ or \] delimiter found; use dollar math delimiters")
if "O-HO" in text:
    errors.append("legacy O-HO typography found; use O···H–O")
if "**Hasanul H. Zarif**" not in text:
    errors.append("author name missing")
if "Independent Researcher, Sylhet, Bangladesh" not in text:
    errors.append("author affiliation missing")
if "189 geometries" not in text:
    errors.append("original 189-conformer dataset reference missing")
if "5,207" not in text:
    errors.append("original rarefaction dataset reference missing")
if errors:
    print("\n".join(errors), file=sys.stderr)
    raise SystemExit(1)
print(f"Manuscript validation passed: {path}")
