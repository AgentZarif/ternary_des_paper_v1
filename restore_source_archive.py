#!/usr/bin/env python3
"""Rebuild the XZ-compressed project source archive from GitHub text segments."""

from __future__ import annotations

import base64
import binascii
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
PARTS = ROOT / ".source_archive_parts"
OUTPUT = ROOT / "ternary_des_paper_v1_source.tar.xz"


def main() -> int:
    paths = sorted(PARTS.glob("part*.b64"))
    expected = [f"part{i:02d}.b64" for i in range(12)]
    found = [p.name for p in paths]
    if found != expected:
        print(
            f"Expected {len(expected)} ordered archive segments; found {len(found)}.",
            file=sys.stderr,
        )
        return 1

    encoded = "".join(path.read_text(encoding="ascii").strip() for path in paths)
    try:
        archive = base64.b64decode(encoded, validate=True)
    except (binascii.Error, ValueError) as exc:
        print(f"Archive segments are not valid Base64: {exc}", file=sys.stderr)
        return 1

    if not archive.startswith(b"\xfd7zXZ\x00"):
        print("Reconstructed bytes do not have an XZ archive signature.", file=sys.stderr)
        return 1

    OUTPUT.write_bytes(archive)
    print(f"Reconstructed {OUTPUT.name} ({len(archive):,} bytes).")
    print("Next: tar -xJf ternary_des_paper_v1_source.tar.xz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
