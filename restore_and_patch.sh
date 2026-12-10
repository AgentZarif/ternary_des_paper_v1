#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
rm -rf ternary_des_paper_v1
python restore_source_archive.py
tar -xJf ternary_des_paper_v1_source.tar.xz
base64 --decode .github/patches/patch_bundle.tar.gz.b64 > /tmp/ternary-des-patch.tar.gz
tar -xzf /tmp/ternary-des-patch.tar.gz -C ternary_des_paper_v1
rm -f /tmp/ternary-des-patch.tar.gz
printf 'Restored source snapshot and applied GFN2-xTB workflow patches.\n'
