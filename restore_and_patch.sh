#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
rm -rf ternary_des_paper_v1
python restore_source_archive.py
tar -xJf ternary_des_paper_v1_source.tar.xz

# Reassemble four individually checksum-verified Base64 text segments.
encoded=/tmp/ternary-des-patch.tar.gz.b64
: > "$encoded"
for part in .patch_bundle_parts/part00.b64 .patch_bundle_parts/part01.b64 .patch_bundle_parts/part02.b64 .patch_bundle_parts/part03.b64; do
  test -s "$part"
  cat "$part" >> "$encoded"
done
base64 --decode "$encoded" > /tmp/ternary-des-patch.tar.gz
echo "3b6f3de9e508dfbee9202f8ce514657351c2b675c9155da9c787839e49cedc1a  /tmp/ternary-des-patch.tar.gz" | sha256sum --check -
tar -xzf /tmp/ternary-des-patch.tar.gz -C ternary_des_paper_v1
rm -f "$encoded" /tmp/ternary-des-patch.tar.gz
printf 'Restored source snapshot and applied checksum-verified GFN2-xTB patches.\n'
