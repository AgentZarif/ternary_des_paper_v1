#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

# Preserve result subtrees owned by independent workflows before restoring the
# archived project snapshot. The snapshot predates some independently added
# result products, so deleting the whole project tree must not delete them.
PRESERVE_ROOT="$(mktemp -d)"

preserve_from_checkout_or_history() {
  local rel="$1"
  local marker="$2"
  if [[ -d "$ROOT/$rel" ]]; then
    mkdir -p "$PRESERVE_ROOT/$(dirname "$rel")"
    cp -a "$ROOT/$rel" "$PRESERVE_ROOT/$rel"
    printf 'Preserved current result directory: %s\n' "$rel"
    return 0
  fi

  # If absent at HEAD, recover from the newest historical commit that contains
  # the summary marker. Checkout must use fetch-depth: 0 for this fallback.
  local commit
  while IFS= read -r commit; do
    if git cat-file -e "$commit:$marker" 2>/dev/null; then
      git archive --format=tar "$commit" "$rel" | tar -xf - -C "$PRESERVE_ROOT"
      if [[ -d "$PRESERVE_ROOT/$rel" ]]; then
        printf 'Recovered historical result directory %s from %s\n' "$rel" "$commit"
        return 0
      fi
    fi
  done < <(git rev-list --all -- "$marker")

  printf 'No existing result archive found for %s; nothing to preserve.\n' "$rel"
  return 0
}

preserve_from_checkout_or_history \
  "ternary_des_paper_v1/results/copper_competition" \
  "ternary_des_paper_v1/results/copper_competition/copper_competition_summary.json"
preserve_from_checkout_or_history \
  "ternary_des_paper_v1/results/extended_research_analysis" \
  "ternary_des_paper_v1/results/extended_research_analysis/extended_research_analysis_summary.json"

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

# Restore independently managed results after the archived project snapshot.
for rel in \
  "ternary_des_paper_v1/results/copper_competition" \
  "ternary_des_paper_v1/results/extended_research_analysis"; do
  if [[ -d "$PRESERVE_ROOT/$rel" ]]; then
    mkdir -p "$ROOT/$(dirname "$rel")"
    cp -a "$PRESERVE_ROOT/$rel" "$ROOT/$rel"
    printf 'Restored preserved result directory: %s\n' "$rel"
  fi
done
rm -rf "$PRESERVE_ROOT"

printf 'Restored source snapshot and applied checksum-verified GFN2-xTB patches.\n'
