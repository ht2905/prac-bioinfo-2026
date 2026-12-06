#!/usr/bin/env bash
set -euo pipefail

# Cleanly removes the sandboxed Blast2GO installation, its Desktop shortcut,
# Install4j registry entries, and any stray caches in real $HOME.

readonly SANDBOX_DIR="${HOME}/.local/opt/blast2go-sandbox"
readonly I4J_PREFS="${HOME}/.java/.userPrefs/com/install4j/installations/prefs.xml"

# Let Install4j run its own quiet uninstaller first if still present
if [[ -x "${SANDBOX_DIR}/uninstall" ]]; then
  HOME="${SANDBOX_DIR}" "${SANDBOX_DIR}/uninstall" -q
fi

TARGETS=(
  "${SANDBOX_DIR}"
  "${HOME}/Desktop/Blast2GO.desktop"
  "${HOME}/.blast2go"
  "${HOME}/.java/fonts/11.0.7"
)

shopt -s nullglob
for desktop_file in "${HOME}/.local/share/applications/"*[Bb]last2[Gg][Oo]*.desktop; do
  TARGETS+=("${desktop_file}")
done
shopt -u nullglob

removed=0
for path in "${TARGETS[@]}"; do
  if [[ -e "${path}" || -L "${path}" ]]; then
    rm -rf -- "${path}"
    printf 'Removed: %s\n' "${path}"
    removed=$((removed + 1))
  fi
done

# Strip Blast2GO entries from Install4j Java userPrefs; drop file if no other apps remain
if [[ -f "${I4J_PREFS}" ]] && grep -q 'blast2go-sandbox' "${I4J_PREFS}"; then
  sed -i '/blast2go-sandbox/d' "${I4J_PREFS}"
  if ! grep -q '<entry ' "${I4J_PREFS}"; then
    rm -f -- "${I4J_PREFS}"
    rmdir -p --ignore-fail-on-non-empty "$(dirname "${I4J_PREFS}")" 2>/dev/null || true
    printf 'Removed: %s\n' "${I4J_PREFS}"
  else
    printf 'Cleaned Blast2GO entries from: %s\n' "${I4J_PREFS}"
  fi
  removed=$((removed + 1))
fi

if (( removed == 0 )); then
  printf 'Nothing to remove — Blast2GO is already gone.\n'
else
  printf 'Done. Cleaned %d item(s).\n' "${removed}"
fi
