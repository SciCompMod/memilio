#!/usr/bin/env bash
# PostToolUse hook for Claude Code: runs MEmilio's existing style checks on every file Claude edits.
#   C++ (cpp/**/*.{cpp,h,hpp,ipp}): clang-format with the repo's .clang-format.
#     Tracked files: only the changed lines are formatted (git clang-format), so no unrelated diffs.
#     New, untracked files: the whole file is formatted.
#   Everything pre-commit covers (Python, YAML outside cpp/ and docs/): pre-commit run --files <file>.
# Exit 0: all fine. Exit 2: problem Claude must fix (stderr is shown to Claude).
# Missing tools are reported but never block.

set -u
input="$(cat)"
file="$(printf '%s' "$input" | python3 -c 'import json,sys; print(json.load(sys.stdin).get("tool_input",{}).get("file_path",""))' 2>/dev/null)"
[ -n "$file" ] && [ -f "$file" ] || exit 0

root="${CLAUDE_PROJECT_DIR:-$(git rev-parse --show-toplevel 2>/dev/null)}"
cd "$root" || exit 0
rel="$(python3 -c 'import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))' "$file" "$root")"
case "$rel" in ../*) exit 0 ;; esac   # outside the repo: not our business

note() { printf '%s\n' "$*" >&2; }

case "$rel" in
  cpp/*.cpp|cpp/*.h|cpp/*.hpp|cpp/*.ipp)
    case "$rel" in cpp/thirdparty/*) exit 0 ;; esac
    if ! command -v clang-format >/dev/null 2>&1; then
      note "format hook: clang-format not found, $rel was not formatted. Install clang-format (version 14 or newer)."
      exit 1
    fi
    if git ls-files --error-unmatch -- "$rel" >/dev/null 2>&1; then
      if git clang-format -h >/dev/null 2>&1; then
        git clang-format --quiet --force HEAD -- "$rel" >/dev/null 2>&1 || true
      else
        note "format hook: git-clang-format not found, $rel was not formatted (formatting the whole file would touch unrelated lines)."
        exit 1
      fi
    else
      if ! out="$(clang-format -i --style=file "$rel" 2>&1)"; then
        note "format hook: clang-format failed on $rel:"; note "$out"; exit 2
      fi
    fi
    exit 0
    ;;
esac

# Everything else: let pre-commit decide (its config excludes cpp/ and docs/).
command -v pre-commit >/dev/null 2>&1 || {
  case "$rel" in *.py) note "format hook: pre-commit not found, $rel was not checked. Run: pip install pre-commit";; esac
  exit 0
}
# First run may fix the file (autopep8, pyupgrade), second run reports what is still wrong.
pre-commit run --files "$rel" >/dev/null 2>&1 && exit 0
if ! out="$(pre-commit run --files "$rel" 2>&1)"; then
  note "format hook: pre-commit still fails on $rel after auto-fixing. Fix these issues:"
  note "$out"
  exit 2
fi
exit 0
