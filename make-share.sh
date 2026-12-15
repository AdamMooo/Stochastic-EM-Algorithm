#!/bin/sh
# Build a slim zip for Katherine (RStudio on Mac).
# Contains only R code, datasets, and the .Rproj — no renv, no git, no dev files.
# Runs automatically after every commit via .git/hooks/post-commit.
# Manual run:  sh make-share.sh

cd "$(git rev-parse --show-toplevel)" || exit 1
out="${SHARE_ZIP:-$(pwd)/Stats 4T06.zip}"
tmp="$(mktemp -d)"
dir="$tmp/Stats 4T06"
mkdir -p "$dir"
fail() { echo "make-share FAILED: $1 (zip not updated)"; rm -rf "$tmp"; exit 1; }

# 1. Copy only what Katherine needs: R code, small datasets, .Rproj
git ls-files -- . \
  ':(exclude).vscode' \
  ':(exclude).claude' \
  ':(exclude).gitignore' \
  ':(exclude).Rbuildignore' \
  ':(exclude).Rprofile' \
  ':(exclude).Renviron' \
  ':(exclude)DESCRIPTION' \
  ':(exclude)README.md' \
  ':(exclude)install.R' \
  ':(exclude)make-share.sh' \
  ':(exclude)renv*' \
  ':(exclude)renv/**' \
  ':(exclude)data/*n50000*' \
  ':(exclude)**/.gitkeep' > "$tmp/files.txt" || fail "git ls-files"
tar -cf - -T "$tmp/files.txt" | tar -xf - -C "$dir" || fail "copy files"

# 2. Zip (Windows tar writes a standard zip that opens fine on macOS)
rm -f "$out"
( cd "$tmp" && /c/Windows/System32/tar.exe -a -c -f "$(cygpath -w "$out")" "Stats 4T06" ) || fail "zip"
rm -rf "$tmp"

echo "Share zip updated: $out"

# When run by hand (double-click), show the zip in File Explorer.
# The post-commit hook sets SHARE_QUIET=1 so commits don't pop windows.
if [ -z "$SHARE_QUIET" ]; then
  explorer.exe "/select,$(cygpath -w "$out")"
fi
