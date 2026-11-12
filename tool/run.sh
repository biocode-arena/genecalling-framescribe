#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [[ ! -x "$here/caller" ]]; then "$here/build.sh"; fi
exec "$here/caller" "$@"
