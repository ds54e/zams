#!/usr/bin/env bash
# Public CI uses read-only permissions. Seed fresh runners from the last
# checksummed Linux companion archive only when its build inputs match.
set -euo pipefail
tools=tools/zams-cosim-xezim
commit=$(jq -er .commit "$tools/PIN.json")
inputs=$(sha256sum "$tools"/{PIN.json,build.sh,xezim.patch,xezim-core.patch,readmem-comments.patch} | sha256sum | cut -d' ' -f1)
key="zams-xezim-$RUNNER_OS-$RUNNER_ARCH-$commit-$inputs"
if [[ ${1:-} == --key ]]; then
  echo "$key"
  exit 0
fi

cache="${XDG_CACHE_HOME:-$HOME/.cache}/zams/$key"
bin="$RUNNER_TEMP/zams-xezim"
restore_release() (
  cd "$(mktemp -d "$RUNNER_TEMP/xezim-cache.XXXXXXXX")" || exit 1
  tag=$(gh release view --repo "$GITHUB_REPOSITORY" --json tagName --jq .tagName) || exit 1
  [[ "$tag" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || exit 1
  asset="zams-cosim-runners-$tag-linux-$(uname -m).tar.gz"
  gh release download "$tag" --repo "$GITHUB_REPOSITORY" -p SHA256SUMS -p "$asset" || exit 1
  awk -v file="$asset" '$2 == file {print}' SHA256SUMS | sha256sum --check --strict - || exit 1
  [[ $(tar -xOzf "$asset" xezim-cache-key) == "$key" ]] || exit 1
  tar -xzf "$asset" -C "$RUNNER_TEMP" zams-xezim
)

echo "Xezim cache key $key"
if [[ -x "$cache" ]]; then
  install -m 755 "$cache" "$bin"
else
  if ! restore_release; then
    echo "No matching release cache. Building Xezim from source."
    unset GH_TOKEN
    "$tools/build.sh"
  fi
  install -Dm755 "$bin" "$cache"
fi
