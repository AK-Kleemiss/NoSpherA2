#!/bin/sh
# One-command build on Linux and macOS: micromamba, a pinned cmake, the dependency environments, configure, build.
#   ./build.sh [preset]
# Needs git and curl or wget, plus the Xcode command line tools on macOS; everything else lands in .mambaenv.
set -e
root=$(cd "$(dirname "$0")" && pwd)
cd "$root"
fail() { echo "build.sh: $*" >&2; exit 1; }
case "$(uname -s)-$(uname -m)" in
	Linux-x86_64) plat=linux-64; preset=release-linux ;;
	Linux-aarch64|Linux-arm64) plat=linux-aarch64; preset=release-linux ;;
	Darwin-arm64) plat=osx-arm64; preset=release-macos-arm64 ;;
	Darwin-x86_64) plat=osx-64; preset=release-macos-x86_64 ;;
	*) fail "no preset for $(uname -s) $(uname -m)" ;;
esac
preset=${1:-$preset}
#only the submodules never initialised; a blanket update would move checked-out ones back to their recorded commits
if git rev-parse --git-dir >/dev/null 2>&1; then
	missing=$(git submodule status | sed -n 's/^-[0-9a-f]* \([^ ]*\).*/\1/p')
	if [ -n "$missing" ]; then
		git submodule update --init --recursive -- $missing
	fi
fi
[ -f dusk/CMakeLists.txt ] && [ -f bite/CMakeLists.txt ] || fail "the submodules are missing: clone with git clone --recursive"
if [ "$(uname -s)" = Darwin ] && ! xcode-select -p >/dev/null 2>&1; then
	fail "the Xcode command line tools are needed: run xcode-select --install"
fi
#same path MicromambaEnvironment.cmake uses, so the bootstrap reuses this binary
mm="$root/.mambaenv/bootstrap/bin/micromamba"
if [ ! -x "$mm" ]; then
	mkdir -p "$(dirname "$mm")"
	url="https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-$plat"
	echo "Downloading micromamba ($plat)"
	if command -v curl >/dev/null 2>&1; then
		curl -fsSL -o "$mm" "$url" || { rm -f "$mm"; fail "micromamba download failed"; }
	elif command -v wget >/dev/null 2>&1; then
		wget -qO "$mm" "$url" || { rm -f "$mm"; fail "micromamba download failed"; }
	else
		fail "curl or wget is needed to download micromamba"
	fi
	chmod +x "$mm"
fi
#cmake 4 refuses cmake_minimum_required below 3.5, which libxc still declares
cmake="$root/.mambaenv/tools/bin/cmake"
if [ ! -x "$cmake" ]; then
	"$mm" create -y -p "$root/.mambaenv/tools" -r "$root/.mambaenv/root" -c conda-forge 'cmake>=3.29,<4'
	[ -x "$cmake" ] || fail "no cmake at $cmake after micromamba create"
fi
#cargo build scripts (metatensor-sys) look cmake up on PATH
export PATH="$root/.mambaenv/tools/bin:$PATH"
"$cmake" -P scripts/BootstrapMicromamba.cmake
"$cmake" --preset "$preset"
"$cmake" --build --preset "$preset"
echo "NoSpherA2 built: $root/build/$preset/bin"
