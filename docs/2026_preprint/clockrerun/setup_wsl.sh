#!/bin/bash
# One-time setup inside WSL (Ubuntu): build Historian (historian-mod) and INDELible, install BAli-Phy 4.1,
# and fetch the archived Experiment 2 data. Safe to rerun.
# Needs g++, make, git, curl, unzip and python3. The other libraries are installed with apt if sudo works
# without a password; otherwise the same Ubuntu packages are unpacked into $TOOLS/sysroot (no root needed).
# Writes $TOOLS/env.sh, which run_all.sh sources.
set -euo pipefail
export GIT_TERMINAL_PROMPT=0
HERE=$(cd "$(dirname "$0")" && pwd)
TOOLS=${TOOLS:-$HOME/clockrerun/tools}; mkdir -p "$TOOLS"; cd "$TOOLS"
SYS=$TOOLS/sysroot; LIB=$SYS/usr/lib/x86_64-linux-gnu
PKGS="libgsl-dev libgsl27 libgslcblas0 zlib1g-dev libboost-regex-dev libboost-regex1.83-dev libboost-regex1.83.0
 libboost1.83-dev libicu-dev libicu74 python3-numpy python3-scipy python3-decorator libblas3 liblapack3 libgfortran5 liblbfgsb0"
# gsl_inline_complex.h: same arithmetic, about 4-5x faster than calling Ubuntu's libgsl (see the file)
MAKE_ARGS=(CPP="g++ -Wl,--no-as-needed -DHAVE_INLINE -include $HERE/gsl_inline_complex.h")
if sudo -n true 2>/dev/null; then
  sudo apt-get update -qq
  sudo apt-get install -y -qq build-essential pkg-config libgsl-dev zlib1g-dev libboost-all-dev \
    python3 python3-numpy python3-scipy git curl unzip ca-certificates >/dev/null
  : > env.sh
else
  if [ ! -f "$SYS/.complete" ]; then
    mkdir -p debs "$SYS"; (cd debs && apt-get download $PKGS)
    for d in debs/*.deb; do dpkg -x "$d" "$SYS"; done
    ln -sf /lib/x86_64-linux-gnu/libz.so.1 "$LIB/libz.so"   # the runtime zlib ships with Ubuntu
    touch "$SYS/.complete"
  fi
  cat > env.sh <<ENV
export LD_LIBRARY_PATH="$LIB:$LIB/blas:$LIB/lapack"
export PYTHONPATH="$SYS/usr/lib/python3/dist-packages"
ENV
  MAKE_ARGS+=(GSL_PREFIX="$SYS/usr" GSL_FLAGS="-I$SYS/usr/include" GSL_LIBS="-L$LIB -Wl,-rpath,$LIB -lgsl -lgslcblas"
              BOOST_FLAGS="-DUSE_BOOST" BOOST_LIBS="-lboost_regex")
fi
. ./env.sh
# Historian, with the trace logging used in the paper
[ -d historian-mod ] || git clone -q https://github.com/blizzard-labs/historian-mod
# Linux fix: random_double() divides by the maximum of the generator's integer type. std::mt19937's type is
# 32-bit on macOS but 64-bit with glibc, so on Linux every draw was ~0 and the sampler only ever proposed
# branch realignments (frozen chains). Dividing by the generator's own maximum is identical on macOS.
if ! grep -q 'Generator::max()' historian-mod/src/util.h; then
  sed -i 's|std::numeric_limits<typename Generator::result_type>::max()|Generator::max()|' historian-mod/src/util.h
  grep -q 'Generator::max()' historian-mod/src/util.h; rm -rf historian-mod/obj historian-mod/bin/historian
fi
[ -x historian-mod/bin/historian ] || make -C historian-mod -j"$(nproc)" "${MAKE_ARGS[@]}" >historian-build.log 2>&1 || { tail -20 historian-build.log; exit 1; }
# INDELible 1.03 (the simulator used for the datasets). indelible.cpp includes the other source files.
[ -d indelible-src ] || git clone -q --depth 1 https://github.com/evolbioinfo/indelible indelible-src
if [ ! -x indelible/indelible ]; then mkdir -p indelible; g++ -O3 -w -o indelible/indelible indelible-src/src/indelible.cpp; fi
# BAli-Phy 4.1, prebuilt Linux release (checksum as published on the GitHub release)
if [ ! -x bali-phy/bin/bali-phy ]; then
  curl -fsSL https://github.com/bredelings/BAli-Phy/releases/download/4.1/bali-phy-4.1-ubuntu-24.04.tar.gz -o bali-phy.tar.gz
  echo "3007577d309d4e537040ebd7b2f5b3de5605c09b97de30da97f4ead00d1d8fd2  bali-phy.tar.gz" | sha256sum -c -
  mkdir -p bali-phy; tar -xzf bali-phy.tar.gz -C bali-phy --strip-components=1
fi
# Archived Experiment 2 datasets (true trees, simulation control files, archived settings)
[ -d experiment2-data ] || git clone -q --depth 1 -b 2025-summer-evaluation --filter=blob:none --sparse \
  https://github.com/blizzard-labs/phylo-mcmc-evaluation experiment2-data
git -C experiment2-data sparse-checkout set data/simulation/experiment2
python3 -c 'import numpy, scipy.stats; print("numpy", numpy.__version__, "scipy", scipy.__version__)'
historian-mod/bin/historian 2>&1 | head -2 || true
bali-phy/bin/bali-phy --version | head -4
echo "setup done in $TOOLS"
