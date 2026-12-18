#!/bin/bash
# One-time setup inside WSL (Ubuntu): build Historian (historian-mod) and INDELible, install BAli-Phy 4.1,
# and fetch the archived Experiment 2 data. Safe to rerun.
set -euo pipefail
TOOLS=${TOOLS:-$HOME/clockrerun/tools}; mkdir -p "$TOOLS"; cd "$TOOLS"
sudo apt-get update -qq
sudo apt-get install -y -qq build-essential pkg-config libgsl-dev zlib1g-dev libboost-all-dev \
  python3 python3-numpy python3-scipy git curl unzip ca-certificates >/dev/null
# Historian, with the trace logging used in the paper
[ -d historian-mod ] || git clone -q https://github.com/blizzard-labs/historian-mod
[ -x historian-mod/bin/historian ] || make -C historian-mod -j"$(nproc)" >historian-build.log 2>&1 || { tail -20 historian-build.log; exit 1; }
# INDELible 1.03 (the simulator used for the datasets)
[ -d indelible ] || git clone -q --depth 1 https://github.com/evolbioinfo/indelible indelible-src
if [ ! -x indelible/indelible ]; then mkdir -p indelible; g++ -O3 -o indelible/indelible indelible-src/src/*.cpp; fi
# BAli-Phy 4.1, prebuilt Linux release
if [ ! -x bali-phy/bin/bali-phy ]; then
  url=$(curl -s https://api.github.com/repos/bali-phy/bali-phy/releases/tags/4.1 |
        python3 -c "import json,sys;a=[x['browser_download_url'] for x in json.load(sys.stdin)['assets'] if 'linux' in x['name'].lower() and x['name'].endswith(('.tar.gz','.tgz'))];print(a[0])")
  curl -sL "$url" -o bali-phy.tar.gz; mkdir -p bali-phy; tar -xzf bali-phy.tar.gz -C bali-phy --strip-components=1
fi
# Archived Experiment 2 datasets (true trees, simulation control files, archived settings)
[ -d experiment2-data ] || git clone -q --depth 1 -b 2025-summer-evaluation --filter=blob:none --sparse \
  https://github.com/blizzard-labs/phylo-mcmc-evaluation experiment2-data
git -C experiment2-data sparse-checkout set data/simulation/experiment2
historian-mod/bin/historian 2>&1 | head -2 || true
bali-phy/bin/bali-phy --version | head -1
echo "setup done in $TOOLS"
