#!/bin/bash
# Build the WSL engine: a minimal Ubuntu root filesystem with RecombiScan and
# its tools in /opt/recombiscan.
#
# Why a Linux root filesystem for a Windows installer: bioconda publishes no
# Windows builds of MAFFT or IQ-TREE, and those two are what the alignment step
# and the phylogenetic confirmation run on. Shipping the Linux versions inside
# WSL keeps all four confirmation checks available on Windows instead of three.
#
# Usage: bash installer/windows/build_engine.sh <output.tar.gz> [wheel]  (needs Docker)
set -euo pipefail
OUT="$(realpath -m "${1:-dist/recombiscan-engine.tar.gz}")"
WHEEL="${2:-}"
mkdir -p "$(dirname "$OUT")"
NAME="recombiscan-engine-build-$$"
# A WSL distribution imported from a tarball has no timezone of its own and
# keeps UTC, so every time the program wrote down came out hours from the
# clock on the user's screen. Set one here, and let the Windows launcher
# override it with the host's zone at startup.
ENGINE_TZ="${ENGINE_TZ:-Asia/Bangkok}"

if [ -z "$WHEEL" ]; then
  WHEEL="$(ls dist/recombiscan-*.whl 2>/dev/null | head -1 || true)"
fi
[ -n "$WHEEL" ] && [ -f "$WHEEL" ] || { echo "need the app wheel; build it with: pip wheel . --no-deps -w dist"; exit 1; }

docker create --name "$NAME" ubuntu:24.04 bash -c 'true' >/dev/null
docker rm "$NAME" >/dev/null

# pip reads the version out of a wheel's filename, so it has to keep it
WHEEL_ABS="$(realpath "$WHEEL")"
docker run --name "$NAME" -e ENGINE_TZ="$ENGINE_TZ" \
    -v "$WHEEL_ABS":"/wheel/$(basename "$WHEEL_ABS")":ro ubuntu:24.04 bash -euo pipefail -c '
  export DEBIAN_FRONTEND=noninteractive
  apt-get update -qq
  apt-get install -y -qq --no-install-recommends ca-certificates curl bzip2 tzdata >/dev/null
  [ -e "/usr/share/zoneinfo/$ENGINE_TZ" ] || { echo "no such timezone: $ENGINE_TZ"; exit 1; }
  ln -sf "/usr/share/zoneinfo/$ENGINE_TZ" /etc/localtime
  echo "$ENGINE_TZ" > /etc/timezone
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
  micromamba create -y -q -p /opt/recombiscan -c conda-forge -c bioconda \
      python=3.11 pip numpy scipy mafft iqtree
  /opt/recombiscan/bin/pip install --no-deps --no-input -q /wheel/*.whl
  micromamba clean -y -a -q
  # RecombiScan calls IQ-TREE as "iqtree"; link whichever name this build installs
  if [ ! -e /opt/recombiscan/bin/iqtree ]; then
    for n in iqtree3 iqtree2; do [ -e /opt/recombiscan/bin/$n ] && ln -s $n /opt/recombiscan/bin/iqtree && break; done
  fi
  for t in iqtree mafft recombiscan recombiscan-gui; do
    command -v /opt/recombiscan/bin/$t >/dev/null || { echo "missing $t"; exit 1; }
  done
  # RecombiScan looks for iqtree and mafft on PATH, and `wsl -e <binary>` does
  # not set one. Without this wrapper the program starts and reports events
  # with two of the four confirmation checks quietly missing.
  for t in recombiscan recombiscan-gui; do
    printf "#!/bin/bash\nexport PATH=/opt/recombiscan/bin:\$PATH\nexport RECOMBISCAN_TZ=\"\${RECOMBISCAN_TZ:-$ENGINE_TZ}\"\nexec /opt/recombiscan/bin/%s \"\$@\"\n" "$t" > /usr/local/bin/$t
    chmod +x /usr/local/bin/$t
  done
  apt-get purge -y -qq curl bzip2 >/dev/null; apt-get autoremove -y -qq >/dev/null
  # /wheel is a read-only bind mount: it cannot be removed from in here,
  # and docker export leaves it out of the rootfs anyway
  rm -rf /var/lib/apt/lists/* /root/.cache /tmp/*
  printf "[automount]\noptions = \"metadata\"\n[interop]\nappendWindowsPath = false\n" > /etc/wsl.conf
  # fail the build here rather than on the user machine
  /usr/local/bin/recombiscan --version
  /usr/local/bin/recombiscan backends
  /usr/local/bin/recombiscan backends | grep -q "auto would use: iqtree" || {
    echo "the engine would fall back to NJ: IQ-TREE is not being resolved"; exit 1; }
  # the clock: a UTC engine was what put every run hours out
  /usr/local/bin/recombiscan backends | grep -q "clock: $ENGINE_TZ" || {
    echo "the engine clock is not set to $ENGINE_TZ:"
    /usr/local/bin/recombiscan backends | grep clock || true; exit 1; }
'
docker export "$NAME" | gzip -6 > "$OUT"
docker rm "$NAME" >/dev/null
ls -la "$OUT"
