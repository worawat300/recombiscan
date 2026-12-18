#!/bin/bash
# Runs once after the installer has unpacked the conda environment into $PREFIX.
set -u
PY="$PREFIX/bin/python"

# 1) Install RecombiScan itself (offline, from the bundled wheel)
"$PY" -m pip install --no-deps --no-index --no-warn-script-location \
    "$PREFIX"/share/recombiscan/recombiscan-*.whl || exit 1
# find_spec locates the package without importing it, so this step does not
# depend on numpy/scipy being importable yet
PKG="$(cd / && "$PY" -I -c 'import importlib.util, os
spec = importlib.util.find_spec("recombiscan")
print(os.path.dirname(spec.origin) if spec and spec.origin else "")' 2>/dev/null)"
if [ -z "$PKG" ] || [ ! -d "$PKG" ]; then
  echo "post_install: recombiscan did not install into $PREFIX" >&2
  exit 1
fi
ICONS="$PKG/assets/icons"

# 2) Launcher that puts this environment's tools (mafft, iqtree) first on PATH.
#    Without it the icon would find whatever MAFFT or IQ-TREE happens to be on
#    the user's PATH -- or none -- and the confirmation step would quietly drop
#    from four checks to three.
cat > "$PREFIX/bin/recombiscan-launch" <<LAUNCH
#!/bin/bash
export PATH="$PREFIX/bin:\$PATH"
exec "$PREFIX/bin/recombiscan-gui" "\$@"
LAUNCH
chmod +x "$PREFIX/bin/recombiscan-launch"

# 3) Shortcuts (never fail the install because of a shortcut)
HOME_DIR="${HOME:-}"
case "$HOME_DIR" in ""|/var/root|/root) HOME_DIR="$(dirname "$PREFIX")";; esac

if [ "$(uname)" = "Darwin" ]; then
  APP="$HOME_DIR/Applications/RecombiScan.app"
  mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources" 2>/dev/null || exit 0
  printf '#!/bin/bash\nexec "%s" "$@"\n' "$PREFIX/bin/recombiscan-launch" \
      > "$APP/Contents/MacOS/RecombiScan"
  chmod +x "$APP/Contents/MacOS/RecombiScan"
  cp "$ICONS/recombiscan.icns" "$APP/Contents/Resources/AppIcon.icns" 2>/dev/null || true
  cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>RecombiScan</string>
  <key>CFBundleDisplayName</key><string>RecombiScan</string>
  <key>CFBundleIdentifier</key><string>io.github.recombiscan.app</string>
  <key>CFBundleExecutable</key><string>RecombiScan</string>
  <key>CFBundleIconFile</key><string>AppIcon</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>LSBackgroundOnly</key><false/>
  <key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
  touch "$APP"   # make Finder pick up the icon
else
  DESK="$HOME_DIR/.local/share/applications"
  mkdir -p "$DESK" 2>/dev/null || exit 0
  ICON_LINE="Icon=$ICONS/recombiscan-256.png"
  [ -f "$ICONS/recombiscan-256.png" ] || ICON_LINE="# icon file missing"
  cat > "$DESK/recombiscan.desktop" <<DESKTOP
[Desktop Entry]
Type=Application
Name=RecombiScan
Comment=Detect genetic recombination in viral sequences
Exec="$PREFIX/bin/recombiscan-launch"
$ICON_LINE
Terminal=false
Categories=Science;Biology;
DESKTOP
fi
exit 0
