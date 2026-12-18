#!/bin/bash
# ==============================================================================
# tools/macos/build_app.sh -- build DANCE.app (and, on a Mac, DANCE.dmg)
#
#   bash tools/macos/build_app.sh [output directory]      (default: dist/)
#
# Runs on macOS or Linux. The app bundle is a standard macOS application
# folder: Contents/Info.plist, the launcher in Contents/MacOS/DANCE, the icon,
# and DANCE itself (app.R, server/, ui/, www/) in Contents/Resources/app.
# It uses the R installed on the Mac (CRAN's R, or Homebrew's); see the README,
# "macOS app". Output: DANCE.app, DANCE-macOS.zip and, where hdiutil exists
# (macOS), DANCE.dmg.
# ==============================================================================
set -euo pipefail
SRC="$(cd "$(dirname "$0")/../.." && pwd)"           # the DANCE directory
OUT="${1:-$SRC/dist}"
VERSION="$(cd "$SRC" && git log -1 --format=%cd --date=format:%Y.%m.%d 2>/dev/null || date +%Y.%m.%d)"
BUILD="$(cd "$SRC" && git rev-parse --short HEAD 2>/dev/null || echo local)"

APP="$OUT/DANCE.app"
rm -rf "$APP"; mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources/app"

cp "$SRC/tools/macos/launcher.sh" "$APP/Contents/MacOS/DANCE"
chmod 755 "$APP/Contents/MacOS/DANCE"
cp "$SRC/tools/macos/launch.R" "$APP/Contents/Resources/launch.R"
cp "$SRC/tools/macos/DANCE.icns" "$APP/Contents/Resources/DANCE.icns"
for f in app.R server ui www README.md CALCULATIONS_LOG.md; do
  cp -R "$SRC/$f" "$APP/Contents/Resources/app/"
done

cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>CFBundleName</key><string>DANCE</string>
  <key>CFBundleDisplayName</key><string>DANCE</string>
  <key>CFBundleIdentifier</key><string>org.dance.app</string>
  <key>CFBundleExecutable</key><string>DANCE</string>
  <key>CFBundleIconFile</key><string>DANCE</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleShortVersionString</key><string>$VERSION</string>
  <key>CFBundleVersion</key><string>$BUILD</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>NSHighResolutionCapable</key><true/>
  <!-- A background app: no Dock icon. The launcher is a script, which never
       checks in with the Dock the way a compiled app does, so a Dock icon
       would bounce for as long as DANCE runs. DANCE itself is in the browser;
       closing its tab stops it. -->
  <key>LSUIElement</key><true/>
  <!-- ... and a background app is what App Nap throttles: R would be slowed
       down whenever DANCE has no window of its own in front, which is always. -->
  <key>NSAppSleepDisabled</key><true/>
  <key>LSApplicationCategoryType</key><string>public.app-category.education</string>
  <key>NSHumanReadableCopyright</key><string>DANCE: Direct Analysis of multivariate Nonlinear and Circadian Effects in R</string>
</dict>
</plist>
PLIST
printf 'APPL????' > "$APP/Contents/PkgInfo"
# This build's own stamp. A DANCE left running from another build (an older
# version still in the background) is stopped by the launcher, never reused:
# reusing it showed the old version and lost the window when it stopped.
echo "$BUILD-$(date +%Y%m%d%H%M%S)" > "$APP/Contents/Resources/BUILD"

# zip with the permissions kept (the launcher must stay executable)
( cd "$OUT" && rm -f DANCE-macOS.zip &&
  if command -v ditto >/dev/null 2>&1; then ditto -c -k --keepParent DANCE.app DANCE-macOS.zip
  else zip -qry DANCE-macOS.zip DANCE.app; fi )

# a disk image, on a Mac
if command -v hdiutil >/dev/null 2>&1; then
  STAGE="$(mktemp -d)"; cp -R "$APP" "$STAGE/"; ln -s /Applications "$STAGE/Applications"
  rm -f "$OUT/DANCE.dmg"
  hdiutil create -volname DANCE -srcfolder "$STAGE" -ov -format UDZO "$OUT/DANCE.dmg" >/dev/null
  rm -rf "$STAGE"
fi
echo "Built $APP (version $VERSION, $BUILD)"; ls -1 "$OUT"
