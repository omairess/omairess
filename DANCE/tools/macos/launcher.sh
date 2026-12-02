#!/bin/bash
# ==============================================================================
# DANCE.app/Contents/MacOS/DANCE -- starts DANCE on this Mac
#
# Finds R, then runs Contents/Resources/launch.R, which checks the packages
# (installing only with the user's consent), starts the app on a free local
# port and opens it in the default browser. A second launch while DANCE is
# running opens the running copy instead of starting another. Messages go to
# ~/Library/Logs/DANCE.log.
# ==============================================================================
HERE="$(cd "$(dirname "$0")/.." && pwd)"            # .../DANCE.app/Contents
RES="$HERE/Resources"
SUPPORT="$HOME/Library/Application Support/DANCE"
LOG="$HOME/Library/Logs/DANCE.log"
mkdir -p "$SUPPORT" "$(dirname "$LOG")" 2>/dev/null

say() {                                               # a dialog on macOS, the console elsewhere
  if command -v osascript >/dev/null 2>&1; then
    osascript -e "display dialog \"$1\" with title \"DANCE\" buttons {\"OK\"} default button \"OK\" with icon caution" >/dev/null 2>&1
  else
    echo "DANCE: $1" >&2
  fi
}

# ---- the browser for DANCE's own window ---------------------------------------
# Chromium-based browsers have an "app" mode: a window with no tabs and no
# address bar. The first one found is used (launch.R); without one, DANCE
# opens in the default browser.
APP_BROWSER="${DANCE_APP_BROWSER:-}"
if [ -z "$APP_BROWSER" ]; then
  for b in "Google Chrome.app/Contents/MacOS/Google Chrome" \
           "Microsoft Edge.app/Contents/MacOS/Microsoft Edge" \
           "Brave Browser.app/Contents/MacOS/Brave Browser" \
           "Chromium.app/Contents/MacOS/Chromium" \
           "Vivaldi.app/Contents/MacOS/Vivaldi"; do
    for root in /Applications "$HOME/Applications"; do
      if [ -x "$root/$b" ]; then APP_BROWSER="$root/$b"; break 2; fi
    done
  done
fi
[ -f "$SUPPORT/use-default-browser" ] && APP_BROWSER=""
export DANCE_APP_BROWSER="$APP_BROWSER"

# ---- already running? bring up its window -----------------------------------------
if [ -f "$SUPPORT/running" ]; then
  read -r PID PORT < "$SUPPORT/running"
  if [ -n "$PID" ] && kill -0 "$PID" 2>/dev/null; then
    URL="http://127.0.0.1:$PORT"
    if [ -n "$APP_BROWSER" ] && [ "$(uname)" = "Darwin" ]; then
      open -n -a "$(dirname "$(dirname "$(dirname "$APP_BROWSER")")")" --args --app="$URL" --user-data-dir="$SUPPORT/window"
    elif [ "$(uname)" = "Darwin" ]; then open "$URL"
    else echo "DANCE is running at $URL"; fi
    exit 0
  fi
  rm -f "$SUPPORT/running"
fi

# ---- R ----------------------------------------------------------------------
# An app started from the Finder does not see the shell's PATH, so the usual
# places are looked at first.
RSCRIPT=""
for c in "$DANCE_RSCRIPT" \
         /Library/Frameworks/R.framework/Resources/bin/Rscript \
         /opt/homebrew/bin/Rscript /usr/local/bin/Rscript \
         "$(command -v Rscript 2>/dev/null)"; do
  if [ -n "$c" ] && [ -x "$c" ]; then RSCRIPT="$c"; break; fi
done
if [ -z "$RSCRIPT" ]; then
  if command -v osascript >/dev/null 2>&1; then
    ANS=$(osascript -e 'display dialog "DANCE needs R, which is not installed on this Mac.\n\nInstall R from CRAN (the .pkg for your Mac: Apple silicon or Intel), then open DANCE again." with title "DANCE" buttons {"Cancel", "Open the R download page"} default button 2 with icon caution' 2>/dev/null)
    case "$ANS" in *"Open the R download page"*) open "https://cloud.r-project.org/bin/macosx/";; esac
  else
    echo "DANCE needs R (Rscript) on the PATH." >&2
  fi
  exit 1
fi

# ---- run --------------------------------------------------------------------
{
  echo "=== DANCE started $(date) with $RSCRIPT ==="
} >> "$LOG"
"$RSCRIPT" --vanilla "$RES/launch.R" "$RES/app" "$SUPPORT" >> "$LOG" 2>&1 &
RPID=$!
# R does every calculation. DANCE.app has no window of its own (it runs in the
# background), and macOS's App Nap slows such apps down -- timers, CPU and disk
# -- which made the app very slow. Info.plist opts out (NSAppSleepDisabled);
# caffeinate also marks R as busy for as long as it runs.
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w "$RPID" >/dev/null 2>&1 & fi
# stopped from outside (logout, Activity Monitor): stop R and close the window too
cleanup() {
  kill "$RPID" 2>/dev/null
  if [ -f "$SUPPORT/window.pid" ]; then kill "$(cat "$SUPPORT/window.pid")" 2>/dev/null; fi
  pkill -f "[u]ser-data-dir=$SUPPORT/window" 2>/dev/null   # every process of DANCE's window
  rm -f "$SUPPORT/running" "$SUPPORT/window.pid"
  exit 0
}
trap cleanup TERM INT HUP
wait "$RPID"
STATUS=$?
rm -f "$SUPPORT/running"
if [ "$STATUS" -ne 0 ]; then
  say "DANCE stopped with an error. Details are in ~/Library/Logs/DANCE.log."
fi
exit "$STATUS"
