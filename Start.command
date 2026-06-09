#!/bin/bash
# Variant Explorer — double-click launcher
# Opens the web UI at http://localhost:5001

# ── Go to the project folder ──────────────────────────────────────────────────
cd "$(dirname "$0")"

echo ""
echo "  Variant Explorer"
echo "  ─────────────────────────────────"

# ── Install dependencies if missing ──────────────────────────────────────────
if ! python3 -c "import anthropic, flask" 2>/dev/null; then
  echo "  Installing dependencies (one-time)..."
  pip3 install -q anthropic flask
  echo "  Done."
fi

# ── Kill any leftover server on port 5001 ────────────────────────────────────
lsof -ti :5001 | xargs kill -9 2>/dev/null

# ── Start the server in the background ───────────────────────────────────────
echo "  Starting server..."
python3 -m explorer.server &
SERVER_PID=$!

# ── Wait until the server responds (up to 10 sec) ────────────────────────────
for i in {1..20}; do
  if curl -s http://localhost:5001 > /dev/null 2>&1; then
    break
  fi
  sleep 0.5
done

# ── Open the browser ─────────────────────────────────────────────────────────
echo "  Opening http://localhost:5001"
echo "  (Close this window to stop the server)"
echo ""
open http://localhost:5001

# ── Keep terminal open — shows server logs; Ctrl+C or close window to quit ───
wait $SERVER_PID
