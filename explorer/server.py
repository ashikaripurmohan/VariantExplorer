"""Flask server for Variant Explorer MVP (ADR 0008).

Routes:
    GET  /         → serves the interactive UI
    POST /run      → streams pipeline events via Server-Sent Events
    POST /gate     → records approve or reject for a ledger record

Run:
    python3 -m explorer.server
    # or: flask --app explorer.server run
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

# Load .env before importing pipeline (pipeline also loads it, but server
# may import before pipeline does on first request).
_env = ROOT / ".env"
if _env.exists():
    for _line in _env.read_text().splitlines():
        _line = _line.strip()
        if _line and not _line.startswith("#") and "=" in _line:
            _k, _v = _line.split("=", 1)
            os.environ.setdefault(_k.strip(), _v.strip())

from flask import Flask, Response, jsonify, render_template, request

from explorer.pipeline import apply_gate, run_pipeline

app = Flask(__name__, template_folder="templates")


@app.route("/")
def index():
    return render_template("index.html")


@app.route("/run", methods=["POST"])
def run():
    data = request.get_json(force=True, silent=True) or {}
    variant = (data.get("variant") or "").strip()
    if not variant:
        return jsonify({"error": "variant is required"}), 400

    def generate():
        for event in run_pipeline(variant):
            yield f"data: {json.dumps(event)}\n\n"
        yield 'data: {"step":"done","status":"done","payload":{}}\n\n'

    return Response(
        generate(),
        mimetype="text/event-stream",
        headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"},
    )


@app.route("/gate", methods=["POST"])
def gate():
    data = request.get_json(force=True, silent=True) or {}
    ledger_id = (data.get("ledger_id") or "").strip()
    action = (data.get("action") or "").strip().lower()
    reviewer = (data.get("reviewer") or "user").strip()

    if not ledger_id or action not in ("approve", "reject"):
        return jsonify({"error": "ledger_id and action (approve|reject) required"}), 400

    try:
        result = apply_gate(ledger_id, action, reviewer)
        return jsonify(result)
    except Exception as exc:
        return jsonify({"error": str(exc)}), 400


if __name__ == "__main__":
    print("Variant Explorer — local web UI")
    print("Open http://localhost:5000 in your browser")
    app.run(debug=True, host="127.0.0.1", port=5001)
