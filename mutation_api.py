#!/usr/bin/env python3
"""
Soybean Genomics Atlas — Mutation Analysis API
Port 8790
Accepts HapMap .hmp.txt + region → runs gbs_hapmap_analysis.py
"""
import json, os, subprocess, sys, tempfile, uuid
from pathlib import Path
from flask import Flask, jsonify, request
from flask_cors import CORS

app = Flask(__name__)
CORS(app)

ANALYSIS_SCRIPT = Path("/mnt/g/soybean_atlas/WEBSITE/Soybean-Genomics-Atlas/gbs-backend/gbs_hapmap_analysis.py")
RUNS_DIR = Path(os.environ.get("RUNS_DIR", "/tmp/mutation_runs"))
RUNS_DIR.mkdir(parents=True, exist_ok=True)

@app.get("/health")
def health():
    return jsonify({"status":"ok","script":ANALYSIS_SCRIPT.exists()})

@app.post("/analyze")
def analyze():
    hmp_file = request.files.get("hmp_file")
    chrom    = request.form.get("chrom","").strip()
    start    = request.form.get("start","").strip()
    end      = request.form.get("end","").strip()
    gene     = request.form.get("gene","").strip()

    if not hmp_file:
        return jsonify({"error":"HapMap file required."}), 400
    if not chrom:
        return jsonify({"error":"Chromosome required."}), 400
    if not start or not end:
        return jsonify({"error":"Start and end positions required."}), 400

    try:
        start_i = int(start)
        end_i   = int(end)
    except ValueError:
        return jsonify({"error":"Start and end must be integers."}), 400

    if start_i < 1:
        return jsonify({"error":"Start must be >= 1."}), 400
    if end_i < start_i:
        return jsonify({"error":"End must be >= start."}), 400
    if (end_i - start_i) > 50_000_000:
        return jsonify({"error":"Region exceeds 50 Mbp limit."}), 400

    # Save uploaded HapMap to temp file
    run_id  = uuid.uuid4().hex[:12]
    run_dir = RUNS_DIR / run_id
    run_dir.mkdir()
    hmp_path = run_dir / (hmp_file.filename or "genotype.hmp.txt")
    hmp_file.save(str(hmp_path))

    try:
        cmd = [
            "python3", str(ANALYSIS_SCRIPT),
            "--hmp",   str(hmp_path),
            "--chrom", chrom,
            "--start", str(start_i),
            "--end",   str(end_i),
            "--gene",  gene,
        ]
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=300
        )

        if result.returncode != 0:
            err = result.stderr.strip() or "Analysis failed."
            return jsonify({"error": err}), 500

        # Find JSON in stdout (after stderr log lines)
        stdout = result.stdout
        json_start = stdout.find("{")
        if json_start < 0:
            return jsonify({"error":"No JSON output from analysis."}), 500

        data = json.loads(stdout[json_start:])
        return jsonify(data)

    except subprocess.TimeoutExpired:
        return jsonify({"error":"Analysis timed out (5 min limit)."}), 504
    except Exception as e:
        return jsonify({"error": str(e)}), 500
    finally:
        # Clean up temp files
        try:
            import shutil
            shutil.rmtree(run_dir, ignore_errors=True)
        except Exception:
            pass

if __name__ == "__main__":
    port = int(os.environ.get("PORT", "8790"))
    print(f"Mutation Analysis API: http://0.0.0.0:{port}")
    app.run(host="0.0.0.0", port=port, debug=False)
