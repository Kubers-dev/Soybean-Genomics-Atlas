#!/usr/bin/env python3
"""Post-GWAS Allele-Phenotype API — port 8791"""
import json, os, shutil, subprocess, tempfile, uuid
from pathlib import Path
from flask import Flask, jsonify, request
from flask_cors import CORS

app = Flask(__name__)
CORS(app)

SCRIPT = Path("/home/taherilab/postgwas_analysis.py")

@app.get("/health")
def health():
    return jsonify({"status":"ok","script":SCRIPT.exists()})

@app.post("/analyze")
def analyze():
    hmp_file = request.files.get("hmp_file")
    phe_file = request.files.get("phenotype_file")
    lead_snp    = request.form.get("lead_snp","").strip()
    region_snps = request.form.get("region_snps","").strip()

    if not hmp_file:
        return jsonify({"error":"HapMap file required"}), 400
    if not phe_file:
        return jsonify({"error":"Phenotype file required"}), 400
    if not lead_snp:
        return jsonify({"error":"Lead SNP ID required"}), 400

    # Support multiple lead SNPs — analyze each separately
    lead_snps = [s.strip() for s in lead_snp.split(",") if s.strip()]

    run_dir = Path(tempfile.mkdtemp())
    try:
        hmp_path = run_dir / "genotype.hmp.txt"
        phe_path = run_dir / "phenotype.xlsx"
        hmp_file.save(str(hmp_path))
        phe_file.save(str(phe_path))

        # Single SNP — return standard result
        if len(lead_snps) == 1:
            cmd = [
                "python3", str(SCRIPT),
                "--hmp",       str(hmp_path),
                "--phenotype", str(phe_path),
                "--lead_snp",  lead_snps[0],
            ]
            if region_snps:
                cmd += ["--region_snps", region_snps]

            result = subprocess.run(
                cmd, capture_output=True, text=True, timeout=300)

            if result.returncode != 0:
                return jsonify({"error": result.stderr.strip() or "Analysis failed"}), 500

            stdout = result.stdout
            js = stdout.find("{")
            if js < 0:
                return jsonify({"error":"No output from analysis"}), 500
            data = json.loads(stdout[js:])
            data["multiSnp"] = False
            return jsonify(data)

        # Multiple SNPs — run each and return combined
        all_results = []
        for snp in lead_snps:
            cmd = [
                "python3", str(SCRIPT),
                "--hmp",       str(hmp_path),
                "--phenotype", str(phe_path),
                "--lead_snp",  snp,
            ]
            if region_snps:
                cmd += ["--region_snps", region_snps]

            result = subprocess.run(
                cmd, capture_output=True, text=True, timeout=300)

            if result.returncode != 0:
                all_results.append({"snp_id": snp,
                    "error": result.stderr.strip()})
                continue

            stdout = result.stdout
            js = stdout.find("{")
            if js >= 0:
                d = json.loads(stdout[js:])
                all_results.append(d)

        return jsonify({
            "multiSnp":   True,
            "leadSnps":   lead_snps,
            "results":    all_results,
            "traits":     all_results[0].get("traits",[]) if all_results else [],
            "sampleCount": all_results[0].get("sampleCount",0) if all_results else 0,
        })

    except subprocess.TimeoutExpired:
        return jsonify({"error":"Timeout (5 min limit)"}), 504
    except Exception as e:
        return jsonify({"error":str(e)}), 500
    finally:
        shutil.rmtree(run_dir, ignore_errors=True)

if __name__ == "__main__":
    print("Post-GWAS API: http://0.0.0.0:8791")
    app.run(host="0.0.0.0", port=8791, debug=False)
