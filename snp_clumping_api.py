#!/usr/bin/env python3
"""
Soybean Genomics Atlas — SNP Clumping API  port 8793
Input:  HapMap + GWAS results CSV + thresholds
Output: Independent lead SNPs after clumping
Pipeline: GWAS hits → sort by p-value → remove SNPs in LD → independent hits
"""
import csv, gzip, math, os, shutil, uuid
from pathlib import Path
from flask import Flask, jsonify, request
from flask_cors import CORS

app  = Flask(__name__)
CORS(app)
RUNS = Path("/tmp/clump_runs")
RUNS.mkdir(parents=True, exist_ok=True)

@app.get("/health")
def health():
    return jsonify({"status":"ok"})

# ── Genotype parsing ─────────────────────────────────────────
def parse_gt(gt, ref, alt):
    g=gt.upper().strip()
    if not g or "N" in g: return None
    a1=g[0]; a2=g[1] if len(g)>1 else g[0]
    n_alt=sum(1 for x in [a1,a2] if x==alt.upper())
    n_ref=sum(1 for x in [a1,a2] if x==ref.upper())
    return n_alt if n_alt+n_ref==2 else None

def calc_r2(x,y):
    pairs=[(a,b) for a,b in zip(x,y) if a is not None and b is not None]
    n=len(pairs)
    if n<10: return None
    xs=[p[0] for p in pairs]; ys=[p[1] for p in pairs]
    mx=sum(xs)/n; my=sum(ys)/n
    num=sum((a-mx)*(b-my) for a,b in pairs)
    dx=math.sqrt(sum((a-mx)**2 for a in xs))
    dy=math.sqrt(sum((b-my)**2 for b in ys))
    if dx==0 or dy==0: return None
    return round((num/(dx*dy))**2,4)

# ── Load GWAS hits ───────────────────────────────────────────
def load_gwas_hits(gwas_file, p_threshold):
    hits = {}
    content = gwas_file.read().decode("utf-8","replace")
    lines = content.strip().split("\n")
    reader = csv.reader(lines)
    hdr = None
    for row in reader:
        if not row: continue
        clean = [c.strip().strip('"') for c in row]
        if hdr is None:
            hdr = [h.upper() for h in clean]
            continue
        try:
            # Find columns flexibly
            snp_i   = next((i for i,h in enumerate(hdr) if h in ("SNP","RS","MARKER","ID")),0)
            chr_i   = next((i for i,h in enumerate(hdr) if h in ("CHROM","CHR","CHROMOSOME")),1)
            pos_i   = next((i for i,h in enumerate(hdr) if h in ("POS","POSITION","BP")),2)
            p_i     = next((i for i,h in enumerate(hdr) if "P" in h and ("VAL" in h or h in ("P","PVALUE","P_VALUE"))),len(hdr)-1)
            snp  = clean[snp_i]
            chrom= clean[chr_i]
            pos  = int(clean[pos_i])
            pval = float(clean[p_i])
        except: continue
        if pval <= p_threshold:
            if snp not in hits or pval < hits[snp][2]:
                hits[snp] = (chrom, pos, pval)
    return hits

# ── Load HapMap genotypes for hit SNPs ───────────────────────
def load_hmp_genos(hmp_file, snp_ids, window_kb=1000):
    snp_set = set(snp_ids)
    hit_positions = {}
    opener = gzip.open if str(hmp_file.name).endswith(".gz") else open
    genos = {}
    samples = []
    hmp_file.seek(0)
    with opener(hmp_file.name,"rt") as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0]=="rs#":
                samples = cols[11:]
                continue
            if cols[0] in snp_set:
                ref=cols[1].split("/")[0]
                alt=cols[1].split("/")[1] if "/" in cols[1] else "N"
                gt_vals=[parse_gt(g,ref,alt) for g in cols[11:]]
                genos[cols[0]]={
                    "chrom":cols[2],"pos":int(cols[3]),
                    "ref":ref,"alt":alt,"gts":gt_vals
                }
    return genos, samples

# ── Clumping algorithm ───────────────────────────────────────
def clump(hits, genos, r2_threshold=0.1, window_kb=1000):
    """
    Standard PLINK-style clumping:
    1. Sort all hits by p-value
    2. Take the top hit as an independent signal
    3. Remove all SNPs within window_kb that have r²>threshold with it
    4. Repeat with next remaining hit
    """
    # Sort hits by p-value
    sorted_hits = sorted(hits.items(), key=lambda x:x[1][2])
    
    remaining = {snp: data for snp,data in sorted_hits}
    independent = []
    clumped_into = {}  # snp → lead snp it was clumped into
    
    while remaining:
        # Take best remaining hit
        lead_snp = next(iter(remaining))
        lead_data = remaining.pop(lead_snp)
        lead_chrom, lead_pos, lead_pval = lead_data
        
        clump_members = []
        to_remove = []
        
        # Check all remaining SNPs
        for snp, (chrom, pos, pval) in list(remaining.items()):
            # Must be same chromosome
            if chrom != lead_chrom:
                continue
            # Must be within window
            if abs(pos - lead_pos) > window_kb * 1000:
                continue
            # Calculate r²
            if lead_snp in genos and snp in genos:
                r2 = calc_r2(genos[lead_snp]["gts"], genos[snp]["gts"])
                if r2 is not None and r2 >= r2_threshold:
                    clump_members.append({
                        "snp_id": snp,
                        "chrom": chrom,
                        "pos": pos,
                        "pval": pval,
                        "r2_with_lead": r2
                    })
                    clumped_into[snp] = lead_snp
                    to_remove.append(snp)
            else:
                # No genotype data — remove if within window
                if abs(pos - lead_pos) <= window_kb * 1000:
                    to_remove.append(snp)

        for snp in to_remove:
            remaining.pop(snp, None)

        independent.append({
            "snp_id":      lead_snp,
            "chrom":       lead_chrom,
            "pos":         lead_pos,
            "pval":        lead_pval,
            "clump_size":  len(clump_members) + 1,
            "clump_members": clump_members,
            "maf":         _maf(genos.get(lead_snp,{}).get("gts",[])),
            "ref":         genos.get(lead_snp,{}).get("ref",""),
            "alt":         genos.get(lead_snp,{}).get("alt",""),
        })

    return independent

def _maf(gts):
    called=[g for g in gts if g is not None]
    if not called: return None
    af=sum(called)/(2*len(called))
    return round(min(af,1-af),4)

# ── Main endpoint ─────────────────────────────────────────────
@app.post("/clump")
def clump_endpoint():
    hmp_file   = request.files.get("hmp_file")
    gwas_file  = request.files.get("gwas_file")
    p_thresh   = float(request.form.get("p_threshold","1e-4"))
    r2_thresh  = float(request.form.get("r2_threshold","0.1"))
    window_kb  = int(request.form.get("window_kb","1000"))

    if not hmp_file:  return jsonify({"error":"HapMap file required"}),400
    if not gwas_file: return jsonify({"error":"GWAS results CSV required"}),400

    try:
        # Save HapMap to temp file first
        import tempfile, shutil
        run_dir = RUNS / uuid.uuid4().hex[:8]
        run_dir.mkdir(parents=True)
        hmp_path = run_dir / "genotype.hmp.txt"
        hmp_file.save(str(hmp_path))

        # Reload as file object for processing
        class FileObj:
            def __init__(self, path):
                self.name = str(path)
                self._f = open(path, "rb")
            def seek(self, n): self._f.seek(n)
            def read(self): return self._f.read()

        hmp_obj = FileObj(hmp_path)

        # Load GWAS hits
        hits = load_gwas_hits(gwas_file, p_thresh)
        if not hits:
            return jsonify({
                "error": f"No SNPs found with p ≤ {p_thresh}. "
                         f"Try a less stringent threshold."
            }), 400

        # Load genotypes for hit SNPs
        genos, samples = load_hmp_genos(hmp_obj, list(hits.keys()), window_kb)

        # Run clumping
        independent = clump(hits, genos, r2_thresh, window_kb)

        # Chromosome summary
        from collections import Counter
        chrom_counts = Counter(s["chrom"] for s in independent)

        try:
            shutil.rmtree(run_dir, ignore_errors=True)
        except: pass

        return jsonify({
            "totalHits":       len(hits),
            "independentHits": len(independent),
            "sampleCount":     len(samples),
            "pThreshold":      p_thresh,
            "r2Threshold":     r2_thresh,
            "windowKb":        window_kb,
            "independentSNPs": independent,
            "chromosomeSummary": dict(chrom_counts),
        })

    except Exception as e:
        return jsonify({"error": str(e)}), 500

if __name__=="__main__":
    print("SNP Clumping API: http://0.0.0.0:8793")
    app.run(host="0.0.0.0", port=8793, debug=False)
