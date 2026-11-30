#!/usr/bin/env python3
"""
Soybean Genomics Atlas — LD Analysis API
Port 8792
Input:  HapMap + lead SNP + window + r² threshold
Output: r² table + LD heatmap (LDBlockShow) + region SNPs for Post-GWAS
"""
import gzip, json, math, os, shutil, subprocess, tempfile, uuid
from pathlib import Path
from flask import Flask, jsonify, request, send_from_directory
from flask_cors import CORS

app     = Flask(__name__)
CORS(app)

LDBLOCK = Path("/mnt/g/soybean_atlas/LD_Block_Server/bin/LDBlockShow")
SHOWSVG = Path("/mnt/g/soybean_atlas/LD_Block_Server/bin/ShowLDSVG")
RSVG    = Path("/usr/bin/rsvg-convert")
RUNS    = Path("/tmp/ld_runs")
RUNS.mkdir(parents=True, exist_ok=True)

@app.get("/health")
def health():
    return jsonify({"status":"ok",
        "LDBlockShow": LDBLOCK.exists(),
        "rsvg": RSVG.exists()})

# ── Genotype parsing ─────────────────────────────────────────
def parse_gt(gt, ref, alt):
    g = gt.upper().strip()
    if not g or "N" in g or g in ("--",""): return None
    a1=g[0]; a2=g[1] if len(g)>1 else g[0]
    n_alt=sum(1 for x in [a1,a2] if x==alt.upper())
    n_ref=sum(1 for x in [a1,a2] if x==ref.upper())
    return n_alt if n_alt+n_ref==2 else None

def calc_r2(x, y):
    pairs=[(a,b) for a,b in zip(x,y) if a is not None and b is not None]
    n=len(pairs)
    if n<10: return None
    xs=[p[0] for p in pairs]; ys=[p[1] for p in pairs]
    mx=sum(xs)/n; my=sum(ys)/n
    num=sum((a-mx)*(b-my) for a,b in pairs)
    dx=math.sqrt(sum((a-mx)**2 for a in xs))
    dy=math.sqrt(sum((b-my)**2 for b in ys))
    if dx==0 or dy==0: return None
    r=num/(dx*dy)
    return round(r*r,4)

# ── HapMap → VCF conversion ─────────────────────────────────
def hmp_to_vcf(hmp_path, chrom, start, end, out_vcf, chrom_label="GM"):
    samples=[]; variants=[]
    opener=gzip.open if str(hmp_path).endswith(".gz") else open
    with opener(hmp_path,"rt") as f:
        for line in f:
            cols=line.rstrip("\n").split("\t")
            if cols[0]=="rs#":
                samples=cols[11:]; continue
            if cols[2].upper()!=chrom.upper(): continue
            pos=int(cols[3])
            if pos<start or pos>end: continue
            ref=cols[1].split("/")[0]
            alt=cols[1].split("/")[1] if "/" in cols[1] else "."
            variants.append((cols[0],pos,ref,alt,cols[11:]))

    # Extract chr number for VCF contig
    import re
    m=re.search(r"GM0*(\d+)$",chrom,re.IGNORECASE)
    vcf_chrom=f"{chrom_label}{int(m.group(1)):02d}" if m else chrom

    with open(out_vcf,"w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID={vcf_chrom}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        f.write("\t".join(samples)+"\n")
        for snp_id,pos,ref,alt,genos in variants:
            gts=[]
            for g in genos:
                g=g.upper().strip()
                if not g or "N" in g: gts.append("./."); continue
                a1=g[0]; a2=g[1] if len(g)>1 else g[0]
                g1="0" if a1==ref else ("1" if a1==alt else ".")
                g2="0" if a2==ref else ("1" if a2==alt else ".")
                gts.append(f"{g1}/{g2}")
            f.write(f"{vcf_chrom}\t{pos}\t{snp_id}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t")
            f.write("\t".join(gts)+"\n")
    return samples, variants, vcf_chrom

# ── Main analysis endpoint ────────────────────────────────────
@app.post("/analyze")
def analyze():
    hmp_file   = request.files.get("hmp_file")
    lead_snp   = request.form.get("lead_snp","").strip()
    chrom      = request.form.get("chrom","").strip()
    window_kb  = int(request.form.get("window_kb","500"))
    r2_thresh  = float(request.form.get("r2_threshold","0.3"))
    maf        = request.form.get("maf","0.05")
    gwas_file  = request.files.get("gwas_file")
    gwas_p_col = request.form.get("gwas_p_col","3")

    if not hmp_file: return jsonify({"error":"HapMap file required"}),400
    if not lead_snp: return jsonify({"error":"Lead SNP ID required"}),400
    if not chrom:    return jsonify({"error":"Chromosome required"}),400

    run_id  = uuid.uuid4().hex[:12]
    run_dir = RUNS/run_id
    run_dir.mkdir(parents=True)

    try:
        # Save HapMap
        hmp_path = run_dir/"genotype.hmp.txt"
        hmp_file.save(str(hmp_path))

        # Find lead SNP position
        lead_pos=None; lead_ref=None; lead_alt=None
        opener=gzip.open if str(hmp_path).endswith(".gz") else open
        with opener(hmp_path,"rt") as f:
            for line in f:
                cols=line.rstrip("\n").split("\t")
                if cols[0]==lead_snp:
                    lead_pos=int(cols[3])
                    lead_ref=cols[1].split("/")[0]
                    lead_alt=cols[1].split("/")[1] if "/" in cols[1] else "N"
                    break

        if lead_pos is None:
            return jsonify({"error":f"Lead SNP '{lead_snp}' not found in HapMap"}),400

        start=max(1, lead_pos - window_kb*1000)
        end  =lead_pos + window_kb*1000

        # Load all SNPs in region + compute r²
        samples=[]; all_snps=[]; lead_genos=None
        with opener(hmp_path,"rt") as f:
            for line in f:
                cols=line.rstrip("\n").split("\t")
                if cols[0]=="rs#":
                    samples=cols[11:]; continue
                if cols[2].upper()!=chrom.upper(): continue
                pos=int(cols[3])
                if pos<start or pos>end: continue
                ref=cols[1].split("/")[0]
                alt=cols[1].split("/")[1] if "/" in cols[1] else "N"
                gt_vals=[parse_gt(g,ref,alt) for g in cols[11:]]
                all_snps.append((cols[0],pos,ref,alt,gt_vals))
                if cols[0]==lead_snp:
                    lead_genos=gt_vals

        # Calculate r² for all SNPs
        ld_results=[]
        for snp_id,pos,ref,alt,gt_vals in all_snps:
            r2=calc_r2(lead_genos,gt_vals)
            maf_val=None
            called=[g for g in gt_vals if g is not None]
            if called:
                af=sum(called)/(2*len(called))
                maf_val=round(min(af,1-af),4)
            ld_results.append({
                "snp_id":  snp_id,
                "pos":     pos,
                "ref":     ref,
                "alt":     alt,
                "r2":      r2,
                "maf":     maf_val,
                "is_lead": snp_id==lead_snp,
            })

        ld_results.sort(key=lambda x:-(x["r2"] or 0))

        # Region SNPs above threshold
        region_snps=[s["snp_id"] for s in ld_results
                     if (s["r2"] or 0)>=r2_thresh]
        # Always include lead SNP
        if lead_snp not in region_snps:
            region_snps.insert(0,lead_snp)

        # Convert HapMap → VCF for LDBlockShow
        out_vcf=str(run_dir/"region.vcf")
        samples_out,variants_out,vcf_chrom=hmp_to_vcf(
            hmp_path,chrom,start,end,out_vcf)

        # Compress + index VCF
        subprocess.run(["bgzip","-f",out_vcf],check=True)
        subprocess.run(["tabix","-p","vcf",out_vcf+".gz"],check=True)

        # Save GWAS p-values if provided
        gwas_path=None
        if gwas_file:
            gwas_path=run_dir/"gwas.txt"
            gwas_file.save(str(gwas_path))

        # Run LDBlockShow
        prefix=str(run_dir/"ldblock")
        region=f"{vcf_chrom}:{start}:{end}"
        cmd=[str(LDBLOCK)
             ,"-InVCF",out_vcf+".gz"
             ,"-OutPut",prefix
             ,"-Region",region
             ,"-SeleVar","2"
             ,"-MAF",maf
             ,"-Miss","0.25"]
        if gwas_path:
            cmd+=["-InGWAS",str(gwas_path)]

        rc=subprocess.run(cmd,capture_output=True,text=True,timeout=120)

        # Run ShowLDSVG
        final_svg=run_dir/"ldblock_rendered.svg"
        svg_cmd=[str(SHOWSVG)
                ,"-InPreFix",prefix
                ,"-OutPut",str(final_svg)]
        if gwas_path:
            svg_cmd+=["-InGWAS",str(gwas_path)]
        subprocess.run(svg_cmd,capture_output=True,text=True,timeout=60)

        # Use best available SVG
        if not final_svg.exists():
            final_svg=run_dir/"ldblock.svg"

        # Convert to PNG
        png_path=run_dir/"ldblock.png"
        if final_svg.exists():
            subprocess.run([str(RSVG),str(final_svg),"-o",str(png_path)],
                          capture_output=True,timeout=60)

        return jsonify({
            "run_id":       run_id,
            "leadSnp":      lead_snp,
            "leadPos":      lead_pos,
            "chrom":        chrom,
            "vcfChrom":     vcf_chrom,
            "start":        start,
            "end":          end,
            "windowKb":     window_kb,
            "r2Threshold":  r2_thresh,
            "sampleCount":  len(samples),
            "snpCount":     len(all_snps),
            "ldResults":    ld_results,
            "regionSnps":   region_snps,
            "files":{
                "png": f"/files/{run_id}/ldblock.png" if png_path.exists() else None,
                "svg": f"/files/{run_id}/{final_svg.name}" if final_svg.exists() else None,
            }
        })

    except Exception as e:
        shutil.rmtree(run_dir,ignore_errors=True)
        return jsonify({"error":str(e)}),500

@app.get("/files/<run_id>/<filename>")
def get_file(run_id,filename):
    return send_from_directory(RUNS/run_id,filename)

if __name__=="__main__":
    print("LD Analysis API: http://0.0.0.0:8792")
    app.run(host="0.0.0.0",port=8792,debug=False)
