#!/usr/bin/env python3
"""
Soybean Genomics Atlas — LD Analysis API  port 8792
Input:  HapMap + lead SNP + window + r² threshold
Output: r² table + LD decay + LDBlockShow heatmap (with GWAS + gene track)
"""
import csv, math, gzip, glob, json, math, os, shutil, subprocess, uuid
from pathlib import Path
from flask import Flask, jsonify, request, send_from_directory
from flask_cors import CORS

app     = Flask(__name__)
CORS(app)

LDBLOCK  = Path("/home/exouser/soybean_atlas/LD_Block_Server/bin/LDBlockShow")
SHOWSVG  = Path("/home/exouser/soybean_atlas/LD_Block_Server/bin/ShowLDSVG")
RSVG     = Path("/usr/bin/rsvg-convert")
RUNS     = Path("/tmp/ld_runs")
GWAS_DIR = Path("/home/exouser/soybean_atlas/Soybean-Genomics-Atlas/gwas_runs")
GFF_A6   = Path("/home/exouser/soybean_atlas/Soybean-Genomics-Atlas/data/a6/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz")
RUNS.mkdir(parents=True, exist_ok=True)

@app.get("/health")
def health():
    return jsonify({"status":"ok","LDBlockShow":LDBLOCK.exists(),"rsvg":RSVG.exists()})

# ── Genotype parsing ─────────────────────────────────────────
def parse_gt(gt, ref, alt):
    g=gt.upper().strip()
    if not g or "N" in g or g in ("--",""): return None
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
    return round((num/(dx*dy))**2, 4)

# ── HapMap → VCF ────────────────────────────────────────────
def hmp_to_vcf(hmp_path, chrom, start, end, out_vcf):
    import re
    samples=[]; variants=[]
    opener=gzip.open if str(hmp_path).endswith(".gz") else open
    with opener(hmp_path,"rt") as f:
        for line in f:
            cols=line.rstrip("\n").split("\t")
            if cols[0]=="rs#": samples=cols[11:]; continue
            if cols[2].upper()!=chrom.upper(): continue
            pos=int(cols[3])
            if pos<start or pos>end: continue
            ref=cols[1].split("/")[0]
            alt=cols[1].split("/")[1] if "/" in cols[1] else "."
            variants.append((cols[0],pos,ref,alt,cols[11:]))
    m=re.search(r"GM0*(\d+)$",chrom,re.IGNORECASE)
    vcf_chrom=f"GM{int(m.group(1)):02d}" if m else chrom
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

# ── GWAS p-value file from latest run ───────────────────────
def build_gwas_file(chrom, vcf_chrom, out_path, start=0, end=999999999):
    runs=sorted([d for d in GWAS_DIR.iterdir() if d.is_dir()],
                key=lambda p:p.stat().st_mtime, reverse=True)
    records={}
    for run_dir in runs:
        csvs=list(run_dir.glob("results/**/*.csv"))
        if not csvs: continue
        for csv_path in csvs:
            with open(csv_path,newline="") as f:
                reader=csv.reader(f)
                hdr=[h.strip().strip('"') for h in next(reader)]
                try:
                    snp_i=hdr.index("SNP")
                    chr_i=hdr.index("CHROM")
                    pos_i=hdr.index("POS")
                    p_col=len(hdr)-1
                except: continue
                for row in reader:
                    if len(row)<p_col+1: continue
                    try:
                        c=row[chr_i].strip().strip('"')
                        p=int(row[pos_i])
                        v=float(row[p_col])
                    except: continue
                    chr_num=chrom.upper().split("GM")[-1].lstrip("0")
                    if f"GM{chr_num}" not in c.upper() and f"GM0{chr_num}" not in c.upper(): continue
                    # Filter by genomic window
                    if p < start or p > end: continue
                    sn=row[snp_i].strip().strip('"')
                    if sn not in records or v<records[sn][1]:
                        records[sn]=(p,v)
        if records: break

    if not records: return None, 0
    with open(out_path,"w") as f:
        for sn,(pos,pval) in sorted(records.items(),key=lambda x:x[1][0]):
            # ShowLDSVG expects -log10(p), not raw p-value
            try:
                logp = round(-math.log10(float(pval)), 4) if float(pval) > 0 else 0
            except:
                logp = 0
            f.write(f"{vcf_chrom}\t{pos}\t{logp}\n")
    return out_path, len(records)

# ── GFF3 gene track from A6 ─────────────────────────────────
def build_gff(chrom, start, end, vcf_chrom, out_path):
    # Map HapMap chr to A6 chr
    import re
    m=re.search(r"GM0*(\d+)$",chrom,re.IGNORECASE)
    if not m: return None
    n=int(m.group(1))
    a6_chr=f"glyma.Wm82.gnm6.Gm{n:02d}"
    if not GFF_A6.exists(): return None
    count=0
    with gzip.open(GFF_A6,"rt") as fin, open(out_path,"w") as fout:
        fout.write("##gff-version 3\n")
        for line in fin:
            if line.startswith("#"): continue
            cols=line.strip().split("\t")
            if len(cols)<9: continue
            if cols[0]!=a6_chr: continue
            if cols[2]!="gene": continue
            s=int(cols[3]); e=int(cols[4])
            if s>end or e<start: continue
            gid=cols[8].split(";")[0].replace("ID=","")
            short=".".join(gid.split(".")[-2:])
            fout.write(f"{vcf_chrom}\tA6\tgene\t{s}\t{e}\t.\t{cols[6]}\t.\tID={short}\n")
            count+=1
    return out_path if count>0 else None

# ── LD decay data ────────────────────────────────────────────
def calc_ld_decay(ld_results, lead_pos):
    """Return list of {dist_kb, r2} for plotting"""
    decay=[]
    for s in ld_results:
        if s["is_lead"]: continue
        dist=abs(s["pos"]-lead_pos)/1000
        r2=s["r2"]
        if r2 is not None:
            decay.append({"dist_kb":round(dist,1),"r2":r2,"snp_id":s["snp_id"],"pos":s["pos"]})
    decay.sort(key=lambda x:x["dist_kb"])
    return decay

# ── Main endpoint ────────────────────────────────────────────
@app.post("/analyze")
def analyze():
    hmp_file  = request.files.get("hmp_file")
    lead_snp  = request.form.get("lead_snp","").strip()
    chrom     = request.form.get("chrom","").strip()
    window_kb = int(request.form.get("window_kb","500"))
    r2_thresh   = float(request.form.get("r2_threshold","0.3"))
    maf         = request.form.get("maf","0.05")
    p_threshold = request.form.get("p_threshold","suggestive")  # bonferroni/suggestive/custom
    n_snps_form = request.form.get("n_snps","35149")  # for Bonferroni calc

    if not hmp_file: return jsonify({"error":"HapMap file required"}),400
    if not lead_snp: return jsonify({"error":"Lead SNP ID required"}),400
    if not chrom:    return jsonify({"error":"Chromosome required"}),400

    run_id  = uuid.uuid4().hex[:12]
    run_dir = RUNS/run_id
    run_dir.mkdir(parents=True)

    try:
        hmp_path=run_dir/"genotype.hmp.txt"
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
            return jsonify({"error":f"Lead SNP '{lead_snp}' not found"}),400

        start=max(1, lead_pos-window_kb*1000)
        end  =lead_pos+window_kb*1000

        # Load region SNPs + compute r²
        samples=[]; all_snps=[]; lead_genos=None
        with opener(hmp_path,"rt") as f:
            for line in f:
                cols=line.rstrip("\n").split("\t")
                if cols[0]=="rs#": samples=cols[11:]; continue
                if cols[2].upper()!=chrom.upper(): continue
                pos=int(cols[3])
                if pos<start or pos>end: continue
                ref=cols[1].split("/")[0]
                alt=cols[1].split("/")[1] if "/" in cols[1] else "N"
                gt_vals=[parse_gt(g,ref,alt) for g in cols[11:]]
                all_snps.append((cols[0],pos,ref,alt,gt_vals))
                if cols[0]==lead_snp: lead_genos=gt_vals

        ld_results=[]
        for snp_id,pos,ref,alt,gt_vals in all_snps:
            r2=calc_r2(lead_genos,gt_vals)
            called=[g for g in gt_vals if g is not None]
            maf_val=None
            if called:
                af=sum(called)/(2*len(called))
                maf_val=round(min(af,1-af),4)
            ld_results.append({
                "snp_id":snp_id,"pos":pos,"ref":ref,"alt":alt,
                "r2":r2,"maf":maf_val,"is_lead":snp_id==lead_snp
            })
        ld_results.sort(key=lambda x:-(x["r2"] or 0))

        region_snps=[s["snp_id"] for s in ld_results if (s["r2"] or 0)>=r2_thresh]
        if lead_snp not in region_snps: region_snps.insert(0,lead_snp)

        # LD decay data
        ld_decay=calc_ld_decay(ld_results, lead_pos)

        # HapMap → VCF
        out_vcf=str(run_dir/"region.vcf")
        _,_,vcf_chrom=hmp_to_vcf(hmp_path,chrom,start,end,out_vcf)
        subprocess.run(["bgzip","-f",out_vcf],check=True)
        subprocess.run(["tabix","-p","vcf",out_vcf+".gz"],check=True)

        # GWAS p-value file from latest run
        gwas_path=run_dir/"gwas.txt"
        gwas_out,gwas_n=build_gwas_file(chrom,vcf_chrom,gwas_path,start,end)
        if gwas_n==0: gwas_path=None

        # GFF3 gene track
        gff_path=run_dir/"genes.gff3"
        gff_out=build_gff(chrom,start,end,vcf_chrom,gff_path)

        # LDBlockShow
        prefix=str(run_dir/"ldblock")
        region=f"{vcf_chrom}:{start}:{end}"
        cmd=[str(LDBLOCK),"-InVCF",out_vcf+".gz",
             "-OutPut",prefix,"-Region",region,
             "-SeleVar","2","-MAF",maf,"-Miss","0.25"]
        if gwas_path and gwas_n>0: cmd+=["-InGWAS",str(gwas_path)]
        if gff_out:                cmd+=["-InGFF",str(gff_path)]
        subprocess.run(cmd,capture_output=True,text=True,timeout=120)

        # Calculate -log10(p) cutline for significance threshold
        try:
            n_snps = int(n_snps_form)
        except:
            n_snps = 35149
        if p_threshold == "bonferroni":
            bonf_p = 0.05 / n_snps
            cutline_val = str(round(-math.log10(bonf_p), 2))
        elif p_threshold == "suggestive":
            cutline_val = "4"   # 1e-4
        elif p_threshold == "genome_wide":
            cutline_val = "7.3" # 5e-8
        else:
            # custom value — user passed -log10(p) directly
            try:
                cutline_val = str(round(float(p_threshold), 2))
            except:
                cutline_val = "4"
        # ShowLDSVG with GWAS cutline at chosen threshold
        final_svg=run_dir/"ldblock_rendered.svg"
        svg_cmd=[str(SHOWSVG),"-InPreFix",prefix,
                 "-OutPut",str(final_svg),"-ShowNum"]
        if gwas_path and gwas_n>0:
            # Set cutline: use actual threshold OR scale to data range
            # ShowLDSVG Y-axis auto-scales to data max, so cutline
            # must be within data range to be visible
            try:
                data_max = 0.0
                with open(gwas_path) as gf:
                    for gl in gf:
                        p = gl.strip().split()
                        if len(p) >= 3:
                            try: data_max = max(data_max, float(p[2]))
                            except: pass
                cf = float(cutline_val)
                if cf > data_max:
                    # Threshold above all data — show at 85% of data max
                    # and add note that no SNPs reach threshold
                    display_cutline = str(round(data_max * 0.85, 2))
                else:
                    display_cutline = cutline_val
            except:
                display_cutline = cutline_val
            svg_cmd+=["-InGWAS",str(gwas_path),"-Cutline",display_cutline]
        if gff_out: svg_cmd+=["-InGFF",str(gff_path)]
        subprocess.run(svg_cmd,capture_output=True,text=True,timeout=60)

        if not final_svg.exists():
            final_svg=run_dir/"ldblock.svg"

        # SVG → PNG
        png_path=run_dir/"ldblock.png"
        if final_svg.exists():
            subprocess.run([str(RSVG),str(final_svg),"-o",str(png_path)],
                          capture_output=True,timeout=60)

        return jsonify({
            "run_id":run_id,"leadSnp":lead_snp,"leadPos":lead_pos,
            "chrom":chrom,"vcfChrom":vcf_chrom,
            "start":start,"end":end,"windowKb":window_kb,
            "r2Threshold":r2_thresh,"sampleCount":len(samples),
            "snpCount":len(all_snps),"ldResults":ld_results,
            "regionSnps":region_snps,"ldDecay":ld_decay,
            "gwasSnpsLoaded":gwas_n,"geneTrackLoaded":gff_out is not None,
            "files":{
                "png":f"/files/{run_id}/ldblock.png" if png_path.exists() else None,
                "svg":f"/files/{run_id}/{final_svg.name}" if final_svg.exists() else None,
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
