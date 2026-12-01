#!/usr/bin/env python3
"""
Soybean Genomics Atlas — TF Analysis API  port 8795
Two analyses:
1. TF query: given a gene → classify as TF + show family + regional TFs
2. Guilt-by-association: given a gene → find co-expressed known oil/trait genes
"""
import json, gzip, re, math, csv, os
from pathlib import Path
from flask import Flask, jsonify, request
from flask_cors import CORS

app  = Flask(__name__)
CORS(app)

ATLAS = Path("/mnt/g/soybean_atlas/WEBSITE/Soybean-Genomics-Atlas")
TF_LIST   = ATLAS/"data/a6/annotation/tf/Gma_TF_list.txt.gz"
TF_COMBINED = ATLAS/"data/a6/annotation/tf/tf_combined_a6.json"
TF_EVIDENCE = ATLAS/"data/multiple-gene/tf_evidence.json"
GFF_PATH  = ATLAS/"data/a6/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz"
EXPR_PATH = ATLAS/"data/expression_atlas/study2_tissue_expression.csv"
BLAST_MAP = ATLAS/"data/glyma_to_string_mapping.json"

# TF family colors
TF_COLORS = {
    "CO-like":"#7b1fa2","bHLH":"#1769aa","MYB":"#2e7d32",
    "ERF":"#e65100","WRKY":"#b71c1c","NAC":"#f57f17",
    "bZIP":"#00838f","GRAS":"#558b2f","HD-ZIP":"#4527a0",
    "LBD":"#00695c","MIKC_MADS":"#ad1457","C2H2":"#6a1b9a",
    "NF-YC":"#1565c0","G2-like":"#2e7d32","MYB_related":"#388e3c",
    "B3":"#4e342e","Dof":"#37474f","FAR1":"#5d4037",
}

# ── Load data once ────────────────────────────────────────────
_tf_list     = {}
_tf_combined = {}
_tf_evidence = {}
_gene_pos    = {}  # gene_id → {chrom,start,end,strand}
_gene_expr   = {}  # gene_id → [tpm values]
_tissues     = []
_blast_map   = {}
_loaded      = False

def load_all():
    global _tf_list,_tf_combined,_tf_evidence,_gene_pos,_gene_expr,_tissues,_blast_map,_loaded
    if _loaded: return

    # PlantTFDB list
    with gzip.open(str(TF_LIST),"rt") as f:
        next(f)
        for line in f:
            parts = line.strip().split("\t")
            if len(parts)>=3:
                _tf_list[parts[1]] = parts[2]
    print(f"Loaded {len(_tf_list)} TFs from PlantTFDB")

    # TF combined
    with open(str(TF_COMBINED)) as f:
        _tf_combined = json.load(f)
    print(f"Loaded {len(_tf_combined)} TF combined entries")

    # TF evidence
    with open(str(TF_EVIDENCE)) as f:
        _tf_evidence = json.load(f)

    # Gene positions from GFF3
    with gzip.open(str(GFF_PATH),"rt") as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.strip().split("\t")
            if len(cols)<9 or cols[2]!="gene": continue
            m = re.search(r'Name=([^;]+)', cols[8])
            if m:
                note = re.search(r'Note=([^;]+)', cols[8])
                ann = note.group(1).replace("%3B",";").replace("%2C",",") if note else ""
                _gene_pos[m.group(1)] = {
                    "chrom":  cols[0],
                    "start":  int(cols[3]),
                    "end":    int(cols[4]),
                    "strand": cols[6],
                    "annotation": ann
                }
    print(f"Loaded {len(_gene_pos)} gene positions")

    # Expression data
    with open(str(EXPR_PATH)) as f:
        reader = csv.reader(f)
        header = next(reader)
        _tissues[:] = header[7:]
        for row in reader:
            gid = row[2] if row[2] else row[1] if row[1] else row[0]
            if not gid: continue
            try:
                vals = [float(x) if x else 0.0 for x in row[7:7+len(_tissues)]]
                _gene_expr[gid] = vals
            except: continue
    print(f"Loaded expression for {len(_gene_expr)} genes")

    # BLAST mapping
    with open(str(BLAST_MAP)) as f:
        _blast_map = json.load(f)
    print(f"Loaded BLAST mapping for {len(_blast_map)} genes")

    _loaded = True

def pearson(x, y):
    n=len(x); mx=sum(x)/n; my=sum(y)/n
    num=sum((a-mx)*(b-my) for a,b in zip(x,y))
    dx=math.sqrt(sum((a-mx)**2 for a in x))
    dy=math.sqrt(sum((b-my)**2 for b in y))
    if dx==0 or dy==0: return None
    return round(num/(dx*dy),4)

@app.get("/health")
def health():
    return jsonify({"status":"ok"})

@app.post("/tf_info")
def tf_info():
    """Get TF classification + regional TFs for a gene"""
    load_all()
    gene_id  = request.form.get("gene_id","").strip()
    window   = int(request.form.get("window_mb","2")) * 1_000_000

    if not gene_id:
        return jsonify({"error":"gene_id required"}),400

    # 1. Is this gene a TF?
    family   = _tf_list.get(gene_id)
    combined = _tf_combined.get(gene_id,{})
    evidence = _tf_evidence.get(gene_id,{})

    # Check by annotation — CCT domain is TF
    pos_info = _gene_pos.get(gene_id,{})
    ann = pos_info.get("annotation","")
    is_tf_by_ann = any(x in ann.lower() for x in
        ["transcription","zinc finger","homeobox","myb","wrky",
         "bzip","bhlh","mads","cct","constans","nac","gras"])

    # Determine TF family from annotation if not in PlantTFDB
    if not family and is_tf_by_ann:
        if "cct" in ann.lower() or "constans" in ann.lower():
            family = "CO-like (CCT domain)"
        elif "zinc finger" in ann.lower():
            family = "C2H2/Zinc finger"

    # 2. Get regional TFs
    chrom = pos_info.get("chrom","")
    pos   = pos_info.get("start",0)
    regional_tfs = []

    for gid, gpos in _gene_pos.items():
        if gpos["chrom"] != chrom: continue
        dist = gpos["start"] - pos
        if abs(dist) > window: continue
        if gid == gene_id: continue
        tf_fam = _tf_list.get(gid)
        if tf_fam:
            expr = _gene_expr.get(gid,[])
            query_expr = _gene_expr.get(gene_id,[])
            cor = pearson(query_expr, expr) if (expr and query_expr) else None
            blast = _blast_map.get(gid,{})
            regional_tfs.append({
                "gene_id":    gid,
                "family":     tf_fam,
                "color":      TF_COLORS.get(tf_fam,"#607d8b"),
                "start":      gpos["start"],
                "end":        gpos["end"],
                "strand":     gpos["strand"],
                "distance":   dist,
                "annotation": gpos.get("annotation","")[:80],
                "correlation": cor,
                "string_id":  blast.get("string_id",""),
                "pident":     blast.get("pident",0),
            })

    regional_tfs.sort(key=lambda x:abs(x["distance"]))

    # 3. TF family members genome-wide (same family)
    family_members = []
    if family:
        fam_simple = family.split()[0].split("(")[0].strip()
        for gid,fam in _tf_list.items():
            if fam == fam_simple or fam_simple in fam:
                gpos = _gene_pos.get(gid,{})
                family_members.append({
                    "gene_id": gid,
                    "chrom":   gpos.get("chrom",""),
                    "start":   gpos.get("start",0),
                    "annotation": gpos.get("annotation","")[:60]
                })

    return jsonify({
        "gene_id":        gene_id,
        "is_tf":          bool(family or is_tf_by_ann),
        "family":         family or ("CO-like (inferred)" if is_tf_by_ann else None),
        "color":          TF_COLORS.get(family,"#7b1fa2"),
        "annotation":     ann,
        "position":       pos_info,
        "regional_tfs":   regional_tfs[:50],
        "regional_count": len(regional_tfs),
        "family_members": family_members[:30],
        "family_count":   len(family_members),
        "tissues":        _tissues,
        "expression":     _gene_expr.get(gene_id,[]),
        "planttfdb_found": gene_id in _tf_list,
    })

@app.post("/guilt_by_association")
def guilt_by_association():
    """Find genes co-expressed with known trait genes"""
    load_all()
    gene_id    = request.form.get("gene_id","").strip()
    trait      = request.form.get("trait","oil")
    top_n      = int(request.form.get("top_n","20"))
    r_threshold= float(request.form.get("r_threshold","0.5"))

    if not gene_id:
        return jsonify({"error":"gene_id required"}),400

    # Known trait-related gene sets
    TRAIT_GENES = {
        "oil": {
            "FAD2 genes": ["Glyma.19G147900","Glyma.03G098600"],
            "WRI1 TF": ["Glyma.19G024400"],
            "LEC1 TF": ["Glyma.11G213400"],
            "Oleosin": ["Glyma.03G161500"],
        },
        "flowering": {
            "GIGANTEA": ["Glyma.16G044600","Glyma.10G289000"],
            "FT": ["Glyma.16G150700"],
            "CO-like": list(_tf_list.keys())[:5],
        },
        "protein": {
            "Seed storage": ["Glyma.10G289000","Glyma.13G317900"],
            "LEC1": ["Glyma.11G213400"],
        }
    }

    query_expr = _gene_expr.get(gene_id,[])
    if not query_expr:
        return jsonify({"error":f"No expression data for {gene_id}"}),404

    # Check if query is a TF
    query_family = _tf_list.get(gene_id,"")
    query_pos    = _gene_pos.get(gene_id,{})

    # Find all TFs co-expressed with query
    tf_coexpr = []
    for gid, fam in _tf_list.items():
        if gid == gene_id: continue
        expr = _gene_expr.get(gid,[])
        if not expr: continue
        r = pearson(query_expr, expr)
        if r is not None and abs(r) >= r_threshold:
            gpos = _gene_pos.get(gid,{})
            tf_coexpr.append({
                "gene_id":    gid,
                "family":     fam,
                "color":      TF_COLORS.get(fam,"#607d8b"),
                "correlation": r,
                "annotation": gpos.get("annotation","")[:60],
                "chrom":      gpos.get("chrom",""),
                "start":      gpos.get("start",0),
            })

    tf_coexpr.sort(key=lambda x:-abs(x["correlation"]))

    # Check known trait genes
    trait_correlations = []
    known = TRAIT_GENES.get(trait, TRAIT_GENES["oil"])
    for group, genes in known.items():
        for gid in genes:
            expr = _gene_expr.get(gid,[])
            if not expr: continue
            r = pearson(query_expr, expr)
            gpos = _gene_pos.get(gid,{})
            trait_correlations.append({
                "gene_id":    gid,
                "group":      group,
                "correlation": r,
                "annotation": gpos.get("annotation","")[:60],
            })

    trait_correlations.sort(key=lambda x:-(x["correlation"] or 0))

    # Data quality assessment
    expressed_tissues = sum(1 for v in query_expr if v > 0.1)
    max_tpm = max(query_expr) if query_expr else 0
    is_reliable = expressed_tissues >= 3  # need ≥3 tissues for meaningful correlation

    # Filter artifact correlations (r=1.0 or r=-1.0)
    meaningful_tfs = [t for t in tf_coexpr
                      if t["correlation"] is not None
                      and abs(t["correlation"]) < 0.999
                      and abs(t["correlation"]) >= r_threshold]
    meaningful_tfs.sort(key=lambda x:-abs(x["correlation"]))

    quality_msg = (
        f"Gene expressed in {expressed_tissues}/7 tissues (max={max_tpm:.1f} TPM). "
        + ("Co-expression results are RELIABLE — broadly expressed gene." if is_reliable
           else "Co-expression results UNRELIABLE — too few expressed tissues. "
                "Need ≥20 RNA-seq conditions for meaningful analysis.")
    )

    return jsonify({
        "gene_id":              gene_id,
        "is_tf":                bool(query_family),
        "family":               query_family,
        "tissues":              _tissues,
        "expression":           query_expr,
        "expressed_tissues":    expressed_tissues,
        "max_tpm":              round(max_tpm,2),
        "is_reliable":          is_reliable,
        "quality_message":      quality_msg,
        "tf_coexpressed":       tf_coexpr[:top_n],
        "meaningful_tfs":       meaningful_tfs[:top_n],
        "tf_coexpr_count":      len(tf_coexpr),
        "meaningful_tf_count":  len(meaningful_tfs),
        "trait_correlations":   trait_correlations,
        "r_threshold":          r_threshold,
        "note": "7-tissue dataset (Libault et al. 2010). Reliable only for broadly-expressed genes (≥3 tissues)."
    })


@app.post("/multi_tf")
def multi_tf():
    """TF analysis for multiple GWAS candidate genes"""
    load_all()
    genes_raw   = request.form.get("gene_ids","").strip()
    window      = int(request.form.get("window_mb","2")) * 1_000_000
    trait       = request.form.get("trait","oil")
    r_threshold = float(request.form.get("r_threshold","0.3"))

    if not genes_raw:
        return jsonify({"error":"gene_ids required"}),400

    gene_ids = [g.strip() for g in genes_raw.replace(",","\n").split("\n") if g.strip()]
    if len(gene_ids)>10:
        return jsonify({"error":"Maximum 10 genes"}),400

    KNOWN = {
        "oil":     {"WRI1":"Glyma.19G024400","LEC1":"Glyma.11G213400",
                    "FAD2":"Glyma.19G147900","Oleosin":"Glyma.03G098600"},
        "flowering":{"GIGANTEA":"Glyma.16G044600","FT":"Glyma.16G150700"},
        "protein": {"LEC1":"Glyma.11G213400"},
    }

    results = []
    shared_region_tfs = {}  # tf_gene_id → count

    for gene_id in gene_ids:
        pos_info = _gene_pos.get(gene_id,{})
        family   = _tf_list.get(gene_id)
        ann      = pos_info.get("annotation","")
        is_tf_ann= any(x in ann.lower() for x in
            ["transcription","zinc finger","homeobox","myb","wrky",
             "bzip","bhlh","mads","cct","constans","nac","gras"])
        if not family and is_tf_ann:
            if "cct" in ann.lower() or "constans" in ann.lower():
                family = "CO-like (CCT domain)"

        chrom = pos_info.get("chrom","")
        pos   = pos_info.get("start",0)
        expr  = _gene_expr.get(gene_id,[])

        # Regional TFs
        reg_tfs = []
        for gid,gpos in _gene_pos.items():
            if gpos["chrom"]!=chrom: continue
            dist = gpos["start"]-pos
            if abs(dist)>window: continue
            if gid==gene_id: continue
            tf_fam = _tf_list.get(gid)
            if tf_fam:
                g_expr = _gene_expr.get(gid,[])
                cor = pearson(expr,g_expr) if (expr and g_expr) else None
                reg_tfs.append({
                    "gene_id":gid,"family":tf_fam,
                    "color":TF_COLORS.get(tf_fam,"#607d8b"),
                    "distance":dist,"correlation":cor,
                    "annotation":gpos.get("annotation","")[:60]
                })
                shared_region_tfs[gid] = shared_region_tfs.get(gid,0)+1

        # Pairwise r with other query genes
        pairwise = {}
        for other in gene_ids:
            if other==gene_id: continue
            oe = _gene_expr.get(other,[])
            pairwise[other] = pearson(expr,oe) if (expr and oe) else None

        # Guilt-by-association
        guilt = {}
        for name,gid in KNOWN.get(trait,KNOWN["oil"]).items():
            ge = _gene_expr.get(gid,[])
            guilt[name] = {"gene_id":gid,"r":pearson(expr,ge) if (expr and ge) else None}

        results.append({
            "gene_id":        gene_id,
            "is_tf":          bool(family or is_tf_ann),
            "family":         family,
            "color":          TF_COLORS.get(family or "","#607d8b"),
            "annotation":     ann[:80],
            "position":       pos_info,
            "expression":     expr,
            "regional_tfs":   sorted(reg_tfs,key=lambda x:abs(x["distance"]))[:20],
            "regional_count": len(reg_tfs),
            "pairwise_r":     pairwise,
            "guilt":          guilt,
        })

    # Shared TFs (near ≥2 query genes)
    shared_tfs = [
        {"gene_id":gid,"count":cnt,
         "family":_tf_list.get(gid,""),
         "annotation":_gene_pos.get(gid,{}).get("annotation","")[:60]}
        for gid,cnt in shared_region_tfs.items() if cnt>1
    ]
    shared_tfs.sort(key=lambda x:-x["count"])

    # TF family summary
    all_fams = {}
    for r in results:
        for t in r["regional_tfs"]:
            all_fams[t["family"]] = all_fams.get(t["family"],0)+1

    return jsonify({
        "genes":       results,
        "shared_tfs":  shared_tfs[:20],
        "tf_families": sorted(all_fams.items(),key=lambda x:-x[1]),
        "total_genes": len(gene_ids),
        "trait":       trait,
        "tissues":     _tissues,
    })

if __name__=="__main__":
    print("TF Analysis API: http://0.0.0.0:8795")
    app.run(host="0.0.0.0", port=8795, debug=False)
