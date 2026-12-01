#!/usr/bin/env python3
"""
Soybean Genomics Atlas — Network Analysis API  port 8794
Uses STRING database for real protein interaction networks
Input:  Gene ID (Glyma format) or protein accession
Output: Interaction network + GO enrichment + expression profile
"""
import json, os, re, gzip
from pathlib import Path
from flask import Flask, jsonify, request
from flask_cors import CORS
import urllib.request, urllib.parse

app  = Flask(__name__)
CORS(app)

ATLAS_DIR = Path("/mnt/g/soybean_atlas/WEBSITE/Soybean-Genomics-Atlas")
CDS_PATH  = ATLAS_DIR / "data/a6/glyma.Wm82.gnm6.ann1.PKSW.cds.fna.gz"
GFF_PATH  = ATLAS_DIR / "data/a6/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz"
EXPR_PATH = ATLAS_DIR / "data/expression_atlas/study2_tissue_expression.csv"
STRING_SPECIES = 3847  # Glycine max
CALLER = "soybean_atlas_tsu"

# ── STRING API helpers ────────────────────────────────────────
def string_get(endpoint, params):
    url = f"https://string-db.org/api/json/{endpoint}?" + \
          urllib.parse.urlencode(params)
    try:
        with urllib.request.urlopen(url, timeout=15) as r:
            return json.loads(r.read())
    except Exception as e:
        return {"error": str(e)}

def find_string_id(gene_id):
    """Try multiple strategies to find STRING ID for a Glyma gene"""
    # Strategy 1: direct lookup
    r = string_get("get_string_ids", {
        "identifiers": gene_id,
        "species": STRING_SPECIES,
        "caller_identity": CALLER
    })
    if isinstance(r, list) and r and "stringId" in r[0]:
        return r[0]

    # Strategy 2: search by gene name
    r2 = string_get("get_string_ids", {
        "identifiers": gene_id.split(".")[-1],
        "species": STRING_SPECIES,
        "caller_identity": CALLER
    })
    if isinstance(r2, list) and r2 and "stringId" in r2[0]:
        return r2[0]

    return None

def get_protein_seq(gene_id):
    """Extract protein sequence from A6 CDS FASTA"""
    codon_table = {
        'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L',
        'CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M',
        'GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S',
        'TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
        'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A',
        'GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
        'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N',
        'AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
        'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R',
        'CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
        'GGT':'G','GGC':'G','GGA':'G','GGG':'G',
    }
    seq = ""
    found = False
    try:
        with gzip.open(CDS_PATH,"rt") as f:
            for line in f:
                if line.startswith(">"):
                    found = gene_id.lower() in line.lower()
                elif found:
                    seq += line.strip()
        if seq:
            protein = ""
            for i in range(0,len(seq)-2,3):
                codon = seq[i:i+3].upper()
                aa = codon_table.get(codon,"?")
                if aa == "*": break
                protein += aa
            return protein
    except: pass
    return None

def get_expression(gene_id):
    """Get expression values from tissue expression CSV"""
    tissues = None
    try:
        with open(EXPR_PATH) as f:
            import csv
            reader = csv.reader(f)
            header = next(reader)
            tissues = header[7:]
            for row in reader:
                # Match by A6 ID, A4 ID, or Libault ID
                if any(gene_id.lower() in (c or "").lower() for c in row[:4]):
                    vals = []
                    for x in row[7:7+len(tissues)]:
                        try: vals.append(float(x))
                        except: vals.append(0.0)
                    return {
                        "tissues": tissues,
                        "values": vals,
                        "max_tissue": tissues[vals.index(max(vals))] if vals else None,
                        "max_value": max(vals) if vals else 0
                    }
    except: pass
    return {"tissues": tissues or [], "values": [], "max_tissue": None, "max_value": 0}

def get_gene_info(gene_id):
    """Get gene coordinates from A6 GFF3"""
    info = {}
    try:
        with gzip.open(GFF_PATH,"rt") as f:
            for line in f:
                if line.startswith("#"): continue
                cols = line.strip().split("\t")
                if len(cols)<9 or cols[2]!="gene": continue
                if gene_id.lower() in cols[8].lower():
                    info = {
                        "chrom": cols[0],
                        "start": int(cols[3]),
                        "end":   int(cols[4]),
                        "strand": cols[6],
                        "length": int(cols[4])-int(cols[3])
                    }
                    break
    except: pass
    return info

# ── Pre-built mapping of known Glyma → STRING IDs ───────────
GLYMA_TO_STRING = {
    "Glyma.15G258200": "3847.A0A0R0GQG6",  # CCT domain CONSTANS-like
}

# ── Load GFF3 annotations for dynamic STRING search ──────────
_gene_annotations = {}
_annotations_loaded = False

def load_gene_annotations():
    global _gene_annotations, _annotations_loaded
    if _annotations_loaded: return
    import re as _re
    try:
        with gzip.open(str(GFF_PATH),"rt") as f:
            for line in f:
                if line.startswith("#"): continue
                cols = line.strip().split("	")
                if len(cols)<9 or cols[2]!="gene": continue
                attrs = cols[8]
                gid = _re.search(r'Name=([^;]+)', attrs)
                note = _re.search(r'Note=([^;]+)', attrs)
                if gid and note:
                    gene_id = gid.group(1)
                    # URL decode %3B → ; %2C → ,
                    ann = note.group(1).replace("%3B",";").replace("%2C",",")
                    _gene_annotations[gene_id] = ann
        _annotations_loaded = True
        print(f"Loaded {len(_gene_annotations)} gene annotations")
    except Exception as e:
        print(f"Warning: Could not load GFF3 annotations: {e}")
        _annotations_loaded = True

def extract_search_term(annotation):
    """Extract best STRING search term from GFF3 annotation"""
    if not annotation: return None
    ann = annotation.lower()
    # Priority order of search terms
    patterns = [
        (r"constans.like", "CONSTANS"),
        (r"cct.motif", "CCT"),
        (r"flowering.locus.t", "FT"),
        (r"lectin.receptor.kinase", "LecRK"),
        (r"receptor.like.kinase", "RLK"),
        (r"peroxidase", "peroxidase"),
        (r"proteasome", "proteasome"),
        (r"lob.domain", "LOB"),
        (r"wrky", "WRKY"),
        (r"myb", "MYB"),
        (r"bzip", "bZIP"),
        (r"ethylene.responsive", "ERF"),
        (r"auxin", "ARF"),
        (r"cytochrome.p450", "CYP"),
        (r"f-box", "F-box"),
        (r"heat.shock", "HSP"),
        (r"ubiquitin", "ubiquitin"),
    ]
    for pattern, term in patterns:
        if re.search(pattern, ann):
            return term
    # Try first word of annotation
    first = annotation.split()[0].strip()
    if len(first)>3 and not first.lower().startswith("uncharacterized"):
        return first
    return None

def find_string_id_full(gene_id):
    """Full pipeline: known map → annotation search → direct lookup"""
    # 1. Check known mapping
    if gene_id in GLYMA_TO_STRING:
        sid = GLYMA_TO_STRING[gene_id]
        return {"stringId": sid, "preferredName": sid.split(".")[-1],
                "annotation": "CCT domain-containing protein",
                "source": "pre-mapped"}

    # 2. Load GFF3 annotations if needed
    load_gene_annotations()
    ann = _gene_annotations.get(gene_id, "")

    # 3. Try direct STRING lookup by gene ID
    r = string_get("get_string_ids", {
        "identifiers": gene_id,
        "species": STRING_SPECIES,
        "caller_identity": CALLER
    })
    if isinstance(r, list) and r and "stringId" in r[0]:
        r[0]["annotation"] = ann or r[0].get("annotation","")
        r[0]["source"] = "direct"
        return r[0]

    # 4. Search STRING by functional annotation term
    search_term = extract_search_term(ann)
    if search_term:
        r2 = string_get("get_string_ids", {
            "identifiers": search_term,
            "species": STRING_SPECIES,
            "limit": 1,
            "caller_identity": CALLER
        })
        if isinstance(r2, list) and r2 and "stringId" in r2[0]:
            r2[0]["gff3_annotation"] = ann
            r2[0]["search_term"] = search_term
            r2[0]["source"] = "annotation_search"
            return r2[0]

    # 5. Return annotation-only result (no STRING ID)
    if ann:
        return {
            "stringId": None,
            "preferredName": gene_id,
            "annotation": ann,
            "source": "annotation_only"
        }
    return None

@app.get("/health")
def health():
    return jsonify({"status":"ok","string":"reachable"})

@app.post("/analyze")
def analyze():
    gene_id  = request.form.get("gene_id","").strip()
    min_score= float(request.form.get("min_score","400"))
    max_nodes= int(request.form.get("max_nodes","20"))

    if not gene_id:
        return jsonify({"error":"Gene ID required"}), 400

    # Step 1: Get expression profile
    expression = get_expression(gene_id)

    # Step 2: Get gene info
    gene_info = get_gene_info(gene_id)

    # Step 3: Find STRING ID
    string_match = find_string_id_full(gene_id)



    if not string_match or not string_match.get("stringId"):
        ann = string_match.get("annotation","") if string_match else ""
        return jsonify({
            "gene_id":    gene_id,
            "expression": expression,
            "gene_info":  gene_info,
            "string_found": False,
            "annotation": ann,
            "network":    [],
            "enrichment": [],
            "message":    f"Gene not directly in STRING. Annotation: {ann[:100]}" if ann
                          else "Gene not found in STRING database."
        })

    string_id   = string_match.get("stringId","")
    string_name = string_match.get("preferredName","")
    annotation  = string_match.get("annotation","")

    # Step 4: Get interaction network
    net_data = string_get("network", {
        "identifiers": string_id,
        "species": STRING_SPECIES,
        "required_score": int(min_score),
        "add_nodes": max_nodes,
        "caller_identity": CALLER
    })

    # Step 5: Get functional enrichment
    # Collect all unique protein IDs in network
    proteins = set()
    proteins.add(string_id.split(".")[-1])
    if isinstance(net_data, list):
        for d in net_data:
            proteins.add(d.get("preferredName_A",""))
            proteins.add(d.get("preferredName_B",""))
    proteins.discard("")

    enrich_data = string_get("enrichment", {
        "identifiers": "%0d".join(list(proteins)[:20]),
        "species": STRING_SPECIES,
        "caller_identity": CALLER
    })

    # Step 6: Get interaction image URL
    image_url = (f"https://string-db.org/api/image/network?"
                 f"identifiers={string_id}&species={STRING_SPECIES}"
                 f"&required_score={int(min_score)}&caller_identity={CALLER}")

    # Format network edges
    network = []
    if isinstance(net_data, list):
        for d in net_data:
            network.append({
                "source": d.get("preferredName_A",""),
                "target": d.get("preferredName_B",""),
                "score":  round(d.get("score",0),3),
                "coexpression": round(d.get("coexpression",0),3),
                "textmining":   round(d.get("textmining",0),3),
                "homology":     round(d.get("homology",0),3),
                "experiments":  round(d.get("experiments",0),3),
                "database":     round(d.get("database",0),3),
            })

    # Format enrichment
    enrichment = []
    if isinstance(enrich_data, list):
        for e in enrich_data[:20]:
            enrichment.append({
                "category":    e.get("category",""),
                "term":        e.get("term",""),
                "description": e.get("description",""),
                "fdr":         e.get("fdr",1.0),
                "genes":       e.get("number_of_genes",0),
                "gene_list":   e.get("inputGenes",""),
            })

    return jsonify({
        "gene_id":      gene_id,
        "string_id":    string_id,
        "string_name":  string_name,
        "annotation":   annotation,
        "string_found": True,
        "gene_info":    gene_info,
        "expression":   expression,
        "network":      network,
        "node_count":   len(proteins),
        "edge_count":   len(network),
        "enrichment":   enrichment,
        "image_url":    image_url,
        "min_score":    min_score,
    })

@app.post("/multi")
def multi_gene():
    """Network for multiple candidate genes from GWAS"""
    genes_raw = request.form.get("gene_ids","").strip()
    min_score = float(request.form.get("min_score","400"))

    if not genes_raw:
        return jsonify({"error":"Gene IDs required"}), 400

    gene_ids = [g.strip() for g in genes_raw.replace(",","\n").split("\n") if g.strip()]
    if len(gene_ids) > 10:
        return jsonify({"error":"Maximum 10 genes for multi-gene network"}), 400

    # Find STRING IDs for all genes
    results = []
    string_ids = []
    for gene_id in gene_ids:
        sm = find_string_id_full(gene_id)
        expr = get_expression(gene_id)
        info = get_gene_info(gene_id)
        string_id = sm.get("stringId") if sm else None
        # Only add to STRING query if we have a valid stringId
        if sm and string_id:
            sid_short = string_id.split(".")[-1] if "." in string_id else string_id
            string_ids.append(sid_short)
            results.append({
                "gene_id":     gene_id,
                "string_id":   string_id,
                "string_name": sm.get("preferredName",""),
                "annotation":  sm.get("annotation","") or sm.get("gff3_annotation",""),
                "source":      sm.get("source",""),
                "found":       True,
                "expression":  expr,
                "gene_info":   info
            })
        elif sm and sm.get("annotation"):
            # Found annotation but no STRING ID
            results.append({
                "gene_id":     gene_id,
                "string_id":   None,
                "string_name": "",
                "annotation":  sm.get("annotation",""),
                "source":      "annotation_only",
                "found":       False,
                "expression":  expr,
                "gene_info":   info
            })
        else:
            results.append({
                "gene_id":    gene_id,
                "string_id":  None,
                "string_name": "",
                "annotation": "",
                "source":     "not_found",
                "found":      False,
                "expression": expr,
                "gene_info":  info
            })

    if not string_ids:
        return jsonify({"error":"None of the genes found in STRING","genes":results}), 404

    # Get network for all found genes
    ids_param = "%0d".join(string_ids)
    net_data = string_get("network", {
        "identifiers": ids_param,
        "species": STRING_SPECIES,
        "required_score": int(min_score),
        "add_nodes": 10,
        "caller_identity": CALLER
    })

    # Collect all proteins in network for enrichment
    all_proteins = set(string_ids)
    if isinstance(net_data, list):
        for d in net_data:
            all_proteins.add(d.get("preferredName_A",""))
            all_proteins.add(d.get("preferredName_B",""))
    all_proteins.discard("")
    enrich_ids = "%0d".join(list(all_proteins)[:20])

    # Enrichment on full network
    enrich_data = string_get("enrichment", {
        "identifiers": enrich_ids,
        "species": STRING_SPECIES,
        "caller_identity": CALLER
    })

    network = []
    if isinstance(net_data, list):
        for d in net_data:
            network.append({
                "source": d.get("preferredName_A",""),
                "target": d.get("preferredName_B",""),
                "score":  round(d.get("score",0),3),
                "coexpression": round(d.get("coexpression",0),3),
                "experiments":  round(d.get("experiments",0),3),
            })

    # Add query gene names as metadata for frontend labeling
    query_node_names = []
    for g in results:
        if g["found"] and g.get("string_id"):
            name = g.get("string_name") or g["string_id"].split(".")[-1]
            query_node_names.append({
                "gene_id": g["gene_id"],
                "string_name": name,
                "annotation": g.get("annotation","")
            })

    enrichment = []
    if isinstance(enrich_data, list):
        for e in enrich_data[:20]:
            enrichment.append({
                "category":    e.get("category",""),
                "term":        e.get("term",""),
                "description": e.get("description",""),
                "fdr":         e.get("fdr",1.0),
                "genes":       e.get("number_of_genes",0),
            })

    image_url = (f"https://string-db.org/api/image/network?"
                 f"identifiers={ids_param}&species={STRING_SPECIES}"
                 f"&required_score={int(min_score)}&caller_identity={CALLER}")

    return jsonify({
        "genes":            results,
        "network":          network,
        "enrichment":       enrichment,
        "image_url":        image_url,
        "found_count":      len(string_ids),
        "total_count":      len(gene_ids),
        "query_node_names": query_node_names,
    })

if __name__=="__main__":
    print("Network Analysis API: http://0.0.0.0:8794")
    app.run(host="0.0.0.0", port=8794, debug=False)
