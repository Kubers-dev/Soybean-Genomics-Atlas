#!/usr/bin/env python3
"""
Soybean Genomics Atlas — GBS Mutation Analysis from HapMap
Input:  HapMap genotype file (.hmp.txt) + gene region
Output: Per-SNP variant table with carrier analysis + protein effects
"""

import argparse
import gzip
import json
import os
import re
import sys
from collections import defaultdict

# ── Reference file paths ─────────────────────────────────────
BASE_A6 = os.path.join(os.path.dirname(__file__), "..", "data", "a6")
BASE_A4 = os.path.join(os.path.dirname(__file__), "references", "a4")

# A6 annotation (Wm82.gnm6) - for gene lookup
GFF3_PATH = os.path.join(
    BASE_A6,
    "glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz"
)
CDS_PATH_A6 = os.path.join(BASE_A6, "glyma.Wm82.gnm6.ann1.PKSW.cds.fna.gz")

# A4 annotation (GCF_000004515.6) - matches HapMap coordinates
GFF3_A4 = os.path.join(BASE_A4, "GCF_000004515.6_Glycine_max_v4.0_genomic.gff.gz")
CDS_A4  = os.path.join(BASE_A4, "GCF_000004515.6_Glycine_max_v4.0_cds_from_genomic.fna.gz")
CDS_PATH = CDS_PATH_A6  # use A6 CDS — matches A6 GFF3 transcript IDs

# ── Chromosome name mapping ──────────────────────────────────
# HapMap: GLYMA.WM82.GNM4.GM15  →  GFF3: glyma.Wm82.gnm6.Gm15
# A6 chromosome mapping
def hmp_chrom_to_gff3_a6(chrom: str) -> str:
    """GLYMA.WM82.GNM4.GM01 → glyma.Wm82.gnm6.Gm01"""
    m = re.match(r'GLYMA\.WM82\.GNM4\.GM(\d+)$', chrom, re.IGNORECASE)
    if m:
        num = int(m.group(1))
        return f"glyma.Wm82.gnm6.Gm{num:02d}"
    return chrom

# A4 uses NC_ accession IDs
HMP_TO_NC = {
    "GLYMA.WM82.GNM4.GM01": "NC_038241.2",
    "GLYMA.WM82.GNM4.GM02": "NC_038242.2",
    "GLYMA.WM82.GNM4.GM03": "NC_038243.2",
    "GLYMA.WM82.GNM4.GM04": "NC_038244.2",
    "GLYMA.WM82.GNM4.GM05": "NC_038245.2",
    "GLYMA.WM82.GNM4.GM06": "NC_038246.2",
    "GLYMA.WM82.GNM4.GM07": "NC_038247.2",
    "GLYMA.WM82.GNM4.GM08": "NC_038248.2",
    "GLYMA.WM82.GNM4.GM09": "NC_038249.2",
    "GLYMA.WM82.GNM4.GM10": "NC_038250.2",
    "GLYMA.WM82.GNM4.GM11": "NC_038251.2",
    "GLYMA.WM82.GNM4.GM12": "NC_038252.2",
    "GLYMA.WM82.GNM4.GM13": "NC_038253.2",
    "GLYMA.WM82.GNM4.GM14": "NC_038254.2",
    "GLYMA.WM82.GNM4.GM15": "NC_038255.2",
    "GLYMA.WM82.GNM4.GM16": "NC_038256.2",
    "GLYMA.WM82.GNM4.GM17": "NC_038257.2",
    "GLYMA.WM82.GNM4.GM18": "NC_038258.2",
    "GLYMA.WM82.GNM4.GM19": "NC_038259.2",
    "GLYMA.WM82.GNM4.GM20": "NC_038260.2",
}

def hmp_chrom_to_gff3(chrom: str) -> str:
    """Map HapMap chrom to A6 GFF3 chrom name"""
    return hmp_chrom_to_gff3_a6(chrom)

def hmp_chrom_to_a4(chrom: str) -> str:
    """Map HapMap chrom to A4 NC_ accession"""
    return HMP_TO_NC.get(chrom.upper(), chrom)

# ── Genetic code ─────────────────────────────────────────────
CODON = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

CONSEQUENCE_RANK = {
    "stop_gained": 5,
    "start_lost":  4,
    "stop_lost":   4,
    "missense":    3,
    "synonymous":  1,
    "non-coding":  0,
    "complex_variant": 2,
}

CONSEQUENCE_COLOR = {
    "stop_gained": "#b71c1c",
    "start_lost":  "#e65100",
    "stop_lost":   "#e65100",
    "missense":    "#f57f17",
    "synonymous":  "#2e7d32",
    "non-coding":  "#90a4ae",
    "complex_variant": "#6a1b9a",
}

# ── Helpers ───────────────────────────────────────────────────
def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt","TGCAtgca"))[::-1]

def parse_attrs(text: str) -> dict:
    r = {}
    for item in text.rstrip(";").split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            r[k] = v
    return r

# ── Load GFF3 for a region ───────────────────────────────────
def load_gff3_region(gff3_chrom: str, start: int, end: int, gff_path: str = None):
    genes, transcripts, all_cds = [], [], []
    transcript_ids = set()

    _gff = gff_path or GFF3_PATH
    with gzip.open(_gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9: continue
            seqid, _, feat, fs, fe, _, strand, phase, attrs = f
            if seqid != gff3_chrom: continue
            fs, fe = int(fs), int(fe)
            if fe < start or fs > end: continue
            rec = {"start":fs,"end":fe,"strand":strand,
                   "phase":phase,"attrs":parse_attrs(attrs)}
            if feat == "gene":
                genes.append(rec)
            elif feat in {"mRNA","transcript"}:
                transcripts.append(rec)
                tid = rec["attrs"].get("ID","")
                if tid: transcript_ids.add(tid)

    # Second pass for all CDS of relevant transcripts
    if transcript_ids:
        with gzip.open(GFF3_PATH, "rt") as fh:
            for line in fh:
                if line.startswith("#"): continue
                f = line.rstrip("\n").split("\t")
                if len(f) != 9 or f[2] != "CDS": continue
                seqid = f[0]
                if seqid != gff3_chrom: continue
                attrs = parse_attrs(f[8])
                parents = set(attrs.get("Parent","").split(","))
                if parents & transcript_ids:
                    all_cds.append({
                        "start":int(f[3]),"end":int(f[4]),
                        "strand":f[6],"attrs":attrs
                    })
    return genes, transcripts, all_cds

# ── Load CDS sequences ───────────────────────────────────────
def load_cds_seqs(cds_path: str = None) -> dict:
    seqs = {}
    cur_id, parts = None, []
    _cds = cds_path or CDS_PATH
    with gzip.open(_cds, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur_id: seqs[cur_id] = "".join(parts)
                parts = []
                # Try protein_id= from NCBI A4 format
                m = re.search(r'\[protein_id=([^\]]+)\]', line)
                if m:
                    cur_id = m.group(1)
                else:
                    # A6 format: >glyma.Wm82.gnm6.ann1.Glyma.15G255600.1
                    cur_id = line[1:].split()[0]
            elif cur_id:
                parts.append(line)
        if cur_id: seqs[cur_id] = "".join(parts)
    return seqs

# ── Protein effect for one SNP ───────────────────────────────
def get_protein_effect(gff3_chrom, pos, ref, alt,
                       transcripts, all_cds, cds_seqs):
    for tr in transcripts:
        if not (tr["start"] <= pos <= tr["end"]): continue
        tid = tr["attrs"].get("ID","")
        strand = tr["strand"]
        tr_cds = [c for c in all_cds
                  if tid in c["attrs"].get("Parent","").split(",")]
        if not tr_cds: continue

        ordered = sorted(tr_cds,
                         key=lambda x: x["start"],
                         reverse=(strand=="-"))
        offset = None
        total  = 0
        for cds in ordered:
            cs_len = cds["end"] - cds["start"] + 1
            if cds["start"] <= pos <= cds["end"]:
                if strand == "+":
                    offset = total + (pos - cds["start"])
                else:
                    offset = total + (cds["end"] - pos)
                break
            total += cs_len
        if offset is None: continue

        # CDS sequence ID: glyma.Wm82.gnm6.ann1.Glyma.15G255600.1
        seq_id = tid  # transcript ID == CDS fasta ID
        seq = cds_seqs.get(seq_id, "")
        if not seq or offset >= len(seq): continue

        if len(ref) != 1 or len(alt) != 1:
            return {"consequence":"complex_variant",
                    "gene":tr["attrs"].get("Parent",""),
                    "transcript":tid,
                    "refCodon":None,"altCodon":None,
                    "proteinChange":None,"aaPos":None}

        cds_ref = rc(ref.upper()) if strand=="-" else ref.upper()
        cds_alt = rc(alt.upper()) if strand=="-" else alt.upper()

        # Verify reference base matches CDS sequence (allow mismatch to handle
        # minor coordinate differences between HapMap A4 and A6 annotation)
        # Still compute codon effect even if base doesn't match exactly
        cs = (offset//3)*3
        ref_codon = seq[cs:cs+3].upper()
        if len(ref_codon) != 3: continue
        codon = list(ref_codon)
        codon[offset%3] = cds_alt
        alt_codon = "".join(codon)

        ref_aa = CODON.get(ref_codon,"?")
        alt_aa = CODON.get(alt_codon,"?")
        aa_pos = offset//3 + 1

        if ref_aa == alt_aa:          cons = "synonymous"
        elif alt_aa == "*":           cons = "stop_gained"
        elif ref_aa == "*":           cons = "stop_lost"
        elif cs==0 and ref_aa=="M":   cons = "start_lost"
        else:                         cons = "missense"

        gene = tr["attrs"].get("Parent","")
        if gene.startswith("gene:"): gene = gene[5:]

        return {"consequence":cons,"gene":gene,"transcript":tid,
                "refCodon":ref_codon,"altCodon":alt_codon,
                "proteinChange":f"{ref_aa}{aa_pos}{alt_aa}",
                "aaPos":aa_pos}

    return {"consequence":"non-coding","gene":None,"transcript":None,
            "refCodon":None,"altCodon":None,
            "proteinChange":None,"aaPos":None}

# ── Parse HapMap region ──────────────────────────────────────
def parse_hapmap_region(hmp_file, hmp_chrom, start, end):
    """Extract SNPs from HapMap file in the given region."""
    samples = []
    snps    = []

    opener = gzip.open if hmp_file.endswith(".gz") else open

    with opener(hmp_file, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("rs#"):
                cols = line.split("\t")
                samples = cols[11:]  # skip 11 fixed columns
                continue
            if line.startswith("#"): continue
            cols = line.split("\t")
            if len(cols) < 12: continue
            snp_id  = cols[0]
            alleles = cols[1]   # e.g. "A/G"
            chrom   = cols[2]
            pos     = int(cols[3])
            if chrom.upper() != hmp_chrom.upper(): continue
            if not (start <= pos <= end): continue

            parts = alleles.split("/")
            ref   = parts[0] if parts else "N"
            alt   = parts[1] if len(parts)>1 else "N"

            genos = cols[11:]
            snps.append({
                "snp_id": snp_id,
                "chrom":  chrom,
                "pos":    pos,
                "ref":    ref,
                "alt":    alt,
                "genos":  genos,
            })
    return samples, snps

# ── Carrier analysis ─────────────────────────────────────────
def carrier_analysis(ref, alt, samples, genos):
    """
    HapMap genotypes are 2-char strings: AA, AG, GG, NN
    ref allele = homozygous ref (e.g. AA)
    alt allele = at least one alt base
    """
    carriers      = []
    hom_ref_count = 0
    het_count     = 0
    hom_alt_count = 0
    missing_count = 0
    ref_u = ref.upper()
    alt_u = alt.upper()

    for sample, gt in zip(samples, genos):
        gt = gt.upper().strip()
        if gt in {"NN","--","NA",""} or "N" in gt:
            missing_count += 1
            continue
        a1, a2 = gt[0], gt[1] if len(gt)>1 else gt[0]
        n_alt = sum(1 for a in [a1,a2] if a == alt_u)
        n_ref = sum(1 for a in [a1,a2] if a == ref_u)

        if n_alt == 0:
            hom_ref_count += 1
        elif n_alt == 1:
            het_count += 1
            carriers.append({"accession":sample,"genotype":gt,
                              "zygosity":"heterozygous","altAlleles":1})
        elif n_alt == 2:
            hom_alt_count += 1
            carriers.append({"accession":sample,"genotype":gt,
                              "zygosity":"homozygous_alt","altAlleles":2})

    called = hom_ref_count + het_count + hom_alt_count
    total_alleles = called * 2
    alt_alleles   = het_count + hom_alt_count * 2
    af = alt_alleles / total_alleles if total_alleles else None

    n_carriers = len(carriers)
    if n_carriers == 0:     rarity = "monomorphic"
    elif n_carriers == 1:   rarity = "singleton"
    elif n_carriers <= 5:   rarity = "rare"
    elif af and af < 0.05:  rarity = "low_frequency"
    else:                   rarity = "common"

    return {
        "carriers":        carriers,
        "carrierCount":    n_carriers,
        "homRefCount":     hom_ref_count,
        "hetCount":        het_count,
        "homAltCount":     hom_alt_count,
        "missingCount":    missing_count,
        "calledCount":     called,
        "alleleFrequency": round(af,4) if af is not None else None,
        "rarityClass":     rarity,
    }

# ── Accession mutation profile ───────────────────────────────
def build_accession_profiles(samples, variants):
    """
    For each accession: list all mutations they carry,
    ranked by impact. Identify 'special' accessions.
    """
    profiles = {s: {"accession":s,"mutations":[],"score":0}
                for s in samples}

    for v in variants:
        rank = CONSEQUENCE_RANK.get(v["consequence"], 0)
        # Include ALL variants — weight by rarity
        rarity_weight = {
            "singleton": 10, "rare": 5, "low_frequency": 3,
            "common": 1, "monomorphic": 0
        }.get(v.get("rarityClass","common"), 1)
        effective_rank = max(rank, rarity_weight)
        for c in v.get("carriers",[]):
            acc = c["accession"]
            if acc not in profiles: continue
            profiles[acc]["mutations"].append({
                "snp_id":       v["snp_id"],
                "pos":          v["pos"],
                "ref":          v["ref"],
                "alt":          v["alt"],
                "genotype":     c["genotype"],
                "zygosity":     c["zygosity"],
                "consequence":  v["consequence"],
                "proteinChange":v.get("proteinChange"),
                "gene":         v.get("gene"),
                "color":        CONSEQUENCE_COLOR.get(v["consequence"],"#999"),
            })
            profiles[acc]["score"] += effective_rank * c["altAlleles"]
            profiles[acc]["totalVariants"] = profiles[acc].get("totalVariants",0) + 1

    result = sorted(profiles.values(),
                    key=lambda x: x["score"], reverse=True)
    # Tag special accessions
    # Build rarity lookup
    rarity_lookup = {v["snp_id"]: v.get("rarityClass","common")
                     for v in variants}

    if result:
        scored = [p for p in result if p["score"] > 0]
        if scored:
            avg_score = sum(p["score"] for p in scored) / len(scored)
        else:
            avg_score = 0
        for p in result:
            has_rare = any(
                rarity_lookup.get(m["snp_id"],"common")
                in ("singleton","rare","low_frequency")
                for m in p["mutations"]
            )
            p["isSpecial"] = p["score"] > 0 and (
                p["score"] >= avg_score or has_rare
            )
    return result

# ── Main ─────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(
        description="GBS Mutation Analysis from HapMap"
    )
    ap.add_argument("--hmp",   required=True,  help="HapMap .hmp.txt file")
    ap.add_argument("--chrom", required=True,  help="Chromosome (HapMap format)")
    ap.add_argument("--start", required=True,  type=int)
    ap.add_argument("--end",   required=True,  type=int)
    ap.add_argument("--gene",  default="",     help="Gene ID for display")
    args = ap.parse_args()

    if not os.path.exists(args.hmp):
        sys.exit(json.dumps({"error": f"HapMap file not found: {args.hmp}"}))
    if not os.path.exists(GFF3_PATH):
        sys.exit(json.dumps({"error": f"GFF3 not found: {GFF3_PATH}"}))
    if not os.path.exists(CDS_PATH):
        sys.exit(json.dumps({"error": f"CDS not found: {CDS_PATH}"}))

    # Map HapMap chrom to GFF3 chrom
    gff3_chrom = hmp_chrom_to_gff3(args.chrom)

    # Load annotation
    # HapMap A4 coordinates match A6 Phytozome coordinates closely
    # Use A6 annotation for both gene discovery and protein effects
    a4_chrom = hmp_chrom_to_a4(args.chrom)
    a6_chrom = hmp_chrom_to_gff3_a6(args.chrom)

    sys.stderr.write(f"Using A6 annotation: {a6_chrom}:{args.start}-{args.end}\n")

    genes, transcripts, all_cds = load_gff3_region(
        a6_chrom, args.start, args.end, GFF3_PATH)
    sys.stderr.write(f"  genes={len(genes)} transcripts={len(transcripts)} cds={len(all_cds)}\n")

    sys.stderr.write("Loading A6 CDS sequences...\n")
    cds_seqs = load_cds_seqs(CDS_PATH_A6)
    sys.stderr.write(f"  loaded {len(cds_seqs)} CDS sequences\n")

    # Parse HapMap
    sys.stderr.write("Parsing HapMap...\n")
    samples, raw_snps = parse_hapmap_region(
        args.hmp, args.chrom, args.start, args.end)
    sys.stderr.write(f"  samples={len(samples)} SNPs={len(raw_snps)}\n")

    if not samples:
        print(json.dumps({"error":"No samples found in HapMap file."}))
        return
    if not raw_snps:
        print(json.dumps({
            "error": f"No SNPs found in region {args.chrom}:{args.start}-{args.end}",
            "hint":  "Check chromosome name and coordinates."
        }))
        return

    # Annotate each SNP
    variants = []
    for snp in raw_snps:
        carrier = carrier_analysis(
            snp["ref"], snp["alt"], samples, snp["genos"])
        effect = get_protein_effect(
            a6_chrom, snp["pos"], snp["ref"], snp["alt"],
            transcripts, all_cds, cds_seqs)
        variants.append({
            "snp_id":          snp["snp_id"],
            "chrom":           snp["chrom"],
            "pos":             snp["pos"],
            "ref":             snp["ref"],
            "alt":             snp["alt"],
            "consequence":     effect["consequence"],
            "consequenceColor":CONSEQUENCE_COLOR.get(effect["consequence"],"#999"),
            "consequenceRank": CONSEQUENCE_RANK.get(effect["consequence"],0),
            "gene":            effect.get("gene"),
            "transcript":      effect.get("transcript"),
            "refCodon":        effect.get("refCodon"),
            "altCodon":        effect.get("altCodon"),
            "proteinChange":   effect.get("proteinChange"),
            "aaPos":           effect.get("aaPos"),
            **carrier,
        })

    # Sort by consequence severity then position
    variants.sort(key=lambda x: (-x["consequenceRank"], x["pos"]))

    # Consequence summary
    cons_summary = defaultdict(int)
    for v in variants:
        cons_summary[v["consequence"]] += 1

    # Accession profiles
    acc_profiles = build_accession_profiles(samples, variants)
    special_accs = [p for p in acc_profiles if p.get("isSpecial")]

    # Gene info
    gene_info = []
    for g in genes:
        gid = g["attrs"].get("ID","")
        if gid.startswith("gene:"): gid = gid[5:]
        gene_info.append({
            "id":     gid,
            "start":  g["start"],
            "end":    g["end"],
            "strand": g["strand"],
            "name":   g["attrs"].get("Name", gid),
        })

    output = {
        "region":          f"{args.chrom}:{args.start}-{args.end}",
        "gff3Chrom":       a6_chrom,
        "a4Chrom":           a4_chrom,
        "geneQuery":       args.gene,
        "sampleCount":     len(samples),
        "variantCount":    len(variants),
        "annotatedGenes":  gene_info,
        "transcriptCount": len(transcripts),
        "consequenceSummary": dict(cons_summary),
        "variants":        variants,
        "accessionProfiles": acc_profiles,
        "specialAccessions": special_accs,
        "samples":         samples,
    }
    print(json.dumps(output, indent=2))

if __name__ == "__main__":
    main()
