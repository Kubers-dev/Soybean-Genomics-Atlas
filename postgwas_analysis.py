#!/usr/bin/env python3
"""
Post-GWAS Allele-Phenotype Analysis
Input:  HapMap genotype + phenotype xlsx + lead SNP ID
Output: REF vs ALT group split, phenotype comparison, haplotype block,
        accession table, divergent accessions
"""
import argparse, gzip, json, os, sys
from collections import defaultdict

try:
    import openpyxl
except ImportError:
    sys.exit('{"error":"openpyxl not installed. Run: pip install openpyxl"}')

# ── Parse phenotype xlsx ──────────────────────────────────────
def parse_phenotype(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb.active
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return {}, []
    header = [str(h).strip() if h else "" for h in rows[0]]
    taxa_col = next((i for i,h in enumerate(header)
                     if h.lower() in ("taxa","accession","line","genotype","name")), 0)
    trait_cols = [(i, header[i]) for i in range(len(header))
                  if i != taxa_col and header[i]]
    phe = {}
    for row in rows[1:]:
        if not row[taxa_col]: continue
        acc = str(row[taxa_col]).strip()
        vals = {}
        for i, name in trait_cols:
            v = row[i]
            if v is not None:
                try: vals[name] = float(v)
                except (ValueError, TypeError): pass
        phe[acc] = vals
    traits = [name for _, name in trait_cols]
    return phe, traits

# ── Parse HapMap ──────────────────────────────────────────────
def parse_hapmap(hmp_path):
    """Returns samples list and snp_dict[snp_id] = {chrom, pos, ref, alt, genos:{acc:gt}}"""
    opener = gzip.open if hmp_path.endswith(".gz") else open
    samples = []
    snps = {}
    with opener(hmp_path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("rs#"):
                cols = line.split("\t")
                samples = cols[11:]
                continue
            if line.startswith("#"): continue
            cols = line.split("\t")
            if len(cols) < 12: continue
            snp_id  = cols[0]
            alleles = cols[1]
            chrom   = cols[2]
            pos     = int(cols[3])
            parts   = alleles.split("/")
            ref     = parts[0] if parts else "N"
            alt     = parts[1] if len(parts)>1 else "N"
            genos   = dict(zip(samples, cols[11:]))
            snps[snp_id] = {
                "snp_id": snp_id, "chrom": chrom,
                "pos": pos, "ref": ref, "alt": alt,
                "genos": genos
            }
    return samples, snps

# ── Classify genotype ─────────────────────────────────────────
def classify_gt(gt, ref, alt):
    """Returns: hom_ref | het | hom_alt | missing"""
    if not gt or gt in ("NN","--","NA",""):
        return "missing"
    r, a = ref.upper(), alt.upper()
    g = gt.upper()
    if len(g) == 1: g = g+g
    a1, a2 = g[0], g[1] if len(g)>1 else g[0]
    n_alt = sum(1 for x in [a1,a2] if x==a)
    if n_alt == 2:   return "hom_alt"
    if n_alt == 1:   return "het"
    if n_alt == 0:   return "hom_ref"
    return "missing"

# ── Stats ─────────────────────────────────────────────────────
def stats(vals):
    if not vals: return None
    n   = len(vals)
    mn  = sum(vals)/n
    sd  = (sum((x-mn)**2 for x in vals)/n)**0.5 if n>1 else 0
    sv  = sorted(vals)
    q1  = sv[n//4]
    med = sv[n//2]
    q3  = sv[3*n//4]
    return {"n":n,"mean":round(mn,4),"sd":round(sd,4),
            "min":round(sv[0],4),"q1":round(q1,4),
            "median":round(med,4),"q3":round(q3,4),
            "max":round(sv[-1],4)}

# ── Main ──────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hmp",         required=True)
    ap.add_argument("--phenotype",   required=True)
    ap.add_argument("--lead_snp",    required=True,
                    help="Lead SNP ID, e.g. ss715622645")
    ap.add_argument("--region_snps", default="",
                    help="Comma-separated SNP IDs in LD block (optional)")
    args = ap.parse_args()

    # Load data
    sys.stderr.write("Loading phenotype...\n")
    phe, traits = parse_phenotype(args.phenotype)
    sys.stderr.write(f"  {len(phe)} accessions, traits: {traits}\n")

    sys.stderr.write("Loading HapMap...\n")
    samples, snps = parse_hapmap(args.hmp)
    sys.stderr.write(f"  {len(samples)} samples, {len(snps)} SNPs\n")

    if args.lead_snp not in snps:
        print(json.dumps({
            "error": f"Lead SNP '{args.lead_snp}' not found in HapMap file.",
            "available_snps": list(snps.keys())[:10]
        }))
        return

    lead = snps[args.lead_snp]
    ref, alt = lead["ref"], lead["alt"]

    # Split accessions into groups
    groups = {"hom_ref":[], "het":[], "hom_alt":[], "missing":[]}
    acc_rows = []

    for acc in samples:
        gt   = lead["genos"].get(acc, "NN")
        grp  = classify_gt(gt, ref, alt)
        phe_vals = phe.get(acc, {})
        groups[grp].append(acc)
        acc_rows.append({
            "accession": acc,
            "genotype":  gt,
            "group":     grp,
            "phenotype": phe_vals,
            "hasPhenotype": bool(phe_vals),
        })

    # Phenotype stats per group per trait
    group_stats = {}
    for grp, accs in groups.items():
        group_stats[grp] = {}
        for trait in traits:
            vals = [phe[a][trait] for a in accs
                    if a in phe and trait in phe[a]]
            group_stats[grp][trait] = stats(vals)

    # Box plot data per trait (for JS rendering)
    boxplot_data = {}
    for trait in traits:
        boxplot_data[trait] = {}
        for grp in ("hom_ref","het","hom_alt"):
            vals = sorted([phe[a][trait] for a in groups[grp]
                           if a in phe and trait in phe[a]])
            boxplot_data[trait][grp] = vals

    # Haplotype analysis — region SNPs
    region_snp_ids = [s.strip() for s in args.region_snps.split(",")
                      if s.strip() and s.strip() in snps]
    if not region_snp_ids:
        # Auto: use lead SNP only
        region_snp_ids = [args.lead_snp]

    # Haplotype per accession
    haplotypes = {}
    for acc in samples:
        hp = ""
        for sid in region_snp_ids:
            gt = snps[sid]["genos"].get(acc,"N")
            gt_class = classify_gt(gt, snps[sid]["ref"], snps[sid]["alt"])
            hp += {"hom_ref":"R","het":"H","hom_alt":"A","missing":"."}.get(gt_class,".")
        haplotypes[acc] = hp

    # Count haplotypes
    hap_counts = defaultdict(list)
    for acc, hp in haplotypes.items():
        hap_counts[hp].append(acc)

    hap_phenotypes = {}
    for hp, accs in hap_counts.items():
        hap_phenotypes[hp] = {}
        for trait in traits:
            vals = [phe[a][trait] for a in accs
                    if a in phe and trait in phe[a]]
            hap_phenotypes[hp][trait] = stats(vals)

    haplotype_summary = [
        {
            "haplotype":   hp,
            "count":       len(accs),
            "accessions":  accs,
            "phenotype":   hap_phenotypes[hp],
        }
        for hp, accs in sorted(hap_counts.items(),
                                key=lambda x: -len(x[1]))
    ]

    # Divergent accessions:
    # REF allele but HIGH phenotype — may carry other loci
    # ALT allele but LOW phenotype — may be suppressed
    divergent = []
    for trait in traits:
        ref_vals = [phe[a][trait] for a in groups["hom_ref"]
                    if a in phe and trait in phe[a]]
        alt_vals = [phe[a][trait] for a in groups["hom_alt"]
                    if a in phe and trait in phe[a]]
        if not ref_vals or not alt_vals: continue
        ref_mean = sum(ref_vals)/len(ref_vals)
        alt_mean = sum(alt_vals)/len(alt_vals)
        ref_sd   = (sum((x-ref_mean)**2 for x in ref_vals)/len(ref_vals))**0.5
        alt_sd   = (sum((x-alt_mean)**2 for x in alt_vals)/len(alt_vals))**0.5

        for acc in samples:
            gt_class = classify_gt(lead["genos"].get(acc,"N"), ref, alt)
            if acc not in phe or trait not in phe[acc]: continue
            val = phe[acc][trait]

            # REF accession but above ALT mean = interesting
            if gt_class == "hom_ref" and alt_sd > 0:
                z_above_alt = (val - alt_mean) / alt_sd
                if z_above_alt > 1.5:
                    divergent.append({
                        "accession": acc,
                        "trait":     trait,
                        "genotype":  lead["genos"].get(acc,"N"),
                        "group":     "hom_ref",
                        "phenotype_value": round(val,3),
                        "divergence_type": "REF_allele_HIGH_phenotype",
                        "z_score":   round(z_above_alt,2),
                        "note": f"Carries REF allele but {trait} = {round(val,3)} "
                                f"({round(z_above_alt,1)} SD above ALT mean "
                                f"{round(alt_mean,2)}). Possible effect from other loci."
                    })

            # ALT accession but below REF mean = suppressed
            if gt_class == "hom_alt" and ref_sd > 0:
                z_below_ref = (ref_mean - val) / ref_sd
                if z_below_ref > 1.5:
                    divergent.append({
                        "accession": acc,
                        "trait":     trait,
                        "genotype":  lead["genos"].get(acc,"N"),
                        "group":     "hom_alt",
                        "phenotype_value": round(val,3),
                        "divergence_type": "ALT_allele_LOW_phenotype",
                        "z_score":   round(z_below_ref,2),
                        "note": f"Carries ALT allele but {trait} = {round(val,3)} "
                                f"({round(z_below_ref,1)} SD below REF mean "
                                f"{round(ref_mean,2)}). Possibly suppressed or epistatic."
                    })

    # Sort divergent by z_score
    divergent.sort(key=lambda x: -x["z_score"])

    output = {
        "leadSnp": {
            "id":    args.lead_snp,
            "chrom": lead["chrom"],
            "pos":   lead["pos"],
            "ref":   ref,
            "alt":   alt,
        },
        "traits":    traits,
        "sampleCount": len(samples),
        "phenotypeCount": len(phe),
        "overlapCount": len(set(samples) & set(phe.keys())),
        "groupCounts": {k: len(v) for k,v in groups.items()},
        "groupStats":  group_stats,
        "boxplotData": boxplot_data,
        "accessionTable": acc_rows,
        "haplotypeSummary": haplotype_summary,
        "divergentAccessions": divergent,
        "regionSnps": region_snp_ids,
    }
    print(json.dumps(output, indent=2))

if __name__ == "__main__":
    main()
