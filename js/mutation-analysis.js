/* ============================================================
   Soybean Genomics Atlas — Mutation Analysis
   HapMap genotype → variant + protein effect + accession heatmap
   ============================================================ */
(() => {
"use strict";

const API = "/api/mutation";
const $ = id => document.getElementById(id);

let _result = null;

function show(el) { el.classList.remove("hidden"); }
function hide(el) { el.classList.add("hidden"); }

function setStatus(msg, type="") {
  const el = $("status");
  el.textContent = msg;
  el.className = "status" + (type ? " "+type : "");
  show(el);
}

const CONS_COLOR = {
  stop_gained:"#b71c1c", start_lost:"#e65100", stop_lost:"#e65100",
  missense:"#f57f17", synonymous:"#2e7d32",
  "non-coding":"#90a4ae", complex_variant:"#6a1b9a"
};
const CONS_RANK = {
  stop_gained:5, start_lost:4, stop_lost:4,
  missense:3, complex_variant:2, synonymous:1, "non-coding":0
};

function consBadge(c) {
  const col = CONS_COLOR[c] || "#999";
  const textCol = ["missense","non-coding"].includes(c) ? "#333":"#fff";
  return `<span class="cons ${c}" style="background:${col};color:${textCol}">${c.replace(/_/g," ")}</span>`;
}

function rarityBadge(r) {
  const cols = {singleton:"#b71c1c",rare:"#e65100",
    low_frequency:"#f57f17",common:"#2e7d32",monomorphic:"#90a4ae"};
  return `<span style="background:${cols[r]||"#999"};color:#fff;padding:2px 7px;
    border-radius:4px;font-size:.78em">${r}</span>`;
}

/* ── Render results ── */
function render(r) {
  _result = r;

  /* Section 3: Summary */
  const coding = r.variants.filter(v => v.consequenceRank > 0).length;
  $("summaryGrid").innerHTML = [
    ["Accessions", r.sampleCount],
    ["Total SNPs", r.variantCount],
    ["Coding SNPs", coding],
    ["Genes Found", r.annotatedGenes?.length || 0],
    ["Transcripts", r.transcriptCount || 0],
    ["Special Accs", r.specialAccessions?.length || 0],
  ].map(([l,v]) => `
    <div class="sbox">
      <div class="sbox-label">${l}</div>
      <div class="sbox-val">${v}</div>
    </div>`).join("");

  // Gene info
  if (r.annotatedGenes?.length) {
    $("geneInfo").innerHTML = "<strong>Genes in region:</strong> " +
      r.annotatedGenes.map(g => `
        <span class="gene-badge" title="${g.start}–${g.end} (${g.strand})">
          ${g.name}
        </span>`).join("");
  }

  // Consequence summary
  const consSummary = r.consequenceSummary || {};
  $("geneInfo").innerHTML += "<div style='margin-top:10px'>" +
    Object.entries(consSummary).sort((a,b)=>
      (CONS_RANK[b[0]]||0)-(CONS_RANK[a[0]]||0))
    .map(([c,n]) => `${consBadge(c)} <span style='font-size:.85em;color:#555'>${n}</span>`)
    .join("  ") + "</div>";

  show($("summaryCard"));

  /* Section 4: Variant Table */
  $("variantBody").innerHTML = r.variants.map(v => `
    <tr>
      <td style="font-family:monospace;font-size:.82em">${v.snp_id}</td>
      <td style="font-family:monospace">${v.pos.toLocaleString()}</td>
      <td style="font-family:monospace;color:#1565c0;font-weight:600">${v.ref}</td>
      <td style="font-family:monospace;color:#b71c1c;font-weight:600">${v.alt}</td>
      <td>${consBadge(v.consequence)}</td>
      <td style="font-size:.82em">${v.gene
        ? `<span class="gene-badge">${v.gene.split(".").slice(-1)[0]||v.gene}</span>`
        : '<span style="color:#aaa">—</span>'}</td>
      <td style="font-family:monospace;font-weight:600;color:${CONS_COLOR[v.consequence]||"#333"}">
        ${v.proteinChange || "—"}</td>
      <td style="text-align:center">${v.aaPos || "—"}</td>
      <td style="text-align:right">${v.alleleFrequency != null
        ? (v.alleleFrequency*100).toFixed(1)+"%":"—"}</td>
      <td style="text-align:center;font-weight:600">${v.carrierCount}</td>
      <td>${rarityBadge(v.rarityClass)}</td>
    </tr>`).join("");
  show($("variantCard"));

  /* Section 5: Heatmap */
  renderHeatmap(r);

  /* Section 6: Special Accessions */
  if (r.specialAccessions?.length) {
    $("specialList").innerHTML = r.specialAccessions.map((p,i) => `
      <div class="special-acc">
        <div style="display:flex;justify-content:space-between;align-items:center">
          <span class="special-acc-name">
            ${i===0?"🏆":i<3?"⭐":"•"} ${p.accession}
          </span>
          <span style="background:#1769aa;color:#fff;padding:3px 10px;
            border-radius:12px;font-size:.82em">
            Impact score: ${p.score}
          </span>
        </div>
        <div style="margin-top:8px">
          ${p.mutations.map(m => {
            const v = r.variants.find(x=>x.snp_id===m.snp_id)||{};
            const isRare = ["singleton","rare","low_frequency"].includes(v.rarityClass);
            return `<span class="mut-chip"
              style="background:${CONS_COLOR[m.consequence]||"#607d8b"};
                     color:${["missense","non-coding"].includes(m.consequence)?"#333":"#fff"};
                     border:${isRare?"2px solid #b71c1c":"1px solid transparent"}">
              ${isRare?"⚡":""}${m.snp_id||""} pos:${m.pos.toLocaleString()}
              ${m.ref}→${m.alt}
              ${m.proteinChange?"("+m.proteinChange+")":""}
              [${m.zygosity==="homozygous_alt"?"HOM":"HET"}]
              ${isRare?"<b style=color:#b71c1c> RARE("+v.rarityClass+")</b>":""}
              carriers:${v.carrierCount||"?"}/${_result?.sampleCount||"?"}
            </span>`;
          }).join(" ")}
        </div>
      </div>`).join("");
    show($("specialCard"));
  }

  /* Section 7: Protein effects */
  const codingVars = r.variants.filter(v => v.consequenceRank >= 1);
  if (codingVars.length) {
    $("proteinBody").innerHTML = codingVars.map(v => `
      <tr>
        <td style="font-family:monospace;font-size:.82em">${v.snp_id}</td>
        <td style="font-family:monospace">${v.pos.toLocaleString()}</td>
        <td style="font-size:.82em">${v.gene
          ? `<span class="gene-badge">${v.gene}</span>`:"—"}</td>
        <td style="font-size:.78em;font-family:monospace">${v.transcript||"—"}</td>
        <td>${consBadge(v.consequence)}</td>
        <td style="font-family:monospace">${v.refCodon||"—"}</td>
        <td style="font-family:monospace">${v.altCodon||"—"}</td>
        <td style="font-family:monospace;font-weight:700;
          color:${CONS_COLOR[v.consequence]||"#333"}">
          ${v.proteinChange||"—"}</td>
        <td style="text-align:center">${v.aaPos||"—"}</td>
        <td style="text-align:center">${v.carrierCount}</td>
      </tr>`).join("");
    show($("proteinCard"));
  }

  /* Section 8: Downloads */
  $("downloadBtns").innerHTML = `
    <button class="dl-btn" onclick="downloadVariantCSV()">
      ⬇ Variants CSV
    </button>
    <button class="dl-btn" onclick="downloadCarrierCSV()">
      ⬇ Accession Carriers CSV
    </button>
    <button class="dl-btn" onclick="downloadJSON()">
      ⬇ Full Results JSON
    </button>`;
  show($("downloadCard"));

  // Scroll to summary
  $("summaryCard").scrollIntoView({behavior:"smooth"});
}

/* ── Heatmap ── */
function renderHeatmap(r) {
  const variants = r.variants.filter(v => v.carrierCount > 0);
  if (!variants.length) return;

  // Build carrier lookup
  const lookup = {};
  variants.forEach(v => {
    v.carriers.forEach(c => {
      if (!lookup[c.accession]) lookup[c.accession] = {};
      lookup[c.accession][v.snp_id] = {
        gt: c.genotype, zyg: c.zygosity, cons: v.consequence,
        color: CONS_COLOR[v.consequence] || "#999"
      };
    });
  });

  // Only show accessions that carry at least one variant
  const carriers = [...new Set(variants.flatMap(v =>
    v.carriers.map(c => c.accession)))].sort();

  const snpIds = variants.map(v => v.snp_id);

  let html = `<table class="heatmap-table" style="border-collapse:collapse;font-size:.8em">
    <thead><tr>
      <th style="text-align:left;padding:4px 8px;font-size:.85em;
                 writing-mode:horizontal-tb;transform:none">Accession</th>
      ${snpIds.map(id => {
        const v = variants.find(x => x.snp_id===id);
        return `<th title="${id} pos:${v?.pos}"
          style="background:${CONS_COLOR[v?.consequence]||"#eee"}22">
          ${id.slice(-6)}</th>`;
      }).join("")}
      <th style="text-align:center;padding:4px 8px;font-size:.85em;
                 writing-mode:horizontal-tb;transform:none">Score</th>
    </tr></thead>
    <tbody>`;

  // Find accession profiles for scores
  const profiles = {};
  r.accessionProfiles?.forEach(p => { profiles[p.accession] = p.score; });

  carriers.forEach(acc => {
    const score = profiles[acc] || 0;
    html += `<tr>
      <td style="padding:3px 8px;font-family:monospace;font-size:.82em;
                 white-space:nowrap;font-weight:${score>0?"600":"400"}">
        ${score>0?"⭐ ":""}${acc}
      </td>`;
    snpIds.forEach(id => {
      const cell = lookup[acc]?.[id];
      if (cell) {
        const isHom = cell.zyg === "homozygous_alt";
        html += `<td style="padding:2px;text-align:center">
          <span class="hm-cell"
            style="background:${cell.color};opacity:${isHom?1:.6};
                   font-size:.65em;line-height:24px;width:24px;height:24px;
                   display:inline-block;border-radius:3px;color:#fff"
            title="${acc}: ${cell.gt} (${cell.zyg})">
            ${isHom?"H":"h"}
          </span></td>`;
      } else {
        html += `<td style="padding:2px;text-align:center">
          <span style="width:24px;height:24px;display:inline-block;
            border-radius:3px;background:#f5f5f5">&nbsp;</span></td>`;
      }
    });
    html += `<td style="text-align:center;font-weight:700;
      color:${score>0?"#b71c1c":"#aaa"}">${score||""}</td></tr>`;
  });

  html += "</tbody></table>";
  html += `<div style="margin-top:10px;font-size:.8em;color:#666">
    <strong>H</strong> = homozygous alt &nbsp;
    <strong>h</strong> = heterozygous &nbsp;
    ${Object.entries(CONS_COLOR).map(([c,col])=>
      `<span style="background:${col};color:#fff;padding:1px 6px;
        border-radius:3px;margin:2px;display:inline-block">${c.replace(/_/g," ")}</span>`
    ).join("")}
  </div>`;

  $("heatmapWrap").innerHTML = html;
  show($("heatmapCard"));
}

/* ── Downloads ── */
window.downloadVariantCSV = function() {
  if (!_result) return;
  const hdr = "SNP_ID,Chrom,Position,REF,ALT,Consequence,Gene,Protein_Change,AA_Position,Allele_Freq,Carrier_Count,Rarity";
  const rows = _result.variants.map(v =>
    [v.snp_id,v.chrom,v.pos,v.ref,v.alt,v.consequence,
     v.gene||"",v.proteinChange||"",v.aaPos||"",
     v.alleleFrequency!=null?v.alleleFrequency.toFixed(4):"",
     v.carrierCount,v.rarityClass].join(","));
  dlCSV([hdr,...rows].join("\n"), "mutation_variants.csv");
};

window.downloadCarrierCSV = function() {
  if (!_result) return;
  const hdr = "SNP_ID,Position,Consequence,Protein_Change,Accession,Genotype,Zygosity";
  const rows = _result.variants.flatMap(v =>
    v.carriers.map(c =>
      [v.snp_id,v.pos,v.consequence,v.proteinChange||"",
       c.accession,c.genotype,c.zygosity].join(",")));
  dlCSV([hdr,...rows].join("\n"), "mutation_carriers.csv");
};

window.downloadJSON = function() {
  if (!_result) return;
  const blob = new Blob([JSON.stringify(_result,null,2)],{type:"application/json"});
  const url  = URL.createObjectURL(blob);
  const a    = Object.assign(document.createElement("a"),
    {href:url,download:"mutation_analysis.json"});
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),3000);
};

function dlCSV(text, filename) {
  const url = URL.createObjectURL(new Blob([text],{type:"text/csv"}));
  const a   = Object.assign(document.createElement("a"),{href:url,download:filename});
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),3000);
}

/* ── Analyze button ── */
$("analyzeBtn").onclick = async () => {
  const hmpFile = $("hmpFile").files[0];
  const chrom   = $("chrom").value.trim();
  const startV  = parseInt($("startPos").value);
  const endV    = parseInt($("endPos").value);
  const flank   = parseInt($("flanking").value||0);
  const geneId  = $("geneId").value.trim();

  if (!hmpFile) { setStatus("Please upload a HapMap genotype file.","error"); return; }
  if (!chrom)   { setStatus("Please enter a chromosome.","error"); return; }
  if (!startV || startV < 1) { setStatus("Enter a valid start position.","error"); return; }
  if (!endV || endV < startV) { setStatus("End must be >= start.","error"); return; }

  // Hide previous results
  ["summaryCard","variantCard","heatmapCard","specialCard",
   "proteinCard","downloadCard"].forEach(id => hide($(id)));

  $("analyzeBtn").disabled = true;
  setStatus(`Uploading genotype file and analyzing region ${chrom}:${(startV-flank).toLocaleString()}–${(endV+flank).toLocaleString()}...\nThis may take 30–60 seconds for large files.`);

  try {
    const form = new FormData();
    form.append("hmp_file", hmpFile);
    form.append("chrom",    chrom);
    form.append("start",    Math.max(1, startV - flank).toString());
    form.append("end",      (endV + flank).toString());
    form.append("gene",     geneId);

    const resp = await fetch(API + "/analyze", {method:"POST", body:form});
    const data = await resp.json();

    if (!resp.ok || data.error) {
      throw new Error(data.error || "Analysis failed.");
    }

    setStatus(
      `✓ Analysis complete — ${data.variantCount} variants across ${data.sampleCount} accessions.`,
      "success"
    );
    render(data);

  } catch(e) {
    setStatus("Error: " + e.message, "error");
    console.error(e);
  } finally {
    $("analyzeBtn").disabled = false;
  }
};

/* ── Clear button ── */
$("clearBtn").onclick = () => {
  $("hmpFile").value=""; $("chrom").value="";
  $("startPos").value=""; $("endPos").value="";
  $("geneId").value=""; $("flanking").value="0";
  hide($("status"));
  ["summaryCard","variantCard","heatmapCard","specialCard",
   "proteinCard","downloadCard"].forEach(id => hide($(id)));
  _result = null;
};

})();
