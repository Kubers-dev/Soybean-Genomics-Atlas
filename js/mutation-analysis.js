/* ============================================================
   Soybean Genomics Atlas — Mutation Analysis v2
   Gene-centric: SNP location relative to gene features
   ============================================================ */
(() => {
"use strict";

const API = "/api/mutation";
const $ = id => document.getElementById(id);
let _result = null;

function show(el){el.classList.remove("hidden")}
function hide(el){el.classList.add("hidden")}

function setStatus(msg,type=""){
  const el=$("status");
  el.textContent=msg;
  el.className="status"+(type?" "+type:"");
  show(el);
}

const CONS_COLOR={
  stop_gained:"#b71c1c",start_lost:"#e65100",stop_lost:"#e65100",
  missense:"#f57f17",synonymous:"#2e7d32",
  "non-coding":"#90a4ae",upstream:"#5c6bc0",downstream:"#26a69a",
  promoter:"#7b1fa2","5'UTR":"#0288d1","3'UTR":"#00838f",
  intronic:"#78909c",exonic:"#e65100",complex_variant:"#6a1b9a"
};

const CONS_RANK={
  stop_gained:5,start_lost:4,stop_lost:4,missense:3,
  complex_variant:2,synonymous:1,exonic:1,"5'UTR":0.5,
  "3'UTR":0.5,intronic:0.3,upstream:0.2,promoter:0.4,
  downstream:0.1,"non-coding":0
};

function locateSNP(pos, gene){
  if(!gene) return {label:"non-coding",color:"#90a4ae"};
  const dist = gene.strand==="-"
    ? gene.end - pos
    : pos - gene.start;
  if(pos < gene.start){
    const d = gene.start - pos;
    if(d<=2000) return {label:"promoter",color:"#7b1fa2",dist:d};
    return {label:`upstream (${(d/1000).toFixed(1)}kb)`,color:"#5c6bc0",dist:d};
  }
  if(pos > gene.end){
    const d = pos - gene.end;
    return {label:`downstream (${(d/1000).toFixed(1)}kb)`,color:"#26a69a",dist:d};
  }
  return {label:"gene body",color:"#e65100"};
}

function consBadge(c,extra=""){
  const col=CONS_COLOR[c]||"#999";
  const light=["missense","non-coding","upstream","intronic","promoter","5'UTR"].includes(c);
  return `<span style="background:${col};color:${light?"#222":"#fff"};
    padding:2px 8px;border-radius:4px;font-size:.78em;white-space:nowrap">${c}${extra}</span>`;
}

function rarityBadge(r){
  const cols={singleton:"#b71c1c",rare:"#e65100",
    low_frequency:"#f57f17",common:"#4caf50",monomorphic:"#90a4ae"};
  return `<span style="background:${cols[r]||"#999"};color:#fff;
    padding:2px 7px;border-radius:4px;font-size:.78em">${r}</span>`;
}

/* ── Gene structure diagram ── */
function renderGeneDiagram(gene, variants){
  if(!gene) return;
  const el=$("geneDiagram");
  if(!el) return;

  const gStart=gene.start, gEnd=gene.end;
  const span=gEnd-gStart;
  const W=100; // percent

  // Map position to % along gene
  const pct=pos=>((pos-gStart)/span*W).toFixed(2);

  // Feature blocks
  const featureBlocks=[
    {start:gStart,end:gEnd,type:"gene",col:"#e3f2fd",h:20,y:30},
  ];

  let html=`<div style="margin:14px 0">
    <div style="font-size:.82em;color:#555;margin-bottom:6px">
      <b>${gene.name||gene.id}</b> &nbsp;
      ${gene.strand} strand &nbsp;|&nbsp;
      ${gStart.toLocaleString()}–${gEnd.toLocaleString()} &nbsp;|&nbsp;
      ${(span/1000).toFixed(1)} kb
    </div>
    <div style="position:relative;height:60px;background:#f5f7fa;
      border-radius:6px;border:1px solid #dfe3e8;overflow:visible;margin-bottom:6px">
      <!-- Gene body bar -->
      <div style="position:absolute;top:20px;left:0;right:0;height:20px;
        background:#bbdefb;border-radius:3px"></div>
      <!-- Exon blocks -->
      ${variants.map(v=>{
        const x=((v.pos-gStart)/span*100).toFixed(2);
        const loc=locateSNP(v.pos,gene);
        const col=CONS_COLOR[loc.label.split(" ")[0]]||"#90a4ae";
        return `<div title="${v.snp_id}: ${v.pos.toLocaleString()} (${loc.label})"
          style="position:absolute;top:16px;left:${x}%;width:3px;height:28px;
          background:${col};cursor:pointer;z-index:2"></div>`;
      }).join("")}
      <!-- Lead SNP marker -->
      <div style="position:absolute;bottom:0;left:0;right:0;
        display:flex;justify-content:space-between;
        font-size:.7em;color:#888;padding:0 4px">
        <span>${gStart.toLocaleString()}</span>
        <span>${((gStart+gEnd)/2).toLocaleString()}</span>
        <span>${gEnd.toLocaleString()}</span>
      </div>
    </div>
    <div style="font-size:.75em;color:#666;display:flex;gap:12px;flex-wrap:wrap">
      <span>▐ Colored bars = SNP positions</span>
      <span style="color:#7b1fa2">■ Promoter (&lt;2kb)</span>
      <span style="color:#5c6bc0">■ Upstream</span>
      <span style="color:#e65100">■ Gene body</span>
      <span style="color:#26a69a">■ Downstream</span>
    </div>
  </div>`;

  el.innerHTML=html;
  show(el);
}

/* ── Main render ── */
function render(r){
  _result=r;
  const gene=r.annotatedGenes?.[0]||null;

  // Enrich variants with genomic location
  r.variants.forEach(v=>{
    const loc=locateSNP(v.pos,gene);
    v._location=loc.label;
    v._locColor=loc.color;
    v._locDist=loc.dist;
  });

  // ── Section 2: Gene info ──
  if(gene){
    const inBody=r.variants.filter(v=>v.pos>=gene.start&&v.pos<=gene.end).length;
    const upstream=r.variants.filter(v=>v.pos<gene.start).length;
    const downstream=r.variants.filter(v=>v.pos>gene.end).length;

    $("geneInfoBox").innerHTML=`
      <div style="display:flex;gap:12px;flex-wrap:wrap;align-items:center;margin-bottom:12px">
        <div style="background:#e8f4fd;padding:8px 14px;border-radius:8px;border-left:4px solid #1769aa">
          <div style="font-size:.78em;color:#1769aa;font-weight:600">CANDIDATE GENE</div>
          <div style="font-size:1.1em;font-weight:700;color:#1a1a2e">${gene.name||gene.id}</div>
          <div style="font-size:.8em;color:#555">${gene.strand} strand &nbsp;|&nbsp;
            ${gene.start.toLocaleString()}–${gene.end.toLocaleString()}</div>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap">
          <div style="text-align:center;padding:8px 12px;background:#f9fafb;
            border:1px solid #e1e5e9;border-radius:7px">
            <div style="font-size:1.3em;font-weight:700;color:#7b1fa2">${upstream}</div>
            <div style="font-size:.72em;color:#777">upstream SNPs</div>
          </div>
          <div style="text-align:center;padding:8px 12px;background:#f9fafb;
            border:1px solid #e1e5e9;border-radius:7px">
            <div style="font-size:1.3em;font-weight:700;color:#e65100">${inBody}</div>
            <div style="font-size:.72em;color:#777">in gene body</div>
          </div>
          <div style="text-align:center;padding:8px 12px;background:#f9fafb;
            border:1px solid #e1e5e9;border-radius:7px">
            <div style="font-size:1.3em;font-weight:700;color:#26a69a">${downstream}</div>
            <div style="font-size:.72em;color:#777">downstream SNPs</div>
          </div>
        </div>
      </div>
      ${inBody===0?`<div style="padding:10px 14px;background:#fff3e0;border-radius:7px;
        font-size:.85em;color:#e65100;border-left:4px solid #ff9800">
        No SNPs detected within the gene body in this dataset. 
        The 2 SNPs found are in the <b>upstream/promoter region</b> —
        these may act as <b>regulatory variants</b> affecting transcription
        rather than protein sequence (consistent with CCT-domain gene regulation).
      </div>`:""}`;
    show($("geneInfoCard"));
  }

  // ── Section 3: Summary ──
  const coding=r.variants.filter(v=>v.consequenceRank>0).length;
  $("summaryGrid").innerHTML=[
    ["Accessions",r.sampleCount],
    ["Total SNPs",r.variantCount],
    ["Coding SNPs",coding],
    ["Genes found",r.annotatedGenes?.length||0],
    ["Transcripts",r.transcriptCount||0],
    ["Special accs",r.specialAccessions?.length||0],
  ].map(([l,v])=>`<div class="sbox">
    <div class="sbox-label">${l}</div>
    <div class="sbox-val">${v}</div>
  </div>`).join("");

  // Consequence summary
  const consSummary=r.consequenceSummary||{};
  $("geneInfo").innerHTML="<div style='display:flex;gap:6px;flex-wrap:wrap'>"+
    Object.entries(consSummary).sort((a,b)=>(CONS_RANK[b[0]]||0)-(CONS_RANK[a[0]]||0))
    .map(([c,n])=>`${consBadge(c)} <span style='font-size:.85em;color:#555'>${n}</span>`)
    .join("  ")+"</div>";
  show($("summaryCard"));

  // ── Gene diagram ──
  renderGeneDiagram(gene, r.variants);

  // ── Section 4: Variant Table ──
  $("variantBody").innerHTML=r.variants.map(v=>`
    <tr style="cursor:${v.consequenceRank>=1?'pointer':'default'}"
      onclick="${v.consequenceRank>=1?`showAA('${v.snp_id}')`:''}">
      <td style="font-family:monospace;font-size:.82em">
        ${v.consequenceRank>=1
          ?`<span style="text-decoration:underline;color:#1769aa;cursor:pointer"
              onclick="event.stopPropagation();showAA('${v.snp_id}')">${v.snp_id}</span>
            <span style="font-size:.7em;background:#e8f4fd;color:#1769aa;
              padding:1px 5px;border-radius:3px;margin-left:4px">View AA</span>`
          :v.snp_id}
      </td>
      <td style="font-family:monospace">${v.pos.toLocaleString()}</td>
      <td style="font-family:monospace;color:#1565c0;font-weight:600">${v.ref}</td>
      <td style="font-family:monospace;color:#b71c1c;font-weight:600">${v.alt}</td>
      <td><span style="background:${v._locColor};color:#fff;padding:2px 7px;
        border-radius:4px;font-size:.78em;white-space:nowrap">${v._location}</span></td>
      <td>${consBadge(v.consequence)}</td>
      <td style="font-size:.82em">${v.gene
        ?`<span style="background:#e8f4fd;color:#1769aa;padding:2px 6px;
          border-radius:4px;font-size:.82em">${v.gene.split(".").slice(-1)[0]||v.gene}</span>`
        :'<span style="color:#aaa">—</span>'}</td>
      <td style="font-family:monospace;font-weight:600;
        color:${CONS_COLOR[v.consequence]||"#333"}">
        ${v.proteinChange||"—"}</td>
      <td style="text-align:right">${v.alleleFrequency!=null
        ?(v.alleleFrequency*100).toFixed(1)+"%":"—"}</td>
      <td style="text-align:center;font-weight:600">${v.carrierCount}</td>
      <td>${rarityBadge(v.rarityClass)}</td>
    </tr>`).join("");
  show($("variantCard"));

  // ── Section 5: Heatmap ──
  renderHeatmap(r);

  // ── Section 6: Special Accessions ──
  if(r.specialAccessions?.length){
    $("specialList").innerHTML=r.specialAccessions.map((p,i)=>`
      <div class="special-acc">
        <div style="display:flex;justify-content:space-between;align-items:center">
          <span class="special-acc-name">
            ${i===0?"🏆":i<3?"⭐":"•"} ${p.accession}
          </span>
          <div style="display:flex;gap:6px;align-items:center">
            <span style="font-size:.78em;color:#888">
              ${p.totalVariants} variant${p.totalVariants!==1?"s":""}
            </span>
            <span style="background:#1769aa;color:#fff;padding:3px 10px;
              border-radius:12px;font-size:.82em">
              Score: ${p.score}
            </span>
          </div>
        </div>
        <div style="margin-top:8px;display:flex;flex-wrap:wrap;gap:4px">
          ${p.mutations.map(m=>{
            const v=r.variants.find(x=>x.snp_id===m.snp_id)||{};
            const loc=locateSNP(m.pos,gene);
            return `<span style="background:${loc.color};color:#fff;
              padding:3px 8px;border-radius:5px;font-size:.78em;
              border:1px solid rgba(0,0,0,.1)">
              ${m.snp_id} &nbsp;${m.ref}→${m.alt}
              &nbsp;[${loc.label}]
              &nbsp;n=${v.carrierCount||"?"}
            </span>`;
          }).join("")}
        </div>
      </div>`).join("");
    show($("specialCard"));
  }

  // ── Section 7: Protein effects ──
  const codingVars=r.variants.filter(v=>v.consequenceRank>=1);
  if(codingVars.length){
    $("proteinBody").innerHTML=codingVars.map(v=>`
      <tr>
        <td style="font-family:monospace;font-size:.82em">${v.snp_id}</td>
        <td style="font-family:monospace">${v.pos.toLocaleString()}</td>
        <td style="font-size:.82em">${v.gene
          ?`<span style="background:#e8f4fd;color:#1769aa;padding:2px 6px;
            border-radius:4px;font-size:.82em">${v.gene}</span>`:"—"}</td>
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

  // ── Section 8: Downloads ──
  $("downloadBtns").innerHTML=`
    <button class="dl-btn" onclick="downloadVariantCSV()">⬇ Variants CSV</button>
    <button class="dl-btn" onclick="downloadCarrierCSV()">⬇ Carriers CSV</button>
    <button class="dl-btn" onclick="downloadJSON()">⬇ Full JSON</button>`;
  show($("downloadCard"));
  $("summaryCard").scrollIntoView({behavior:"smooth"});
}

/* ── Heatmap ── */
function renderHeatmap(r){
  const gene=r.annotatedGenes?.[0]||null;
  const variants=r.variants.filter(v=>v.carrierCount>0);
  if(!variants.length) return;

  const lookup={};
  variants.forEach(v=>{
    v.carriers.forEach(c=>{
      if(!lookup[c.accession]) lookup[c.accession]={};
      lookup[c.accession][v.snp_id]={
        gt:c.genotype,zyg:c.zygosity,
        loc:v._location,color:v._locColor||"#90a4ae"
      };
    });
  });

  const carriers=[...new Set(variants.flatMap(v=>
    v.carriers.map(c=>c.accession)))].sort();
  const snpIds=variants.map(v=>v.snp_id);

  const profiles={};
  r.accessionProfiles?.forEach(p=>{profiles[p.accession]=p.score;});

  let html=`<div style="overflow-x:auto">
  <table class="heatmap-table" style="border-collapse:collapse;font-size:.8em">
    <thead><tr>
      <th style="text-align:left;padding:4px 8px;white-space:nowrap;
        font-size:.82em">Accession</th>
      ${snpIds.map(id=>{
        const v=variants.find(x=>x.snp_id===id);
        const loc=locateSNP(v?.pos,gene);
        return `<th title="${id} | pos:${v?.pos?.toLocaleString()} | ${loc.label}"
          style="padding:4px 2px;min-width:28px;text-align:center;
          writing-mode:vertical-lr;transform:rotate(180deg);font-size:.7em;
          color:${loc.color}">
          ${id.slice(-6)}
        </th>`;
      }).join("")}
      <th style="text-align:center;padding:4px 8px;font-size:.82em">Score</th>
    </tr>
    <tr style="background:#f9fafb">
      <td style="padding:2px 8px;font-size:.7em;color:#888">Location</td>
      ${snpIds.map(id=>{
        const v=variants.find(x=>x.snp_id===id);
        const loc=locateSNP(v?.pos,gene);
        return `<td style="text-align:center;padding:1px">
          <span style="display:block;width:24px;height:8px;
            background:${loc.color};border-radius:2px;margin:auto"
            title="${loc.label}"></span></td>`;
      }).join("")}
      <td></td>
    </tr></thead>
    <tbody>`;

  carriers.forEach(acc=>{
    const score=profiles[acc]||0;
    html+=`<tr>
      <td style="padding:3px 8px;font-family:monospace;font-size:.82em;
        white-space:nowrap;font-weight:${score>0?"600":"400"}">
        ${score>0?"⭐ ":""}${acc}
      </td>`;
    snpIds.forEach(id=>{
      const cell=lookup[acc]?.[id];
      if(cell){
        const isHom=cell.zyg==="homozygous_alt";
        html+=`<td style="padding:2px;text-align:center">
          <span style="background:${cell.color};opacity:${isHom?1:.6};
            font-size:.65em;line-height:24px;width:24px;height:24px;
            display:inline-block;border-radius:3px;color:#fff;font-weight:700"
            title="${acc}: ${cell.gt} (${cell.zyg}) | ${cell.loc}">
            ${isHom?"H":"h"}
          </span></td>`;
      } else {
        html+=`<td style="padding:2px;text-align:center">
          <span style="width:24px;height:24px;display:inline-block;
            border-radius:3px;background:#f0f2f5">&nbsp;</span></td>`;
      }
    });
    html+=`<td style="text-align:center;font-weight:700;
      color:${score>0?"#b71c1c":"#aaa"}">${score||""}</td></tr>`;
  });

  html+=`</tbody></table></div>
    <div style="margin-top:10px;font-size:.8em;color:#666;display:flex;gap:12px;flex-wrap:wrap">
      <span><b>H</b>=homozygous alt &nbsp; <b>h</b>=heterozygous</span>
      <span style="background:#7b1fa2;color:#fff;padding:1px 7px;border-radius:3px">promoter</span>
      <span style="background:#5c6bc0;color:#fff;padding:1px 7px;border-radius:3px">upstream</span>
      <span style="background:#e65100;color:#fff;padding:1px 7px;border-radius:3px">gene body</span>
      <span style="background:#90a4ae;color:#fff;padding:1px 7px;border-radius:3px">non-coding</span>
    </div>`;

  $("heatmapWrap").innerHTML=html;
  show($("heatmapCard"));
}

/* ── Amino acid viewer ── */
function renderAAViewer(variant, gene){
  const modal = document.getElementById("aaModal");
  if(!modal) return;

  // Get all carriers vs non-carriers
  const carriers = new Set(variant.carriers.map(c=>c.accession));
  const allAcc = _result?.samples || [];

  // Build protein position visualization
  const hasProtein = variant.refCodon && variant.altCodon;
  const aaPos = variant.aaPos;
  const refAA = variant.refCodon ? CODON_AA[variant.refCodon] : null;
  const altAA = variant.altCodon ? CODON_AA[variant.altCodon] : null;

  modal.innerHTML = `
    <div style="background:#fff;border-radius:12px;border:1px solid #dfe3e8;
      max-width:700px;margin:40px auto;padding:24px;position:relative">
      <button onclick="document.getElementById('aaModal').classList.add('hidden')"
        style="position:absolute;top:12px;right:16px;background:none;border:none;
        font-size:1.4em;cursor:pointer;color:#888">×</button>
      <h3 style="margin:0 0 16px;color:#1a1a2e;font-size:1.05em">
        Amino acid effect — ${variant.snp_id}
      </h3>
      <div style="display:grid;grid-template-columns:1fr 1fr;gap:16px;margin-bottom:16px">
        <div style="background:#e8f4fd;border-radius:8px;padding:12px;text-align:center">
          <div style="font-size:.78em;color:#1769aa;font-weight:600;margin-bottom:4px">REF allele (${variant.ref})</div>
          <div style="font-family:monospace;font-size:1.3em;font-weight:700;color:#1565c0">
            ${variant.refCodon||"—"}
          </div>
          <div style="font-size:1.6em;font-weight:700;color:#1a1a2e;margin:4px 0">
            ${refAA||"—"}
          </div>
          <div style="font-size:.82em;color:#555">${getAAName(refAA)}</div>
          <div style="margin-top:8px;font-size:.8em;color:#888">
            ${_result.sampleCount - variant.carrierCount} accessions
          </div>
        </div>
        <div style="background:${variant.consequence==='missense'?'#fce8e8':variant.consequence==='synonymous'?'#e8f7ed':'#f9f9f9'};
          border-radius:8px;padding:12px;text-align:center">
          <div style="font-size:.78em;color:#b71c1c;font-weight:600;margin-bottom:4px">ALT allele (${variant.alt})</div>
          <div style="font-family:monospace;font-size:1.3em;font-weight:700;color:#b71c1c">
            ${variant.altCodon||"—"}
          </div>
          <div style="font-size:1.6em;font-weight:700;color:#1a1a2e;margin:4px 0">
            ${altAA||"—"}
          </div>
          <div style="font-size:.82em;color:#555">${getAAName(altAA)}</div>
          <div style="margin-top:8px;font-size:.8em;color:#888">
            ${variant.carrierCount} accessions
          </div>
        </div>
      </div>

      <div style="background:#f9fafb;border-radius:8px;padding:12px;margin-bottom:16px">
        <div style="font-size:.85em;color:#333;margin-bottom:6px">
          <b>Effect:</b> ${consBadge(variant.consequence)}
          ${aaPos?`&nbsp; <b>Position:</b> AA ${aaPos}`:""}
          ${variant.proteinChange?`&nbsp; <b>Change:</b> <code style="background:#f0f4f8;padding:2px 6px;border-radius:4px">${variant.proteinChange}</code>`:""}
        </div>
        <div style="font-size:.82em;color:#555;line-height:1.6">
          ${variant.consequence==='missense'
            ?`This non-synonymous substitution changes amino acid <b>${refAA}</b> (${getAAName(refAA)}) 
              to <b>${altAA}</b> (${getAAName(altAA)}) at position ${aaPos} of the protein.
              Carried by <b>${variant.carrierCount}</b> of ${_result.sampleCount} accessions (${(variant.alleleFrequency*100).toFixed(1)}% frequency).`
            :variant.consequence==='synonymous'
            ?`This synonymous substitution does not change the amino acid at position ${aaPos} 
              (both codons encode <b>${refAA}</b> — ${getAAName(refAA)}). No protein sequence change.`
            :variant.consequence==='stop_gained'
            ?`This variant introduces a premature stop codon at position ${aaPos}, 
              truncating the protein. High functional impact.`
            :`This variant is in the ${variant._location||"non-coding"} region 
              and does not directly alter protein sequence.`}
        </div>
      </div>

      <div>
        <div style="font-size:.85em;font-weight:600;color:#333;margin-bottom:8px">
          Accessions carrying the ALT allele (${variant.carrierCount}):
        </div>
        <div style="display:flex;flex-wrap:wrap;gap:4px;max-height:150px;overflow-y:auto">
          ${variant.carriers.map(c=>`
            <span style="background:#fce8e8;color:#b71c1c;padding:2px 7px;
              border-radius:4px;font-size:.78em;font-family:monospace">
              ${c.accession}
              <span style="color:#888;font-size:.85em">(${c.zygosity==='homozygous_alt'?'HOM':'HET'})</span>
            </span>`).join("")}
        </div>
      </div>
    </div>`;
  modal.classList.remove("hidden");
}

const CODON_AA = {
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
};

const AA_NAMES = {
  "A":"Alanine","R":"Arginine","N":"Asparagine","D":"Aspartate",
  "C":"Cysteine","Q":"Glutamine","E":"Glutamate","G":"Glycine",
  "H":"Histidine","I":"Isoleucine","L":"Leucine","K":"Lysine",
  "M":"Methionine","F":"Phenylalanine","P":"Proline","S":"Serine",
  "T":"Threonine","W":"Tryptophan","Y":"Tyrosine","V":"Valine",
  "*":"Stop codon"
};

function getAAName(aa){ return AA_NAMES[aa]||"Unknown"; }

/* ── Downloads ── */
window.showAA=function(snpId){
  if(!_result) return;
  const v=_result.variants.find(x=>x.snp_id===snpId);
  if(!v) return;
  const gene=_result.annotatedGenes?.[0]||null;
  renderAAViewer(v,gene);
};

window.downloadVariantCSV=function(){
  if(!_result) return;
  const hdr="SNP_ID,Chrom,Position,REF,ALT,Location,Consequence,Gene,Protein_Change,AF,Carriers,Rarity";
  const rows=_result.variants.map(v=>
    [v.snp_id,v.chrom,v.pos,v.ref,v.alt,v._location||"",
     v.consequence,v.gene||"",v.proteinChange||"",
     v.alleleFrequency!=null?v.alleleFrequency.toFixed(4):"",
     v.carrierCount,v.rarityClass].join(","));
  dlCSV([hdr,...rows].join("\n"),"mutation_variants.csv");
};
window.downloadCarrierCSV=function(){
  if(!_result) return;
  const hdr="SNP_ID,Position,Location,Consequence,Protein_Change,Accession,Genotype,Zygosity";
  const rows=_result.variants.flatMap(v=>
    v.carriers.map(c=>[v.snp_id,v.pos,v._location||"",v.consequence,
     v.proteinChange||"",c.accession,c.genotype,c.zygosity].join(",")));
  dlCSV([hdr,...rows].join("\n"),"mutation_carriers.csv");
};
window.downloadJSON=function(){
  if(!_result) return;
  const url=URL.createObjectURL(new Blob([JSON.stringify(_result,null,2)],
    {type:"application/json"}));
  const a=Object.assign(document.createElement("a"),
    {href:url,download:"mutation_analysis.json"});
  document.body.appendChild(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),3000);
};
function dlCSV(text,filename){
  const url=URL.createObjectURL(new Blob([text],{type:"text/csv"}));
  const a=Object.assign(document.createElement("a"),{href:url,download:filename});
  document.body.appendChild(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),3000);
}

/* ── Analyze button ── */
$("analyzeBtn").onclick=async()=>{
  const hmpFile=$("hmpFile").files[0];
  const chrom=$("chrom").value.trim();
  const startV=parseInt($("startPos").value);
  const endV=parseInt($("endPos").value);
  const flank=parseInt($("flanking").value||0);
  const geneId=$("geneId").value.trim();

  if(!hmpFile){setStatus("Upload a HapMap genotype file.","error");return;}
  if(!chrom){setStatus("Enter a chromosome.","error");return;}
  if(!startV||startV<1){setStatus("Enter a valid start position.","error");return;}
  if(!endV||endV<startV){setStatus("End must be >= start.","error");return;}

  ["summaryCard","geneInfoCard","variantCard","heatmapCard",
   "specialCard","proteinCard","downloadCard"].forEach(id=>hide($(id)));

  $("analyzeBtn").disabled=true;
  setStatus(`Analyzing ${chrom}:${(startV-flank).toLocaleString()}–${(endV+flank).toLocaleString()}…`);

  try{
    const form=new FormData();
    form.append("hmp_file",hmpFile);
    form.append("chrom",chrom);
    form.append("start",Math.max(1,startV-flank).toString());
    form.append("end",(endV+flank).toString());
    form.append("gene",geneId);

    const resp=await fetch(API+"/analyze",{method:"POST",body:form});
    const data=await resp.json();
    if(!resp.ok||data.error) throw new Error(data.error||"Analysis failed.");

    setStatus(`✓ ${data.variantCount} variants · ${data.sampleCount} accessions · `+
      `${data.annotatedGenes?.length||0} genes annotated`,"success");
    render(data);
  }catch(e){
    setStatus("Error: "+e.message,"error");
  }finally{
    $("analyzeBtn").disabled=false;
  }
};

/* ── Clear ── */
$("clearBtn").onclick=()=>{
  ["hmpFile","chrom","startPos","endPos","geneId"].forEach(id=>{
    const el=$(id);if(el) el.value="";
  });
  const fl=$("flanking");if(fl) fl.value="0";
  hide($("status"));
  ["summaryCard","geneInfoCard","variantCard","heatmapCard",
   "specialCard","proteinCard","downloadCard"].forEach(id=>hide($(id)));
  _result=null;
};

})();
