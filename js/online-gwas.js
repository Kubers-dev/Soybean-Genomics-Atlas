/* ============================================================
   Soybean Genomics Atlas — Online GWAS
   Sections 4 (summary), 5 (inline plots), 6 (downloads + ZIP)
   ============================================================ */
(() => {
  "use strict";

  const API_BASE = "";
  const RUNS_BASE = "/gwas_runs";
  const GITHUB_R = "https://raw.githubusercontent.com/Kubers-dev/Soybean-Genomics-Atlas/main/GWAS_R_EDITOR.R";

  const $ = id => document.getElementById(id);
  const statusEl      = $("status");
  const resultsCard   = $("resultsCard");
  const plotsCard     = $("plotsCard");
  const downloadsCard = $("downloadsCard");
  const summaryEl     = $("summary");
  const plotsEl       = $("plots");
  const downloadsEl   = $("downloads");

  function setStatus(msg, type = "") {
    statusEl.textContent = msg;
    statusEl.className   = "status" + (type ? " " + type : "");
  }
  function show(el) { el.classList.remove("hidden"); }
  function hide(el) { el.classList.add("hidden"); }
  function humanSize(b) {
    if (b < 1024) return b + " B";
    if (b < 1048576) return (b/1024).toFixed(1) + " KB";
    return (b/1048576).toFixed(1) + " MB";
  }
  function classifyFile(name) {
    const n = name.toLowerCase();
    if (n.endsWith(".jpg") || n.endsWith(".png")) return "plot";
    if (n.endsWith(".csv"))  return "csv";
    if (n.endsWith(".txt") || n.endsWith(".log")) return "text";
    if (n.endsWith(".rdata") || n.endsWith(".bin") ||
        n.endsWith(".desc")  || n.endsWith(".ind") ||
        n.endsWith(".map")   || n.endsWith(".phe")) return "binary";
    return "other";
  }
  function plotLabel(name) {
    const labels = {
      "Cir_Manhtn":           "Circular Manhattan",
      "Multi-tracks_Manhtn":  "Multi-Model Manhattan",
      "Multi-tracks_QQplot":  "Multi-Model QQ Plot",
      "SNP-Density":          "SNP Density",
      "PCA_2D":               "PCA 2D",
      "Phe_Dist":             "Phenotype Distribution",
    };
    for (const [k,v] of Object.entries(labels)) {
      if (name.includes(k)) return v;
    }
    return name.replace(/\.[^.]+$/,"")
      .replace(/Count\./g,"").replace(/GLM\./g,"GLM · ")
      .replace(/MLM\./g,"MLM · ").replace(/FarmCPU\./g,"FarmCPU · ")
      .replace(/Cir_Manhtn\./g,"Circular Manhattan · ")
      .replace(/Multi-tracks_/g,"Multi-Model · ")
      .replace(/\./g," · ").replace(/-/g," ").trim();
  }

  /* ── render all three result sections ── */
  function renderResults(result) {
    const { run_id, runtime_seconds, files, stdout } = result;

    const indM   = stdout.match(/Individuals:\s*(\d+)/);
    const marM   = stdout.match(/Markers:\s*(\d+)/);
    const trM    = stdout.match(/Traits:\s*(\d+)/);
    const trNM   = stdout.match(/Traits detected:\s*\n\[1\] "([^"]+)"/);

    /* Section 4 — summary */
    summaryEl.innerHTML = `
      <div class="summary-grid">
        <div class="summary-box">
          <div class="summary-label">Individuals</div>
          <div class="summary-value">${indM ? indM[1] : "—"}</div>
        </div>
        <div class="summary-box">
          <div class="summary-label">Markers (SNPs)</div>
          <div class="summary-value">${marM ? Number(marM[1]).toLocaleString() : "—"}</div>
        </div>
        <div class="summary-box">
          <div class="summary-label">Traits analyzed</div>
          <div class="summary-value">${trM ? trM[1] : "—"}</div>
        </div>
        <div class="summary-box">
          <div class="summary-label">Runtime</div>
          <div class="summary-value">${runtime_seconds}s</div>
        </div>
        <div class="summary-box">
          <div class="summary-label">Output files</div>
          <div class="summary-value">${files.length}</div>
        </div>
        <div class="summary-box">
          <div class="summary-label">Trait(s)</div>
          <div class="summary-value" style="font-size:.95em">${trNM ? trNM[1] : "—"}</div>
        </div>
      </div>
      <div style="margin-top:10px;color:#666;font-size:.85em">Run ID: <code>${run_id}</code></div>`;
    show(resultsCard);

    /* Section 5 — inline plots */
    plotsEl.innerHTML = "";
    // Keep only CMplot-generated plots
    const CMPLOT_PREFIXES=["Rect_Manhtn.","QQplot.","Cir_Manhtn.","Marker_Density.","Multi-tracks_Manhtn.","Multi-traits_Manhtn.","Multi-tracks_QQplot."];
    const isCMplot=f=>CMPLOT_PREFIXES.some(p=>f.name.startsWith(p));
    const plots=files.filter(f=>classifyFile(f.name)==="plot"&&isCMplot(f));
    const plotOrder = ["SNP-Density","PCA","Phe_Dist","Circular-Manhattan",
      "Rectangular-Manhattan","Multracks-Manhattan","Multraits-Manhattan",
      "QQplot","Multracks-QQplot","Multraits-QQplot"];
    [...plots].sort((a,b) => {
      const ai = plotOrder.findIndex(k => a.name.includes(k));
      const bi = plotOrder.findIndex(k => b.name.includes(k));
      return (ai<0?99:ai)-(bi<0?99:bi);
    }).forEach(f => {
      const imgUrl = `${RUNS_BASE}/${run_id}/results/${f.path}`;
      const div = document.createElement("div");
      div.className = "plot-card";
      div.innerHTML = `
        <div class="plot-title">${plotLabel(f.name)}</div>
        <img src="${imgUrl}" alt="${f.name}" loading="lazy"
             onerror="this.style.display='none'">
        <div style="margin-top:8px">
          <a href="${imgUrl}" download="${f.name}"
             style="font-size:.85em;color:#1769aa;text-decoration:none">
            ⬇ Download image
          </a>
        </div>`;
      plotsEl.appendChild(div);
    });
    show(plotsCard);

    /* Section 6 — downloads */
    downloadsEl.innerHTML = "";

    /* Download All ZIP */
    const zipRow = document.createElement("div");
    zipRow.style.cssText = "grid-column:1/-1;margin-bottom:16px";
    zipRow.innerHTML = `
      <button id="downloadAllBtn" type="button"
        style="background:#176b35;font-size:1em;padding:14px 28px">
        ⬇ Download All Results (ZIP)
      </button>
      <span id="zipStatus" style="margin-left:14px;color:#555;font-size:.9em"></span>`;
    downloadsEl.appendChild(zipRow);
    document.getElementById("downloadAllBtn").onclick = () => downloadAllZip(run_id, files);

    /* CSV group */
    const csvFiles = files.filter(f => classifyFile(f.name)==="csv");
    if (csvFiles.length) {
      const g = document.createElement("div");
      g.className = "result-group";
      g.innerHTML = "<h3>📊 GWAS Result Tables (CSV)</h3>" +
        csvFiles.map(f=>`
          <a class="result-link"
             href="${RUNS_BASE}/${run_id}/results/${f.path}"
             download="${f.name}">
            ⬇ ${f.name}
            <span style="color:#999;font-size:.82em;margin-left:6px">${humanSize(f.size)}</span>
          </a>`).join("");
      downloadsEl.appendChild(g);
    }

    /* Plots group */
    if (plots.length) {
      const g = document.createElement("div");
      g.className = "result-group";
      g.innerHTML = "<h3>🖼 Plot Images (JPG)</h3>" +
        plots.map(f=>`
          <a class="result-link"
             href="${RUNS_BASE}/${run_id}/results/${f.path}"
             download="${f.name}">
            ⬇ ${f.name}
            <span style="color:#999;font-size:.82em;margin-left:6px">${humanSize(f.size)}</span>
          </a>`).join("");
      downloadsEl.appendChild(g);
    }

    /* Other files */
    const others = files.filter(f => !["plot","binary"].includes(classifyFile(f.name)));
    if (others.length) {
      const g = document.createElement("div");
      g.className = "result-group";
      g.innerHTML = "<h3>📁 Other Files</h3>" +
        others.map(f=>`
          <a class="result-link"
             href="${RUNS_BASE}/${run_id}/results/${f.path}"
             download="${f.name}">
            ⬇ ${f.name}
            <span style="color:#999;font-size:.82em;margin-left:6px">${humanSize(f.size)}</span>
          </a>`).join("");
      downloadsEl.appendChild(g);
    }

    show(downloadsCard);
    resultsCard.scrollIntoView({ behavior: "smooth" });
  }

  /* ── ZIP download ── */
  async function downloadAllZip(run_id, files) {
    const btn  = document.getElementById("downloadAllBtn");
    const stat = document.getElementById("zipStatus");
    btn.disabled = true;
    stat.textContent = "Fetching files...";
    try {
      const zip = new JSZip();
      const toGet = files.filter(f => classifyFile(f.name) !== "binary" ||
                                      f.name.endsWith(".map") || f.name.endsWith(".phe"));
      let done = 0;
      await Promise.all(toGet.map(async f => {
        const r = await fetch(`${RUNS_BASE}/${run_id}/results/${f.path}`);
        if (!r.ok) return;
        zip.file(f.path, await r.arrayBuffer());
        stat.textContent = `Fetching... ${++done}/${toGet.length}`;
      }));
      stat.textContent = "Building ZIP...";
      const blob = await zip.generateAsync({ type:"blob", compression:"DEFLATE", compressionOptions:{level:6} });
      const url  = URL.createObjectURL(blob);
      const a    = Object.assign(document.createElement("a"), { href:url, download:`GWAS_Results_${run_id}.zip` });
      document.body.appendChild(a); a.click(); a.remove();
      setTimeout(()=>URL.revokeObjectURL(url), 8000);
      stat.textContent = `✓ Downloaded (${humanSize(blob.size)})`;
      stat.style.color = "#176b35";
    } catch(e) {
      stat.textContent = "ZIP failed: " + e.message;
      stat.style.color = "#9b111e";
    } finally { btn.disabled = false; }
  }

  /* ── LOCAL R GWAS PACKAGE button ── */
  const localButton = $("localRBtn");
  if (localButton) {
    localButton.onclick = async () => {
      const phe = $("phenotype").files[0];
      const gen = $("genotype").files[0];
      if (!phe || !gen) { setStatus("Select both files first.", "error"); return; }
      if (typeof JSZip === "undefined") { setStatus("JSZip not loaded. Refresh.", "error"); return; }
      localButton.disabled = true;
      setStatus("Preparing local R package...");
      try {
        const rResp = await fetch(GITHUB_R, { cache:"no-store" });
        if (!rResp.ok) throw new Error("Cannot fetch GWAS_R_EDITOR.R from GitHub (status " + rResp.status + ").");
        const masterR = await rResp.text();
        const ext = n => (n.toLowerCase().match(/(\.[a-z0-9.]+)$/)||[""])[0];
        const launcher = `options(repos=c(CRAN="https://cloud.r-project.org"))
required<-c("rMVP","readxl","data.table","bigmemory")
missing<-required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,dependencies=TRUE)
root<-normalizePath(getwd(),winslash="/")
phe<-list.files(root,pattern="^PHENOTYPE_INPUT",ignore.case=TRUE,full.names=TRUE)[1]
gen<-list.files(root,pattern="^GENOTYPE_INPUT",ignore.case=TRUE,full.names=TRUE)[1]
outdir<-file.path(root,"GWAS_RESULTS")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
code<-readLines(file.path(root,"GWAS_R_EDITOR.R"),warn=FALSE)
repl<-function(code,nm,val){i<-grep(paste0("^\\\\s*",nm,"\\\\s*<-"),code)[1];code[i]<-paste0(nm,' <- "',val,'"');code}
code<-repl(code,"PHENOTYPE_FILE",phe)
code<-repl(code,"GENOTYPE_FILE",gen)
code<-repl(code,"OUTPUT_DIR",outdir)
writeLines(code,file.path(root,"GWAS_EXECUTION.R"))
source(file.path(root,"GWAS_EXECUTION.R"),echo=TRUE)
message("DONE. Results: ",outdir)`;
        const bat = `@echo off\ntitle Soybean Atlas GWAS\ncd /d "%~dp0"\nwhere Rscript >nul 2>&1 || (echo Install R from https://cran.r-project.org && pause && exit /b 1)\nRscript --vanilla Run_Online_GWAS.R\nif errorlevel 1 (echo FAILED && pause && exit /b 1)\necho DONE - results in GWAS_RESULTS\\ && pause`;
        const zip = new JSZip();
        zip.file("PHENOTYPE_INPUT"+ext(phe.name), await phe.arrayBuffer());
        zip.file("GENOTYPE_INPUT"+ext(gen.name),  await gen.arrayBuffer());
        zip.file("GWAS_R_EDITOR.R",   masterR);
        zip.file("Run_Online_GWAS.R", launcher);
        zip.file("RUN_GWAS.bat",      bat);
        setStatus("Building package ZIP...");
        const blob = await zip.generateAsync({ type:"blob", compression:"DEFLATE" });
        const url  = URL.createObjectURL(blob);
        const a    = Object.assign(document.createElement("a"),{href:url,download:"Soybean_Atlas_Local_R_GWAS.zip"});
        document.body.appendChild(a); a.click(); a.remove();
        setTimeout(()=>URL.revokeObjectURL(url),5000);
        setStatus("✓ Local GWAS package downloaded. Extract and double-click RUN_GWAS.bat.", "success");
      } catch(e) {
        setStatus("Failed: " + e.message, "error");
      } finally { localButton.disabled = false; }
    };
  }


  /* ── Significant SNPs Table ── */
  async function renderSignificantSNPs(result) {
    const card    = document.getElementById("sigSnpsCard");
    const content = document.getElementById("sigSnpsContent");
    if (!card || !content) return;
    const { run_id, files } = result;
    const csvFiles = files.filter(f => f.name.endsWith(".csv") &&
      !f.name.startsWith("phenotype") && !f.name.startsWith("runtime"));
    if (!csvFiles.length) return;
    content.innerHTML = "<p style='color:#666'>Loading significant SNPs...</p>";
    show(card);
    try {
      const t1El  = document.getElementById("threshold1");
      const userT = t1El && t1El.value.trim() ? parseFloat(t1El.value) : null;
      let allRows = [], bonf = null;
      const modelColors = {GLM:"#1769aa", MLM:"#2e7d32", FarmCPU:"#b71c1c"};
      const chromLabel  = c => { const m=c.match(/GM(\d+)$/); return m?"Chr"+parseInt(m[1]):c; };

      for (const f of csvFiles) {
        const url  = `${RUNS_BASE}/${run_id}/results/${f.path}`;
        const resp = await fetch(url);
        if (!resp.ok) continue;
        const text   = await resp.text();
        const lines2 = text.trim().split("\n");
        const header = lines2[0].replace(/"/g,"").split(",");
        const snpI   = header.indexOf("SNP");
        const chrI   = header.indexOf("CHROM");
        const posI   = header.indexOf("POS");
        const pI     = header.length - 1;
        const model  = header[pI].split(".").pop();
        // Extract trait name from p-value column: e.g. "Count.GLM" -> "Count"
        const parts = header[pI].split(".");
        const trait = parts.length > 1 ? parts.slice(0,-1).join(".") : header[pI];
        const rows   = lines2.slice(1).map(l2 => {
          const c = l2.replace(/"/g,"").split(",");
          return {SNP:c[snpI], CHROM:c[chrI], POS:parseInt(c[posI]),
                  P:parseFloat(c[pI]), Model:model, Trait:trait};
        }).filter(r => !isNaN(r.P) && r.SNP);
        if (!bonf) bonf = 0.05 / rows.length;
        // Use user primary if set, else secondary threshold (1e-4) for display
        const t2El = document.getElementById("threshold2");
        const secT = t2El && t2El.value.trim() ? parseFloat(t2El.value) : 1e-4;
        const cut  = (userT !== null && !isNaN(userT)) ? userT : secT;
        const sigRows = rows.filter(r => r.P <= cut).map(r => ({
          ...r,
          PassesBonf: r.P <= bonf
        }));
        allRows = allRows.concat(sigRows);
      }
      allRows.sort((a,b) => a.P - b.P);
      if (!allRows.length) {
        content.innerHTML = `<p style="color:#666;padding:12px">No SNPs passed threshold
          (Bonferroni = ${bonf ? bonf.toExponential(2) : "N/A"}).</p>`;
        return;
      }
      const trs = allRows.map((r,i) => `<tr style="background:${i%2?"#f8f9fa":"#fff"}">
        <td style="padding:8px 12px;font-family:monospace;font-size:.88em">${r.SNP}</td>
        <td style="padding:8px 12px;text-align:center">${chromLabel(r.CHROM)}</td>
        <td style="padding:8px 12px;text-align:right;font-family:monospace">${r.POS.toLocaleString()}</td>
        <td style="padding:8px 12px;text-align:right;font-family:monospace;font-weight:600;color:#b71c1c">${r.P.toExponential(3)}</td>
        <td style="padding:8px 12px;text-align:center">
          <span style="background:${modelColors[r.Model]||"#555"};color:#fff;
            padding:2px 8px;border-radius:4px;font-size:.82em">${r.Model}</span>
        </td></tr>`).join("");
      content.innerHTML = `
        <div style="margin-bottom:10px;display:flex;justify-content:space-between;
          align-items:center;flex-wrap:wrap;gap:8px">
          <span style="color:#555;font-size:.9em">
            ${allRows.length} significant SNP${allRows.length>1?"s":""}
            &nbsp;|&nbsp; Bonferroni threshold: ${bonf ? bonf.toExponential(2) : ""}
          </span>
          <button onclick="downloadSigSNPsCSV()" type="button"
            style="background:#1769aa;color:#fff;border:0;padding:7px 16px;
              border-radius:6px;font-size:.85em;cursor:pointer">
            ⬇ Download Significant SNPs (CSV)
          </button>
        </div>
        <div style="overflow-x:auto">
          <table style="width:100%;border-collapse:collapse;font-size:.9em">
            <thead><tr style="background:#f0f4f8;border-bottom:2px solid #dfe3e8">
              <th style="padding:10px 12px;text-align:left">SNP ID</th>
              <th style="padding:10px 12px;text-align:center">Chromosome</th>
              <th style="padding:10px 12px;text-align:right">Position (bp)</th>
              <th style="padding:10px 12px;text-align:right">P-value</th>
              <th style="padding:10px 12px;text-align:center">Model</th>
              <th style="padding:10px 12px;text-align:left">Trait</th>
              <th style="padding:10px 12px;text-align:center">Significance</th>
            </tr></thead>
            <tbody>${trs}</tbody>
          </table>
        </div>`;
      window._sigSnpsData = allRows;
    } catch(e) {
      content.innerHTML = `<p style="color:#9b111e">Error: ${e.message}</p>`;
    }
  }

  window.downloadSigSNPsCSV = function() {
    const data = window._sigSnpsData;
    if (!data || !data.length) return;
    const csv = ["SNP,Chromosome,Position,P_value,Model,Trait",
      ...data.map(r => `${r.SNP},${r.CHROM},${r.POS},${r.P},${r.Model},${r.Trait||""}`)
    ].join("\n");
    const url = URL.createObjectURL(new Blob([csv],{type:"text/csv"}));
    const a   = Object.assign(document.createElement("a"),
      {href:url, download:"Significant_SNPs.csv"});
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(()=>URL.revokeObjectURL(url),3000);
  };

  /* ── RUN R CODE button ── */
  const runRButton = $("runRBtn");
  if (!runRButton) return;

  runRButton.onclick = async () => {
    const pheInput = $("phenotype");
    const genInput = $("genotype");
    if (!pheInput?.files.length) { setStatus("Select a phenotype file first.", "error"); return; }
    if (!genInput?.files.length)  { setStatus("Select a genotype file first.",  "error"); return; }

    hide(resultsCard); hide(plotsCard); hide(downloadsCard);
    summaryEl.innerHTML = plotsEl.innerHTML = downloadsEl.innerHTML = "";
    runRButton.disabled = true;
    setStatus("Connecting to Online GWAS server...");

    try {
      /* health check */
      const hResp = await fetch("/health", { cache:"no-store" });
      if (!hResp.ok) throw new Error("GWAS server not responding. Run: python3 gwas_server.py");
      const h = await hResp.json();
      if (!h.r_script || !h.rscript)
        throw new Error("Rscript or GWAS_R_EDITOR.R missing on server.");

      setStatus("Server connected. Fetching R script from GitHub...");

      /* fetch R code */
      const cResp = await fetch(GITHUB_R, { cache:"no-store" });
      if (!cResp.ok)
        throw new Error("Cannot load GWAS_R_EDITOR.R from GitHub (status "+cResp.status+"). Is the repo public?");
      const masterR = await cResp.text();

      setStatus("Files uploaded. GWAS running (GLM + MLM + FarmCPU)…\nTypically 30–120 seconds.");

      /* submit */
      const form = new FormData();
      form.append("phenotype", pheInput.files[0]);
      form.append("genotype",  genInput.files[0]);
      form.append("code", new Blob([masterR],{type:"text/plain"}), "GWAS_R_EDITOR.R");

      const rResp  = await fetch("/run-r", { method:"POST", body:form });
      const result = await rResp.json();

      if (!rResp.ok || result.status !== "ok") {
        const detail = result.stderr
          ? "\n\nR stderr (last 1500 chars):\n" + result.stderr.slice(-1500)
          : (result.error || "R execution failed.");
        throw new Error(detail);
      }

      setStatus(`✓ GWAS completed in ${result.runtime_seconds}s — ${result.files.length} files generated.`, "success");
      renderResults(result);
      await renderSignificantSNPs(result);

    } catch(e) {
      setStatus("GWAS failed: " + e.message, "error");
      console.error(e);
    } finally {
      runRButton.disabled = false;
    }
  };

})();
