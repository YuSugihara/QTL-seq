/* QC Metrics, Auto-Parameter Provenance & Diagnostics Dashboard for SNPindexViewer */
(function (root) {
  "use strict";

  function esc(s) {
    if (root.SNPindexViewer && root.SNPindexViewer.Utils) {
      return root.SNPindexViewer.Utils.escHtml(s);
    }
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function fmtInt(n) {
    return Number.isFinite(Number(n)) ? Number(n).toLocaleString("en-US") : "—";
  }

  function fmtNum(n) {
    return (n !== null && n !== undefined && n !== "" && Number.isFinite(Number(n))) ? String(Number(n)) : "—";
  }

  function fmtPct(x) {
    return Number.isFinite(Number(x)) ? `${(Number(x) * 100).toFixed(2)}%` : "—";
  }

  function renderQcPanel(container, dataset, analysis, onCopyCmd) {
    if (!container) return;
    const summary = dataset.summary || null;
    const qc = dataset.qc || null;

    if (!summary && !qc) {
      container.innerHTML = `
        <div class="qc-empty-card">
          <h4>Legacy v2 or Standalone TSV Input Detected</h4>
          <p class="muted">No v3 <code>summary.json</code> or <code>qc/qc_metrics.json</code> was found in this folder. Interactive plots, live sliding-window tuning, and candidate interval detection remain fully available in the <strong>Genome Explorer</strong> view.</p>
          <p class="muted">Active dataset counts: <strong>${fmtInt(dataset.variants.length)}</strong> loaded variants across <strong>${fmtInt(dataset.chroms.length)}</strong> contigs.</p>
        </div>
      `;
      return;
    }

    const diag = (qc && qc.diagnostics) || {};
    const warnings = Array.isArray(diag.warnings) ? diag.warnings : [];
    const status = diag.status || (warnings.length ? "warn" : "ok");
    const bannerCls = warnings.length ? "qc-banner-warn" : "qc-banner-ok";
    const bannerTitle = warnings.length
      ? `${warnings.length} Parameter / QC Warning${warnings.length > 1 ? "s" : ""} (${esc(status)})`
      : "All QC & Auto-Parameter Checks Passed";

    const fsum = (qc && qc.filter_summary) || (summary && summary.filter_summary) || {};
    const totalVcf = fsum.total_vcf_records || dataset.variants.length;
    const keptVars = fsum.kept_variants || dataset.variants.length;
    const keptSnps = fsum.kept_snps ?? null;
    const keptIndels = fsum.kept_indels ?? null;

    const req = (summary && summary.parameters_requested) || {};
    const res = (summary && summary.parameters_resolved) || (qc && qc.resolved_parameters) || {};
    const reasons = (summary && summary.auto_parameter_reasons) || (qc && qc.auto_parameter_reasons) || {};
    const paramKeys = Array.from(new Set([...Object.keys(req), ...Object.keys(res)]));

    const paramRows = paramKeys.map((k) => {
      const rq = req[k] === undefined || req[k] === null ? "—" : String(req[k]);
      const rs = res[k] === undefined || res[k] === null ? "—" : String(res[k]);
      const rsn = reasons[k] || "—";
      return `<tr>
        <td class="mono"><strong>${esc(k)}</strong></td>
        <td class="mono">${esc(rq)}</td>
        <td class="mono"><strong>${esc(rs)}</strong></td>
        <td class="muted">${esc(rsn)}</td>
      </tr>`;
    }).join("");

    const reproCmd = (summary && summary.reproducible_command) || "";

    // Variant filtering breakdown
    const discards = fsum.discard_reasons || {};
    const barTotal = Math.max(1, Number(totalVcf) || 1);
    const segData = [
      { label: "Kept SNPs", val: Number(keptSnps) || 0, color: "#0072B2" },
      { label: "Kept INDELs", val: Number(keptIndels) || 0, color: "#009E73" },
      { label: "Monomorphic", val: Number(discards.monomorphic) || 0, color: "#cbd5e1" },
      { label: "Not homozygous", val: Number(discards.not_homozygous) || 0, color: "#94a3b8" },
      { label: "Depth filtered", val: Number(discards.depth) || 0, color: "#f59e0b" },
      { label: "Min index", val: Number(discards.min_snpindex) || 0, color: "#fb923c" },
      { label: "Strand bias", val: Number(discards.strand_bias) || 0, color: "#ef4444" },
      { label: "Other", val: Number(discards.fixed_alt || 0) + Number(discards.parent2_mismatch ?? discards.p2_mismatch ?? 0), color: "#64748b" },
    ].filter((s) => s.val > 0);

    const barHtml = segData.map((s) => {
      const w = ((s.val / barTotal) * 100).toFixed(2);
      return `<div class="qc-bar-seg" style="width:${w}%;background:${s.color}" title="${esc(s.label)}: ${fmtInt(s.val)}"></div>`;
    }).join("");
    const barLegend = segData.map((s) =>
      `<span class="qc-bar-item"><span class="legend-dot" style="background:${s.color}"></span>${esc(s.label)}: <strong class="mono">${fmtInt(s.val)}</strong> (${((s.val / barTotal) * 100).toFixed(1)}%)</span>`
    ).join("");

    // FASTQ table
    const fastqList = (qc && Array.isArray(qc.fastq) ? qc.fastq : []);
    const fastqHtml = fastqList.length ? `
      <article class="card">
        <div class="card-header"><h3>FASTQ Trimming QC (${esc(fastqList[0].mode || "fastp")})</h3></div>
        <div class="table-scroll">
          <table class="data-table">
            <thead>
              <tr>
                <th>Sample</th>
                <th>Before Reads</th>
                <th>After Reads</th>
                <th>Retention</th>
                <th>After Q30</th>
                <th>Mean Length</th>
                <th>Est. Coverage</th>
              </tr>
            </thead>
            <tbody>
              ${fastqList.map((f) => `<tr>
                <td class="mono"><strong>${esc(f.sample_id || f.label)}</strong></td>
                <td class="mono">${fmtInt(f.before_reads)}</td>
                <td class="mono">${fmtInt(f.after_reads)}</td>
                <td class="mono">${fmtPct(f.retention_rate)}</td>
                <td class="mono">${fmtPct(f.after_q30_rate)}</td>
                <td class="mono">${fmtNum(f.after_read1_mean_len)} bp</td>
                <td class="mono">${fmtNum(f.est_trimmed_coverage ?? f.est_raw_coverage)}×</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>
      </article>
    ` : "";

    // BAM table
    const bamMap = (qc && qc.bam && typeof qc.bam === "object") ? qc.bam : {};
    const bamEntries = Object.entries(bamMap);
    const bamHtml = bamEntries.length ? `
      <article class="card">
        <div class="card-header"><h3>BAM Alignment &amp; Coverage QC</h3></div>
        <div class="table-scroll">
          <table class="data-table">
            <thead>
              <tr>
                <th>Sample</th>
                <th>Total Reads</th>
                <th>Properly Paired</th>
                <th>Duplicate Rate</th>
                <th>Mean Depth</th>
                <th>Median Depth (p5–p95)</th>
                <th>Covered (≥1×)</th>
                <th>Mean MAPQ</th>
              </tr>
            </thead>
            <tbody>
              ${bamEntries.map(([name, b]) => `<tr>
                <td class="mono"><strong>${esc(b.label || name)}</strong></td>
                <td class="mono">${fmtInt(b.total_reads)}</td>
                <td class="mono">${fmtPct(b.properly_paired_rate)}</td>
                <td class="mono">${fmtPct(b.duplicate_rate)}</td>
                <td class="mono"><strong>${fmtNum(b.mean_depth)}×</strong></td>
                <td class="mono">${fmtNum(b.depth_median_covered)}× (${fmtNum(b.depth_p5)}–${fmtNum(b.depth_p95)}×)</td>
                <td class="mono">${fmtNum(b.covered_pct)}%</td>
                <td class="mono">${fmtNum(b.mean_mapq)}</td>
              </tr>`).join("")}
            </tbody>
          </table>
        </div>
      </article>
    ` : "";

    container.innerHTML = `
      <div class="qc-banner ${bannerCls}">
        <div>
          <strong>${bannerTitle}</strong>
          ${warnings.length ? `<ul class="qc-warn-list">${warnings.map((w) => `<li>${esc(w.message || JSON.stringify(w))}</li>`).join("")}</ul>` : `<p class="small-note" style="margin:2px 0 0">Pipeline parameters, depth bounds, and window densities passed all automated QC thresholds.</p>`}
        </div>
      </div>

      <div class="qc-kpi-grid">
        <div class="qc-kpi"><span>Total VCF Records</span><strong class="mono">${fmtInt(totalVcf)}</strong></div>
        <div class="qc-kpi"><span>Kept Variants</span><strong class="mono">${fmtInt(keptVars)}</strong>${keptSnps !== null ? `<small class="muted">${fmtInt(keptSnps)} SNPs · ${fmtInt(keptIndels)} INDELs</small>` : ""}</div>
        <div class="qc-kpi"><span>Sliding Windows</span><strong class="mono">${fmtInt(analysis.allWindows.length)}</strong><small class="muted">Active live view</small></div>
        <div class="qc-kpi"><span>Candidate Loci</span><strong class="mono">${fmtInt(analysis.intervals.length)}</strong><small class="muted">${analysis.intervals.filter((i) => i.isP99).length} regions reaching p99</small></div>
      </div>

      <article class="card">
        <div class="card-header">
          <h3>Auto-Parameter Provenance</h3>
          ${reproCmd ? `<button type="button" class="btn btn-subtle btn-xs" id="btn-copy-repro">Copy Reproducible Command</button>` : ""}
        </div>
        ${reproCmd ? `<pre class="qc-cmd-box mono">${esc(reproCmd)}</pre>` : ""}
        ${paramRows ? `
          <div class="table-scroll">
            <table class="data-table">
              <thead><tr><th>Parameter</th><th>Requested</th><th>Resolved</th><th>Auto Rationale</th></tr></thead>
              <tbody>${paramRows}</tbody>
            </table>
          </div>
        ` : ""}
      </article>

      ${segData.length ? `
        <article class="card">
          <div class="card-header"><h3>VCF Filtering Breakdown</h3></div>
          <div class="qc-bar-wrap">
            <div class="qc-bar-track">${barHtml}</div>
            <div class="qc-bar-legend">${barLegend}</div>
          </div>
        </article>
      ` : ""}

      ${fastqHtml}
      ${bamHtml}
    `;

    const copyBtn = container.querySelector("#btn-copy-repro");
    if (copyBtn && reproCmd) {
      copyBtn.addEventListener("click", () => {
        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(reproCmd);
        }
        if (onCopyCmd) onCopyCmd("Copied reproducible command to clipboard.");
      });
    }
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.QcView = {
    renderQcPanel,
  };
})(typeof window !== "undefined" ? window : globalThis);
