/* High-density Split-Dock Peak Cards and Scannable Candidate List for SNPindexViewer */
(function (root) {
  "use strict";

  const PAGE_SIZE = 50;
  const IMPACT_RANK = { HIGH: 4, MODERATE: 3, LOW: 2, MODIFIER: 1 };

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

  function safeImpact(imp) {
    if (root.SNPindexViewer && root.SNPindexViewer.Utils) {
      return root.SNPindexViewer.Utils.safeImpact(imp);
    }
    const u = String(imp ?? "").trim().toUpperCase();
    return IMPACT_RANK[u] ? u : "";
  }

  function fmtNum(n) {
    return Number(n).toLocaleString("en-US");
  }

  function isQtl(dataset) {
    return dataset.tool === "qtlseq";
  }

  function isTwoSided(dataset) {
    return dataset.tool === "qtlseq" || dataset.tool === "mutmap_plus";
  }

  function variantMetricVal(v, dataset) {
    return isQtl(dataset) ? v.delta : v.snpIndex;
  }

  function isVariantSig(v, dataset, level) {
    const two = isQtl(dataset);
    const val = two ? Math.abs(variantMetricVal(v, dataset)) : variantMetricVal(v, dataset);
    const th = level === "p99" ? Math.abs(v.p99) : Math.abs(v.p95);
    return val > th + 1e-12;
  }

  function renderPeaks(container, intervals, dataset, onSelectInterval) {
    if (!container) return;
    if (!intervals.length) {
      container.innerHTML = '<div class="small-note muted">No windows exceeded p95 under current filters.</div>';
      return;
    }
    const metricShort = isTwoSided(dataset) ? "ΔIdx" : "Idx";
    container.innerHTML = intervals.slice(0, 12).map((iv, idx) => {
      const spanMb = ((iv.end - iv.start + 1) / 1e6).toFixed(2);
      const badge = iv.isP99
        ? '<span class="sig-pill sig-p99">p99</span>'
        : '<span class="sig-pill sig-p95">p95</span>';
      return `<button type="button" class="peak-card ${iv.isP99 ? "is-p99" : ""}" data-iv-idx="${idx}">
        <div class="peak-top">
          <strong class="mono">Chr ${esc(iv.chrom)}: ${(iv.start / 1e6).toFixed(2)}–${(iv.end / 1e6).toFixed(2)} Mb</strong>
          <span>${badge} <strong class="mono">${metricShort} ${iv.peakVal.toFixed(3)}</strong></span>
        </div>
        <div class="peak-meta">
          <span>Span ${spanMb} Mb · Peak ${(iv.peakPos / 1e6).toFixed(2)} Mb</span>
          <span>${iv.highMod} HIGH/MOD · ${iv.p99Snps} p99 SNPs</span>
        </div>
      </button>`;
    }).join("");

    container.querySelectorAll(".peak-card").forEach((btn) => {
      btn.addEventListener("click", () => {
        const iv = intervals[Number(btn.dataset.ivIdx)];
        if (iv && onSelectInterval) onSelectInterval(iv);
      });
    });
  }

  function getVisibleVariants(filtered, dataset, state) {
    const q = (state.search || "").trim().toLowerCase();
    const out = [];
    const two = isQtl(dataset);
    const impFilter = state.impactFilter || "ALL";

    for (let i = 0; i < filtered.length; i++) {
      const v = filtered[i];
      const isP99 = isVariantSig(v, dataset, "p99");
      const isP95 = isVariantSig(v, dataset, "p95");
      if (state.varSig === "p99" && !isP99) continue;
      if (state.varSig === "p95" && !isP95) continue;
      if (dataset.hasImpact && impFilter !== "ALL") {
        const imp = v.impact || "MODIFIER";
        if (impFilter === "HIGH_MOD") {
          if (imp !== "HIGH" && imp !== "MODERATE") continue;
        } else if (imp !== impFilter) {
          continue;
        }
      }
      if (state.varTypeFilter && state.varTypeFilter !== "ALL" && v.variant !== state.varTypeFilter) continue;
      if (state.syncZoom && state.zoomRange) {
        if (v.chrom !== state.selectedChrom) continue;
        if (v.pos < state.zoomRange[0] || v.pos > state.zoomRange[1]) continue;
      }
      if (q) {
        const hay = `${v.chrom}:${v.pos} ${v.gene} ${v.effect} ${v.hgvsC} ${v.hgvsP} ${v.impact || ""} ${v.ref}/${v.alt}`.toLowerCase();
        if (!hay.includes(q)) continue;
      }
      out.push(v);
    }

    const key = state.sortKey || "impact";
    out.sort((a, b) => {
      if (key === "impact") {
        const ra = IMPACT_RANK[a.impact] || 0;
        const rb = IMPACT_RANK[b.impact] || 0;
        if (rb !== ra) return rb - ra;
        const va = two ? Math.abs(variantMetricVal(a, dataset)) : variantMetricVal(a, dataset);
        const vb = two ? Math.abs(variantMetricVal(b, dataset)) : variantMetricVal(b, dataset);
        return vb - va || a.pos - b.pos;
      }
      if (key === "value") {
        const va = two ? Math.abs(variantMetricVal(a, dataset)) : variantMetricVal(a, dataset);
        const vb = two ? Math.abs(variantMetricVal(b, dataset)) : variantMetricVal(b, dataset);
        return vb - va || a.pos - b.pos;
      }
      if (key === "depth") {
        return b.depth - a.depth || a.pos - b.pos;
      }
      const chCmp = String(a.chrom).localeCompare(String(b.chrom), undefined, { numeric: true });
      return chCmp !== 0 ? chCmp : a.pos - b.pos;
    });
    return out;
  }

  function renderCandidateList(container, pageInfoEl, countLabelEl, rows, dataset, state, onSelectVariant) {
    if (!container) return;
    const qtl = isQtl(dataset);
    const total = rows.length;
    const totalPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    if (state.page >= totalPages) state.page = totalPages - 1;
    if (state.page < 0) state.page = 0;

    const start = state.page * PAGE_SIZE;
    const slice = rows.slice(start, start + PAGE_SIZE);

    if (countLabelEl) countLabelEl.textContent = `${fmtNum(total)} matches`;
    if (pageInfoEl) pageInfoEl.textContent = `Page ${state.page + 1}/${totalPages}`;

    if (!slice.length) {
      container.innerHTML = '<div class="small-note muted" style="padding:12px 4px">No variants match the active filters.</div>';
      return;
    }

    container.innerHTML = slice.map((v, idx) => {
      const isP99 = isVariantSig(v, dataset, "p99");
      const isP95 = isVariantSig(v, dataset, "p95");
      const sigBadge = isP99
        ? '<span class="sig-pill sig-p99">p99</span>'
        : isP95
          ? '<span class="sig-pill sig-p95">p95</span>'
          : '<span class="sig-pill sig-ns">ns</span>';
      const impSafe = safeImpact(v.impact);
      const impBadge = impSafe ? `<span class="impact-badge impact-${impSafe}">${impSafe}</span>` : "";
      const valNum = variantMetricVal(v, dataset);
      const dpStr = qtl ? `B1:${v.bulk1Depth}/B2:${v.bulk2Depth}` : `DP:${v.depth}`;
      const primaryTitle = v.gene ? esc(v.gene) : `${esc(v.chrom)}:${fmtNum(v.pos)}`;
      const alleleTxt = v.ref && v.alt ? `${esc(v.ref)}→${esc(v.alt)}` : esc(v.variant);
      const effTxt = v.hgvsP ? `${esc(v.effect || "")} (${esc(v.hgvsP)})` : esc(v.effect || "intergenic/unannotated");
      const isSel = state.selectedVariant && state.selectedVariant.chrom === v.chrom && state.selectedVariant.pos === v.pos;

      return `<div class="cand-item ${isSel ? "is-selected" : ""}" data-row-idx="${start + idx}">
        <div class="cand-line1">
          <div class="cand-locus">
            <span class="cand-gene">${primaryTitle}</span>
            ${impBadge}
          </div>
          <div class="cand-score">
            ${sigBadge}
            <strong class="mono">${valNum.toFixed(3)}</strong>
          </div>
        </div>
        <div class="cand-line2">
          <span class="mono">${esc(v.chrom)}:${fmtNum(v.pos)} · ${alleleTxt}</span>
          <span>${effTxt} · <span class="mono">${dpStr}</span></span>
        </div>
      </div>`;
    }).join("");

    container.querySelectorAll(".cand-item").forEach((el) => {
      el.addEventListener("click", () => {
        const v = rows[Number(el.dataset.rowIdx)];
        if (v && onSelectVariant) onSelectVariant(v);
      });
    });
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.TableView = {
    PAGE_SIZE,
    renderPeaks,
    getVisibleVariants,
    renderCandidateList,
    isVariantSig,
    variantMetricVal,
  };
})(typeof window !== "undefined" ? window : globalThis);
