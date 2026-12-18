/* PNG / SVG / TSV / CSV / IGV / Self-Contained Offline HTML exporters for SNPindexViewer */
(function (root) {
  "use strict";

  function downloadBlob(filename, blob) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function downloadText(filename, text, mime) {
    downloadBlob(filename, new Blob([text], { type: mime || "text/plain;charset=utf-8" }));
  }

  function exportCanvas2xPng(width, height, renderFn, filename) {
    const canvas = document.createElement("canvas");
    const scale = 2;
    canvas.width = width * scale;
    canvas.height = height * scale;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(scale, 0, 0, scale, 0, 0);
    renderFn(ctx, width, height);
    canvas.toBlob((blob) => {
      if (blob) downloadBlob(filename, blob);
    }, "image/png");
  }

  function formatCell(val, sep) {
    const raw = String(val ?? "");
    if (sep === "\t") {
      return raw.replace(/[\t\r\n]+/g, " ");
    }
    let clean = raw.replace(/[\r\n]+/g, " ");
    if (/^[=+\-@]/.test(clean) && !Number.isFinite(Number(clean))) {
      clean = "'" + clean;
    }
    if (clean.includes(",") || clean.includes('"')) {
      return `"${clean.replace(/"/g, '""')}"`;
    }
    return clean;
  }

  function buildFilteredDelimitedText(dataset, rows, sep) {
    const qtl = dataset.tool === "qtlseq";
    const twoSided = qtl || dataset.tool === "mutmap_plus";
    const idxCol = twoSided ? "DELTA_SNPINDEX" : "SNPINDEX";
    const lines = [
      qtl
        ? ["CHROM", "POSI", "VARIANT", "REF", "ALT", "IMPACT", "EFFECT", "GENE", "HGVS_C", "HGVS_P", "BULK1_DEPTH", "BULK2_DEPTH", "BULK1_SNPINDEX", "BULK2_SNPINDEX", "DELTA_SNPINDEX", "P95", "P99", "SIGNIFICANCE"].join(sep)
        : ["CHROM", "POSI", "VARIANT", "REF", "ALT", "IMPACT", "EFFECT", "GENE", "HGVS_C", "HGVS_P", "DEPTH", idxCol, "P95", "P99", "SIGNIFICANCE", "CULTIVAR_GT"].join(sep),
    ];
    for (const v of rows) {
      const valNum = qtl ? v.delta : v.snpIndex;
      const cmp = twoSided ? Math.abs(valNum) : valNum;
      const c99 = twoSided ? Math.abs(v.p99) : v.p99;
      const c95 = twoSided ? Math.abs(v.p95) : v.p95;
      const sig = cmp > c99 + 1e-12 ? "p99" : (cmp > c95 + 1e-12 ? "p95" : "ns");
      const imp = v.impact || "";
      const cols = qtl
        ? [v.chrom, v.pos, v.variant, v.ref, v.alt, imp, v.effect, v.gene, v.hgvsC, v.hgvsP, v.bulk1Depth, v.bulk2Depth, v.bulk1Idx.toFixed(4), v.bulk2Idx.toFixed(4), v.delta.toFixed(4), v.p95.toFixed(4), v.p99.toFixed(4), sig]
        : [v.chrom, v.pos, v.variant, v.ref, v.alt, imp, v.effect, v.gene, v.hgvsC, v.hgvsP, v.depth, v.snpIndex.toFixed(4), v.p95.toFixed(4), v.p99.toFixed(4), sig, v.cultivarGt || ""];
      lines.push(cols.map((x) => formatCell(x, sep)).join(sep));
    }
    return lines.join("\n") + "\n";
  }

  function exportFilteredDelimited(dataset, rows, sep, ext) {
    const mime = sep === "," ? "text/csv;charset=utf-8" : "text/tab-separated-values;charset=utf-8";
    downloadText(`${dataset.name}_variants.${ext}`, buildFilteredDelimitedText(dataset, rows, sep), mime);
  }

  function scrubLocalString(str) {
    const baseOf = (p) => {
      const cleaned = String(p || "").replace(/[\\/]+$/, "");
      const parts = cleaned.split(/[\\/]/).filter(Boolean);
      return parts.length ? parts[parts.length - 1] : "path";
    };
    return String(str)
      .replace(/(^|[\s=,])'((?:\/|[A-Za-z]:\\)[^'\r\n]+)'/g, (m, pfx, p) => `${pfx}'${baseOf(p)}'`)
      .replace(/(^|[\s=,])"((?:\/|[A-Za-z]:\\)[^"\r\n]+)"/g, (m, pfx, p) => `${pfx}"${baseOf(p)}"`)
      .replace(/(^|[\s=,'"])((?:\/[^/\s'",]+){2,}\/?)/g, (m, pfx, p) => `${pfx}${baseOf(p)}`)
      .replace(/(?:[A-Za-z]:\\(?:[^\s'"\\]+\\)+)([^\s'"]+)/g, "$1");
  }

  const _PATH_KEYS = new Set([
    "vcf", "out", "ref", "gff", "adapter", "cultivar", "wt_bulk", "bulk",
    "parent", "parent2", "bulk1", "bulk2", "path",
  ]);
  const _CMD_KEYS = new Set(["reproducible_command", "command"]);

  function _scrubPathVal(val) {
    if (typeof val !== "string") return scrubLocalPaths(val);
    if (val.includes(",") && (val.includes("/") || val.includes("\\"))) {
      return val.split(",").map((part) => _scrubPathVal(part.trim())).join(",");
    }
    if (val.includes("/") || /^[A-Za-z]:\\/.test(val)) {
      const cleaned = val.replace(/[\\/]+$/, "");
      const parts = cleaned.split(/[\\/]/).filter(Boolean);
      return parts.length ? parts[parts.length - 1] : "path";
    }
    return scrubLocalString(val);
  }

  function _scrubCommandString(text) {
    const raw = String(text);
    const toks = raw.match(/'[^']*'|"[^"]*"|\S+/g);
    if (!toks) return scrubLocalString(raw);
    const quoteIfNeeded = (s) => (/\s/.test(s) ? `'${s.replace(/'/g, "'\"'\"'")}'` : s);
    return toks.map((tok) => {
      let inner = tok;
      if ((tok.startsWith("'") && tok.endsWith("'")) || (tok.startsWith('"') && tok.endsWith('"'))) {
        inner = tok.slice(1, -1);
      }
      if ((inner.includes("/") || /^[A-Za-z]:\\/.test(inner)) && !inner.startsWith("-")) {
        return quoteIfNeeded(_scrubPathVal(inner));
      }
      return scrubLocalString(tok);
    }).join(" ");
  }

  function scrubLocalPaths(obj) {
    if (obj === null || obj === undefined) return obj;
    if (typeof obj === "string") return scrubLocalString(obj);
    if (Array.isArray(obj)) return obj.map(scrubLocalPaths);
    if (typeof obj === "object") {
      const out = {};
      for (const [k, v] of Object.entries(obj)) {
        if (_CMD_KEYS.has(k)) {
          if (Array.isArray(v)) {
            out[k] = v.map((item) => (typeof item === "string" ? _scrubPathVal(item) : scrubLocalPaths(item)));
          } else if (typeof v === "string") {
            out[k] = _scrubCommandString(v);
          } else {
            out[k] = scrubLocalPaths(v);
          }
        } else if (_PATH_KEYS.has(k)) {
          out[k] = Array.isArray(v) ? v.map(_scrubPathVal) : _scrubPathVal(v);
        } else {
          out[k] = scrubLocalPaths(v);
        }
      }
      return out;
    }
    return obj;
  }

  function exportWindowTsv(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [];
    const fmt = (x) => (Number.isFinite(x) ? x.toFixed(4) : "nan");
    for (const w of analysis.allWindows) {
      if (qtl) {
        lines.push([w.chrom, w.pos, fmt(w.meanP99), fmt(w.meanP95), fmt(w.meanBulk1), fmt(w.meanBulk2), fmt(w.meanIdx)].join("\t"));
      } else {
        lines.push([w.chrom, w.pos, fmt(w.meanP99), fmt(w.meanP95), fmt(w.meanIdx)].join("\t"));
      }
    }
    downloadText(`${dataset.name}_sliding_window.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIntervalsTsv(dataset, analysis) {
    const colPeak = dataset.tool === "qtlseq" ? "PEAK_DELTA_SNPINDEX" : "PEAK_SNPINDEX";
    const header = `CHROM\tSTART\tEND\tSPAN_KB\tPEAK_POS\t${colPeak}\tPEAK_P95\tPEAK_P99\tSIGNIFICANCE\tN_P95_SNPS\tN_P99_SNPS\tN_HIGH_MOD`;
    const lines = [header];
    for (const iv of analysis.intervals) {
      lines.push([
        iv.chrom, iv.start, iv.end, ((iv.end - iv.start + 1) / 1000).toFixed(1),
        iv.peakPos, iv.peakVal.toFixed(4), iv.peakP95.toFixed(4), iv.peakP99.toFixed(4),
        iv.isP99 ? "p99" : "p95", iv.p95Snps, iv.p99Snps, iv.highMod,
      ].join("\t"));
    }
    downloadText(`${dataset.name}_candidate_regions.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIgvSnp(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [qtl ? "CHROM\tStart\tEnd\tFeature\tdelta_SNPindex" : "CHROM\tStart\tEnd\tFeature\tSNPindex"];
    for (const v of analysis.filtered) {
      const val = qtl ? v.delta : v.snpIndex;
      lines.push([v.chrom, v.pos - 1, v.pos, `${v.chrom}:${v.pos}:${v.variant}:${v.p99.toFixed(4)}:${v.p95.toFixed(4)}`, val.toFixed(4)].join("\t"));
    }
    downloadText(`${dataset.name}_snp_index.igv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIgvWin(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [qtl ? "CHROM\tStart\tEnd\tFeature\tmean_delta_SNPindex" : "CHROM\tStart\tEnd\tFeature\tmean_SNPindex"];
    for (const w of analysis.allWindows) {
      if (!Number.isFinite(w.meanIdx)) continue;
      lines.push([w.chrom, w.pos - 1, w.pos, `${w.chrom}:${w.pos}:${w.meanP99.toFixed(4)}:${w.meanP95.toFixed(4)}`, w.meanIdx.toFixed(4)].join("\t"));
    }
    downloadText(`${dataset.name}_sliding_window.igv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  async function fetchBundleAssets() {
    const cssHref = document.querySelector('link[rel="stylesheet"][href^="css/style.css"]')?.getAttribute("href") || "css/style.css";
    const cssText = await fetch(cssHref).then((r) => {
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      return r.text();
    });
    const scriptEls = Array.from(document.querySelectorAll("script[data-viewer-bundle][src]"));
    const scripts = await Promise.all(
      scriptEls.map((el) =>
        fetch(el.getAttribute("src")).then((r) => {
          if (!r.ok) throw new Error(`HTTP ${r.status}`);
          return r.text();
        })
      )
    );
    return { cssText, scripts };
  }

  function buildOfflinePayload(dataset, state) {
    const { Parser } = root.SNPindexViewer;
    const serial = Parser.toSerializable(dataset);
    if (serial.summary) serial.summary = scrubLocalPaths(serial.summary);
    if (serial.qc) serial.qc = scrubLocalPaths(serial.qc);
    return {
      dataset: serial,
      ui: {
        selectedChrom: state.selectedChrom,
        windowKb: state.windowKb,
        stepKb: state.stepKb,
        minDepth: state.minDepth,
        maxDepth: state.maxDepth,
        includeIndels: state.includeIndels,
        impactFilter: state.impactFilter,
        showHigh: state.showHigh !== false,
        showModerate: state.showModerate !== false,
        metric: state.metric,
      },
    };
  }

  async function exportOfflineHtml(dataset, state) {
    const { Parser } = root.SNPindexViewer;
    if (!root.fflate || typeof root.fflate.gzipSync !== "function") {
      throw new Error("fflate gzipSync unavailable for offline HTML export.");
    }
    const payload = buildOfflinePayload(dataset, state);
    const compressed = root.fflate.gzipSync(root.fflate.strToU8(JSON.stringify(payload)), { level: 6 });
    const b64 = Parser.uint8ToBase64(compressed);

    const docClone = document.documentElement.cloneNode(true);
    docClone.querySelectorAll("#snpindex-embedded-data").forEach((el) => el.remove());
    docClone.querySelectorAll('meta[http-equiv="Content-Security-Policy"]').forEach((el) => el.remove());

    const loaderEl = docClone.querySelector("#loader-panel");
    if (loaderEl) loaderEl.setAttribute("hidden", "");
    const loadOtherBtn = docClone.querySelector("#btn-load-other");
    if (loadOtherBtn) loadOtherBtn.setAttribute("hidden", "");

    const linkedCss = docClone.querySelector('link[rel="stylesheet"][href^="css/style.css"]');
    const bundleEls = docClone.querySelectorAll("script[data-viewer-bundle][src]");
    if (linkedCss && bundleEls.length > 0) {
      const assets = await fetchBundleAssets();
      const styleEl = document.createElement("style");
      styleEl.textContent = assets.cssText;
      linkedCss.replaceWith(styleEl);

      bundleEls.forEach((el, idx) => {
        const inlineScript = document.createElement("script");
        inlineScript.setAttribute("data-viewer-bundle", "1");
        inlineScript.textContent = assets.scripts[idx].replace(/<\/script/gi, "<\\/script");
        el.replaceWith(inlineScript);
      });
    }

    const dataScript = document.createElement("script");
    dataScript.id = "snpindex-embedded-data";
    dataScript.type = "application/x-gzip+base64";
    dataScript.textContent = b64;
    const body = docClone.querySelector("body");
    const firstBundle = body.querySelector("script[data-viewer-bundle]");
    body.insertBefore(dataScript, firstBundle || body.firstChild);

    const html = "<!DOCTYPE html>\n" + docClone.outerHTML;
    downloadText(`${dataset.name}_snpindex_report.html`, html, "text/html;charset=utf-8");
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.Exporter = {
    formatCell,
    scrubLocalPaths,
    buildFilteredDelimitedText,
    buildOfflinePayload,
    downloadText,
    exportCanvas2xPng,
    exportFilteredDelimited,
    exportWindowTsv,
    exportIntervalsTsv,
    exportIgvSnp,
    exportIgvWin,
    exportOfflineHtml,
  };
})(typeof window !== "undefined" ? window : globalThis);
