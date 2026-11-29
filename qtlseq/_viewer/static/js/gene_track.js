/* Pixel-aligned GFF3/GTF Gene & Exon Structure Track (Editorial Paper & Graphite) */
(function (root) {
  "use strict";

  const ZOOM_DETAIL_MAX_BP = 8_000_000;
  let fetchController = null;
  const regionCache = new Map();

  function clearCache() {
    regionCache.clear();
  }

  function resizeCanvas(canvas, cssHeight) {
    const dpr = Math.max(window.devicePixelRatio || 1, 1);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(320, Math.round(rect.width || (canvas.parentElement && canvas.parentElement.clientWidth) || 900));
    canvas.style.height = `${cssHeight}px`;
    canvas.width = w * dpr;
    canvas.height = cssHeight * dpr;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h: cssHeight };
  }

  function packGenes(genes, xStart, xEnd, plotW, maxLanes) {
    const span = Math.max(1, xEnd - xStart);
    const lanesEndPx = new Array(maxLanes).fill(-Infinity);
    const placed = [];
    let skipped = 0;

    for (let i = 0; i < genes.length; i++) {
      const g = genes[i];
      if (g.end < xStart || g.start > xEnd) continue;
      const gx0 = ((Math.max(g.start, xStart) - xStart) / span) * plotW;
      const gx1 = ((Math.min(g.end, xEnd) - xStart) / span) * plotW;
      const labelPad = span <= 600_000 ? 64 : 16;
      let lane = -1;
      for (let l = 0; l < maxLanes; l++) {
        if (gx0 >= lanesEndPx[l] + 4) {
          lane = l;
          lanesEndPx[l] = Math.max(gx1 + labelPad, gx0 + 16);
          break;
        }
      }
      if (lane === -1) {
        skipped++;
      } else {
        placed.push({ g, gx0, gx1, lane });
      }
    }
    return { placed, skipped };
  }

  function getGenesForRegion(dataset, chrom, xStart, xEnd, onServerData) {
    const localGenes = dataset.genesByChr ? (dataset.genesByChr.get(chrom) || []) : [];
    const span = xEnd - xStart;

    if (localGenes.length > 0) {
      return {
        genes: localGenes.filter((g) => g.end >= xStart && g.start <= xEnd),
        total: localGenes.length,
        truncated: false,
        source: dataset.gffSource || "loaded GFF3/GTF",
        loading: false,
      };
    }

    if (dataset.apiGffAvailable && span <= ZOOM_DETAIL_MAX_BP) {
      const s = Math.max(1, Math.floor(xStart));
      const e = Math.ceil(xEnd);
      const exactKey = `${chrom}:${s}:${e}`;
      if (regionCache.has(exactKey)) {
        const hit = regionCache.get(exactKey);
        return {
          genes: hit.genes,
          total: hit.total,
          truncated: hit.truncated,
          source: dataset.gffSource || "server GFF3",
          loading: false,
        };
      }
      for (const entry of regionCache.values()) {
        if (entry.chrom === chrom && !entry.truncated && entry.start <= s && entry.end >= e) {
          return {
            genes: entry.genes.filter((g) => g.end >= xStart && g.start <= xEnd),
            total: entry.total,
            truncated: false,
            source: dataset.gffSource || "server GFF3",
            loading: false,
          };
        }
      }
      if (fetchController) fetchController.abort();
      fetchController = new AbortController();
      fetch(`api/gff?chrom=${encodeURIComponent(chrom)}&start=${s}&end=${e}`, { signal: fetchController.signal })
        .then((r) => (r.ok ? r.json() : null))
        .then((data) => {
          if (data && Array.isArray(data.genes)) {
            if (regionCache.size >= 64) {
              const firstKey = regionCache.keys().next().value;
              if (firstKey !== undefined) regionCache.delete(firstKey);
            }
            regionCache.set(exactKey, {
              chrom,
              start: s,
              end: e,
              genes: data.genes,
              total: Number(data.total || data.genes.length),
              truncated: Boolean(data.truncated),
            });
            if (onServerData) onServerData();
          }
        })
        .catch(() => {});
      return { genes: [], total: 0, truncated: false, source: dataset.gffSource || "server GFF3", loading: true };
    }

    return { genes: [], total: 0, truncated: false, source: dataset.gffSource || null, loading: false };
  }

  function drawGeneTrack(canvas, statusEl, dataset, analysis, state, onServerData) {
    if (!canvas) return;
    const cs = getComputedStyle(document.documentElement);
    const get = (v, fb) => (cs.getPropertyValue(v) || "").trim() || fb;
    const pal = {
      surface: get("--surface", "#ffffff"),
      surfaceSub: get("--surface-sub", "#fafbfc"),
      ink: get("--ink", "#181d24"),
      muted: get("--ink-muted", "#525e6e"),
      borderStrong: get("--border-strong", "#cbd3de"),
      signal: get("--signal", "#d55e00"),
      high: "#7B2C6F",
      cds: "#2B4C7E",
      utr: "#94A3B8",
    };

    const chrom = state.selectedChrom;
    const chromLen = dataset.chromLengths[chrom] || 1;
    const xStart = state.zoomRange ? state.zoomRange[0] : 0;
    const xEnd = state.zoomRange ? state.zoomRange[1] : chromLen;
    const span = Math.max(1, xEnd - xStart);

    const pad = { l: 58, r: 34, t: 8, b: 10 };
    const cssH = Math.round(canvas.getBoundingClientRect().height || canvas.clientHeight) || 128;
    const { ctx, w, h } = resizeCanvas(canvas, cssH);
    const plotW = Math.max(120, w - pad.l - pad.r);
    const plotH = h - pad.t - pad.b;

    ctx.clearRect(0, 0, w, h);
    ctx.fillStyle = pal.surface;
    ctx.fillRect(0, 0, w, h);

    ctx.save();
    ctx.translate(15, pad.t + plotH / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center";
    ctx.fillStyle = pal.muted;
    ctx.font = '600 10.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
    ctx.fillText("Genes", 0, 0);
    ctx.restore();

    ctx.fillStyle = pal.surfaceSub;
    ctx.strokeStyle = pal.borderStrong;
    ctx.fillRect(pad.l, pad.t, plotW, plotH);
    ctx.strokeRect(pad.l, pad.t, plotW, plotH);

    const hasAnyGff = Boolean(dataset.gffSource) || dataset.apiGffAvailable || (dataset.genesByChr && dataset.genesByChr.size > 0);
    if (!hasAnyGff) {
      if (statusEl) statusEl.textContent = "· none loaded";
      ctx.fillStyle = pal.muted;
      ctx.font = '11.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText("Load a .gff3 / .gff3.gz / .gtf file to display aligned exon structures", pad.l + plotW / 2, pad.t + plotH / 2);
      canvas._geneHitState = { hits: [] };
      return;
    }

    const { genes, total, truncated, source, loading } = getGenesForRegion(dataset, chrom, xStart, xEnd, onServerData);
    const xMap = (bp) => pad.l + ((bp - xStart) / span) * plotW;

    const chrVars = analysis.byChr.get(chrom) || [];
    ctx.save();
    ctx.beginPath();
    ctx.rect(pad.l, pad.t, plotW, plotH);
    ctx.clip();

    const showHigh = !state || state.showHigh !== false;
    const showMod = !state || state.showModerate !== false;
    const highModPos = [];
    for (let i = 0; i < chrVars.length; i++) {
      const v = chrVars[i];
      if (v.pos < xStart || v.pos > xEnd) continue;
      if ((v.impact === "HIGH" && showHigh) || (v.impact === "MODERATE" && showMod)) {
        highModPos.push(v);
        const vx = xMap(v.pos);
        ctx.strokeStyle = v.impact === "HIGH" ? "rgba(123, 44, 111, 0.35)" : "rgba(213, 94, 0, 0.28)";
        ctx.lineWidth = v.impact === "HIGH" ? 1.4 : 1.0;
        ctx.beginPath();
        ctx.moveTo(vx, pad.t);
        ctx.lineTo(vx, pad.t + plotH);
        ctx.stroke();
      }
    }

    if (span > ZOOM_DETAIL_MAX_BP && dataset.apiGffAvailable && !genes.length) {
      if (statusEl) statusEl.textContent = `· ${source} · zoom < 8 Mb (or click Peak / Candidate)`;
      ctx.fillStyle = pal.muted;
      ctx.font = '11.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText("Zoom below 8.0 Mb to load GFF3 gene & exon models", pad.l + plotW / 2, pad.t + plotH / 2);
      ctx.restore();
      canvas._geneHitState = { hits: [] };
      return;
    }

    if (loading) {
      if (statusEl) statusEl.textContent = `· loading ${source}...`;
      ctx.fillStyle = pal.muted;
      ctx.font = '11.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText("Querying GFF3 index...", pad.l + plotW / 2, pad.t + plotH / 2);
      ctx.restore();
      return;
    }

    if (!genes.length) {
      if (statusEl) statusEl.textContent = `· ${source} · 0 genes in view`;
      ctx.fillStyle = pal.muted;
      ctx.font = '11.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(`No annotated genes in ${chrom}:${Math.round(xStart).toLocaleString()}–${Math.round(xEnd).toLocaleString()}`, pad.l + plotW / 2, pad.t + plotH / 2);
      ctx.restore();
      canvas._geneHitState = { hits: [] };
      return;
    }

    if (span > ZOOM_DETAIL_MAX_BP) {
      const nBins = Math.min(140, Math.max(40, Math.floor(plotW / 6)));
      const counts = new Int32Array(nBins);
      let maxC = 1;
      for (const g of genes) {
        const mid = (g.start + g.end) / 2;
        const bin = Math.min(nBins - 1, Math.max(0, Math.floor(((mid - xStart) / span) * nBins)));
        counts[bin]++;
        if (counts[bin] > maxC) maxC = counts[bin];
      }
      const bw = plotW / nBins;
      for (let b = 0; b < nBins; b++) {
        if (!counts[b]) continue;
        const bh = (counts[b] / maxC) * (plotH - 20);
        ctx.fillStyle = "rgba(43, 76, 126, 0.48)";
        ctx.fillRect(pad.l + b * bw, pad.t + plotH - 16 - bh, Math.max(1.5, bw - 1), bh);
      }
      ctx.fillStyle = pal.muted;
      ctx.font = '10.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "center";
      ctx.textBaseline = "bottom";
      ctx.fillText(`Gene density (${genes.length} genes) — zoom < 8.0 Mb for exon track`, pad.l + plotW / 2, pad.t + plotH - 2);
      ctx.restore();
      if (statusEl) statusEl.textContent = `· ${source} · ${genes.length} genes (density)`;
      canvas._geneHitState = { hits: [] };
      return;
    }

    const maxLanes = 4;
    const laneH = (plotH - 6) / maxLanes;
    const { placed, skipped } = packGenes(genes, xStart, xEnd, plotW, maxLanes);
    const hits = [];
    const labelCandidates = [];

    for (const item of placed) {
      const g = item.g;
      const cy = pad.t + 7 + item.lane * laneH + 7;
      const x0 = Math.max(pad.l, pad.l + item.gx0);
      const x1 = Math.min(pad.l + plotW, pad.l + item.gx1);
      const hasVar = highModPos.some((v) => v.pos >= g.start && v.pos <= g.end);
      const isSelected = state.selectedGene && state.selectedGene.id === g.id;

      ctx.strokeStyle = isSelected ? pal.signal : (hasVar ? pal.high : pal.utr);
      ctx.lineWidth = isSelected ? 2 : 1.1;
      ctx.beginPath();
      ctx.moveTo(x0, cy);
      ctx.lineTo(Math.max(x0 + 2, x1), cy);
      ctx.stroke();

      const exons = g.exons || [];
      if (exons.length === 0) {
        ctx.fillStyle = isSelected ? pal.signal : (hasVar ? pal.high : pal.cds);
        ctx.fillRect(x0, cy - 3.5, Math.max(2, x1 - x0), 7);
      } else {
        for (const ex of exons) {
          if (ex.end < xStart || ex.start > xEnd) continue;
          const ex0 = Math.max(pad.l, xMap(ex.start));
          const ex1 = Math.min(pad.l + plotW, xMap(ex.end));
          const ew = Math.max(1.5, ex1 - ex0);
          const isCds = ex.type === "CDS";
          const bh = isCds ? 8 : 5;
          ctx.fillStyle = isSelected ? pal.signal : (hasVar ? pal.high : (isCds ? pal.cds : pal.utr));
          ctx.fillRect(ex0, cy - bh / 2, ew, bh);
        }
      }

      if (isSelected) {
        ctx.strokeStyle = pal.ink;
        ctx.lineWidth = 1.2;
        ctx.strokeRect(x0 - 2, cy - 6, Math.max(6, x1 - x0 + 4), 12);
      }

      if (span <= 800_000 || hasVar || isSelected) {
        labelCandidates.push({ g, lane: item.lane, cy, x0, hasVar, isSelected });
      }

      hits.push({ x0, x1, y0: cy - 8, y1: cy + 12, g });
    }

    // Draw labels without horizontal collisions, giving priority to selected & variant-bearing genes
    labelCandidates.sort((a, b) => (Number(b.isSelected) - Number(a.isSelected)) || (Number(b.hasVar) - Number(a.hasVar)) || (a.x0 - b.x0));
    const drawnRangesByLane = Array.from({ length: maxLanes }, () => []);
    for (const lc of labelCandidates) {
      const dirArrow = lc.g.strand === "+" ? "▸" : lc.g.strand === "-" ? "◂" : "";
      const label = `${lc.g.name || lc.g.id}${dirArrow}`;
      ctx.font = (lc.hasVar || lc.isSelected ? "700 " : "500 ") + '9.5px "SF Mono", ui-monospace, monospace';
      const lw = ctx.measureText(label).width;
      const tx = Math.min(pad.l + plotW - lw - 2, Math.max(pad.l + 2, lc.x0));
      const txEnd = tx + lw + 8;
      const collides = drawnRangesByLane[lc.lane].some(([s, e]) => tx < e && txEnd > s);
      if (collides) continue;
      drawnRangesByLane[lc.lane].push([tx, txEnd]);
      ctx.fillStyle = lc.isSelected ? pal.signal : (lc.hasVar ? pal.high : pal.ink);
      ctx.textAlign = "left";
      ctx.textBaseline = "top";
      ctx.fillText(label, tx, lc.cy + 5);
    }

    if (truncated) {
      ctx.fillStyle = pal.signal;
      ctx.font = '600 10px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.textAlign = "right";
      ctx.textBaseline = "bottom";
      ctx.fillText(`Showing first ${genes.length} of ${total} genes — zoom in`, pad.l + plotW - 6, pad.t + plotH - 3);
    }

    ctx.restore();
    canvas._geneHitState = { hits };
    if (statusEl) {
      const sk = skipped > 0 ? ` (+${skipped} packed)` : "";
      const tr = truncated ? ` (server truncated at ${genes.length}/${total} — zoom in)` : "";
      statusEl.textContent = `· ${source} · ${placed.length} genes${sk}${tr}`;
    }
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.GeneTrack = {
    drawGeneTrack,
    clearCache,
    ZOOM_DETAIL_MAX_BP,
  };
})(typeof window !== "undefined" ? window : globalThis);
