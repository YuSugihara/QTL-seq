/* QC Metrics, Auto-Parameter Provenance & Diagnostics Dashboard for SNPindexViewer */
(function (root) {
  "use strict";

  const _histCache = new WeakMap();
  const SAMPLE_ORDER = ["parent", "parent2", "cultivar", "wt_bulk", "bulk1", "bulk2", "bulk"];
  const SAMPLE_COLORS = {
    parent: "#64748b",
    parent2: "#475569",
    cultivar: "#64748b",
    wt_bulk: "#64748b",
    bulk1: "#56B4E9",
    bulk2: "#E69F00",
    bulk: "#0072B2",
  };
  const SAMPLE_LABELS = {
    parent: "Parent 1",
    parent2: "Parent 2",
    cultivar: "Cultivar",
    wt_bulk: "WT Bulk",
    bulk1: "Bulk 1",
    bulk2: "Bulk 2",
    bulk: "Bulk",
  };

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
    if (x === null || x === undefined || x === "") return "—";
    return Number.isFinite(Number(x)) ? `${(Number(x) * 100).toFixed(2)}%` : "—";
  }

  function incCount(map, depth) {
    if (!Number.isFinite(depth) || depth < 0) return -1;
    const d = Math.round(depth);
    map.set(d, (map.get(d) || 0) + 1);
    return d;
  }

  function quantileFromCounts(map, total, q) {
    if (!total || !map.size) return 0;
    const keys = Array.from(map.keys()).sort((a, b) => a - b);
    const target = Math.max(1, Math.ceil(total * q));
    let acc = 0;
    for (let i = 0; i < keys.length; i++) {
      acc += map.get(keys[i]);
      if (acc >= target) return keys[i];
    }
    return keys[keys.length - 1];
  }

  function computeDepthHistogramData(dataset, includeIndels) {
    if (!dataset || !Array.isArray(dataset.variants)) return null;
    const key = includeIndels ? "withIndels" : "snpOnly";
    let entry = _histCache.get(dataset);
    if (!entry) {
      entry = {};
      _histCache.set(dataset, entry);
    }
    if (entry[key]) return entry[key];

    const qtl = dataset.tool === "qtlseq";
    const vars = dataset.variants;
    const b1Counts = new Map();
    const b2Counts = new Map();
    const singleCounts = new Map();
    let nTotal = 0;
    let maxObs = 0;

    for (let i = 0; i < vars.length; i++) {
      const v = vars[i];
      if (!includeIndels && v.variant !== "snp") continue;
      if (qtl) {
        const d1 = incCount(b1Counts, Number(v.bulk1Depth));
        const d2 = incCount(b2Counts, Number(v.bulk2Depth));
        if (d1 < 0 && d2 < 0) continue;
        nTotal++;
        if (d1 > maxObs) maxObs = d1;
        if (d2 > maxObs) maxObs = d2;
      } else {
        const d = incCount(singleCounts, Number(v.depth));
        if (d < 0) continue;
        nTotal++;
        if (d > maxObs) maxObs = d;
      }
    }

    const res = qtl
      ? {
          tool: dataset.tool,
          isQtl: true,
          nTotal,
          maxObs,
          b1Counts,
          b2Counts,
          b1Median: quantileFromCounts(b1Counts, nTotal, 0.5),
          b2Median: quantileFromCounts(b2Counts, nTotal, 0.5),
          p99Obs: Math.max(
            quantileFromCounts(b1Counts, nTotal, 0.99),
            quantileFromCounts(b2Counts, nTotal, 0.99)
          ),
        }
      : {
          tool: dataset.tool,
          isQtl: false,
          nTotal,
          maxObs,
          counts: singleCounts,
          median: quantileFromCounts(singleCounts, nTotal, 0.5),
          p99Obs: quantileFromCounts(singleCounts, nTotal, 0.99),
        };
    entry[key] = res;
    return res;
  }

  function countDepthRetained(dataset, minDepth, maxDepth, includeIndels) {
    if (!dataset || !Array.isArray(dataset.variants)) return { kept: 0, total: 0 };
    const qtl = dataset.tool === "qtlseq";
    const vars = dataset.variants;
    let kept = 0;
    let total = 0;
    for (let i = 0; i < vars.length; i++) {
      const v = vars[i];
      if (!includeIndels && v.variant !== "snp") continue;
      total++;
      if (qtl) {
        if (v.bulk1Depth >= minDepth && v.bulk1Depth <= maxDepth &&
            v.bulk2Depth >= minDepth && v.bulk2Depth <= maxDepth) {
          kept++;
        }
      } else if (v.depth >= minDepth && v.depth <= maxDepth) {
        kept++;
      }
    }
    return { kept, total };
  }

  function pickBinWidth(xMax, maxBins) {
    const steps = [1, 2, 5, 10, 20, 25, 50, 100];
    for (let i = 0; i < steps.length; i++) {
      if (Math.ceil((xMax + 1) / steps[i]) <= maxBins) return steps[i];
    }
    return Math.max(100, Math.ceil((xMax + 1) / maxBins));
  }

  function binDepthMap(countsMap, nBins, binW) {
    const bins = new Array(nBins).fill(0);
    countsMap.forEach((cnt, depth) => {
      const idx = Math.min(nBins - 1, Math.floor(depth / binW));
      bins[idx] += cnt;
    });
    return bins;
  }

  function pickThresholdLabelPositions(xMinPx, xMaxPx, minPlotX, maxPlotX) {
    if (xMaxPx - xMinPx >= 56) {
      return {
        x1: Math.max(minPlotX + 16, Math.min(maxPlotX - 16, xMinPx)),
        a1: "middle",
        x2: Math.max(minPlotX + 16, Math.min(maxPlotX - 16, xMaxPx)),
        a2: "middle",
      };
    }
    return {
      x1: Math.max(minPlotX + 34, Math.min(maxPlotX - 38, xMinPx - 3)),
      a1: "end",
      x2: Math.min(maxPlotX - 2, Math.max(minPlotX + 42, xMaxPx + 3)),
      a2: "start",
    };
  }

  function getPipelineDepthDefaults(dataset) {
    const defs = (dataset && dataset.defaults) || {};
    const res = (dataset && dataset.summary && dataset.summary.parameters_resolved) || {};
    const pipeMin = Number.isFinite(Number(defs.minDepth)) ? Number(defs.minDepth) : Number(res.min_depth);
    const pipeMax = Number.isFinite(Number(defs.maxDepth)) ? Number(defs.maxDepth) : Number(res.max_depth);
    return {
      pipeMin: Number.isFinite(pipeMin) && pipeMin > 0 ? pipeMin : null,
      pipeMax: Number.isFinite(pipeMax) && pipeMax > 0 ? pipeMax : null,
    };
  }

  function buildDepthHistogramSvg(dataset, state, opts) {
    const compact = Boolean(opts && opts.compact);
    const includeIndels = state && state.includeIndels !== undefined
      ? Boolean(state.includeIndels)
      : Boolean(dataset && dataset.defaults && dataset.defaults.includeIndels);
    const { pipeMin, pipeMax } = getPipelineDepthDefaults(dataset);
    const minDepth = Math.max(1, Number((state && state.minDepth) ?? pipeMin ?? 4) || 1);
    const maxDepth = Math.max(minDepth, Number((state && state.maxDepth) ?? pipeMax ?? 250) || minDepth);

    const hist = computeDepthHistogramData(dataset, includeIndels);
    if (!hist || !hist.nTotal) {
      return {
        svg: "",
        kept: 0,
        total: 0,
        pct: 0,
        summaryText: "No variant depth data available.",
        isLowRetention: false,
      };
    }

    const { kept, total } = countDepthRetained(dataset, minDepth, maxDepth, includeIndels);
    const pct = total > 0 ? (kept / total) * 100 : 0;
    const isLowRetention = total > 0 && pct < 50;

    const w = compact ? 320 : 560;
    const h = compact ? 132 : 186;
    const pad = compact
      ? { l: 10, r: 10, t: 20, b: 22 }
      : { l: 14, r: 14, t: 24, b: 26 };
    const plotW = w - pad.l - pad.r;
    const plotH = h - pad.t - pad.b;

    const baseLimit = Math.max(
      Math.ceil((hist.p99Obs || 10) * 1.25),
      maxDepth,
      pipeMax || 0,
      12
    );
    const xMax = Math.max(10, Math.min(Math.max(hist.maxObs, maxDepth, 10), baseLimit));
    const hasOverflow = hist.maxObs > xMax;
    const binW = pickBinWidth(xMax, compact ? 28 : 42);
    const nBins = Math.max(4, Math.ceil((xMax + 1) / binW));
    const axisEnd = nBins * binW;
    const xScale = (val) => pad.l + (Math.max(0, Math.min(axisEnd, val)) / axisEnd) * plotW;

    const parts = [
      `<svg class="depth-hist-svg" viewBox="0 0 ${w} ${h}" role="img" aria-label="Variant depth distribution histogram">`,
    ];

    // Shaded exclusion zones outside [minDepth, maxDepth]
    const xLo = xScale(minDepth);
    const xHi = xScale(Math.min(axisEnd, maxDepth + 1));
    if (xLo > pad.l) {
      parts.push(`<rect x="${pad.l.toFixed(1)}" y="${pad.t}" width="${(xLo - pad.l).toFixed(1)}" height="${plotH}" class="svg-excl-zone"/>`);
    }
    if (maxDepth < axisEnd && xHi < pad.l + plotW) {
      parts.push(`<rect x="${xHi.toFixed(1)}" y="${pad.t}" width="${(pad.l + plotW - xHi).toFixed(1)}" height="${plotH}" class="svg-excl-zone"/>`);
    }

    // Subtle horizontal gridlines
    for (let g = 1; g <= 2; g++) {
      const yg = (pad.t + (plotH * g) / 3).toFixed(1);
      parts.push(`<line x1="${pad.l}" y1="${yg}" x2="${pad.l + plotW}" y2="${yg}" class="svg-grid-line"/>`);
    }

    // Bars
    const gap = nBins > 26 ? 0.6 : 1.0;
    if (hist.isQtl) {
      const b1Bins = binDepthMap(hist.b1Counts, nBins, binW);
      const b2Bins = binDepthMap(hist.b2Counts, nBins, binW);
      const peak = Math.max(1, ...b1Bins, ...b2Bins);
      for (let i = 0; i < nBins; i++) {
        const b0 = i * binW;
        const b1 = (i + 1) * binW - 1;
        const inside = b1 >= minDepth && b0 <= maxDepth;
        const x0 = xScale(b0) + gap * 0.5;
        const bw = Math.max(1.2, xScale(b0 + binW) - xScale(b0) - gap);
        const h1 = (b1Bins[i] / peak) * (plotH - 4);
        const h2 = (b2Bins[i] / peak) * (plotH - 4);
        if (b1Bins[i] > 0) {
          parts.push(`<rect x="${x0.toFixed(1)}" y="${(pad.t + plotH - h1).toFixed(1)}" width="${bw.toFixed(1)}" height="${Math.max(1.2, h1).toFixed(1)}" fill="#56B4E9" fill-opacity="${inside ? "0.62" : "0.20"}"/>`);
        }
        if (b2Bins[i] > 0) {
          parts.push(`<rect x="${x0.toFixed(1)}" y="${(pad.t + plotH - h2).toFixed(1)}" width="${bw.toFixed(1)}" height="${Math.max(1.2, h2).toFixed(1)}" fill="#E69F00" fill-opacity="${inside ? "0.52" : "0.18"}"/>`);
        }
      }
    } else {
      const bins = binDepthMap(hist.counts, nBins, binW);
      const peak = Math.max(1, ...bins);
      for (let i = 0; i < nBins; i++) {
        if (bins[i] <= 0) continue;
        const b0 = i * binW;
        const b1 = (i + 1) * binW - 1;
        const inside = b1 >= minDepth && b0 <= maxDepth;
        const x0 = xScale(b0) + gap * 0.5;
        const bw = Math.max(1.2, xScale(b0 + binW) - xScale(b0) - gap);
        const bh = (bins[i] / peak) * (plotH - 4);
        parts.push(`<rect x="${x0.toFixed(1)}" y="${(pad.t + plotH - bh).toFixed(1)}" width="${bw.toFixed(1)}" height="${Math.max(1.2, bh).toFixed(1)}" fill="${inside ? "#0072B2" : "#94a3b8"}" fill-opacity="${inside ? "0.78" : "0.35"}"/>`);
      }
    }

    // Pipeline baseline vertical dotted lines if user altered minDepth/maxDepth
    if (pipeMin !== null && pipeMin !== minDepth && pipeMin <= axisEnd) {
      const px = xScale(pipeMin).toFixed(1);
      parts.push(`<line x1="${px}" y1="${pad.t}" x2="${px}" y2="${pad.t + plotH}" class="svg-pipe-line"/>`);
    }
    if (pipeMax !== null && pipeMax !== maxDepth && pipeMax <= axisEnd) {
      const px = xScale(Math.min(axisEnd, pipeMax + 1)).toFixed(1);
      parts.push(`<line x1="${px}" y1="${pad.t}" x2="${px}" y2="${pad.t + plotH}" class="svg-pipe-line"/>`);
    }

    // Live threshold dashed lines + labels
    const tx1 = xScale(minDepth);
    const tx2 = xScale(Math.min(axisEnd, maxDepth + 1));
    parts.push(`<line x1="${tx1.toFixed(1)}" y1="${pad.t}" x2="${tx1.toFixed(1)}" y2="${pad.t + plotH}" stroke="#D55E00" stroke-width="1.6" stroke-dasharray="3.5 2.5"/>`);
    if (maxDepth < axisEnd) {
      parts.push(`<line x1="${tx2.toFixed(1)}" y1="${pad.t}" x2="${tx2.toFixed(1)}" y2="${pad.t + plotH}" stroke="#D55E00" stroke-width="1.6" stroke-dasharray="3.5 2.5"/>`);
      const pos = pickThresholdLabelPositions(tx1, tx2, pad.l, pad.l + plotW);
      parts.push(`<text x="${pos.x1.toFixed(1)}" y="${pad.t - 5}" text-anchor="${pos.a1}" class="svg-thresh-text">d=${minDepth}</text>`);
      parts.push(`<text x="${pos.x2.toFixed(1)}" y="${pad.t - 5}" text-anchor="${pos.a2}" class="svg-thresh-text">D=${maxDepth}</text>`);
    } else {
      const lx = Math.max(pad.l + 18, Math.min(pad.l + plotW - 18, tx1));
      parts.push(`<text x="${lx.toFixed(1)}" y="${pad.t - 5}" text-anchor="middle" class="svg-thresh-text">d=${minDepth}</text>`);
      parts.push(`<text x="${(pad.l + plotW).toFixed(1)}" y="${pad.t - 5}" text-anchor="end" class="svg-axis-text">D=${maxDepth}</text>`);
    }

    // X-axis & ticks
    const yBase = pad.t + plotH;
    parts.push(`<line x1="${pad.l}" y1="${yBase}" x2="${pad.l + plotW}" y2="${yBase}" class="svg-axis-line"/>`);
    const tickFracs = [0, 0.25, 0.5, 0.75, 1];
    let lastTickVal = -1;
    for (let t = 0; t < tickFracs.length; t++) {
      const f = tickFracs[t];
      const val = f === 1 ? axisEnd : Math.round((axisEnd * f) / binW) * binW;
      if (val === lastTickVal) continue;
      lastTickVal = val;
      const xt = xScale(val).toFixed(1);
      const anchor = f === 0 ? "start" : (f === 1 ? "end" : "middle");
      const label = f === 1 && hasOverflow ? `${val}+×` : `${val}×`;
      parts.push(`<line x1="${xt}" y1="${yBase}" x2="${xt}" y2="${yBase + 3}" class="svg-axis-line"/>`);
      parts.push(`<text x="${xt}" y="${yBase + (compact ? 14 : 16)}" text-anchor="${anchor}" class="svg-axis-text">${label}</text>`);
    }

    parts.push("</svg>");

    const summaryText = hist.isQtl
      ? `Kept: ${fmtInt(kept)} / ${fmtInt(total)} (${pct.toFixed(1)}%) · B1 med ${hist.b1Median}× / B2 med ${hist.b2Median}×`
      : `Kept: ${fmtInt(kept)} / ${fmtInt(total)} (${pct.toFixed(1)}%) · med ${hist.median}×`;

    return {
      svg: parts.join(""),
      kept,
      total,
      pct,
      summaryText,
      isLowRetention,
      b1Median: hist.isQtl ? hist.b1Median : undefined,
      b2Median: hist.isQtl ? hist.b2Median : undefined,
      median: hist.isQtl ? undefined : hist.median,
    };
  }

  function buildSampleDepthRangeSvg(dataset, state) {
    const depths = dataset && dataset.qc && dataset.qc.variant && dataset.qc.variant.depths;
    if (!depths || typeof depths !== "object") return null;

    const rawKeys = Object.keys(depths).filter((k) => {
      const d = depths[k];
      return d && Number.isFinite(Number(d.median));
    });
    if (!rawKeys.length) return null;

    const ordered = [
      ...SAMPLE_ORDER.filter((k) => rawKeys.includes(k)),
      ...rawKeys.filter((k) => !SAMPLE_ORDER.includes(k)),
    ];

    const { pipeMin, pipeMax } = getPipelineDepthDefaults(dataset);
    const liveMin = state && Number.isFinite(Number(state.minDepth)) ? Number(state.minDepth) : pipeMin;
    const liveMax = state && Number.isFinite(Number(state.maxDepth)) ? Number(state.maxDepth) : pipeMax;

    let maxP95 = 0;
    let maxP99 = 0;
    for (let i = 0; i < ordered.length; i++) {
      const d = depths[ordered[i]];
      const p95 = Number.isFinite(Number(d.p95)) ? Number(d.p95) : Number(d.median);
      const p99 = Number.isFinite(Number(d.p99)) ? Number(d.p99) : p95;
      if (p95 > maxP95) maxP95 = p95;
      if (p99 > maxP99) maxP99 = p99;
    }
    const threshRef = Math.max(pipeMax || 0, liveMax || 0);
    const cappedUpper = maxP99 > maxP95 * 2.5 ? Math.ceil(maxP95 * 1.6) : maxP99;
    const xMax = Math.max(20, Math.ceil(Math.max(cappedUpper, threshRef) * 1.08));

    const w = 560;
    const rowH = 30;
    const pad = { l: 74, r: 132, t: 24, b: 26 };
    const plotW = w - pad.l - pad.r;
    const plotH = ordered.length * rowH;
    const h = pad.t + plotH + pad.b;
    const xScale = (v) => pad.l + (Math.max(0, Math.min(xMax, Number(v) || 0)) / xMax) * plotW;

    const parts = [
      `<svg class="depth-range-svg" viewBox="0 0 ${w} ${h}" role="img" aria-label="Pre-filter VCF depth quantiles by sample">`,
    ];

    // Pipeline allowed band [pipeMin, pipeMax]
    const bandMin = pipeMin ?? liveMin;
    const bandMax = pipeMax ?? liveMax;
    if (bandMin !== null && bandMax !== null) {
      const bx0 = xScale(bandMin);
      const bx1 = xScale(bandMax);
      if (bx1 > bx0) {
        parts.push(`<rect x="${bx0.toFixed(1)}" y="${pad.t}" width="${(bx1 - bx0).toFixed(1)}" height="${plotH}" class="svg-allow-band"/>`);
      }
    }

    // Subtle vertical grid lines
    const gridTicks = [0, 0.25, 0.5, 0.75, 1];
    for (let i = 0; i < gridTicks.length; i++) {
      const val = Math.round(xMax * gridTicks[i]);
      const xg = xScale(val).toFixed(1);
      parts.push(`<line x1="${xg}" y1="${pad.t}" x2="${xg}" y2="${pad.t + plotH}" class="svg-grid-line"/>`);
      const anchor = i === 0 ? "start" : (i === gridTicks.length - 1 ? "end" : "middle");
      parts.push(`<text x="${xg}" y="${pad.t + plotH + 16}" text-anchor="${anchor}" class="svg-axis-text">${val}×</text>`);
    }

    // Sample rows (p5-p95 whisker, p25-p75 box, median marker, p99 diamond)
    for (let i = 0; i < ordered.length; i++) {
      const key = ordered[i];
      const d = depths[key];
      const p5 = Number.isFinite(Number(d.p5)) ? Number(d.p5) : 0;
      const p25 = Number.isFinite(Number(d.p25)) ? Number(d.p25) : Number(d.median);
      const med = Number(d.median);
      const p75 = Number.isFinite(Number(d.p75)) ? Number(d.p75) : med;
      const p95 = Number.isFinite(Number(d.p95)) ? Number(d.p95) : p75;
      const p99 = Number.isFinite(Number(d.p99)) ? Number(d.p99) : p95;

      const cy = pad.t + i * rowH + rowH / 2;
      const color = SAMPLE_COLORS[key] || "#64748b";
      const label = SAMPLE_LABELS[key] || key;

      parts.push(`<line x1="${pad.l}" y1="${cy.toFixed(1)}" x2="${pad.l + plotW}" y2="${cy.toFixed(1)}" class="svg-row-guide"/>`);
      parts.push(`<text x="${pad.l - 8}" y="${(cy + 3.5).toFixed(1)}" text-anchor="end" class="svg-sample-label">${esc(label)}</text>`);

      const x5 = xScale(p5);
      const x25 = xScale(p25);
      const x50 = xScale(med);
      const x75 = xScale(p75);
      const x95 = xScale(p95);
      const x99 = xScale(p99);

      // p5-p95 whisker + caps
      parts.push(`<line x1="${x5.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${x95.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${color}" stroke-width="1.6" stroke-opacity="0.75"/>`);
      parts.push(`<line x1="${x5.toFixed(1)}" y1="${(cy - 3).toFixed(1)}" x2="${x5.toFixed(1)}" y2="${(cy + 3).toFixed(1)}" stroke="${color}" stroke-width="1.3"/>`);
      parts.push(`<line x1="${x95.toFixed(1)}" y1="${(cy - 3).toFixed(1)}" x2="${x95.toFixed(1)}" y2="${(cy + 3).toFixed(1)}" stroke="${color}" stroke-width="1.3"/>`);

      // IQR box p25-p75
      const boxW = Math.max(3, x75 - x25);
      parts.push(`<rect x="${x25.toFixed(1)}" y="${(cy - 5).toFixed(1)}" width="${boxW.toFixed(1)}" height="10" rx="2" fill="${color}" fill-opacity="0.78"/>`);

      // Median mark
      parts.push(`<circle cx="${x50.toFixed(1)}" cy="${cy.toFixed(1)}" r="3.4" fill="#ffffff" stroke="#181d24" stroke-width="1.6"/>`);

      // p99 hollow diamond
      const xd = x99.toFixed(1);
      const yTop = (cy - 3.2).toFixed(1);
      const yBot = (cy + 3.2).toFixed(1);
      const xdL = (x99 - 3.2).toFixed(1);
      const xdR = (x99 + 3.2).toFixed(1);
      parts.push(`<polygon points="${xd},${yTop} ${xdR},${cy.toFixed(1)} ${xd},${yBot} ${xdL},${cy.toFixed(1)}" fill="none" stroke="${color}" stroke-width="1.3"/>`);

      parts.push(`<text x="${(pad.l + plotW + 8).toFixed(1)}" y="${(cy + 3.5).toFixed(1)}" class="svg-sample-readout">med ${med.toFixed(0)}× (${p5.toFixed(0)}–${p95.toFixed(0)}×)</text>`);
    }

    // Pipeline threshold dashed lines
    if (bandMin !== null && bandMax !== null) {
      const bx0 = xScale(bandMin);
      const bx1 = xScale(bandMax);
      const bPos = pickThresholdLabelPositions(bx0, bx1, pad.l, pad.l + plotW);
      parts.push(`<line x1="${bx0.toFixed(1)}" y1="${pad.t}" x2="${bx0.toFixed(1)}" y2="${pad.t + plotH}" stroke="#009E73" stroke-width="1.5" stroke-dasharray="4 2.5"/>`);
      if (bandMax <= xMax) {
        parts.push(`<line x1="${bx1.toFixed(1)}" y1="${pad.t}" x2="${bx1.toFixed(1)}" y2="${pad.t + plotH}" stroke="#009E73" stroke-width="1.5" stroke-dasharray="4 2.5"/>`);
        parts.push(`<text x="${bPos.x1.toFixed(1)}" y="${pad.t - 5}" text-anchor="${bPos.a1}" class="svg-pipe-thresh-text">d=${bandMin}</text>`);
        parts.push(`<text x="${bPos.x2.toFixed(1)}" y="${pad.t - 5}" text-anchor="${bPos.a2}" class="svg-pipe-thresh-text">D=${bandMax}</text>`);
      } else {
        parts.push(`<text x="${bPos.x1.toFixed(1)}" y="${pad.t - 5}" text-anchor="${bPos.a1}" class="svg-pipe-thresh-text">d=${bandMin}</text>`);
      }
    }

    // Live Tune overlay lines if changed from pipeline defaults
    if (liveMin !== null && pipeMin !== null && liveMin !== pipeMin) {
      const lx = xScale(liveMin).toFixed(1);
      parts.push(`<line x1="${lx}" y1="${pad.t}" x2="${lx}" y2="${pad.t + plotH}" stroke="#D55E00" stroke-width="1.5" stroke-dasharray="2.5 2"/>`);
    }
    if (liveMax !== null && pipeMax !== null && liveMax !== pipeMax && liveMax <= xMax) {
      const lx = xScale(liveMax).toFixed(1);
      parts.push(`<line x1="${lx}" y1="${pad.t}" x2="${lx}" y2="${pad.t + plotH}" stroke="#D55E00" stroke-width="1.5" stroke-dasharray="2.5 2"/>`);
    }

    parts.push(`<line x1="${pad.l}" y1="${pad.t + plotH}" x2="${pad.l + plotW}" y2="${pad.t + plotH}" class="svg-axis-line"/>`);
    parts.push("</svg>");
    return parts.join("");
  }

  function renderHistLegendHtml(dataset) {
    if (dataset && dataset.tool === "qtlseq") {
      return `
        <span class="depth-leg-item"><span class="legend-dot" style="background:#56B4E9"></span>Bulk 1</span>
        <span class="depth-leg-item"><span class="legend-dot" style="background:#E69F00"></span>Bulk 2</span>
        <span class="depth-leg-item"><span class="depth-dash-swatch"></span>Threshold</span>
      `;
    }
    return `
      <span class="depth-leg-item"><span class="legend-dot" style="background:#0072B2"></span>Bulk (kept)</span>
      <span class="depth-leg-item"><span class="depth-dash-swatch"></span>Threshold</span>
    `;
  }

  function renderTuneDepthWidget(container, dataset, state) {
    if (!container || !dataset) return;
    const res = buildDepthHistogramSvg(dataset, state, { compact: true });
    if (!res.svg) {
      container.innerHTML = "";
      return;
    }
    const { pipeMin, pipeMax } = getPipelineDepthDefaults(dataset);
    const pipeFloor = (pipeMin !== null && pipeMax !== null)
      ? `<div class="depth-viz-sub muted">Loaded sites pre-filtered by pipeline (-d ${pipeMin}, -D ${pipeMax}).</div>`
      : "";
    container.innerHTML = `
      <div class="depth-viz-head">
        <span class="depth-viz-title">Depth Distribution</span>
        <div class="depth-viz-legend">${renderHistLegendHtml(dataset)}</div>
      </div>
      ${res.svg}
      <div class="depth-viz-meta mono ${res.isLowRetention ? "is-warn" : ""}">${esc(res.summaryText)}</div>
      ${pipeFloor}
    `;
  }

  function renderQcPanel(container, dataset, analysis, stateOrOnCopy, maybeOnCopy) {
    if (!container) return;
    let state = null;
    let onCopyCmd = null;
    if (typeof stateOrOnCopy === "function") {
      onCopyCmd = stateOrOnCopy;
    } else {
      state = stateOrOnCopy || null;
      onCopyCmd = typeof maybeOnCopy === "function" ? maybeOnCopy : null;
    }

    const summary = dataset.summary || null;
    const qc = dataset.qc || null;
    const histRes = buildDepthHistogramSvg(dataset, state, { compact: false });
    const rangeSvg = buildSampleDepthRangeSvg(dataset, state);

    const depthCardHtml = (rangeSvg || histRes.svg) ? `
      <article class="card">
        <div class="card-header"><h3>Depth Distribution &amp; Filter Thresholds</h3></div>
        <div class="qc-depth-grid ${rangeSvg && histRes.svg ? "" : "is-single"}">
          ${rangeSvg ? `
            <div class="qc-depth-pane">
              <div class="depth-viz-head">
                <span class="depth-viz-title">Pre-filter VCF Depth by Sample</span>
                <div class="depth-viz-legend">
                  <span class="depth-leg-item muted">Whisker p5–p95 · Box p25–p75 · Dot med · ◇ p99</span>
                </div>
              </div>
              ${rangeSvg}
            </div>
          ` : ""}
          ${histRes.svg ? `
            <div class="qc-depth-pane">
              <div class="depth-viz-head">
                <span class="depth-viz-title">Loaded Variant Depth Histogram</span>
                <div class="depth-viz-legend">${renderHistLegendHtml(dataset)}</div>
              </div>
              ${histRes.svg}
              <div class="depth-viz-meta mono ${histRes.isLowRetention ? "is-warn" : ""}">${esc(histRes.summaryText)}</div>
            </div>
          ` : ""}
        </div>
      </article>
    ` : "";

    if (!summary && !qc) {
      container.innerHTML = `
        <div class="qc-empty-card">
          <h4>Legacy v2 or Standalone TSV Input Detected</h4>
          <p class="muted">No v3 <code>summary.json</code> or <code>qc/qc_metrics.json</code> was found in this folder. Interactive plots, live sliding-window tuning, and candidate interval detection remain fully available in the <strong>Genome Explorer</strong> view.</p>
          <p class="muted">Active dataset counts: <strong>${fmtInt(dataset.variants.length)}</strong> loaded variants across <strong>${fmtInt(dataset.chroms.length)}</strong> contigs.</p>
        </div>
        ${depthCardHtml}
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
                <td class="mono">${b.markdup_skipped ? "Skipped" : fmtPct(b.duplicate_rate)}</td>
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
        <div class="qc-kpi"><span>Candidate Loci</span><strong class="mono">${fmtInt(analysis.intervals.length)}</strong><small class="muted">${(() => { const n = analysis.intervals.filter((i) => i.isP99).length; return `${n} ${n === 1 ? "region" : "regions"} reaching p99`; })()}</small></div>
      </div>

      <article class="card">
        <div class="card-header">
          <h3>Auto-Parameter Provenance</h3>
          ${reproCmd ? `<button type="button" class="btn btn-subtle btn-xs" id="btn-copy-repro">Copy Reproducible Command</button>` : ""}
        </div>
        ${reproCmd ? `<pre class="qc-cmd-box mono">${esc(reproCmd)}</pre>` : ""}
        ${paramRows ? `
          <div class="table-scroll">
            <table class="data-table data-table-wrap">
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

      ${depthCardHtml}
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
    computeDepthHistogramData,
    buildDepthHistogramSvg,
    buildSampleDepthRangeSvg,
    renderTuneDepthWidget,
    renderQcPanel,
  };
})(typeof window !== "undefined" ? window : globalThis);
