/* Interactive Genome Minimap & Dynamic-Height Chromosome Explorer (Okabe-Ito Palette) */
(function (root) {
  "use strict";

  const PALETTE = {
    mean: "#D55E00",
    p95: "#009E73",
    p99: "#0072B2",
    peakFill: "rgba(213, 94, 0, 0.20)",
    dotPrimary: "#7C9BB8",
    dotBulk1: "#56B4E9",
    dotBulk2: "#E69F00",
    high: "#7B2C6F",
    moderate: "#334155",
    baseline: "#334155",
  };

  function themeColors() {
    const cs = getComputedStyle(document.documentElement);
    const get = (v, fb) => (cs.getPropertyValue(v) || "").trim() || fb;
    return {
      surface: get("--surface", "#ffffff"),
      surfaceSub: get("--surface-sub", "#fafbfc"),
      ink: get("--ink", "#181d24"),
      muted: get("--ink-muted", "#525e6e"),
      border: get("--border", "#e3e7ed"),
      borderStrong: get("--border-strong", "#cbd3de"),
      signal: get("--signal", "#d55e00"),
      grid: get("--grid-line", "#edf0f4"),
      ...PALETTE,
    };
  }

  function resizeHiDpiCanvas(canvas, cssHeight) {
    const dpr = Math.max(window.devicePixelRatio || 1, 1);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(320, Math.round(rect.width || (canvas.parentElement && canvas.parentElement.clientWidth) || 900));
    const h = cssHeight;
    canvas.style.height = `${h}px`;
    canvas.width = w * dpr;
    canvas.height = h * dpr;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  function getMetricMeta(dataset, metric) {
    const isQtl = dataset.tool === "qtlseq";
    if (!isQtl || metric === "delta") {
      if (isQtl) {
        return {
          key: "delta",
          label: "ΔSNP-index",
          yMin: -1.08,
          yMax: 1.08,
          ticks: [-1.0, -0.5, 0.0, 0.5, 1.0],
          baseline: 0.0,
          twoSided: true,
          showCI: true,
          dotColor: PALETTE.dotPrimary,
          varVal: (v) => v.delta,
          winVal: (w) => w.meanIdx,
        };
      }
      const isPlus = dataset.tool === "mutmap_plus";
      return {
        key: "snpIndex",
        label: isPlus ? "ΔSNP-index" : "SNP-index",
        yMin: isPlus ? -1.08 : -0.05,
        yMax: isPlus ? 1.08 : 1.06,
        ticks: isPlus ? [-1.0, -0.5, 0.0, 0.5, 1.0] : [0.0, 0.25, 0.5, 0.75, 1.0],
        baseline: isPlus ? 0.0 : 0.5,
        twoSided: isPlus,
        showCI: true,
        dotColor: PALETTE.dotPrimary,
        varVal: (v) => v.snpIndex,
        winVal: (w) => w.meanIdx,
      };
    }
    if (metric === "bulk1") {
      return {
        key: "bulk1",
        label: "Bulk 1 SNP-index",
        yMin: -0.05,
        yMax: 1.06,
        ticks: [0.0, 0.25, 0.5, 0.75, 1.0],
        baseline: 0.5,
        twoSided: false,
        showCI: false,
        dotColor: PALETTE.dotBulk1,
        varVal: (v) => v.bulk1Idx,
        winVal: (w) => w.meanBulk1,
      };
    }
    return {
      key: "bulk2",
      label: "Bulk 2 SNP-index",
      yMin: -0.05,
      yMax: 1.06,
      ticks: [0.0, 0.25, 0.5, 0.75, 1.0],
      baseline: 0.5,
      twoSided: false,
      showCI: false,
      dotColor: PALETTE.dotBulk2,
      varVal: (v) => v.bulk2Idx,
      winVal: (w) => w.meanBulk2,
    };
  }

  function getActiveTracks(dataset, state) {
    if (!dataset || dataset.tool !== "qtlseq") {
      return [getMetricMeta(dataset, (state && state.metric) || "delta")];
    }
    const qt = state && state.qtlTracks;
    if (!qt) {
      return [
        getMetricMeta(dataset, "bulk1"),
        getMetricMeta(dataset, "bulk2"),
        getMetricMeta(dataset, "delta"),
      ];
    }
    const keys = ["bulk1", "bulk2", "delta"].filter((k) => Boolean(qt[k]));
    return (keys.length ? keys : ["delta"]).map((k) => getMetricMeta(dataset, k));
  }

  function getOverviewMetricKey(dataset, state) {
    if (!dataset || dataset.tool !== "qtlseq") return "delta";
    const qt = state && state.qtlTracks;
    if (!qt || qt.delta) return "delta";
    const active = getActiveTracks(dataset, state);
    return active.length ? active[0].key : "delta";
  }

  function computeTrackBands(tracks, topY, totalH, gap) {
    const n = tracks.length;
    if (n <= 1) return [{ meta: tracks[0], top: topY, height: totalH }];
    const availH = Math.max(90, totalH - gap * (n - 1));
    const hasDelta = tracks.some((t) => t.key === "delta");
    const weights = n === 3
      ? tracks.map((t) => (t.key === "delta" ? 0.42 : 0.29))
      : (hasDelta ? tracks.map((t) => (t.key === "delta" ? 0.56 : 0.44)) : [0.5, 0.5]);
    const wSum = weights.reduce((a, b) => a + b, 0) || 1;
    let curY = topY;
    return tracks.map((meta, idx) => {
      const h = (availH * weights[idx]) / wSum;
      const band = { meta, top: curY, height: h };
      curY += h + gap;
      return band;
    });
  }

  function computeManhattanLayout(dataset, analysis, plotW) {
    const chroms = (dataset.primaryChroms && dataset.primaryChroms.length ? dataset.primaryChroms : dataset.chroms).slice(0, 50);
    const otherChroms = dataset.otherChroms || [];
    const spans = chroms.map((c) => {
      const len = dataset.chromLengths[c] || 1;
      const vars = analysis.byChr.get(c) || [];
      const wins = analysis.windowsByChr.get(c) || [];
      const maxV = vars.length ? vars[vars.length - 1].pos : 0;
      const maxW = wins.length ? wins[wins.length - 1].pos : 0;
      return Math.max(len, maxV, maxW, 1000);
    });

    let otherSpan = 0;
    const otherVars = [];
    if (otherChroms.length > 0) {
      let sumOtherLen = 0;
      for (const oc of otherChroms) {
        sumOtherLen += (dataset.chromLengths[oc] || 1000);
        const ov = analysis.byChr.get(oc) || [];
        for (const v of ov) otherVars.push(v);
      }
      const medianSpan = spans.length ? spans[Math.floor(spans.length / 2)] : 1000000;
      otherSpan = Math.max(medianSpan * 0.45, Math.min(sumOtherLen, medianSpan * 0.9));
    }

    const allSpans = otherSpan > 0 ? [...spans, otherSpan] : spans;
    const totalRaw = allSpans.reduce((a, b) => a + b, 0) || 1;
    const nSlots = allSpans.length;
    const gapPx = nSlots > 1 ? Math.min(5, Math.max(2, plotW * 0.004)) : 0;
    const usableW = Math.max(50, plotW - gapPx * Math.max(0, nSlots - 1));

    let xCursor = 0;
    const regions = [];
    for (let i = 0; i < chroms.length; i++) {
      const wPx = (spans[i] / totalRaw) * usableW;
      regions.push({ chrom: chroms[i], spanBp: spans[i], x0: xCursor, x1: xCursor + wPx, idx: i, isOther: false });
      xCursor += wPx + gapPx;
    }
    if (otherSpan > 0) {
      const wPx = (otherSpan / totalRaw) * usableW;
      regions.push({
        chrom: `Other (${otherChroms.length})`,
        spanBp: otherSpan,
        x0: xCursor,
        x1: xCursor + wPx,
        idx: chroms.length,
        isOther: true,
        otherChroms,
        otherVars,
      });
    }
    return { regions, totalBp: totalRaw };
  }

  function drawVariantDot(ctx, x, y, v, baseColor, highColor, modColor, isSelected, opts) {
    if (isSelected) {
      ctx.save();
      ctx.beginPath();
      ctx.arc(x, y, 6.5, 0, Math.PI * 2);
      ctx.strokeStyle = "#181d24";
      ctx.lineWidth = 2;
      ctx.fillStyle = "#fde047";
      ctx.fill();
      ctx.stroke();
      ctx.restore();
      return;
    }
    const showHigh = !opts || opts.showHigh !== false;
    const showMod = !opts || opts.showModerate !== false;
    if (v.impact === "HIGH" && showHigh) {
      ctx.strokeStyle = highColor;
      ctx.lineWidth = 1.9;
      ctx.beginPath();
      ctx.moveTo(x - 3.6, y - 3.6);
      ctx.lineTo(x + 3.6, y + 3.6);
      ctx.moveTo(x + 3.6, y - 3.6);
      ctx.lineTo(x - 3.6, y + 3.6);
      ctx.stroke();
    } else if (v.impact === "MODERATE" && showMod) {
      ctx.strokeStyle = modColor;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.moveTo(x - 3.4, y);
      ctx.lineTo(x + 3.4, y);
      ctx.moveTo(x, y - 3.4);
      ctx.lineTo(x, y + 3.4);
      ctx.stroke();
    } else {
      ctx.fillStyle = baseColor;
      ctx.globalAlpha = 0.58;
      ctx.beginPath();
      ctx.arc(x, y, 1.9, 0, Math.PI * 2);
      ctx.fill();
      ctx.globalAlpha = 1;
    }
  }

  function drawLineSeries(ctx, pts, xFn, yFn, color, width, dash, haloSurface) {
    if (haloSurface) {
      drawLineSeries(ctx, pts, xFn, yFn, haloSurface, width + 1.8, dash, null);
    }
    ctx.save();
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    ctx.lineCap = "round";
    if (dash) ctx.setLineDash(dash);
    ctx.beginPath();
    let started = false;
    for (let i = 0; i < pts.length; i++) {
      const yVal = yFn(pts[i]);
      if (!Number.isFinite(yVal)) {
        started = false;
        continue;
      }
      const x = xFn(pts[i]);
      if (!started) {
        ctx.moveTo(x, yVal);
        started = true;
      } else {
        ctx.lineTo(x, yVal);
      }
    }
    ctx.stroke();
    ctx.restore();
  }

  function drawPeakFill(ctx, wins, xFn, yScale, metricMeta, fillStyle) {
    if (!metricMeta.showCI || !wins.length) return;
    ctx.save();
    ctx.fillStyle = fillStyle;
    const drawSide = (sign) => {
      let inPeak = false;
      for (let i = 0; i < wins.length; i++) {
        const w = wins[i];
        const mv = metricMeta.winVal(w);
        const p95 = sign * Math.abs(w.meanP95);
        const active = Number.isFinite(mv) && Number.isFinite(p95) && (sign > 0 ? mv > p95 : mv < p95);
        const x = xFn(w.pos);
        if (active) {
          const ym = yScale(mv);
          const yp = yScale(p95);
          if (!inPeak) {
            ctx.beginPath();
            ctx.moveTo(x, yp);
            ctx.lineTo(x, ym);
            inPeak = { pts: [[x, yp]] };
          } else {
            ctx.lineTo(x, ym);
            inPeak.pts.push([x, yp]);
          }
        } else if (inPeak) {
          for (let j = inPeak.pts.length - 1; j >= 0; j--) {
            ctx.lineTo(inPeak.pts[j][0], inPeak.pts[j][1]);
          }
          ctx.closePath();
          ctx.fill();
          inPeak = false;
        }
      }
      if (inPeak) {
        for (let j = inPeak.pts.length - 1; j >= 0; j--) {
          ctx.lineTo(inPeak.pts[j][0], inPeak.pts[j][1]);
        }
        ctx.closePath();
        ctx.fill();
      }
    };
    drawSide(1);
    if (metricMeta.twoSided) drawSide(-1);
    ctx.restore();
  }

  function drawCrispAxesAndGrid(ctx, pad, plotW, plotH, yScale, metricMeta, pal, showYTitle, compact) {
    ctx.font = compact
      ? '10px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif'
      : '10.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    const ticks = compact ? (metricMeta.twoSided ? [-1.0, 0.0, 1.0] : [0.0, 0.5, 1.0]) : metricMeta.ticks;
    for (const tick of ticks) {
      const y = yScale(tick);
      ctx.save();
      const isBase = Math.abs(tick - metricMeta.baseline) < 1e-6;
      ctx.strokeStyle = isBase ? pal.baseline : pal.grid;
      if (isBase) ctx.setLineDash([4, 3]);
      ctx.lineWidth = isBase ? 1.0 : 0.8;
      ctx.beginPath();
      ctx.moveTo(pad.l, y);
      ctx.lineTo(pad.l + plotW, y);
      ctx.stroke();
      ctx.restore();
      ctx.fillStyle = pal.muted;
      ctx.fillText(tick.toFixed(metricMeta.twoSided ? 1 : (compact ? 1 : 2)), pad.l - 6, y);
    }

    if (showYTitle) {
      ctx.save();
      ctx.translate(15, pad.t + plotH / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.fillStyle = pal.ink;
      ctx.font = '600 11px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
      ctx.fillText(metricMeta.label, 0, 0);
      ctx.restore();
    }
  }

  function drawFourSidedFrame(ctx, pad, plotW, plotH, pal) {
    ctx.strokeStyle = pal.borderStrong;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(pad.l, pad.t);
    ctx.lineTo(pad.l + plotW, pad.t);
    ctx.lineTo(pad.l + plotW, pad.t + plotH);
    ctx.stroke();

    ctx.strokeStyle = pal.ink;
    ctx.lineWidth = 1.1;
    ctx.beginPath();
    ctx.moveTo(pad.l, pad.t);
    ctx.lineTo(pad.l, pad.t + plotH);
    ctx.lineTo(pad.l + plotW, pad.t + plotH);
    ctx.stroke();
  }

  function shortenContigLabel(name, maxLen) {
    const lim = maxLen || 16;
    const s = String(name || "");
    if (s.length <= lim) return s;
    const head = Math.max(4, Math.min(6, Math.floor((lim - 1) / 2)));
    const tail = Math.max(4, lim - head - 1);
    return `${s.slice(0, head)}…${s.slice(-tail)}`;
  }

  function planOverviewXLabels(regions, padL, plotW, selectedChrom, peakChromSet, measureFn) {
    const meas = typeof measureFn === "function" ? measureFn : (t) => String(t).length * 6.2;
    const cands = (regions || []).map((reg) => {
      const label = shortenContigLabel(reg.chrom, 16);
      const cx = padL + (reg.x0 + reg.x1) / 2;
      const tw = meas(label);
      return {
        reg,
        cx,
        drawX: cx,
        align: "center",
        left: cx - tw / 2,
        right: cx + tw / 2,
        label,
        tw,
        isSelected: !reg.isOther && reg.chrom === selectedChrom,
        isPeak: Boolean(!reg.isOther && peakChromSet && peakChromSet.has(reg.chrom)),
      };
    });
    if (!cands.length) return { rotated: false, padBottom: 22, items: [] };

    if (cands[0].left < padL - 2) {
      cands[0].align = "left";
      cands[0].drawX = padL;
      cands[0].left = padL;
      cands[0].right = padL + cands[0].tw;
    }
    const last = cands[cands.length - 1];
    if (last.right > padL + plotW + 2) {
      last.align = "right";
      last.drawX = padL + plotW;
      last.right = padL + plotW;
      last.left = padL + plotW - last.tw;
    }

    let fitsHoriz = cands[0].left >= padL - 2 && last.right <= padL + plotW + 2;
    for (let i = 1; fitsHoriz && i < cands.length; i++) {
      if (cands[i].left < cands[i - 1].right + 6) {
        fitsHoriz = false;
      }
    }
    if (fitsHoriz) {
      return { rotated: false, padBottom: 22, items: cands };
    }

    const angle = (40 * Math.PI) / 180;
    const cos40 = Math.cos(angle);
    const sin40 = Math.sin(angle);
    const minPitch = 15;
    const ordered = [
      ...cands.filter((c) => c.isSelected),
      ...cands.filter((c) => !c.isSelected && c.isPeak),
      ...cands.filter((c) => !c.isSelected && !c.isPeak && (c.reg.idx === 0 || c.reg.isOther)),
      ...cands.filter((c) => !c.isSelected && !c.isPeak && c.reg.idx !== 0 && !c.reg.isOther),
    ];

    const placed = [];
    for (const c of ordered) {
      const collides = placed.some((p) => Math.abs(c.cx - p.cx) < minPitch);
      if (collides && !(c.isSelected && placed.length === 0)) continue;
      let lbl = c.label;
      let tw = c.tw;
      if (c.cx - tw * cos40 < 4) {
        for (let lim = 12; lim >= 7; lim -= 2) {
          const candLbl = shortenContigLabel(c.reg.chrom, lim);
          const candTw = meas(candLbl);
          lbl = candLbl;
          tw = candTw;
          if (c.cx - tw * cos40 >= 4) break;
        }
      }
      placed.push({ ...c, label: lbl, tw });
    }
    placed.sort((a, b) => a.cx - b.cx);
    const maxTw = placed.reduce((m, p) => Math.max(m, p.tw), 24);
    const padBottom = Math.min(82, Math.max(50, Math.ceil(maxTw * sin40 + 18)));
    return { rotated: true, padBottom, items: placed };
  }

  function renderOverviewToCtx(ctx, w, h, dataset, analysis, state) {
    const pal = themeColors();
    const metricMeta = getMetricMeta(dataset, getOverviewMetricKey(dataset, state));
    const provPad = { l: 48, r: 12 };
    const plotW = Math.max(100, w - provPad.l - provPad.r);
    const { regions } = computeManhattanLayout(dataset, analysis, plotW);
    const peakChromSet = new Set((analysis && analysis.intervals ? analysis.intervals : []).map((iv) => iv.chrom));
    const xLabelPlan = planOverviewXLabels(regions, provPad.l, plotW, state.selectedChrom, peakChromSet, (txt) => {
      ctx.font = '500 10px "SF Mono", ui-monospace, monospace';
      return ctx.measureText(txt).width;
    });
    const pad = { l: provPad.l, r: provPad.r, t: 8, b: xLabelPlan.padBottom };
    const plotH = Math.max(50, h - pad.t - pad.b);

    ctx.clearRect(0, 0, w, h);
    ctx.fillStyle = pal.surface;
    ctx.fillRect(0, 0, w, h);

    const yScale = (v) => pad.t + ((metricMeta.yMax - v) / (metricMeta.yMax - metricMeta.yMin)) * plotH;

    for (const reg of regions) {
      const xStart = pad.l + reg.x0;
      const bandW = reg.x1 - reg.x0;
      if (reg.idx % 2 === 1) {
        ctx.fillStyle = pal.surfaceSub;
        ctx.fillRect(xStart, pad.t, bandW, plotH);
      }
      if (!reg.isOther && reg.chrom === state.selectedChrom) {
        ctx.fillStyle = "rgba(213, 94, 0, 0.06)";
        ctx.fillRect(xStart, pad.t, bandW, plotH);
        // Clean vermilion top selection bar instead of teal box
        ctx.fillStyle = pal.signal;
        ctx.fillRect(xStart, pad.t, bandW, 2.5);
      }
      if (reg.isOther && reg.idx > 0) {
        ctx.save();
        ctx.strokeStyle = pal.muted;
        ctx.setLineDash([2, 3]);
        ctx.beginPath();
        ctx.moveTo(xStart - 2, pad.t);
        ctx.lineTo(xStart - 2, pad.t + plotH);
        ctx.stroke();
        ctx.restore();
      }
    }

    drawCrispAxesAndGrid(ctx, pad, plotW, plotH, yScale, metricMeta, pal, false, false);

    const impactOpts = {
      showHigh: state.showHigh !== false,
      showModerate: state.showModerate !== false,
    };

    for (const reg of regions) {
      const xBase = pad.l + reg.x0;
      const bw = reg.x1 - reg.x0;
      if (reg.isOther) {
        const vars = reg.otherVars || [];
        const nO = vars.length || 1;
        const stride = nO > 800 ? Math.ceil(nO / 800) : 1;
        for (let i = 0; i < nO; i += stride) {
          const v = vars[i];
          const x = xBase + ((i + 0.5) / nO) * bw;
          drawVariantDot(ctx, x, yScale(metricMeta.varVal(v)), v, metricMeta.dotColor, pal.high, pal.moderate, false, impactOpts);
        }
      } else {
        const xMap = (bp) => xBase + (Math.min(Math.max(bp, 0), reg.spanBp) / reg.spanBp) * bw;
        const vars = analysis.byChr.get(reg.chrom) || [];
        const stride = vars.length > 1500 ? Math.ceil(vars.length / 1500) : 1;
        for (let i = 0; i < vars.length; i++) {
          const v = vars[i];
          const isHighActive = v.impact === "HIGH" && impactOpts.showHigh;
          if (!isHighActive && i % stride !== 0) continue;
          drawVariantDot(ctx, xMap(v.pos), yScale(metricMeta.varVal(v)), v, metricMeta.dotColor, pal.high, pal.moderate, false, impactOpts);
        }

        const wins = analysis.windowsByChr.get(reg.chrom) || [];
        if (wins.length > 0) {
          drawPeakFill(ctx, wins, (bp) => xMap(bp), yScale, metricMeta, pal.peakFill);
          if (metricMeta.showCI) {
            if (metricMeta.twoSided) {
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(Math.abs(u.meanP99)), pal.p99, 1.15);
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(-Math.abs(u.meanP99)), pal.p99, 1.15);
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(Math.abs(u.meanP95)), pal.p95, 1.0, [3, 2.5]);
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(-Math.abs(u.meanP95)), pal.p95, 1.0, [3, 2.5]);
            } else {
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(u.meanP99), pal.p99, 1.15);
              drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(u.meanP95), pal.p95, 1.0, [3, 2.5]);
            }
          }
          drawLineSeries(ctx, wins, (u) => xMap(u.pos), (u) => yScale(metricMeta.winVal(u)), pal.mean, 1.85, null, pal.surface);
        }
      }

    }

    drawFourSidedFrame(ctx, pad, plotW, plotH, pal);

    if (!xLabelPlan.rotated) {
      ctx.textBaseline = "top";
      for (const it of xLabelPlan.items) {
        ctx.textAlign = it.align || "center";
        ctx.fillStyle = it.isSelected ? pal.signal : pal.ink;
        ctx.font = it.isSelected
          ? '700 10px "SF Mono", ui-monospace, monospace'
          : '500 10px "SF Mono", ui-monospace, monospace';
        ctx.fillText(it.label, it.drawX !== undefined ? it.drawX : it.cx, pad.t + plotH + 4);
      }
    } else {
      const rot = -(40 * Math.PI) / 180;
      for (const it of xLabelPlan.items) {
        ctx.strokeStyle = it.isSelected ? pal.signal : pal.borderStrong;
        ctx.lineWidth = it.isSelected ? 1.4 : 1.0;
        ctx.beginPath();
        ctx.moveTo(it.cx, pad.t + plotH);
        ctx.lineTo(it.cx, pad.t + plotH + 3.5);
        ctx.stroke();

        ctx.save();
        ctx.translate(it.cx, pad.t + plotH + 5);
        ctx.rotate(rot);
        ctx.textAlign = "right";
        ctx.textBaseline = "top";
        ctx.fillStyle = it.isSelected ? pal.signal : pal.ink;
        ctx.font = it.isSelected
          ? '700 9.5px "SF Mono", ui-monospace, monospace'
          : '500 9.5px "SF Mono", ui-monospace, monospace';
        ctx.fillText(it.label, 0, 0);
        ctx.restore();
      }
    }

    return regions.filter((r) => !r.isOther).map((r) => ({
      chrom: r.chrom,
      x0: pad.l + r.x0,
      x1: pad.l + r.x1,
      spanBp: r.spanBp,
    }));
  }

  function drawOverview(canvas, dataset, analysis, state) {
    if (!canvas) return;
    const rect = canvas.getBoundingClientRect();
    const wEst = Math.max(320, Math.round(rect.width || (canvas.parentElement && canvas.parentElement.clientWidth) || 900));
    const { regions } = computeManhattanLayout(dataset, analysis, Math.max(100, wEst - 60));
    const peakChromSet = new Set((analysis && analysis.intervals ? analysis.intervals : []).map((iv) => iv.chrom));
    const xLabelPlan = planOverviewXLabels(regions, 48, Math.max(100, wEst - 60), state && state.selectedChrom, peakChromSet);
    const cssHeight = xLabelPlan.rotated ? 128 + xLabelPlan.padBottom : 152;
    const { ctx, w, h } = resizeHiDpiCanvas(canvas, cssHeight);
    canvas._chrRegions = renderOverviewToCtx(ctx, w, h, dataset, analysis, state);
  }

  function renderChrToCtx(ctx, w, h, dataset, analysis, state) {
    const pal = themeColors();
    const tracks = getActiveTracks(dataset, state);
    const chrom = state.selectedChrom;
    const chromLen = dataset.chromLengths[chrom] || 1;
    const xStart = state.zoomRange ? state.zoomRange[0] : 0;
    const xEnd = state.zoomRange ? state.zoomRange[1] : chromLen;
    const span = Math.max(1, xEnd - xStart);
    const chromVars = analysis.byChr.get(chrom) || [];
    const chromWins = analysis.windowsByChr.get(chrom) || [];

    ctx.clearRect(0, 0, w, h);
    ctx.fillStyle = pal.surface;
    ctx.fillRect(0, 0, w, h);

    const pad = { l: 58, r: 34, t: 10, b: 28 };
    const plotW = Math.max(120, w - pad.l - pad.r);
    const totalPlotH = Math.max(120, h - pad.t - pad.b);
    const gap = tracks.length > 1 ? 10 : 0;
    const bands = computeTrackBands(tracks, pad.t, totalPlotH, gap);
    const xScale = (pos) => pad.l + ((pos - xStart) / span) * plotW;

    const visWins = chromWins.filter((u) => u.pos >= xStart - span * 0.2 && u.pos <= xEnd + span * 0.2);
    const visVars = [];
    for (let i = 0; i < chromVars.length; i++) {
      const v = chromVars[i];
      if (v.pos >= xStart && v.pos <= xEnd) visVars.push(v);
    }
    const stride = visVars.length > 6000 ? Math.ceil(visVars.length / 6000) : 1;
    const hits = [];

    for (const band of bands) {
      const mMeta = band.meta;
      const subPad = { l: pad.l, r: pad.r, t: band.top, b: 0 };
      const subH = band.height;
      const yScale = (val) => band.top + ((mMeta.yMax - val) / (mMeta.yMax - mMeta.yMin)) * subH;
      const compact = subH < 105;

      ctx.strokeStyle = pal.grid;
      ctx.lineWidth = 0.8;
      for (let i = 1; i < 6; i++) {
        const px = pad.l + (plotW * i) / 6;
        ctx.beginPath();
        ctx.moveTo(px, band.top);
        ctx.lineTo(px, band.top + subH);
        ctx.stroke();
      }

      drawCrispAxesAndGrid(ctx, subPad, plotW, subH, yScale, mMeta, pal, tracks.length === 1, compact);

      ctx.save();
      ctx.beginPath();
      ctx.rect(pad.l, band.top, plotW, subH);
      ctx.clip();

      drawPeakFill(ctx, visWins, xScale, yScale, mMeta, pal.peakFill);

      const impactOpts = {
        showHigh: state.showHigh !== false,
        showModerate: state.showModerate !== false,
      };
      for (let i = 0; i < visVars.length; i++) {
        const v = visVars[i];
        const isSpecial = (v.impact === "HIGH" && impactOpts.showHigh) || (v.impact === "MODERATE" && impactOpts.showModerate);
        const isSel = state.selectedVariant && state.selectedVariant.chrom === v.chrom && state.selectedVariant.pos === v.pos;
        if (!isSpecial && !isSel && i % stride !== 0) continue;
        const vx = xScale(v.pos);
        const vy = yScale(mMeta.varVal(v));
        drawVariantDot(ctx, vx, vy, v, mMeta.dotColor, pal.high, pal.moderate, isSel, impactOpts);
        hits.push({ x: vx, y: vy, v, trackKey: mMeta.key, trackLabel: mMeta.label });
      }

      if (mMeta.showCI) {
        if (mMeta.twoSided) {
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(Math.abs(u.meanP99)), pal.p99, 1.6);
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(-Math.abs(u.meanP99)), pal.p99, 1.6);
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(Math.abs(u.meanP95)), pal.p95, 1.4, [5, 4]);
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(-Math.abs(u.meanP95)), pal.p95, 1.4, [5, 4]);
        } else {
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(u.meanP99), pal.p99, 1.6);
          drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(u.meanP95), pal.p95, 1.4, [5, 4]);
        }
      }
      drawLineSeries(ctx, visWins, (u) => xScale(u.pos), (u) => yScale(mMeta.winVal(u)), pal.mean, 2.4, null, pal.surface);

      if (state.selectedVariant && state.selectedVariant.chrom === chrom && state.selectedVariant.pos >= xStart && state.selectedVariant.pos <= xEnd) {
        const sx = xScale(state.selectedVariant.pos);
        ctx.strokeStyle = "rgba(213, 94, 0, 0.35)";
        ctx.lineWidth = 1;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(sx, band.top);
        ctx.lineTo(sx, band.top + subH);
        ctx.stroke();
        ctx.setLineDash([]);
      }

      if (tracks.length > 1) {
        ctx.font = '600 10.5px -apple-system, BlinkMacSystemFont, "Helvetica Neue", sans-serif';
        const badgeText = mMeta.label;
        const badgeW = Math.ceil(ctx.measureText(badgeText).width) + 20;
        ctx.fillStyle = "rgba(255, 255, 255, 0.88)";
        ctx.fillRect(pad.l + 6, band.top + 4, badgeW, 17);
        ctx.strokeStyle = pal.border;
        ctx.lineWidth = 0.8;
        ctx.strokeRect(pad.l + 6, band.top + 4, badgeW, 17);
        ctx.fillStyle = mMeta.key === "delta" ? pal.mean : mMeta.dotColor;
        ctx.beginPath();
        ctx.arc(pad.l + 14, band.top + 12.5, 3, 0, Math.PI * 2);
        ctx.fill();
        ctx.fillStyle = pal.ink;
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(badgeText, pad.l + 20, band.top + 12.5);
      }
      ctx.restore();

      drawFourSidedFrame(ctx, subPad, plotW, subH, pal);
    }

    const bottomY = pad.t + totalPlotH;
    ctx.fillStyle = pal.muted;
    ctx.font = '10.5px "SF Mono", ui-monospace, Menlo, monospace';
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (let i = 0; i <= 6; i++) {
      const pos = xStart + (span * i) / 6;
      const px = pad.l + (plotW * i) / 6;
      ctx.strokeStyle = pal.muted;
      ctx.beginPath();
      ctx.moveTo(px, bottomY);
      ctx.lineTo(px, bottomY + 4);
      ctx.stroke();
      const label = span >= 1_000_000 ? `${(pos / 1e6).toFixed(2)} Mb` : `${Math.round(pos / 1000)} kb`;
      ctx.fillText(label, px, bottomY + 6);
    }

    if (state.brush && state.brush.active) {
      const bx0 = Math.max(pad.l, Math.min(state.brush.startX, state.brush.curX));
      const bx1 = Math.min(pad.l + plotW, Math.max(state.brush.startX, state.brush.curX));
      ctx.fillStyle = "rgba(213, 94, 0, 0.12)";
      ctx.fillRect(bx0, pad.t, bx1 - bx0, totalPlotH);
      ctx.strokeStyle = pal.signal;
      ctx.lineWidth = 1.1;
      ctx.strokeRect(bx0, pad.t, bx1 - bx0, totalPlotH);
    }

    return { padL: pad.l, padR: pad.r, plotW, padT: pad.t, bottomY, xStart, xEnd, chromLen, hits, w };
  }

  function drawChrExplorer(canvas, legendEl, dataset, analysis, state) {
    if (!canvas) return;
    const tracks = getActiveTracks(dataset, state);
    if (canvas.parentElement) {
      canvas.parentElement.classList.toggle("is-tracks-2", tracks.length === 2);
      canvas.parentElement.classList.toggle("is-tracks-3", tracks.length === 3);
    }
    const minH = tracks.length === 3 ? 280 : (tracks.length === 2 ? 240 : 210);
    const parentH = canvas.parentElement ? canvas.parentElement.clientHeight : 300;
    const targetH = Math.min(560, Math.max(minH, parentH || minH));
    const dpr = Math.max(window.devicePixelRatio || 1, 1);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(320, Math.round(rect.width || (canvas.parentElement && canvas.parentElement.clientWidth) || 900));
    canvas.width = w * dpr;
    canvas.height = targetH * dpr;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    canvas._hitState = renderChrToCtx(ctx, w, targetH, dataset, analysis, state);

    if (legendEl) {
      const pal = themeColors();
      const hasCI = tracks.some((t) => t.showCI);
      const titleSuffix = tracks.length === 1 ? tracks[0].label : "Window mean";
      const items = [
        `<span class="legend-item"><span class="legend-swatch" style="background:${pal.mean}"></span>${tracks.length === 1 ? `Mean ${titleSuffix}` : titleSuffix}</span>`,
      ];
      if (hasCI) {
        items.push(`<span class="legend-item"><span class="legend-swatch-fill" style="background:${pal.peakFill};border:1px solid ${pal.mean}"></span>Peak (&gt;p95)</span>`);
        items.push(`<span class="legend-item"><span class="legend-swatch-dash" style="border-color:${pal.p95}"></span>p95</span>`);
        items.push(`<span class="legend-item"><span class="legend-swatch" style="background:${pal.p99}"></span>p99</span>`);
      }
      if (tracks.length > 1) {
        for (const t of tracks) {
          const shortLbl = t.key === "bulk1" ? "Bulk 1" : (t.key === "bulk2" ? "Bulk 2" : "ΔSNP-index");
          items.push(`<span class="legend-item"><span class="legend-dot" style="background:${t.dotColor}"></span>${shortLbl}</span>`);
        }
      } else {
        items.push(`<span class="legend-item"><span class="legend-dot" style="background:${tracks[0].dotColor}"></span>Variant</span>`);
      }
      if (dataset.hasImpact) {
        const showHigh = state.showHigh !== false;
        const showMod = state.showModerate !== false;
        items.push(`<button type="button" class="legend-toggle${showHigh ? "" : " is-off"}" data-legend-toggle="high" aria-pressed="${showHigh ? "true" : "false"}" title="Click to show/hide HIGH-impact markers (×)"><strong style="color:${pal.high}">×</strong> HIGH</button>`);
        items.push(`<button type="button" class="legend-toggle${showMod ? "" : " is-off"}" data-legend-toggle="moderate" aria-pressed="${showMod ? "true" : "false"}" title="Click to show/hide MODERATE-impact markers (+)"><strong style="color:${pal.moderate}">+</strong> MOD</button>`);
      }
      legendEl.innerHTML = items.join("");
    }
  }

  function svgEsc(s) {
    return String(s ?? "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }

  function polylinePath(points) {
    let d = "";
    let penDown = false;
    for (const [x, y] of points) {
      if (!Number.isFinite(y)) {
        penDown = false;
        continue;
      }
      d += `${penDown ? "L" : "M"}${x.toFixed(1)},${y.toFixed(1)} `;
      penDown = true;
    }
    return d;
  }

  function buildOverviewSvg(dataset, analysis, state) {
    const metricMeta = getMetricMeta(dataset, getOverviewMetricKey(dataset, state));
    const w = 1200;
    const padBase = { l: 68, r: 24, t: 34 };
    const plotW = w - padBase.l - padBase.r;
    const plotH = 258;
    const { regions } = computeManhattanLayout(dataset, analysis, plotW);
    const peakChromSet = new Set((analysis && analysis.intervals ? analysis.intervals : []).map((iv) => iv.chrom));
    const xLabelPlan = planOverviewXLabels(
      regions, padBase.l, plotW, state && state.selectedChrom, peakChromSet,
      (t) => String(t).length * 6.6
    );
    const pad = { ...padBase, b: xLabelPlan.rotated ? xLabelPlan.padBottom + 10 : 48 };
    const h = pad.t + plotH + pad.b;
    const yScale = (v) => pad.t + ((metricMeta.yMax - v) / (metricMeta.yMax - metricMeta.yMin)) * plotH;
    const parts = [
      `<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" style="background:#ffffff;font-family:'Helvetica Neue',Arial,sans-serif">`,
      `<defs><clipPath id="ov-plot-clip"><rect x="${pad.l}" y="${pad.t}" width="${plotW}" height="${plotH}"/></clipPath></defs>`,
      `<text x="${w / 2}" y="20" text-anchor="middle" font-size="14" font-weight="700" fill="#181d24">Genome-wide ${svgEsc(metricMeta.label)} (${svgEsc(dataset.name)})</text>`,
    ];

    for (const reg of regions) {
      if (reg.idx % 2 === 1) {
        parts.push(`<rect x="${(pad.l + reg.x0).toFixed(1)}" y="${pad.t}" width="${(reg.x1 - reg.x0).toFixed(1)}" height="${plotH}" fill="#f8fafc"/>`);
      }
    }
    for (const tk of metricMeta.ticks) {
      const y = yScale(tk).toFixed(1);
      const isBase = Math.abs(tk - metricMeta.baseline) < 1e-6;
      const dash = isBase ? ' stroke-dasharray="4 3" stroke="#334155"' : ' stroke="#edf0f4"';
      parts.push(`<line x1="${pad.l}" y1="${y}" x2="${pad.l + plotW}" y2="${y}"${dash} stroke-width="1"/>`);
      parts.push(`<text x="${pad.l - 8}" y="${y}" text-anchor="end" dominant-baseline="middle" font-size="11" fill="#525e6e">${tk.toFixed(metricMeta.twoSided ? 1 : 2)}</text>`);
    }

    const showHigh = !state || state.showHigh !== false;
    parts.push('<g clip-path="url(#ov-plot-clip)">');
    for (const reg of regions) {
      const xBase = pad.l + reg.x0;
      const bw = reg.x1 - reg.x0;
      if (reg.isOther) {
        const vars = reg.otherVars || [];
        const stride = vars.length > 1000 ? Math.ceil(vars.length / 1000) : 1;
        for (let i = 0; i < vars.length; i += stride) {
          const v = vars[i];
          const vx = (xBase + ((i + 0.5) / vars.length) * bw).toFixed(1);
          const vy = yScale(metricMeta.varVal(v)).toFixed(1);
          parts.push(`<circle cx="${vx}" cy="${vy}" r="1.6" fill="${metricMeta.dotColor}" opacity="0.55"/>`);
        }
      } else {
        const xMap = (bp) => xBase + (Math.min(Math.max(bp, 0), reg.spanBp) / reg.spanBp) * bw;
        const vars = analysis.byChr.get(reg.chrom) || [];
        const stride = vars.length > 2000 ? Math.ceil(vars.length / 2000) : 1;
        for (let i = 0; i < vars.length; i++) {
          const v = vars[i];
          const isHighActive = v.impact === "HIGH" && showHigh;
          if (!isHighActive && i % stride !== 0) continue;
          const vx = xMap(v.pos).toFixed(1);
          const vy = yScale(metricMeta.varVal(v)).toFixed(1);
          if (isHighActive) {
            parts.push(`<path d="M${Number(vx) - 3},${Number(vy) - 3} L${Number(vx) + 3},${Number(vy) + 3} M${Number(vx) + 3},${Number(vy) - 3} L${Number(vx) - 3},${Number(vy) + 3}" stroke="${PALETTE.high}" stroke-width="1.6"/>`);
          } else {
            parts.push(`<circle cx="${vx}" cy="${vy}" r="1.6" fill="${metricMeta.dotColor}" opacity="0.55"/>`);
          }
        }
        const wins = analysis.windowsByChr.get(reg.chrom) || [];
        if (wins.length) {
          if (metricMeta.showCI) {
            if (metricMeta.twoSided) {
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(Math.abs(u.meanP99))]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.4"/>`);
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(-Math.abs(u.meanP99))]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.4"/>`);
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(Math.abs(u.meanP95))]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.2" stroke-dasharray="4 3"/>`);
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(-Math.abs(u.meanP95))]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.2" stroke-dasharray="4 3"/>`);
            } else {
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(u.meanP99)]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.4"/>`);
              parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(u.meanP95)]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.2" stroke-dasharray="4 3"/>`);
            }
          }
          parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(metricMeta.winVal(u))]))}" fill="none" stroke="#ffffff" stroke-width="3.6"/>`);
          parts.push(`<path d="${polylinePath(wins.map((u) => [xMap(u.pos), yScale(metricMeta.winVal(u))]))}" fill="none" stroke="${PALETTE.mean}" stroke-width="2.1"/>`);
        }
      }
    }
    parts.push("</g>");
    if (!xLabelPlan.rotated) {
      for (const it of xLabelPlan.items) {
        const anchor = it.align === "right" ? "end" : (it.align === "left" ? "start" : "middle");
        const tx = (it.drawX !== undefined ? it.drawX : it.cx).toFixed(1);
        parts.push(`<text x="${tx}" y="${pad.t + plotH + 18}" text-anchor="${anchor}" font-size="11" fill="#181d24">${svgEsc(it.label)}</text>`);
      }
    } else {
      for (const it of xLabelPlan.items) {
        const xStr = it.cx.toFixed(1);
        const yTick = pad.t + plotH;
        const yTxt = yTick + 7;
        parts.push(`<line x1="${xStr}" y1="${yTick}" x2="${xStr}" y2="${yTick + 4}" stroke="#94a3b8" stroke-width="1"/>`);
        parts.push(`<text x="${xStr}" y="${yTxt}" text-anchor="end" dominant-baseline="hanging" transform="rotate(-40 ${xStr} ${yTxt})" font-size="10" fill="${it.isSelected ? PALETTE.mean : "#181d24"}">${svgEsc(it.label)}</text>`);
      }
    }
    parts.push(`<rect x="${pad.l}" y="${pad.t}" width="${plotW}" height="${plotH}" fill="none" stroke="#cbd3de"/></svg>`);
    return parts.join("\n");
  }

  function buildChrSvg(dataset, analysis, state) {
    const tracks = getActiveTracks(dataset, state);
    const chrom = state.selectedChrom;
    const chromLen = dataset.chromLengths[chrom] || 1;
    const xStart = state.zoomRange ? state.zoomRange[0] : 0;
    const xEnd = state.zoomRange ? state.zoomRange[1] : chromLen;
    const span = Math.max(1, xEnd - xStart);
    const w = 1000;
    const h = tracks.length === 3 ? 520 : (tracks.length === 2 ? 440 : 360);
    const pad = { l: 68, r: 24, t: 34, b: 44 };
    const plotW = w - pad.l - pad.r;
    const totalPlotH = h - pad.t - pad.b;
    const gap = tracks.length > 1 ? 14 : 0;
    const bands = computeTrackBands(tracks, pad.t, totalPlotH, gap);
    const xMap = (pos) => pad.l + ((pos - xStart) / span) * plotW;

    const chromVars = (analysis.byChr.get(chrom) || []).filter((v) => v.pos >= xStart && v.pos <= xEnd);
    const chromWins = (analysis.windowsByChr.get(chrom) || []).filter((u) => u.pos >= xStart - span * 0.2 && u.pos <= xEnd + span * 0.2);
    const titleLabel = tracks.map((t) => t.label).join(" + ");

    const clipDefs = bands.map((b, idx) =>
      `<clipPath id="chr-band-clip-${idx}"><rect x="${pad.l}" y="${b.top.toFixed(1)}" width="${plotW}" height="${b.height.toFixed(1)}"/></clipPath>`
    ).join("");
    const parts = [
      `<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" style="background:#ffffff;font-family:'Helvetica Neue',Arial,sans-serif">`,
      `<defs>${clipDefs}</defs>`,
      `<text x="${w / 2}" y="20" text-anchor="middle" font-size="14" font-weight="700" fill="#181d24">Chr ${svgEsc(chrom)} — ${svgEsc(titleLabel)} (${Math.round(xStart).toLocaleString("en-US")}..${Math.round(xEnd).toLocaleString("en-US")} bp)</text>`,
    ];
    const showHigh = !state || state.showHigh !== false;
    const showMod = !state || state.showModerate !== false;
    const stride = chromVars.length > 5000 ? Math.ceil(chromVars.length / 5000) : 1;
    for (let bIdx = 0; bIdx < bands.length; bIdx++) {
      const band = bands[bIdx];
      const mMeta = band.meta;
      const yMap = (val) => band.top + ((mMeta.yMax - val) / (mMeta.yMax - mMeta.yMin)) * band.height;
      const ticks = band.height < 110 ? (mMeta.twoSided ? [-1.0, 0.0, 1.0] : [0.0, 0.5, 1.0]) : mMeta.ticks;
      for (const tk of ticks) {
        const yv = yMap(tk).toFixed(1);
        const isBase = Math.abs(tk - mMeta.baseline) < 1e-6;
        const dash = isBase ? ' stroke-dasharray="4 3" stroke="#334155"' : ' stroke="#edf0f4"';
        parts.push(`<line x1="${pad.l}" y1="${yv}" x2="${pad.l + plotW}" y2="${yv}"${dash} stroke-width="1"/>`);
        parts.push(`<text x="${pad.l - 8}" y="${yv}" text-anchor="end" dominant-baseline="middle" font-size="11" fill="#525e6e">${tk.toFixed(mMeta.twoSided ? 1 : 2)}</text>`);
      }
      parts.push(`<g clip-path="url(#chr-band-clip-${bIdx})">`);
      for (let i = 0; i < chromVars.length; i++) {
        const v = chromVars[i];
        const isHighActive = v.impact === "HIGH" && showHigh;
        const isModActive = v.impact === "MODERATE" && showMod;
        if (!isHighActive && !isModActive && i % stride !== 0) continue;
        const vx = xMap(v.pos).toFixed(1);
        const vy = yMap(mMeta.varVal(v)).toFixed(1);
        if (isHighActive) {
          parts.push(`<path d="M${Number(vx) - 3.5},${Number(vy) - 3.5} L${Number(vx) + 3.5},${Number(vy) + 3.5} M${Number(vx) + 3.5},${Number(vy) - 3.5} L${Number(vx) - 3.5},${Number(vy) + 3.5}" stroke="${PALETTE.high}" stroke-width="1.8"/>`);
        } else if (isModActive) {
          parts.push(`<path d="M${Number(vx) - 3.5},${vy} L${Number(vx) + 3.5},${vy} M${vx},${Number(vy) - 3.5} L${vx},${Number(vy) + 3.5}" stroke="${PALETTE.moderate}" stroke-width="1.5"/>`);
        } else {
          parts.push(`<circle cx="${vx}" cy="${vy}" r="1.9" fill="${mMeta.dotColor}" opacity="0.6"/>`);
        }
      }
      if (chromWins.length) {
        if (mMeta.showCI) {
          if (mMeta.twoSided) {
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(Math.abs(u.meanP99))]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.6"/>`);
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(-Math.abs(u.meanP99))]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.6"/>`);
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(Math.abs(u.meanP95))]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.4" stroke-dasharray="5 4"/>`);
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(-Math.abs(u.meanP95))]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.4" stroke-dasharray="5 4"/>`);
          } else {
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(u.meanP99)]))}" fill="none" stroke="${PALETTE.p99}" stroke-width="1.6"/>`);
            parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(u.meanP95)]))}" fill="none" stroke="${PALETTE.p95}" stroke-width="1.4" stroke-dasharray="5 4"/>`);
          }
        }
        parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(mMeta.winVal(u))]))}" fill="none" stroke="#ffffff" stroke-width="4.2"/>`);
        parts.push(`<path d="${polylinePath(chromWins.map((u) => [xMap(u.pos), yMap(mMeta.winVal(u))]))}" fill="none" stroke="${PALETTE.mean}" stroke-width="2.6"/>`);
      }
      parts.push("</g>");
      if (tracks.length > 1) {
        parts.push(`<text x="${pad.l + 8}" y="${band.top + 14}" font-size="11" font-weight="700" fill="#181d24">${svgEsc(mMeta.label)}</text>`);
      }
      parts.push(`<rect x="${pad.l}" y="${band.top.toFixed(1)}" width="${plotW}" height="${band.height.toFixed(1)}" fill="none" stroke="#cbd3de"/>`);
    }
    parts.push("</svg>");
    return parts.join("\n");
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.GenomeView = {
    PALETTE,
    getMetricMeta,
    getActiveTracks,
    shortenContigLabel,
    planOverviewXLabels,
    drawOverview,
    drawChrExplorer,
    buildOverviewSvg,
    buildChrSvg,
    renderOverviewToCtx,
    renderChrToCtx,
  };
})(typeof window !== "undefined" ? window : globalThis);
