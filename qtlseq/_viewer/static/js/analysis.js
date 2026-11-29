/* Fast O(N + W) unified filtering, sliding-window smoothing, and candidate interval detection */
(function (root) {
  "use strict";

  function isQtlseq(dataset) {
    return dataset.tool === "qtlseq";
  }

  function isTwoSided(dataset) {
    return dataset.tool === "qtlseq" || dataset.tool === "mutmap_plus";
  }

  function filterVariants(dataset, opts) {
    const { minDepth, maxDepth, includeIndels } = opts;
    const qtl = isQtlseq(dataset);
    const byChr = new Map();
    const allDepthByChr = new Map();
    for (const c of dataset.chroms) {
      byChr.set(c, []);
      allDepthByChr.set(c, []);
    }
    const filtered = [];

    for (let i = 0; i < dataset.variants.length; i++) {
      const v = dataset.variants[i];
      if (qtl) {
        if (v.bulk1Depth < minDepth || v.bulk1Depth > maxDepth) continue;
        if (v.bulk2Depth < minDepth || v.bulk2Depth > maxDepth) continue;
      } else {
        if (v.depth < minDepth || v.depth > maxDepth) continue;
      }
      if (!allDepthByChr.has(v.chrom)) allDepthByChr.set(v.chrom, []);
      allDepthByChr.get(v.chrom).push(v);

      if (!includeIndels && v.variant !== "snp") continue;
      filtered.push(v);
      if (!byChr.has(v.chrom)) byChr.set(v.chrom, []);
      byChr.get(v.chrom).push(v);
    }

    for (const arr of byChr.values()) {
      arr.sort((a, b) => a.pos - b.pos);
    }
    for (const arr of allDepthByChr.values()) {
      arr.sort((a, b) => a.pos - b.pos);
    }
    return { filtered, byChr, allDepthByChr };
  }

  function computeSlidingWindows(dataset, byChr, windowKb, stepKb) {
    const winSize = Math.max(1000, windowKb * 1000);
    const stepSize = Math.max(1000, stepKb * 1000);
    const qtl = isQtlseq(dataset);
    const windowsByChr = new Map();
    const allWindows = [];

    for (const chrom of dataset.chroms) {
      const vars = byChr.get(chrom) || [];
      if (vars.length === 0) {
        windowsByChr.set(chrom, []);
        continue;
      }

      const maxPos = vars[vars.length - 1].pos;
      const winList = [];

      if (maxPos <= winSize) {
        let s99 = 0, s95 = 0, sIdx = 0, sb1 = 0, sb2 = 0;
        for (let i = 0; i < vars.length; i++) {
          const v = vars[i];
          s99 += v.p99;
          s95 += v.p95;
          if (qtl) {
            sb1 += v.bulk1Idx;
            sb2 += v.bulk2Idx;
            sIdx += v.delta;
          } else {
            sIdx += v.snpIndex;
          }
        }
        const n = vars.length;
        const w = {
          chrom,
          pos: Math.floor(maxPos / 2),
          start: 1,
          end: winSize,
          n,
          meanP99: s99 / n,
          meanP95: s95 / n,
          meanIdx: sIdx / n,
          meanBulk1: qtl ? sb1 / n : NaN,
          meanBulk2: qtl ? sb2 / n : NaN,
        };
        winList.push(w);
        allWindows.push(w);
        windowsByChr.set(chrom, winList);
        continue;
      }

      let left = 0;
      let right = 0;
      let s99 = 0, s95 = 0, sIdx = 0, sb1 = 0, sb2 = 0;
      const nVars = vars.length;
      let winEdge = winSize;

      while (true) {
        const winStart = winEdge - winSize;
        while (right < nVars && vars[right].pos <= winEdge) {
          const v = vars[right];
          s99 += v.p99;
          s95 += v.p95;
          if (qtl) {
            sb1 += v.bulk1Idx;
            sb2 += v.bulk2Idx;
            sIdx += v.delta;
          } else {
            sIdx += v.snpIndex;
          }
          right++;
        }
        while (left < right && (winStart > 0 ? vars[left].pos <= winStart : false)) {
          const v = vars[left];
          s99 -= v.p99;
          s95 -= v.p95;
          if (qtl) {
            sb1 -= v.bulk1Idx;
            sb2 -= v.bulk2Idx;
            sIdx -= v.delta;
          } else {
            sIdx -= v.snpIndex;
          }
          left++;
        }
        const count = right - left;
        const center = Math.floor(winEdge - winSize / 2);
        const w = count > 0 ? {
          chrom,
          pos: center,
          start: winStart + 1,
          end: winEdge,
          n: count,
          meanP99: s99 / count,
          meanP95: s95 / count,
          meanIdx: sIdx / count,
          meanBulk1: qtl ? sb1 / count : NaN,
          meanBulk2: qtl ? sb2 / count : NaN,
        } : {
          chrom,
          pos: center,
          start: winStart + 1,
          end: winEdge,
          n: 0,
          meanP99: NaN,
          meanP95: NaN,
          meanIdx: NaN,
          meanBulk1: NaN,
          meanBulk2: NaN,
        };
        winList.push(w);
        allWindows.push(w);
        if (winEdge >= maxPos) break;
        winEdge += stepSize;
      }

      windowsByChr.set(chrom, winList);
    }

    return { windowsByChr, allWindows };
  }

  function detectCandidateIntervals(dataset, windowsByChr, byChr, filtered, allDepthByChr) {
    const twoSidedCall = isQtlseq(dataset);
    const totalCount = filtered ? filtered.length : dataset.variants.length;
    const minWinVariants = totalCount >= 20 ? 3 : 1;
    const intervals = [];

    for (const chrom of dataset.chroms) {
      const wins = windowsByChr.get(chrom) || [];
      const vars = byChr.get(chrom) || [];
      const allVars = (allDepthByChr && allDepthByChr.get(chrom)) || vars;
      const maxVarPos = vars.length ? vars[vars.length - 1].pos : Infinity;
      const chrLimit = (dataset.chromLengths && dataset.chromLengths[chrom]) || maxVarPos;
      let cur = null;

      for (const w of wins) {
        if (!Number.isFinite(w.meanIdx) || w.n < minWinVariants) {
          if (cur) { intervals.push(cur); cur = null; }
          continue;
        }
        const metric = twoSidedCall ? Math.abs(w.meanIdx) : w.meanIdx;
        const th95 = Math.abs(w.meanP95);
        const th99 = Math.abs(w.meanP99);
        const isP95 = metric > th95 + 1e-12;
        const isP99 = metric > th99 + 1e-12;
        const wEnd = chrLimit >= w.start ? Math.min(w.end, chrLimit) : w.end;

        if (isP95) {
          if (!cur && intervals.length && intervals[intervals.length - 1].chrom === chrom && w.start <= intervals[intervals.length - 1].end) {
            cur = intervals.pop();
          }
          if (!cur || w.start > cur.end) {
            if (cur) intervals.push(cur);
            cur = {
              chrom,
              start: w.start,
              end: wEnd,
              peakPos: w.pos,
              peakVal: w.meanIdx,
              peakAbsVal: metric,
              peakP95: w.meanP95,
              peakP99: w.meanP99,
              isP99,
            };
          } else {
            cur.end = Math.max(cur.end, wEnd);
            if (metric > cur.peakAbsVal) {
              cur.peakAbsVal = metric;
              cur.peakVal = w.meanIdx;
              cur.peakPos = w.pos;
              cur.peakP95 = w.meanP95;
              cur.peakP99 = w.meanP99;
            }
            if (isP99) cur.isP99 = true;
          }
        } else if (cur) {
          intervals.push(cur);
          cur = null;
        }
      }
      if (cur) intervals.push(cur);

      for (const iv of intervals) {
        if (iv.chrom !== chrom || iv._counted) continue;
        let p99Snps = 0, p95Snps = 0, highMod = 0;
        for (const v of vars) {
          if (v.pos < iv.start) continue;
          if (v.pos > iv.end) break;
          const rawVal = isQtlseq(dataset) ? v.delta : v.snpIndex;
          const val = twoSidedCall ? Math.abs(rawVal) : rawVal;
          const c99 = Math.abs(v.p99);
          const c95 = Math.abs(v.p95);
          if (val > c99 + 1e-12) p99Snps++;
          if (val > c95 + 1e-12) p95Snps++;
        }
        for (const v of allVars) {
          if (v.pos < iv.start) continue;
          if (v.pos > iv.end) break;
          if (v.impact === "HIGH" || v.impact === "MODERATE") highMod++;
        }
        iv.p99Snps = p99Snps;
        iv.p95Snps = p95Snps;
        iv.highMod = highMod;
        iv._counted = true;
      }
    }

    intervals.sort((a, b) => Number(b.isP99) - Number(a.isP99) || b.peakAbsVal - a.peakAbsVal);
    return intervals;
  }

  function runAnalysis(dataset, opts) {
    const { filtered, byChr, allDepthByChr } = filterVariants(dataset, opts);
    const { windowsByChr, allWindows } = computeSlidingWindows(dataset, byChr, opts.windowKb, opts.stepKb);
    const intervals = detectCandidateIntervals(dataset, windowsByChr, byChr, filtered, allDepthByChr);
    return { filtered, byChr, allDepthByChr, windowsByChr, allWindows, intervals };
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.Analysis = {
    isTwoSided,
    filterVariants,
    computeSlidingWindows,
    detectCandidateIntervals,
    runAnalysis,
  };
})(typeof window !== "undefined" ? window : globalThis);
