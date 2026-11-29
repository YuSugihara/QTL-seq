/* Client-side & Local-CLI unified parser for MutMap / MutMap+ / QTL-seq v3 & v2 outputs */
(function (root) {
  "use strict";

  const IMPACT_RANK = { HIGH: 4, MODERATE: 3, LOW: 2, MODIFIER: 1 };
  const ANN_RE = /(?:^|;)ANN=([^;]+)/;

  function decodeBytes(bytes) {
    if (typeof bytes === "string") return bytes;
    return new TextDecoder("utf-8").decode(bytes);
  }

  function isGzip(bytes) {
    return bytes instanceof Uint8Array && bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b;
  }

  function gunzipAllMembers(bytes) {
    if (!root.fflate || typeof root.fflate.gunzipSync !== "function") {
      throw new Error("fflate library failed to load; cannot decompress .gz files.");
    }
    const chunks = [];
    let offset = 0;
    while (offset < bytes.length) {
      if (offset + 2 < bytes.length && bytes[offset] === 0x1f && bytes[offset + 1] === 0x8b) {
        let memberFound = false;
        if (typeof root.fflate.Gunzip === "function") {
          const out = [];
          const gz = new root.fflate.Gunzip((chunk, final) => {
            if (chunk && chunk.length) out.push(chunk);
            if (final) memberFound = true;
          });
          gz.push(bytes.subarray(offset), true);
          for (const c of out) chunks.push(c);
          if (memberFound && out.length > 0 && chunks.length > 0) break;
        }
        return root.fflate.gunzipSync(bytes.subarray(offset));
      } else {
        chunks.push(bytes.subarray(offset));
        break;
      }
    }
    if (chunks.length === 1) return chunks[0];
    const total = chunks.reduce((acc, c) => acc + c.length, 0);
    const merged = new Uint8Array(total);
    let p = 0;
    for (const c of chunks) {
      merged.set(c, p);
      p += c.length;
    }
    return merged;
  }

  function maybeGunzipText(bytes) {
    if (typeof bytes === "string") return bytes;
    if (isGzip(bytes)) return decodeBytes(gunzipAllMembers(bytes));
    return decodeBytes(bytes);
  }

  function uint8ToBase64(bytes) {
    const chunk = 0x8000;
    const parts = [];
    for (let i = 0; i < bytes.length; i += chunk) {
      parts.push(String.fromCharCode.apply(null, bytes.subarray(i, i + chunk)));
    }
    return btoa(parts.join(""));
  }

  function base64ToUint8(b64) {
    const bin = atob(b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    return bytes;
  }

  function naturalCompareChrom(a, b) {
    const clean = (s) => String(s).replace(/^chr(?:omosome)?[-_.]?/i, "");
    const sa = clean(a);
    const sb = clean(b);
    const na = Number(sa);
    const nb = Number(sb);
    const aNum = Number.isFinite(na) && sa !== "";
    const bNum = Number.isFinite(nb) && sb !== "";
    if (aNum && bNum) return na - nb;
    if (aNum) return -1;
    if (bNum) return 1;
    return String(a).localeCompare(String(b), undefined, { numeric: true, sensitivity: "base" });
  }

  function parseAnnField(info) {
    const m = ANN_RE.exec(info);
    if (!m) return null;
    let best = null;
    const entries = m[1].split(",");
    for (let i = 0; i < entries.length; i++) {
      const f = entries[i].split("|");
      if (f.length < 4) continue;
      const impact = f[2] || "MODIFIER";
      const rank = IMPACT_RANK[impact] || 0;
      if (!best || rank > best.rank) {
        best = {
          rank,
          impact,
          effect: f[1] || "",
          gene: f[3] || f[4] || "",
          hgvsC: f[9] || "",
          hgvsP: f[10] || "",
        };
      }
    }
    return best;
  }

  function parseVcfText(text) {
    const contigLengths = new Map();
    const contigOrder = [];
    const metaByKey = new Map();
    let hasAnn = false;

    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i];
      if (!line) continue;
      if (line[0] === "#") {
        if (line.startsWith("##contig")) {
          const idM = /ID=([^,>]+)/.exec(line);
          const lenM = /length=(\d+)/.exec(line);
          if (idM) {
            const cid = idM[1];
            if (!contigLengths.has(cid)) contigOrder.push(cid);
            if (lenM) contigLengths.set(cid, Number(lenM[1]));
          }
        }
        continue;
      }
      const cols = line.split("\t");
      if (cols.length < 8) continue;
      const ann = parseAnnField(cols[7]);
      if (ann) hasAnn = true;
      const refA = cols[3];
      const altA = cols[4];
      const vtype = refA.length === 1 && altA.length === 1 ? "snp" : "indel";
      const rec = {
        ref: refA,
        alt: altA,
        impact: ann ? ann.impact : null,
        effect: ann ? ann.effect : "",
        gene: ann ? ann.gene : "",
        hgvsC: ann ? ann.hgvsC : "",
        hgvsP: ann ? ann.hgvsP : "",
      };
      metaByKey.set(`${cols[0]}\t${cols[1]}\t${vtype}`, rec);
      if (!metaByKey.has(`${cols[0]}\t${cols[1]}`)) metaByKey.set(`${cols[0]}\t${cols[1]}`, rec);
    }
    return { contigLengths, contigOrder, metaByKey, hasAnn };
  }

  function parseSnpIndexText(text, toolHint) {
    const variants = [];
    let hasImpact = false;
    let detectedTool = toolHint || null;
    const lines = text.split(/\r?\n/);

    for (let i = 0; i < lines.length; i++) {
      const line = lines[i].trim();
      if (!line) continue;
      const c = line.split("\t");
      if (c.length < 7) continue;
      const pos = Number(c[1]);
      if (!Number.isFinite(pos)) continue;

      if (!detectedTool) {
        detectedTool = c.length >= 10 ? "qtlseq" : "mutmap";
      }

      if (detectedTool === "qtlseq" || c.length >= 10) {
        let impact = null;
        let offset = 0;
        if (c.length >= 11) {
          hasImpact = true;
          impact = c[3];
          offset = 1;
        }
        const b1d = Number(c[3 + offset]);
        const b2d = Number(c[4 + offset]);
        const b1Idx = Number(c[7 + offset]);
        const b2Idx = Number(c[8 + offset]);
        const delta = Number(c[9 + offset]);
        variants.push({
          chrom: c[0],
          pos,
          variant: c[2],
          impact,
          depth: Math.round((b1d + b2d) / 2),
          bulk1Depth: b1d,
          bulk2Depth: b2d,
          p99: Number(c[5 + offset]),
          p95: Number(c[6 + offset]),
          bulk1Idx: b1Idx,
          bulk2Idx: b2Idx,
          delta,
          snpIndex: delta,
          ref: "",
          alt: "",
          gene: "",
          effect: "",
          hgvsC: "",
          hgvsP: "",
          cultivarGt: "",
        });
      } else {
        let impact = null;
        let offset = 0;
        if (c.length >= 8) {
          hasImpact = true;
          impact = c[3];
          offset = 1;
        }
        const idx = Number(c[6 + offset]);
        variants.push({
          chrom: c[0],
          pos,
          variant: c[2],
          impact,
          depth: Number(c[3 + offset]),
          p99: Number(c[4 + offset]),
          p95: Number(c[5 + offset]),
          snpIndex: idx,
          delta: idx,
          ref: "",
          alt: "",
          gene: "",
          effect: "",
          hgvsC: "",
          hgvsP: "",
          cultivarGt: "",
        });
      }
    }
    return { variants, hasImpact, detectedTool: detectedTool || "mutmap" };
  }

  function parseCandidateVariantsText(text) {
    const byKey = new Map();
    if (!text) return byKey;
    const lines = text.split(/\r?\n/);
    if (lines.length < 2) return byKey;
    const headers = lines[0].split("\t").map((h) => h.trim().toUpperCase());
    const idxMap = {};
    headers.forEach((h, idx) => { idxMap[h] = idx; });

    for (let i = 1; i < lines.length; i++) {
      const line = lines[i].trim();
      if (!line) continue;
      const c = line.split("\t");
      const chrom = c[idxMap.CHROM ?? 0];
      const pos = c[idxMap.POSI ?? 1];
      if (!chrom || !pos) continue;
      const vtypeRaw = idxMap.VARIANT !== undefined ? String(c[idxMap.VARIANT] || "").toLowerCase() : "";
      const refA = c[idxMap.REF] || "";
      const altA = c[idxMap.ALT] || "";
      const vtype = vtypeRaw === "snp" || vtypeRaw === "indel"
        ? vtypeRaw
        : (refA.length === 1 && altA.length === 1 ? "snp" : (refA || altA ? "indel" : ""));
      const rec = {
        ref: refA,
        alt: altA,
        impact: c[idxMap.IMPACT] || null,
        effect: c[idxMap.EFFECT] || "",
        gene: c[idxMap.GENE] || "",
        hgvsC: c[idxMap.HGVS_C] || "",
        hgvsP: c[idxMap.HGVS_P] || "",
        cultivarGt: idxMap.CULTIVAR_GT !== undefined
          ? (c[idxMap.CULTIVAR_GT] || "")
          : (idxMap.PARENT_GT !== undefined ? (c[idxMap.PARENT_GT] || "") : ""),
      };
      if (vtype) byKey.set(`${chrom}\t${pos}\t${vtype}`, rec);
      if (!byKey.has(`${chrom}\t${pos}`)) byKey.set(`${chrom}\t${pos}`, rec);
    }
    return byKey;
  }

  function inferWindowParams(winText, maxPos, summary) {
    if (summary && summary.parameters_resolved) {
      const w = Number(summary.parameters_resolved.window);
      const s = Number(summary.parameters_resolved.step);
      if (Number.isFinite(w) && Number.isFinite(s) && w > 0 && s > 0) {
        return { windowKb: w, stepKb: s };
      }
    }
    if (summary && summary.parameters) {
      const w = Number(summary.parameters.window);
      const s = Number(summary.parameters.step);
      if (Number.isFinite(w) && Number.isFinite(s) && w > 0 && s > 0) {
        return { windowKb: w, stepKb: s };
      }
    }
    const byChr = new Map();
    if (winText) {
      const lines = winText.split(/\r?\n/);
      for (const line of lines) {
        const t = line.trim();
        if (!t) continue;
        const c = t.split("\t");
        if (c.length < 5) continue;
        const pos = Number(c[1]);
        if (!Number.isFinite(pos)) continue;
        if (!byChr.has(c[0])) byChr.set(c[0], []);
        byChr.get(c[0]).push(pos);
      }
      for (const positions of byChr.values()) {
        if (positions.length >= 2) {
          const stepKb = Math.max(1, Math.round((positions[1] - positions[0]) / 1000));
          const winKb = Math.max(stepKb, Math.round((positions[0] * 2) / 1000));
          return { windowKb: winKb, stepKb };
        }
      }
    }
    if (maxPos > 1_500_000) return { windowKb: 2000, stepKb: 100 };
    return { windowKb: 100, stepKb: 20 };
  }

  function cleanFeatureId(raw) {
    return String(raw || "")
      .replace(/^(?:gene|transcript|mRNA|CDS|exon):/i, "")
      .trim();
  }

  const GENE_FTYPES = new Set(["gene", "ncrna_gene", "pseudogene", "protein_coding_gene", "transposable_element_gene"]);
  const TX_FTYPES = new Set([
    "mrna", "transcript", "lnc_rna", "ncrna", "trna", "rrna",
    "snorna", "snrna", "mirna", "primary_transcript", "pseudogenic_transcript", "mrna_te_gene",
  ]);
  const EXON_FTYPES = new Set(["exon", "cds"]);
  const GFF3_ATTR_START_RE = /^\s*[A-Za-z_][A-Za-z0-9_.-]*=/;

  function parseAttributes(attrStr) {
    const out = {};
    if (!attrStr) return out;
    // GFF3 style key=val;key2=val2 (require leading key= to avoid '=' inside GTF quotes)
    if (GFF3_ATTR_START_RE.test(attrStr)) {
      const parts = attrStr.split(";");
      for (const p of parts) {
        const eq = p.indexOf("=");
        if (eq <= 0) continue;
        const k = p.slice(0, eq).trim();
        let v = p.slice(eq + 1).trim();
        try { v = decodeURIComponent(v); } catch (_e) {}
        out[k] = v;
      }
    } else {
      const re = /([A-Za-z_][A-Za-z0-9_.-]*)\s+(?:"([^"]*)"|([^;\s"]+))/g;
      let m;
      while ((m = re.exec(attrStr)) !== null) {
        out[m[1]] = m[2] !== undefined ? m[2] : m[3];
      }
    }
    return out;
  }

  function parseGffText(text, regionFilter) {
    const genesByChr = new Map();
    const geneById = new Map();
    const txToGene = new Map();
    const exonsPending = [];

    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i];
      if (line.startsWith("##FASTA")) break;
      if (!line || line[0] === "#") continue;
      const c = line.split("\t");
      if (c.length < 9) continue;
      const chrom = c[0];
      if (regionFilter && chrom !== regionFilter.chrom) continue;
      const ftype = c[2];
      const fl = ftype.toLowerCase();
      if (!GENE_FTYPES.has(fl) && !TX_FTYPES.has(fl) && !EXON_FTYPES.has(fl)) continue;
      const start = Number(c[3]);
      const end = Number(c[4]);
      if (!Number.isFinite(start) || !Number.isFinite(end)) continue;
      if (regionFilter && (end < regionFilter.start || start > regionFilter.end)) continue;

      const strand = c[6] === "+" || c[6] === "-" ? c[6] : ".";
      const rawAttr = c[8].trim();
      const attrs = parseAttributes(c[8]);
      const bareId = (!Object.keys(attrs).length && rawAttr && !/[\s;="]/.test(rawAttr)) ? rawAttr : null;

      if (GENE_FTYPES.has(fl)) {
        const rawId = attrs.ID || attrs.gene_id || bareId || `${chrom}:${start}-${end}`;
        const cid = cleanFeatureId(rawId);
        const name = cleanFeatureId(attrs.Name || attrs.gene_name || attrs.gene || cid);
        const g = {
          id: cid,
          name,
          chrom,
          start,
          end,
          strand,
          biotype: attrs.biotype || attrs.gene_biotype || attrs.gene_type || "",
          exons: [],
        };
        geneById.set(rawId, g);
        geneById.set(cid, g);
        if (!genesByChr.has(chrom)) genesByChr.set(chrom, []);
        genesByChr.get(chrom).push(g);
      } else if (TX_FTYPES.has(fl)) {
        const txId = attrs.ID || attrs.transcript_id || bareId;
        const parentRaw = (attrs.Parent || attrs.gene_id || "").split(",")[0].trim();
        if (txId && parentRaw) {
          txToGene.set(txId, parentRaw);
          txToGene.set(cleanFeatureId(txId), cleanFeatureId(parentRaw));
        }
      } else {
        exonsPending.push({ chrom, ftype: fl === "cds" ? "CDS" : "exon", start, end, strand, attrs });
      }
    }

    for (const ex of exonsPending) {
      const parentList = (ex.attrs.Parent || ex.attrs.transcript_id || ex.attrs.gene_id || "").split(",");
      let targetGene = null;
      for (const pRaw of parentList) {
        const p = pRaw.trim();
        if (!p) continue;
        const gId = txToGene.get(p) || txToGene.get(cleanFeatureId(p)) || p;
        targetGene = geneById.get(gId) || geneById.get(cleanFeatureId(gId));
        if (targetGene) break;
      }
      if (!targetGene && ex.attrs.gene_id) {
        const gid = cleanFeatureId(ex.attrs.gene_id);
        targetGene = geneById.get(gid);
        if (!targetGene) {
          targetGene = {
            id: gid,
            name: cleanFeatureId(ex.attrs.gene_name || ex.attrs.gene || gid),
            chrom: ex.chrom,
            start: ex.start,
            end: ex.end,
            strand: ex.strand,
            biotype: ex.attrs.gene_biotype || ex.attrs.gene_type || "",
            exons: [],
          };
          geneById.set(gid, targetGene);
          if (!genesByChr.has(ex.chrom)) genesByChr.set(ex.chrom, []);
          genesByChr.get(ex.chrom).push(targetGene);
        }
      }
      if (targetGene) {
        const candName = cleanFeatureId(ex.attrs.gene_name || ex.attrs.gene || "");
        if (candName && targetGene.name === targetGene.id) {
          targetGene.name = candName;
        }
        targetGene.exons.push({ start: ex.start, end: ex.end, type: ex.ftype });
        if (ex.start < targetGene.start) targetGene.start = ex.start;
        if (ex.end > targetGene.end) targetGene.end = ex.end;
      }
    }

    for (const arr of genesByChr.values()) {
      arr.sort((a, b) => a.start - b.start || a.end - b.end);
      for (const g of arr) {
        g.exons.sort((a, b) => a.start - b.start || a.end - b.end);
      }
    }
    return genesByChr;
  }

  function pickFiles(fileMap) {
    const entries = Array.from(fileMap.entries()).map(([path, bytes]) => ({
      path,
      base: path.split("/").pop().toLowerCase(),
      bytes,
    }));
    const findBest = (pred) => {
      const cands = entries.filter(pred);
      cands.sort((a, b) => a.path.length - b.path.length);
      return cands[0] || null;
    };

    const summaryFile = findBest((e) => e.base === "summary.json");
    const qcFile = findBest((e) => e.base === "qc_metrics.json");
    const snpFile = findBest(
      (e) => e.base === "snp_index.tsv" || (e.base.endsWith("snp_index.tsv") && !e.base.includes(".p9"))
    );
    const winFile = findBest(
      (e) => e.base === "sliding_window.tsv" || (e.base.endsWith("sliding_window.tsv") && !e.base.includes(".p9"))
    );
    const candVarFile = findBest((e) => e.base === "candidate_variants.tsv");
    const candRegFile = findBest((e) => e.base === "candidate_regions.tsv");
    const gffFile = findBest(
      (e) => e.base.endsWith(".gff3") || e.base.endsWith(".gff3.gz") || e.base.endsWith(".gff") || e.base.endsWith(".gff.gz") || e.base.endsWith(".gtf") || e.base.endsWith(".gtf.gz")
    );
    const vcfCandidates = entries.filter((e) => e.base.endsWith(".vcf") || e.base.endsWith(".vcf.gz"));
    vcfCandidates.sort((a, b) => {
      const aAnn = (a.base.includes("annotated") || a.base.includes("snpeff")) ? 0 : 1;
      const bAnn = (b.base.includes("annotated") || b.base.includes("snpeff")) ? 0 : 1;
      return aAnn - bAnn || a.path.length - b.path.length;
    });

    return {
      summaryFile,
      qcFile,
      snpFile,
      winFile,
      candVarFile,
      candRegFile,
      gffFile,
      vcfFile: vcfCandidates[0] || null,
    };
  }

  function inferDatasetName(fileMap, summary) {
    if (summary && summary.parameters && summary.parameters.out) {
      const parts = String(summary.parameters.out).replace(/\/+$/, "").split("/");
      const tail = parts[parts.length - 1];
      if (tail) return tail;
    }
    const keys = Array.from(fileMap.keys());
    if (keys.length) {
      const firstSeg = keys[0].split("/")[0];
      if (firstSeg && !firstSeg.endsWith(".tsv") && !firstSeg.endsWith(".vcf") && !firstSeg.endsWith(".gz") && !firstSeg.endsWith(".json")) {
        return firstSeg;
      }
    }
    return "snpindex_run";
  }

  function parseFileMap(fileMap, explicitName) {
    const picked = pickFiles(fileMap);
    if (!picked.snpFile) {
      throw new Error("Could not find 'snp_index.tsv' in the provided directory or files.");
    }

    let summary = null;
    if (picked.summaryFile) {
      try {
        summary = JSON.parse(decodeBytes(picked.summaryFile.bytes));
      } catch (_) {}
    }

    let qc = null;
    if (picked.qcFile) {
      try {
        qc = JSON.parse(decodeBytes(picked.qcFile.bytes));
      } catch (_) {}
    }
    if (!qc && summary && summary.qc) qc = summary.qc;

    const toolHint = summary && summary.tool ? String(summary.tool).toLowerCase() : null;
    const snpText = maybeGunzipText(picked.snpFile.bytes);
    const { variants, hasImpact: tsvHasImpact, detectedTool } = parseSnpIndexText(snpText, toolHint);
    if (variants.length === 0) {
      throw new Error("No variant records were found in 'snp_index.tsv'.");
    }

    const candMeta = picked.candVarFile ? parseCandidateVariantsText(decodeBytes(picked.candVarFile.bytes)) : null;
    const winText = picked.winFile ? maybeGunzipText(picked.winFile.bytes) : null;
    const vcfInfo = picked.vcfFile ? parseVcfText(maybeGunzipText(picked.vcfFile.bytes)) : null;

    let hasImpact = tsvHasImpact || Boolean(vcfInfo && vcfInfo.hasAnn) || Boolean(candMeta && candMeta.size > 0);
    let maxPosGlobal = 0;
    const chromMaxPos = new Map();
    const chromCounts = new Map();
    const seenChrom = new Set();

    for (let i = 0; i < variants.length; i++) {
      const v = variants[i];
      seenChrom.add(v.chrom);
      chromCounts.set(v.chrom, (chromCounts.get(v.chrom) || 0) + 1);
      if (v.pos > maxPosGlobal) maxPosGlobal = v.pos;
      const prevMax = chromMaxPos.get(v.chrom) || 0;
      if (v.pos > prevMax) chromMaxPos.set(v.chrom, v.pos);

      const keyTyped = `${v.chrom}\t${v.pos}\t${String(v.variant || "").toLowerCase()}`;
      const keyPos = `${v.chrom}\t${v.pos}`;
      const cm = candMeta && (candMeta.get(keyTyped) || candMeta.get(keyPos));
      if (cm) {
        v.ref = cm.ref || v.ref;
        v.alt = cm.alt || v.alt;
        v.effect = cm.effect || v.effect;
        v.gene = cm.gene || v.gene;
        v.hgvsC = cm.hgvsC || v.hgvsC;
        v.hgvsP = cm.hgvsP || v.hgvsP;
        v.cultivarGt = cm.cultivarGt || v.cultivarGt;
        if (!v.impact && cm.impact) {
          v.impact = cm.impact;
          hasImpact = true;
        }
      }
      const meta = vcfInfo && (vcfInfo.metaByKey.get(keyTyped) || vcfInfo.metaByKey.get(keyPos));
      if (meta) {
        v.ref = v.ref || meta.ref;
        v.alt = v.alt || meta.alt;
        v.gene = v.gene || meta.gene;
        v.effect = v.effect || meta.effect;
        v.hgvsC = v.hgvsC || meta.hgvsC;
        v.hgvsP = v.hgvsP || meta.hgvsP;
        if (!v.impact && meta.impact) {
          v.impact = meta.impact;
          hasImpact = true;
        }
      }
    }

    const chromLengths = {};
    const finalChroms = Array.from(seenChrom).sort(naturalCompareChrom);
    for (const c of finalChroms) {
      chromLengths[c] = (vcfInfo && vcfInfo.contigLengths.get(c)) || chromMaxPos.get(c) || 1;
    }

    const mclRaw = summary && summary.parameters_resolved ? Number(summary.parameters_resolved.min_contig_len) : NaN;
    const minContigLen = Number.isFinite(mclRaw) ? mclRaw : 0;
    const primaryChroms = minContigLen > 0
      ? finalChroms.filter((c) => (chromLengths[c] || 0) >= minContigLen)
      : finalChroms.slice();
    const otherChroms = finalChroms.filter((c) => !primaryChroms.includes(c));
    if (primaryChroms.length === 0) primaryChroms.push(...finalChroms);

    const defaults = inferWindowParams(winText, maxPosGlobal, summary);
    let minDp = Infinity;
    let maxDp = 0;
    for (const v of variants) {
      if (detectedTool === "qtlseq") {
        minDp = Math.min(minDp, v.bulk1Depth, v.bulk2Depth);
        maxDp = Math.max(maxDp, v.bulk1Depth, v.bulk2Depth);
      } else {
        minDp = Math.min(minDp, v.depth);
        maxDp = Math.max(maxDp, v.depth);
      }
    }
    if (!Number.isFinite(minDp)) minDp = 4;
    if (maxDp < minDp) maxDp = 250;

    const resolvedMinDp = summary && summary.parameters_resolved && Number.isFinite(Number(summary.parameters_resolved.min_depth))
      ? Number(summary.parameters_resolved.min_depth)
      : minDp;
    const resolvedMaxDp = summary && summary.parameters_resolved && Number.isFinite(Number(summary.parameters_resolved.max_depth))
      ? Number(summary.parameters_resolved.max_depth)
      : maxDp;

    let genesByChr = new Map();
    let gffSource = null;
    if (picked.gffFile) {
      genesByChr = parseGffText(maybeGunzipText(picked.gffFile.bytes));
      gffSource = picked.gffFile.path.split("/").pop();
    }

    let tool = detectedTool;
    if (summary && summary.tool) {
      const st = String(summary.tool).toLowerCase();
      if (st === "mutmap+" || st === "mutmap_plus" || (st === "mutmap" && summary.parameters && summary.parameters.mutmap_plus)) {
        tool = "mutmap_plus";
      } else if (st === "qtlseq" || st === "mutmap") {
        tool = st;
      }
    } else if (tool === "mutmap" && variants.some((v) => v.snpIndex < 0)) {
      tool = "mutmap_plus";
    }

    return {
      tool,
      version: (summary && summary.version) || "v2/v3",
      name: explicitName || inferDatasetName(fileMap, summary),
      summary,
      qc,
      variants,
      chroms: finalChroms,
      primaryChroms,
      otherChroms,
      chromLengths,
      chromCounts,
      hasImpact,
      defaults: {
        windowKb: defaults.windowKb,
        stepKb: defaults.stepKb,
        minDepth: resolvedMinDp,
        maxDepth: resolvedMaxDp,
        includeIndels: Boolean(summary && summary.parameters && summary.parameters.indel),
      },
      genesByChr,
      gffSource,
      apiGffAvailable: false,
    };
  }

  function parseZipBuffer(buffer, filename) {
    if (!root.fflate || typeof root.fflate.unzipSync !== "function") {
      throw new Error("fflate library failed to load; cannot read .zip archive.");
    }
    const entries = root.fflate.unzipSync(new Uint8Array(buffer));
    const fileMap = new Map();
    for (const [k, v] of Object.entries(entries)) {
      if (!k.endsWith("/") && v.length > 0 && !k.includes("__MACOSX")) {
        fileMap.set(k, v);
      }
    }
    const baseName = (filename || "snpindex_run").replace(/\.zip$/i, "");
    return parseFileMap(fileMap, baseName);
  }

  function encodeGenesCompact(genesByChr) {
    if (!genesByChr) return [];
    const entries = genesByChr instanceof Map ? Array.from(genesByChr.entries()) : Object.entries(genesByChr);
    const out = [];
    for (const [chrom, glist] of entries) {
      if (!Array.isArray(glist) || glist.length === 0) continue;
      const arr = [];
      for (let i = 0; i < glist.length; i++) {
        const g = glist[i];
        const start = Number(g.start) || 0;
        const end = Number(g.end) || start;
        const strand = g.strand === "+" || g.strand === "-" ? g.strand : ".";
        const flatExons = [];
        const exons = Array.isArray(g.exons) ? g.exons : [];
        for (let j = 0; j < exons.length; j++) {
          const ex = exons[j];
          const es = Number(ex.start) || start;
          const ee = Number(ex.end) || es;
          flatExons.push(es - start, Math.max(0, ee - es), ex.type === "CDS" ? 1 : 0);
        }
        arr.push([
          String(g.id || ""),
          !g.name || g.name === g.id ? "" : String(g.name),
          start,
          Math.max(0, end - start),
          strand,
          String(g.biotype || ""),
          flatExons,
        ]);
      }
      out.push([String(chrom), arr]);
    }
    return out;
  }

  function decodeGenesCompact(genesCompact) {
    const byChr = new Map();
    if (!Array.isArray(genesCompact)) return byChr;
    for (let i = 0; i < genesCompact.length; i++) {
      const pair = genesCompact[i];
      if (!Array.isArray(pair) || pair.length < 2) continue;
      const chrom = String(pair[0]);
      const arr = Array.isArray(pair[1]) ? pair[1] : [];
      const glist = [];
      for (let j = 0; j < arr.length; j++) {
        const row = arr[j];
        if (!Array.isArray(row) || row.length < 5) continue;
        const cid = String(row[0] || "");
        const cname = String(row[1] || "") || cid;
        const start = Number(row[2]) || 0;
        const glen = Number(row[3]) || 0;
        const strand = row[4] === "+" || row[4] === "-" ? row[4] : ".";
        const biotype = row.length >= 6 ? String(row[5] || "") : "";
        const flatExons = row.length >= 7 && Array.isArray(row[6]) ? row[6] : [];
        const exons = [];
        for (let k = 0; k + 2 < flatExons.length; k += 3) {
          const es = start + (Number(flatExons[k]) || 0);
          const elen = Number(flatExons[k + 1]) || 0;
          exons.push({
            start: es,
            end: es + Math.max(0, elen),
            type: flatExons[k + 2] === 1 ? "CDS" : "exon",
          });
        }
        glist.push({
          id: cid,
          name: cname,
          chrom,
          start,
          end: start + Math.max(0, glen),
          strand,
          biotype,
          exons,
        });
      }
      if (glist.length > 0) byChr.set(chrom, glist);
    }
    return byChr;
  }

  const _COMPACT_IMPACTS = [null, "HIGH", "MODERATE", "LOW", "MODIFIER"];
  const _COMPACT_IMPACT_MAP = { HIGH: 1, MODERATE: 2, LOW: 3, MODIFIER: 4 };

  function _impToCode(imp) {
    if (!imp) return 0;
    const code = _COMPACT_IMPACT_MAP[String(imp).toUpperCase()];
    return code !== undefined ? code : String(imp);
  }

  function _codeToImp(code) {
    if (code === 0 || code === null || code === undefined || code === "") return null;
    if (typeof code === "number") return _COMPACT_IMPACTS[code] ?? null;
    return String(code);
  }

  function encodeVariantsCompact(variants, tool, chroms) {
    const chromIndex = new Map();
    const chList = Array.isArray(chroms) ? chroms : [];
    for (let i = 0; i < chList.length; i++) chromIndex.set(chList[i], i);
    const qtl = tool === "qtlseq";
    const rows = [];
    for (let i = 0; i < (variants || []).length; i++) {
      const v = variants[i];
      let cIdx = chromIndex.get(v.chrom);
      if (cIdx === undefined) {
        cIdx = chList.length;
        chList.push(v.chrom);
        chromIndex.set(v.chrom, cIdx);
      }
      const isIndel = v.variant === "indel" ? 1 : 0;
      const impCode = _impToCode(v.impact);
      const row = qtl
        ? [cIdx, v.pos, isIndel, impCode, v.bulk1Depth, v.bulk2Depth, v.p99, v.p95, v.bulk1Idx, v.bulk2Idx, v.delta]
        : [cIdx, v.pos, isIndel, impCode, v.depth, v.p99, v.p95, v.snpIndex];
      if (v.ref || v.alt || v.effect || v.gene || v.hgvsC || v.hgvsP || v.cultivarGt) {
        row.push([v.ref || "", v.alt || "", v.effect || "", v.gene || "", v.hgvsC || "", v.hgvsP || "", v.cultivarGt || ""]);
      }
      rows.push(row);
    }
    return rows;
  }

  function decodeVariantsCompact(rows, tool, chroms) {
    const qtl = tool === "qtlseq";
    const chList = Array.isArray(chroms) ? chroms : [];
    const baseLen = qtl ? 11 : 8;
    const out = [];
    for (let i = 0; i < (rows || []).length; i++) {
      const r = rows[i];
      if (!Array.isArray(r) || r.length < baseLen) continue;
      const chrom = typeof r[0] === "number" ? (chList[r[0]] ?? String(r[0])) : String(r[0]);
      const pos = Number(r[1]);
      const variant = r[2] === 1 ? "indel" : "snp";
      const impact = _codeToImp(r[3]);
      const ann = r.length > baseLen && Array.isArray(r[baseLen]) ? r[baseLen] : null;
      if (qtl) {
        const b1d = Number(r[4]);
        const b2d = Number(r[5]);
        const delta = Number(r[10]);
        out.push({
          chrom,
          pos,
          variant,
          impact,
          depth: Math.round((b1d + b2d) / 2),
          bulk1Depth: b1d,
          bulk2Depth: b2d,
          p99: Number(r[6]),
          p95: Number(r[7]),
          bulk1Idx: Number(r[8]),
          bulk2Idx: Number(r[9]),
          delta,
          snpIndex: delta,
          ref: ann ? (ann[0] || "") : "",
          alt: ann ? (ann[1] || "") : "",
          effect: ann ? (ann[2] || "") : "",
          gene: ann ? (ann[3] || "") : "",
          hgvsC: ann ? (ann[4] || "") : "",
          hgvsP: ann ? (ann[5] || "") : "",
          cultivarGt: ann ? (ann[6] || "") : "",
        });
      } else {
        const idx = Number(r[7]);
        out.push({
          chrom,
          pos,
          variant,
          impact,
          depth: Number(r[4]),
          p99: Number(r[5]),
          p95: Number(r[6]),
          snpIndex: idx,
          delta: idx,
          ref: ann ? (ann[0] || "") : "",
          alt: ann ? (ann[1] || "") : "",
          effect: ann ? (ann[2] || "") : "",
          gene: ann ? (ann[3] || "") : "",
          hgvsC: ann ? (ann[4] || "") : "",
          hgvsP: ann ? (ann[5] || "") : "",
          cultivarGt: ann ? (ann[6] || "") : "",
        });
      }
    }
    return out;
  }

  function toSerializable(dataset) {
    const chroms = Array.isArray(dataset.chroms) ? [...dataset.chroms] : [];
    return {
      tool: dataset.tool,
      version: dataset.version,
      name: dataset.name,
      summary: dataset.summary,
      qc: dataset.qc,
      variantsCompact: encodeVariantsCompact(dataset.variants, dataset.tool, chroms),
      chroms,
      primaryChroms: dataset.primaryChroms,
      otherChroms: dataset.otherChroms,
      chromLengths: dataset.chromLengths,
      hasImpact: dataset.hasImpact,
      defaults: dataset.defaults,
      gffSource: dataset.gffSource,
      genesCompact: encodeGenesCompact(dataset.genesByChr),
    };
  }

  function fromSerializable(obj) {
    const variants = Array.isArray(obj.variantsCompact)
      ? decodeVariantsCompact(obj.variantsCompact, obj.tool, obj.chroms)
      : (obj.variants || []);
    const chromCounts = new Map();
    for (const v of variants) {
      chromCounts.set(v.chrom, (chromCounts.get(v.chrom) || 0) + 1);
    }
    const genesByChr = Array.isArray(obj.genesCompact)
      ? decodeGenesCompact(obj.genesCompact)
      : new Map(obj.genes || []);
    return {
      ...obj,
      variants,
      chromCounts,
      genesByChr,
      apiGffAvailable: false,
    };
  }

  const ALLOWED_IMPACTS = new Set(["HIGH", "MODERATE", "LOW", "MODIFIER"]);

  function escHtml(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function safeImpact(imp) {
    const u = String(imp ?? "").trim().toUpperCase();
    return ALLOWED_IMPACTS.has(u) ? u : "";
  }

  function safeNum(val, digits) {
    const n = Number(val);
    if (!Number.isFinite(n)) return "—";
    return digits === undefined ? String(n) : n.toFixed(digits);
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.Utils = {
    escHtml,
    safeImpact,
    safeNum,
  };
  root.SNPindexViewer.Parser = {
    parseFileMap,
    parseZipBuffer,
    parseGffText,
    maybeGunzipText,
    naturalCompareChrom,
    encodeGenesCompact,
    decodeGenesCompact,
    encodeVariantsCompact,
    decodeVariantsCompact,
    toSerializable,
    fromSerializable,
    uint8ToBase64,
    base64ToUint8,
  };
})(typeof window !== "undefined" ? window : globalThis);
