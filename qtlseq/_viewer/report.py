"""Self-contained pure-stdlib generator for standalone offline SNPindexViewer HTML reports.

This module intentionally uses only Python standard library imports so it can be
synced directly into sibling bioinformatics pipelines (MutMap / QTL-seq) without
requiring external packages or creating an extra dependency chain.
"""

import base64
import csv
import gzip
import json
import os
import re
import shlex
from urllib.parse import unquote

_PREFIX_RE = re.compile(r"^(?:gene|transcript|mRNA|CDS|exon):", re.IGNORECASE)
_GTF_ATTR_RE = re.compile(r'([A-Za-z_][A-Za-z0-9_.-]*)\s+(?:"([^"]*)"|([^;\s"]+))')
_GFF3_ATTR_START_RE = re.compile(r"^\s*[A-Za-z_][A-Za-z0-9_.-]*=")
_GENE_FTYPES = frozenset({"gene", "ncrna_gene", "pseudogene", "protein_coding_gene", "transposable_element_gene"})
_TX_FTYPES = frozenset({
    "mrna", "transcript", "lnc_rna", "ncrna", "trna", "rrna",
    "snorna", "snrna", "mirna", "primary_transcript", "pseudogenic_transcript", "mrna_te_gene",
})
_EXON_FTYPES = frozenset({"exon", "cds"})
_CHROM_PREFIX_RE = re.compile(r"^chr(?:omosome)?[-_.]?", re.IGNORECASE)
_CONTIG_RE = re.compile(r"^##contig=<[^>]*\bID=([^,>]+)(?:[^>]*\blength=(\d+))?")
_ANN_RE = re.compile(r"(?:^|;)ANN=([^;]+)")
_VALID_GFF_EXTS = (
    ".gff", ".gff3", ".gtf",
    ".gff.gz", ".gff3.gz", ".gtf.gz",
    ".gff.bgz", ".gff3.bgz", ".gtf.bgz",
)
_IMPACT_RANK = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}
_COMPACT_IMPACT_CODE = {"HIGH": 1, "MODERATE": 2, "LOW": 3, "MODIFIER": 4}
_DEFAULT_MAX_JSON_BYTES = 250 * 1024 * 1024

_QUOTED_SINGLE_PATH_RE = re.compile(r"(^|[\s=,])'((?:\/|[A-Za-z]:\\)[^'\r\n]+)'")
_QUOTED_DOUBLE_PATH_RE = re.compile(r'(^|[\s=,])"((?:\/|[A-Za-z]:\\)[^"\r\n]+)"')
_POSIX_MULTI_PATH_RE = re.compile(r"(^|[\s=,'\"])((?:/[^/\s'\",]+){2,}/?)")
_ROOT_SINGLE_PATH_RE = re.compile(r"(^|[\s=,'\"])(/(?:Users|home|Volumes|tmp|var|mnt|scratch|data)/[^\s'\",]+)")
_WIN_PATH_RE = re.compile(r"[A-Za-z]:\\(?:[^\s'\"\\]+\\)+([^\s'\"\\]+)")
_PATH_KEYS = frozenset({
    "vcf", "out", "ref", "gff", "adapter", "cultivar", "wt_bulk", "bulk",
    "parent", "parent2", "bulk1", "bulk2", "path",
})
_CMD_KEYS = frozenset({"reproducible_command", "command"})


def _clean_id(val):
    return _PREFIX_RE.sub("", val or "").strip()


def _parse_attrs(attr_str):
    out = {}
    if not attr_str:
        return out
    if _GFF3_ATTR_START_RE.match(attr_str.lstrip()):
        for part in attr_str.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                out[k.strip()] = unquote(v.strip())
    else:
        for m in _GTF_ATTR_RE.finditer(attr_str):
            val = m.group(2) if m.group(2) is not None else m.group(3)
            out[m.group(1)] = val
    return out


def _natural_chrom_key(chrom):
    cleaned = _CHROM_PREFIX_RE.sub("", str(chrom))
    try:
        num = float(cleaned)
        if cleaned != "" and num == num:
            return (0, num, "")
    except ValueError:
        pass
    parts = re.split(r"(\d+)", str(chrom))
    nat = tuple((0, int(p), "") if p.isdigit() else (1, 0, p.lower()) for p in parts)
    return (1, 0.0, nat)


def _path_basename(p):
    cleaned = str(p or "").rstrip("/\\")
    if not cleaned:
        return "path"
    if "\\" in cleaned and "/" not in cleaned:
        parts = [tok for tok in cleaned.split("\\") if tok]
        return parts[-1] if parts else "path"
    parts = [tok for tok in re.split(r"[\\/]+", cleaned) if tok]
    return parts[-1] if parts else "path"


def _scrub_path_token(val):
    if not isinstance(val, str):
        return scrub_local_paths(val)
    if "," in val and ("/" in val or "\\" in val):
        return ",".join(_scrub_path_token(part.strip()) for part in val.split(","))
    if "/" in val or re.match(r"^[A-Za-z]:\\", val):
        return _path_basename(val)
    return _scrub_local_string(val)


def _scrub_command_string(text):
    raw = str(text)
    try:
        tokens = shlex.split(raw)
    except ValueError:
        return _scrub_local_string(raw)
    out = []
    for tok in tokens:
        if "=" in tok and not tok.startswith("-"):
            out.append(shlex.quote(_scrub_local_string(tok)))
        elif "/" in tok or re.match(r"^[A-Za-z]:\\", tok):
            out.append(shlex.quote(_scrub_path_token(tok)))
        else:
            out.append(shlex.quote(_scrub_local_string(tok)))
    return " ".join(out)


def _scrub_local_string(text):
    s = str(text)
    s = _QUOTED_SINGLE_PATH_RE.sub(lambda m: f"{m.group(1)}'{_scrub_path_token(m.group(2))}'", s)
    s = _QUOTED_DOUBLE_PATH_RE.sub(lambda m: f'{m.group(1)}"{_scrub_path_token(m.group(2))}"', s)
    s = _POSIX_MULTI_PATH_RE.sub(lambda m: f"{m.group(1)}{_path_basename(m.group(2))}", s)
    s = _ROOT_SINGLE_PATH_RE.sub(lambda m: f"{m.group(1)}{_path_basename(m.group(2))}", s)
    s = _WIN_PATH_RE.sub(r"\1", s)
    return s


def scrub_local_paths(obj):
    """Recursively sanitize local absolute filesystem paths before embedding."""
    if obj is None:
        return obj
    if isinstance(obj, str):
        return _scrub_local_string(obj)
    if isinstance(obj, list):
        return [scrub_local_paths(item) for item in obj]
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k in _CMD_KEYS:
                if isinstance(v, list):
                    out[k] = [_scrub_path_token(item) if isinstance(item, str) else scrub_local_paths(item) for item in v]
                elif isinstance(v, str):
                    out[k] = _scrub_command_string(v)
                else:
                    out[k] = scrub_local_paths(v)
            elif k in _PATH_KEYS:
                if isinstance(v, list):
                    out[k] = [_scrub_path_token(item) for item in v]
                else:
                    out[k] = _scrub_path_token(v)
            else:
                out[k] = scrub_local_paths(v)
        return out
    return obj


def _open_maybe_gzip(path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b" or path.endswith(".gz") or path.endswith(".bgz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def parse_gff_file(gff_path):
    """Parse a GFF3/GTF (.gz supported) file into {chrom: [gene_dict, ...]}."""
    genes_by_chr = {}
    gene_by_id = {}
    tx_to_gene = {}
    exons_pending = []

    with _open_maybe_gzip(gff_path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue
            ftype = cols[2]
            fl = ftype.lower()
            if fl not in _GENE_FTYPES and fl not in _TX_FTYPES and fl not in _EXON_FTYPES:
                continue
            try:
                start = int(cols[3])
                end = int(cols[4])
            except ValueError:
                continue
            chrom = cols[0]
            strand = cols[6] if cols[6] in ("+", "-") else "."
            raw_attr = cols[8].strip()
            attrs = _parse_attrs(cols[8])
            bare_id = raw_attr if (not attrs and raw_attr and not any(c in raw_attr for c in ' \t;="')) else None

            if fl in _GENE_FTYPES:
                raw_id = attrs.get("ID") or attrs.get("gene_id") or bare_id or f"{chrom}:{start}-{end}"
                cid = _clean_id(raw_id)
                name = _clean_id(attrs.get("Name") or attrs.get("gene_name") or attrs.get("gene") or cid)
                g = {
                    "id": cid,
                    "name": name,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "biotype": attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("gene_type") or "",
                    "exons": [],
                }
                gene_by_id[raw_id] = g
                gene_by_id[cid] = g
                genes_by_chr.setdefault(chrom, []).append(g)
            elif fl in _TX_FTYPES:
                tx_id = attrs.get("ID") or attrs.get("transcript_id") or bare_id
                parent_raw = (attrs.get("Parent") or attrs.get("gene_id") or "").split(",")[0].strip()
                if tx_id and parent_raw:
                    tx_to_gene[tx_id] = parent_raw
                    tx_to_gene[_clean_id(tx_id)] = _clean_id(parent_raw)
            else:
                norm_type = "CDS" if fl == "cds" else "exon"
                parent_str = attrs.get("Parent") or attrs.get("transcript_id") or attrs.get("gene_id") or ""
                gene_id_str = attrs.get("gene_id") or ""
                gene_name_str = attrs.get("gene_name") or attrs.get("gene") or ""
                biotype_str = attrs.get("gene_biotype") or attrs.get("gene_type") or ""
                exons_pending.append((chrom, norm_type, start, end, strand, parent_str, gene_id_str, gene_name_str, biotype_str))

    for chrom, ftype, start, end, strand, parent_str, gene_id_str, gene_name_str, biotype_str in exons_pending:
        parents = parent_str.split(",") if parent_str else ()
        target = None
        for p_raw in parents:
            p = p_raw.strip()
            if not p:
                continue
            gid = tx_to_gene.get(p) or tx_to_gene.get(_clean_id(p)) or p
            target = gene_by_id.get(gid) or gene_by_id.get(_clean_id(gid))
            if target is not None:
                break
        if target is None and gene_id_str:
            gid = _clean_id(gene_id_str)
            target = gene_by_id.get(gid)
            if target is None:
                target = {
                    "id": gid,
                    "name": _clean_id(gene_name_str or gid),
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "biotype": biotype_str,
                    "exons": [],
                }
                gene_by_id[gid] = target
                genes_by_chr.setdefault(chrom, []).append(target)
        if target is not None:
            cand_name = _clean_id(gene_name_str) if gene_name_str else ""
            if cand_name and target["name"] == target["id"]:
                target["name"] = cand_name
            target["exons"].append({"start": start, "end": end, "type": ftype})
            if start < target["start"]:
                target["start"] = start
            if end > target["end"]:
                target["end"] = end

    for glist in genes_by_chr.values():
        glist.sort(key=lambda item: (item["start"], item["end"]))
        for g in glist:
            seen = set()
            uniq = []
            for ex in sorted(g["exons"], key=lambda e: (e["start"], e["end"], 0 if e["type"] == "CDS" else 1)):
                sig = (ex["start"], ex["end"], ex["type"])
                if sig not in seen:
                    seen.add(sig)
                    uniq.append(ex)
            g["exons"] = uniq
    return genes_by_chr


def encode_genes_compact(genes_by_chr):
    """Lossless compact array encoding matching JS Parser.decodeGenesCompact."""
    if not genes_by_chr:
        return []
    out = []
    for chrom, glist in genes_by_chr.items():
        if not glist:
            continue
        arr = []
        for g in glist:
            g_start = int(g["start"])
            g_end = int(g["end"])
            gid = str(g.get("id") or "")
            gname = str(g.get("name") or "")
            strand = g.get("strand") if g.get("strand") in ("+", "-") else "."
            biotype = str(g.get("biotype") or "")
            flat_exons = []
            for ex in g.get("exons") or ():
                es = int(ex["start"])
                ee = int(ex["end"])
                flat_exons.extend((
                    es - g_start,
                    max(0, ee - es),
                    1 if ex.get("type") == "CDS" else 0,
                ))
            arr.append([
                gid,
                "" if (not gname or gname == gid) else gname,
                g_start,
                max(0, g_end - g_start),
                strand,
                biotype,
                flat_exons,
            ])
        out.append([str(chrom), arr])
    return out


def _resolve_static_root(static_root=None):
    if static_root and os.path.isfile(os.path.join(static_root, "index.html")):
        return static_root
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(pkg_dir, "static"),
        os.path.abspath(os.path.join(pkg_dir, "..")),
    ]
    for cand in candidates:
        if os.path.isfile(os.path.join(cand, "index.html")):
            return cand
    raise FileNotFoundError("Could not locate SNPindexViewer static assets (index.html).")


def _first_existing(out_dir, rel_candidates):
    for rel in rel_candidates:
        path = os.path.join(out_dir, rel)
        if os.path.isfile(path):
            return path
    return None


def _read_json_safe(path):
    if not path or not os.path.isfile(path):
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return None


def _imp_to_code(impact):
    if not impact:
        return 0
    return _COMPACT_IMPACT_CODE.get(str(impact).upper(), str(impact))


def _parse_snp_index_tsv(path, tool_hint=None):
    rows = []
    seen_chroms = []
    chrom_to_raw_idx = {}
    chrom_max_pos = {}
    min_depth_obs = None
    max_depth_obs = None
    has_negative_idx = False
    has_impact = False
    detected_tool = tool_hint
    with _open_maybe_gzip(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            cols = s.split("\t")
            if len(cols) < 7:
                continue
            try:
                pos = int(float(cols[1]))
            except ValueError:
                continue

            chrom = cols[0]
            raw_idx = chrom_to_raw_idx.get(chrom)
            if raw_idx is None:
                raw_idx = len(seen_chroms)
                chrom_to_raw_idx[chrom] = raw_idx
                seen_chroms.append(chrom)
            if pos > chrom_max_pos.get(chrom, 0):
                chrom_max_pos[chrom] = pos

            if not detected_tool:
                detected_tool = "qtlseq" if len(cols) >= 10 else "mutmap"

            is_indel = 1 if cols[2].strip().lower() == "indel" else 0
            if detected_tool == "qtlseq" or len(cols) >= 10:
                impact = None
                offset = 0
                if len(cols) >= 11:
                    has_impact = True
                    impact = cols[3]
                    offset = 1
                b1d = int(round(float(cols[3 + offset])))
                b2d = int(round(float(cols[4 + offset])))
                p99 = float(cols[5 + offset])
                p95 = float(cols[6 + offset])
                b1_idx = float(cols[7 + offset])
                b2_idx = float(cols[8 + offset])
                delta = float(cols[9 + offset])
                min_depth_obs = b1d if min_depth_obs is None else min(min_depth_obs, b1d)
                min_depth_obs = min(min_depth_obs, b2d)
                max_depth_obs = b1d if max_depth_obs is None else max(max_depth_obs, b1d)
                max_depth_obs = max(max_depth_obs, b2d)
                rows.append([
                    raw_idx, pos, is_indel, _imp_to_code(impact),
                    b1d, b2d, p99, p95, b1_idx, b2_idx, delta,
                ])
            else:
                impact = None
                offset = 0
                if len(cols) >= 8:
                    has_impact = True
                    impact = cols[3]
                    offset = 1
                depth = int(round(float(cols[3 + offset])))
                p99 = float(cols[4 + offset])
                p95 = float(cols[5 + offset])
                idx_val = float(cols[6 + offset])
                if idx_val < 0:
                    has_negative_idx = True
                min_depth_obs = depth if min_depth_obs is None else min(min_depth_obs, depth)
                max_depth_obs = depth if max_depth_obs is None else max(max_depth_obs, depth)
                rows.append([
                    raw_idx, pos, is_indel, _imp_to_code(impact),
                    depth, p99, p95, idx_val,
                ])
    return (
        rows,
        seen_chroms,
        chrom_max_pos,
        min_depth_obs,
        max_depth_obs,
        has_negative_idx,
        has_impact,
        (detected_tool or "mutmap"),
    )


def _parse_candidate_variants_tsv(path):
    by_key = {}
    if not path or not os.path.isfile(path):
        return by_key
    with _open_maybe_gzip(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        headers = next(reader, None)
        if not headers:
            return by_key
        idx_map = {h.strip().upper(): i for i, h in enumerate(headers)}
        c_idx = idx_map.get("CHROM", 0)
        p_idx = idx_map.get("POSI", 1)
        for row in reader:
            if not row or len(row) <= max(c_idx, p_idx):
                continue
            chrom = row[c_idx].strip()
            pos_str = row[p_idx].strip()
            if not chrom or not pos_str:
                continue
            try:
                pos_key = str(int(float(pos_str)))
            except ValueError:
                continue

            def _col(name):
                ci = idx_map.get(name)
                return row[ci] if (ci is not None and ci < len(row)) else ""

            ref_a = _col("REF")
            alt_a = _col("ALT")
            vtype_raw = _col("VARIANT").lower()
            if vtype_raw in ("snp", "indel"):
                vtype = vtype_raw
            elif len(ref_a) == 1 and len(alt_a) == 1:
                vtype = "snp"
            elif ref_a or alt_a:
                vtype = "indel"
            else:
                vtype = ""

            rec = {
                "ref": ref_a,
                "alt": alt_a,
                "impact": _col("IMPACT") or None,
                "effect": _col("EFFECT"),
                "gene": _col("GENE"),
                "hgvsC": _col("HGVS_C"),
                "hgvsP": _col("HGVS_P"),
                "cultivarGt": _col("CULTIVAR_GT") or _col("PARENT_GT"),
            }
            if vtype:
                by_key[f"{chrom}\t{pos_key}\t{vtype}"] = rec
            by_key.setdefault(f"{chrom}\t{pos_key}", rec)
    return by_key


def _parse_ann_field(info):
    m = _ANN_RE.search(info)
    if not m:
        return None
    best = None
    best_rank = -1
    for entry in m.group(1).split(","):
        f = entry.split("|")
        if len(f) < 4:
            continue
        impact = f[2] or "MODIFIER"
        rank = _IMPACT_RANK.get(impact, 0)
        if rank > best_rank:
            best_rank = rank
            best = {
                "impact": impact,
                "effect": f[1] if len(f) > 1 else "",
                "gene": (f[3] if len(f) > 3 and f[3] else (f[4] if len(f) > 4 else "")),
                "hgvsC": f[9] if len(f) > 9 else "",
                "hgvsP": f[10] if len(f) > 10 else "",
            }
    return best


def _find_best_vcf(out_dir):
    vcf_dir = os.path.join(out_dir, "vcf")
    search_dirs = [d for d in (vcf_dir, out_dir) if os.path.isdir(d)]
    cands = []
    for d in search_dirs:
        for name in os.listdir(d):
            if name.endswith((".vcf", ".vcf.gz", ".vcf.bgz")):
                ann_rank = 0 if ("annotated" in name or "snpeff" in name) else 1
                cands.append((ann_rank, len(name), os.path.join(d, name)))
    cands.sort()
    return cands[0][2] if cands else None


def _parse_vcf_meta(vcf_path, kept_pos_keys):
    contig_lengths = {}
    meta_by_key = {}
    has_ann = False
    if not vcf_path or not os.path.isfile(vcf_path):
        return contig_lengths, meta_by_key, has_ann

    with _open_maybe_gzip(vcf_path) as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == "#":
                if line.startswith("##contig="):
                    m = _CONTIG_RE.match(line.strip())
                    if m and m.group(2):
                        contig_lengths[m.group(1)] = int(m.group(2))
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            ann = _parse_ann_field(cols[7])
            if ann:
                has_ann = True
            pos_key = f"{cols[0]}\t{cols[1]}"
            if pos_key not in kept_pos_keys:
                continue
            ref_a = cols[3]
            alt_a = cols[4].split(",")[0]
            vtype = "snp" if (len(ref_a) == 1 and len(alt_a) == 1) else "indel"
            rec = {
                "ref": ref_a,
                "alt": alt_a,
                "impact": ann["impact"] if ann else None,
                "effect": ann["effect"] if ann else "",
                "gene": ann["gene"] if ann else "",
                "hgvsC": ann["hgvsC"] if ann else "",
                "hgvsP": ann["hgvsP"] if ann else "",
            }
            meta_by_key[f"{cols[0]}\t{cols[1]}\t{vtype}"] = rec
            meta_by_key.setdefault(pos_key, rec)
    return contig_lengths, meta_by_key, has_ann


def _infer_window_params(win_path, max_pos, summary):
    for key in ("parameters_resolved", "parameters"):
        sec = (summary or {}).get(key) or {}
        try:
            w = float(sec.get("window"))
            s = float(sec.get("step"))
            if w > 0 and s > 0:
                return int(round(w)), int(round(s))
        except (TypeError, ValueError):
            pass

    if win_path and os.path.isfile(win_path):
        by_chr = {}
        with _open_maybe_gzip(win_path) as fh:
            for line in fh:
                t = line.strip()
                if not t:
                    continue
                c = t.split("\t")
                if len(c) < 5:
                    continue
                try:
                    pos = float(c[1])
                except ValueError:
                    continue
                by_chr.setdefault(c[0], []).append(pos)
                if len(by_chr[c[0]]) >= 2:
                    positions = by_chr[c[0]]
                    step_kb = max(1, int(round((positions[1] - positions[0]) / 1000.0)))
                    win_kb = max(step_kb, int(round((positions[0] * 2.0) / 1000.0)))
                    return win_kb, step_kb

    if max_pos > 1_500_000:
        return 2000, 100
    return 100, 20


def _resolve_gff_candidate(out_dir, gff_path, summary):
    cands = []
    if gff_path:
        cands.append(gff_path)
    params_gff = ((summary or {}).get("parameters") or {}).get("gff")
    if isinstance(params_gff, str) and params_gff.strip():
        cands.append(params_gff.strip())
    for name in os.listdir(out_dir):
        if name.lower().endswith(_VALID_GFF_EXTS):
            cands.append(os.path.join(out_dir, name))
    for cand in cands:
        if os.path.isfile(cand) and cand.lower().endswith(_VALID_GFF_EXTS):
            return cand
    return None


def _pick_initial_chrom(summary, cand_reg_path, primary_chroms):
    cand_regs = (summary or {}).get("candidate_regions") or []
    if not cand_regs and cand_reg_path and os.path.isfile(cand_reg_path):
        with open(cand_reg_path, "r", encoding="utf-8") as fh:
            cand_regs = list(csv.DictReader(fh, delimiter="\t"))
    best = None
    best_rank = None
    for reg in cand_regs:
        chrom = str(reg.get("CHROM") or "").strip()
        if not chrom:
            continue
        sig_rank = 0 if str(reg.get("SIGNIFICANCE") or "").lower() == "p99" else 1
        peak_raw = reg.get("PEAK_DELTA_SNPINDEX")
        if peak_raw is None:
            peak_raw = reg.get("PEAK_SNPINDEX")
        try:
            peak_abs = abs(float(peak_raw))
        except (TypeError, ValueError):
            peak_abs = 0.0
        try:
            span = float(reg.get("SPAN_KB") or 0.0)
        except (TypeError, ValueError):
            span = 0.0
        rank = (sig_rank, -peak_abs, -span)
        if best_rank is None or rank < best_rank:
            best_rank = rank
            best = chrom
    if best:
        return best
    return primary_chroms[0] if primary_chroms else None


def build_offline_html(
    out_dir,
    output_html=None,
    gff_path=None,
    vcf_path=None,
    contig_lengths=None,
    static_root=None,
    scrub_paths=True,
    max_json_bytes=_DEFAULT_MAX_JSON_BYTES,
):
    """Build a self-contained single-file interactive SNPindexViewer HTML report."""
    if not out_dir or not os.path.isdir(out_dir):
        raise FileNotFoundError(f"Output directory not found: {out_dir}")

    snp_path = _first_existing(out_dir, ("tables/snp_index.tsv", "snp_index.tsv"))
    if not snp_path:
        raise FileNotFoundError(f"Could not find tables/snp_index.tsv in {out_dir}")

    resolved_static = _resolve_static_root(static_root)
    summary_path = _first_existing(out_dir, ("summary.json",))
    qc_path = _first_existing(out_dir, ("qc/qc_metrics.json", "qc_metrics.json"))
    win_path = _first_existing(out_dir, ("tables/sliding_window.tsv", "sliding_window.tsv"))
    cand_var_path = _first_existing(out_dir, ("candidates/candidate_variants.tsv", "candidate_variants.tsv"))
    cand_reg_path = _first_existing(out_dir, ("candidates/candidate_regions.tsv", "candidate_regions.tsv"))

    summary = _read_json_safe(summary_path)
    qc = _read_json_safe(qc_path)
    if qc is None and isinstance(summary, dict) and isinstance(summary.get("qc"), dict):
        qc = summary["qc"]

    tool_hint = str(summary["tool"]).lower() if isinstance(summary, dict) and summary.get("tool") else None
    (
        variants_compact,
        seen_chrom_list,
        chrom_max_pos,
        dp_min_obs,
        dp_max_obs,
        has_negative_idx,
        has_impact,
        detected_tool,
    ) = _parse_snp_index_tsv(snp_path, tool_hint=tool_hint)
    if not variants_compact:
        raise ValueError(f"No variant records found in {snp_path}")

    cand_meta = _parse_candidate_variants_tsv(cand_var_path)
    kept_pos_keys = {f"{seen_chrom_list[r[0]]}\t{r[1]}" for r in variants_compact}
    resolved_vcf = vcf_path or _find_best_vcf(out_dir)
    vcf_contigs, vcf_meta, vcf_has_ann = _parse_vcf_meta(resolved_vcf, kept_pos_keys)
    has_impact = bool(has_impact or vcf_has_ann or cand_meta)

    final_chroms = sorted(seen_chrom_list, key=_natural_chrom_key)
    final_idx_by_chrom = {c: idx for idx, c in enumerate(final_chroms)}
    remap_idx = [final_idx_by_chrom[c] for c in seen_chrom_list]

    max_pos_global = max(chrom_max_pos.values()) if chrom_max_pos else 0
    for row in variants_compact:
        chrom = seen_chrom_list[row[0]]
        row[0] = remap_idx[row[0]]
        pos = row[1]
        vtype = "indel" if row[2] == 1 else "snp"
        key_typed = f"{chrom}\t{pos}\t{vtype}"
        key_pos = f"{chrom}\t{pos}"
        cm = cand_meta.get(key_typed) or cand_meta.get(key_pos)
        vm = vcf_meta.get(key_typed) or vcf_meta.get(key_pos)
        if cm or vm:
            ref_a = (cm["ref"] if cm else "") or (vm["ref"] if vm else "")
            alt_a = (cm["alt"] if cm else "") or (vm["alt"] if vm else "")
            effect = (cm["effect"] if cm else "") or (vm["effect"] if vm else "")
            gene = (cm["gene"] if cm else "") or (vm["gene"] if vm else "")
            hgvs_c = (cm["hgvsC"] if cm else "") or (vm["hgvsC"] if vm else "")
            hgvs_p = (cm["hgvsP"] if cm else "") or (vm["hgvsP"] if vm else "")
            cult_gt = (cm["cultivarGt"] if cm else "")
            if row[3] == 0:
                imp = (cm["impact"] if cm else None) or (vm["impact"] if vm else None)
                if imp:
                    row[3] = _imp_to_code(imp)
                    has_impact = True
            if ref_a or alt_a or effect or gene or hgvs_c or hgvs_p or cult_gt:
                row.append([ref_a, alt_a, effect, gene, hgvs_c, hgvs_p, cult_gt])

    resolved_lengths = {}
    for c in final_chroms:
        length = None
        if contig_lengths and contig_lengths.get(c):
            length = int(contig_lengths[c])
        elif vcf_contigs.get(c):
            length = int(vcf_contigs[c])
        else:
            length = int(chrom_max_pos.get(c, 1))
        resolved_lengths[c] = max(1, length)

    resolved_params = (summary or {}).get("parameters_resolved") or {}
    params = (summary or {}).get("parameters") or {}
    try:
        min_contig_len = int(float(resolved_params.get("min_contig_len", 0) or 0))
    except (TypeError, ValueError):
        min_contig_len = 0

    if min_contig_len > 0:
        primary_chroms = [c for c in final_chroms if resolved_lengths.get(c, 0) >= min_contig_len]
    else:
        primary_chroms = list(final_chroms)
    if not primary_chroms:
        primary_chroms = list(final_chroms)
    primary_set = set(primary_chroms)
    other_chroms = [c for c in final_chroms if c not in primary_set]

    win_kb, step_kb = _infer_window_params(win_path, max_pos_global, summary)
    dp_lo = dp_min_obs if dp_min_obs is not None else 4
    dp_hi = dp_max_obs if dp_max_obs is not None else 250
    if dp_hi < dp_lo:
        dp_hi = 250

    try:
        res_min_dp = int(float(resolved_params["min_depth"]))
    except (KeyError, TypeError, ValueError):
        res_min_dp = dp_lo
    try:
        res_max_dp = int(float(resolved_params["max_depth"]))
    except (KeyError, TypeError, ValueError):
        res_max_dp = dp_hi

    tool = detected_tool
    if isinstance(summary, dict) and summary.get("tool"):
        st = str(summary["tool"]).lower()
        if st in ("mutmap+", "mutmap_plus") or (st == "mutmap" and params.get("mutmap_plus")):
            tool = "mutmap_plus"
        elif st in ("qtlseq", "mutmap"):
            tool = st
    elif tool == "mutmap" and has_negative_idx:
        tool = "mutmap_plus"

    resolved_gff = _resolve_gff_candidate(out_dir, gff_path, summary)
    genes_compact = []
    gff_source = None
    if resolved_gff:
        genes_compact = encode_genes_compact(parse_gff_file(resolved_gff))
        gff_source = os.path.basename(resolved_gff)

    run_name = os.path.basename(os.path.abspath(out_dir)) or "snpindex_run"
    if isinstance(params.get("out"), str) and params["out"].strip():
        tail = os.path.basename(params["out"].rstrip("/\\"))
        if tail:
            run_name = tail

    embedded_summary = scrub_local_paths(summary) if (scrub_paths and summary is not None) else summary
    embedded_qc = scrub_local_paths(qc) if (scrub_paths and qc is not None) else qc
    include_indels = bool(params.get("indel", False))

    selected_chrom = _pick_initial_chrom(summary, cand_reg_path, primary_chroms)
    payload = {
        "dataset": {
            "tool": tool,
            "version": (summary or {}).get("version") or "v2/v3",
            "name": run_name,
            "summary": embedded_summary,
            "qc": embedded_qc,
            "variantsCompact": variants_compact,
            "chroms": final_chroms,
            "primaryChroms": primary_chroms,
            "otherChroms": other_chroms,
            "chromLengths": resolved_lengths,
            "hasImpact": has_impact,
            "defaults": {
                "windowKb": win_kb,
                "stepKb": step_kb,
                "minDepth": res_min_dp,
                "maxDepth": res_max_dp,
                "includeIndels": include_indels,
            },
            "gffSource": gff_source,
            "genesCompact": genes_compact,
        },
        "ui": {
            "selectedChrom": selected_chrom,
            "windowKb": win_kb,
            "stepKb": step_kb,
            "minDepth": res_min_dp,
            "maxDepth": res_max_dp,
            "includeIndels": include_indels,
            "impactFilter": "ALL",
            "metric": "delta",
        },
    }

    raw_json = json.dumps(payload, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    if max_json_bytes and len(raw_json) > int(max_json_bytes):
        raise ValueError(
            f"Embedded report JSON size ({len(raw_json) / (1024 * 1024):.1f} MiB) exceeds "
            f"safety limit ({int(max_json_bytes) / (1024 * 1024):.1f} MiB) for {len(variants_compact)} variants."
        )
    b64_payload = base64.b64encode(gzip.compress(raw_json, compresslevel=6)).decode("ascii")

    with open(os.path.join(resolved_static, "index.html"), "r", encoding="utf-8") as fh:
        html = fh.read()

    # Strip server CSP meta so file:// or standalone offline viewing works consistently
    html = re.sub(
        r'<meta\s+http-equiv=["\']Content-Security-Policy["\'][^>]*>\s*',
        "",
        html,
        flags=re.IGNORECASE,
    )

    # Inline favicon SVG if present
    favicon_path = os.path.join(resolved_static, "favicon.svg")
    if os.path.isfile(favicon_path):
        with open(favicon_path, "rb") as fh:
            fav_b64 = base64.b64encode(fh.read()).decode("ascii")
        html = re.sub(
            r'href=["\']favicon\.svg(?:\?[^"\']*)?["\']',
            f'href="data:image/svg+xml;base64,{fav_b64}"',
            html,
        )

    # Hide file-loader entry points cleanly in standalone offline report
    html = html.replace('<section id="loader-panel" class="loader-panel">', '<section id="loader-panel" class="loader-panel" hidden>')
    html = re.sub(r'(<button[^>]*id="btn-load-other"[^>]*)(>)', r"\1 hidden\2", html, count=1)

    # Inline stylesheet
    css_path = os.path.join(resolved_static, "css", "style.css")
    with open(css_path, "r", encoding="utf-8") as fh:
        css_text = re.sub(r"</style", r"<\/style", fh.read(), flags=re.IGNORECASE)
    html = re.sub(
        r'<link\s+rel=["\']stylesheet["\']\s+href=["\']css/style\.css(?:\?[^"\']*)?["\']\s*/?>',
        lambda _m: f"<style>\n{css_text}\n</style>",
        html,
        count=1,
    )

    # Inline bundle scripts + inject embedded data right before first bundle script
    bundle_re = re.compile(
        r'<script\s+data-viewer-bundle=["\']1["\']\s+src=["\']([^"\']+)["\']\s*>\s*</script>',
        re.IGNORECASE,
    )
    injected_data = False

    def _replace_script(match):
        nonlocal injected_data
        rel_src = match.group(1).split("?", 1)[0].lstrip("/")
        script_path = os.path.join(resolved_static, rel_src)
        with open(script_path, "r", encoding="utf-8") as fh:
            js_text = re.sub(r"</script", r"<\/script", fh.read(), flags=re.IGNORECASE)
        inline_js = f'<script data-viewer-bundle="1">\n{js_text}\n</script>'
        if not injected_data:
            injected_data = True
            data_tag = (
                f'<script id="snpindex-embedded-data" type="application/x-gzip+base64">'
                f"{b64_payload}</script>\n  "
            )
            return data_tag + inline_js
        return inline_js

    html = bundle_re.sub(_replace_script, html)
    if not injected_data:
        data_tag = (
            f'\n<script id="snpindex-embedded-data" type="application/x-gzip+base64">'
            f"{b64_payload}</script>\n"
        )
        html = html.replace("</body>", f"{data_tag}</body>")

    target_path = output_html or os.path.join(out_dir, "report.html")
    parent_dir = os.path.dirname(os.path.abspath(target_path))
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)
    with open(target_path, "w", encoding="utf-8") as fh:
        fh.write(html)
    return target_path
