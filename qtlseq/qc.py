"""Runtime FASTQ, BAM, variant, and sliding-window QC extraction and parameter diagnostics."""

import gzip
import json
import math
import os
import shlex
import subprocess as sbp
import sys

import numpy as np

from qtlseq.exec import timestamp


def _open_maybe_gz(path):
    if path.endswith('.gz') or path.endswith('.bgz'):
        return gzip.open(path, 'rt', errors='replace')
    return open(path, 'r', errors='replace')


def _sample_single_fastq(path, max_reads=50000):
    lens = []
    q20 = 0
    q30 = 0
    gc = 0
    total_bases = 0
    with _open_maybe_gz(path) as fh:
        while len(lens) < max_reads:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            qual = fh.readline().strip()
            if not seq or not qual:
                break
            n = len(seq)
            lens.append(n)
            total_bases += n
            gc += seq.count('G') + seq.count('C')
            for ch in qual:
                q = ord(ch) - 33
                if q >= 20:
                    q20 += 1
                    if q >= 30:
                        q30 += 1
    if not lens:
        return {'n_reads': 0, 'mean_len': 0.0, 'min_len': 0, 'max_len': 0, 'q20': 0, 'q30': 0, 'gc': 0, 'bases': 0}
    return {
        'n_reads': len(lens),
        'mean_len': round(sum(lens) / float(len(lens)), 2),
        'min_len': int(min(lens)),
        'max_len': int(max(lens)),
        'q20': q20,
        'q30': q30,
        'gc': gc,
        'bases': total_bases,
    }


def collect_fastq_metrics(r1, r2, sample_id, label, fastp_json=None, ref_len_bp=None, sample_reads=50000):
    """Collect FASTQ QC metrics from fastp JSON or lightweight read sampling."""
    if fastp_json and os.path.isfile(fastp_json) and os.path.getsize(fastp_json) > 0:
        try:
            with open(fastp_json, 'r') as fh:
                data = json.load(fh)
            summary = data.get('summary', {})
            before = summary.get('before_filtering', {})
            after = summary.get('after_filtering', {})
            b_reads = int(before.get('total_reads', 0) or 0)
            a_reads = int(after.get('total_reads', 0) or 0)
            b_bases = int(before.get('total_bases', 0) or 0)
            a_bases = int(after.get('total_bases', 0) or 0)
            adapter_reads = int((data.get('adapter_cutting') or {}).get('adapter_trimmed_reads', 0) or 0)
            dup_rate = float((data.get('duplication') or {}).get('rate', 0.0) or 0.0)
            too_short = int((data.get('filtering_result') or {}).get('too_short_reads', 0) or 0)
            return {
                'mode': 'fastp',
                'sample_id': sample_id,
                'label': label,
                'before_reads': b_reads,
                'before_bases': b_bases,
                'before_read1_mean_len': float(before.get('read1_mean_length', 0.0) or 0.0),
                'before_read2_mean_len': float(before.get('read2_mean_length', 0.0) or 0.0),
                'before_q20_rate': round(float(before.get('q20_rate', 0.0) or 0.0), 4),
                'before_q30_rate': round(float(before.get('q30_rate', 0.0) or 0.0), 4),
                'before_gc': round(float(before.get('gc_content', 0.0) or 0.0), 4),
                'after_reads': a_reads,
                'after_bases': a_bases,
                'after_read1_mean_len': float(after.get('read1_mean_length', 0.0) or 0.0),
                'after_read2_mean_len': float(after.get('read2_mean_length', 0.0) or 0.0),
                'after_q20_rate': round(float(after.get('q20_rate', 0.0) or 0.0), 4),
                'after_q30_rate': round(float(after.get('q30_rate', 0.0) or 0.0), 4),
                'after_gc': round(float(after.get('gc_content', 0.0) or 0.0), 4),
                'retention_rate': round(a_reads / float(b_reads), 4) if b_reads > 0 else 0.0,
                'too_short_rate': round(too_short / float(b_reads), 4) if b_reads > 0 else 0.0,
                'adapter_trimmed_reads': adapter_reads,
                'adapter_trimmed_rate': round(adapter_reads / float(b_reads), 4) if b_reads > 0 else 0.0,
                'fastp_dup_rate': round(dup_rate, 4),
                'est_raw_coverage': round(b_bases / float(ref_len_bp), 2) if ref_len_bp else None,
                'est_trimmed_coverage': round(a_bases / float(ref_len_bp), 2) if ref_len_bp else None,
            }
        except Exception:
            pass

    if not (r1 and r2 and os.path.isfile(r1) and os.path.isfile(r2)):
        return {
            'mode': 'sampled',
            'sample_id': sample_id,
            'label': label,
            'sampled_reads_per_mate': 0,
            'r1_mean_len': 0.0,
            'r1_min_len': 0,
            'r1_max_len': 0,
            'r2_mean_len': 0.0,
            'r2_min_len': 0,
            'r2_max_len': 0,
            'q20_rate': 0.0,
            'q30_rate': 0.0,
            'gc_content': 0.0,
            'r1_file_bytes': None,
            'r2_file_bytes': None,
        }

    s1 = _sample_single_fastq(r1, max_reads=sample_reads)
    s2 = _sample_single_fastq(r2, max_reads=sample_reads)
    tot_bases = max(1, s1['bases'] + s2['bases'])
    return {
        'mode': 'sampled',
        'sample_id': sample_id,
        'label': label,
        'sampled_reads_per_mate': max(s1['n_reads'], s2['n_reads']),
        'r1_mean_len': s1['mean_len'],
        'r1_min_len': s1['min_len'],
        'r1_max_len': s1['max_len'],
        'r2_mean_len': s2['mean_len'],
        'r2_min_len': s2['min_len'],
        'r2_max_len': s2['max_len'],
        'q20_rate': round((s1['q20'] + s2['q20']) / float(tot_bases), 4),
        'q30_rate': round((s1['q30'] + s2['q30']) / float(tot_bases), 4),
        'gc_content': round((s1['gc'] + s2['gc']) / float(tot_bases), 4),
        'r1_file_bytes': os.path.getsize(r1) if os.path.isfile(r1) else None,
        'r2_file_bytes': os.path.getsize(r2) if os.path.isfile(r2) else None,
    }


def parse_markdup_stats(stats_path):
    """Parse samtools markdup -f stats file into duplicate count and rate."""
    if not stats_path or not os.path.isfile(stats_path):
        return {}
    raw = {}
    with open(stats_path, 'r', errors='replace') as fh:
        for line in fh:
            if ':' not in line:
                continue
            key, val = line.split(':', 1)
            k = key.strip().upper()
            v = val.strip()
            try:
                raw[k] = int(v)
            except ValueError:
                pass
    examined = raw.get('EXAMINED')
    if examined is None:
        examined = raw.get('READ', 0)
    dup = raw.get('DUPLICATE TOTAL')
    if dup is None:
        dup = raw.get('DUPLICATE PRIMARY TOTAL', 0)
    rate = round(dup / float(examined), 4) if examined and examined > 0 else 0.0
    return {
        'examined_reads': int(examined or 0),
        'duplicate_reads': int(dup or 0),
        'duplicate_rate': rate,
    }


def _weighted_quantiles_from_cov(cov_pairs):
    if not cov_pairs:
        return {}
    cov_pairs.sort(key=lambda x: x[0])
    total_bases = sum(nb for _, nb in cov_pairs)
    if total_bases <= 0:
        return {}
    weighted_sum = sum(d * nb for d, nb in cov_pairs)
    probs = (0.05, 0.25, 0.50, 0.75, 0.95, 0.99)
    targets = [p * total_bases for p in probs]
    results = {}
    cum = 0
    t_idx = 0
    for depth_val, nbases in cov_pairs:
        cum += nbases
        while t_idx < len(targets) and cum >= targets[t_idx]:
            results[probs[t_idx]] = int(depth_val)
            t_idx += 1
        if t_idx >= len(targets):
            break
    return {
        'depth_mean_covered': round(weighted_sum / float(total_bases), 2),
        'depth_p5': results.get(0.05, cov_pairs[0][0]),
        'depth_p25': results.get(0.25, cov_pairs[0][0]),
        'depth_median_covered': results.get(0.50, cov_pairs[0][0]),
        'depth_p75': results.get(0.75, cov_pairs[-1][0]),
        'depth_p95': results.get(0.95, cov_pairs[-1][0]),
        'depth_p99': results.get(0.99, cov_pairs[-1][0]),
    }


def collect_bam_metrics(
    bam_path,
    label,
    threads=1,
    min_mq=40,
    min_depth=8,
    max_depth=250,
    markdup_stats_path=None,
    prefilter_stats_path=None,
    cache_path=None,
    skip_markdup=False,
):
    """Collect BAM alignment, coverage, and duplicate QC metrics using samtools stats & coverage."""
    cache_key = {
        'min_mq': int(min_mq),
        'min_depth': int(min_depth),
        'max_depth': int(max_depth),
    }
    if skip_markdup:
        cache_key['skip_markdup'] = True
    if cache_path and os.path.isfile(cache_path) and os.path.isfile(bam_path):
        try:
            if os.path.getmtime(cache_path) >= os.path.getmtime(bam_path):
                with open(cache_path, 'r') as fh:
                    cached = json.load(fh)
                if cached.get('_cache_key') == cache_key:
                    return cached
        except Exception:
            pass

    stats_proc = sbp.run(
        ['samtools', 'stats', '-@', str(max(1, int(threads))), bam_path],
        capture_output=True, text=True, check=False,
    )
    sn = {}
    cov_pairs = []
    stats_ok = False
    if stats_proc.returncode == 0 and stats_proc.stdout:
        for line in stats_proc.stdout.splitlines():
            if line.startswith('SN\t'):
                parts = line.split('\t')
                if len(parts) >= 3:
                    key = parts[1].rstrip(':').strip()
                    try:
                        sn[key] = float(parts[2])
                    except ValueError:
                        pass
            elif line.startswith('COV\t'):
                parts = line.split('\t')
                if len(parts) >= 4:
                    try:
                        cov_pairs.append((int(parts[2]), int(parts[3])))
                    except ValueError:
                        pass
        stats_ok = bool(sn)
    else:
        sys.stderr.write(
            '{} Warning: samtools stats failed for {} (exit {}).\n'.format(
                timestamp(), label, stats_proc.returncode
            )
        )

    filtered_reads = int(sn.get('raw total sequences', 0) or 0)
    mapped_reads = int(sn.get('reads mapped', 0) or 0)
    prop_paired = int(sn.get('reads properly paired', 0) or 0)
    mq0_reads = int(sn.get('reads MQ0', 0) or 0)

    prefilter = {}
    if prefilter_stats_path and os.path.isfile(prefilter_stats_path):
        try:
            with open(prefilter_stats_path, 'r') as fh:
                prefilter = json.load(fh)
        except Exception:
            prefilter = {}

    if prefilter and int(prefilter.get('total_reads', 0) or 0) > 0:
        total_reads = int(prefilter['total_reads'])
        pre_mapped = int(prefilter.get('mapped_reads', 0) or 0)
        pre_prop = int(prefilter.get('properly_paired_reads', 0) or 0)
        mapped_rate = round(pre_mapped / float(total_reads), 4)
        prop_rate = round(pre_prop / float(total_reads), 4)
    elif stats_ok and filtered_reads > 0:
        total_reads = filtered_reads
        mapped_rate = round(mapped_reads / float(total_reads), 4)
        prop_rate = round(prop_paired / float(total_reads), 4)
    else:
        total_reads = filtered_reads
        mapped_rate = None
        prop_rate = None

    cov_proc = sbp.run(['samtools', 'coverage', bam_path], capture_output=True, text=True, check=False)
    cov_ok = cov_proc.returncode == 0
    if not cov_ok:
        sys.stderr.write(
            '{} Warning: samtools coverage failed for {} (exit {}).\n'.format(
                timestamp(), label, cov_proc.returncode
            )
        )
    total_ref_bp = 0
    covered_bases = 0
    n_contigs = 0
    w_depth = 0.0
    w_baseq = 0.0
    w_mapq = 0.0
    if cov_ok:
        for line in cov_proc.stdout.splitlines():
            if not line or line.startswith('#'):
                continue
            cols = line.split('\t')
            if len(cols) >= 9:
                try:
                    c_len = int(cols[2]) - int(cols[1]) + 1
                    c_cov = int(cols[4])
                    c_dp = float(cols[6])
                    c_bq = float(cols[7])
                    c_mq = float(cols[8])
                except ValueError:
                    continue
                if c_len > 0:
                    n_contigs += 1
                    total_ref_bp += c_len
                    covered_bases += c_cov
                    w_depth += c_dp * c_len
                    w_baseq += c_bq * c_cov
                    w_mapq += c_mq * c_cov

    cov_q = _weighted_quantiles_from_cov(cov_pairs)
    bases_ge_1x = sum(nb for d, nb in cov_pairs if d >= 1)
    bases_ge_min = sum(nb for d, nb in cov_pairs if d >= int(min_depth))
    bases_gt_max = sum(nb for d, nb in cov_pairs if d > int(max_depth))
    denom_bp = float(total_ref_bp if total_ref_bp > 0 else max(1, bases_ge_1x))

    metrics = {
        'label': label,
        'stats_ok': stats_ok,
        'coverage_ok': cov_ok,
        'total_reads': total_reads,
        'filtered_reads': filtered_reads,
        'mapped_reads': int(prefilter.get('mapped_reads', mapped_reads)) if prefilter else mapped_reads,
        'mapped_rate': mapped_rate,
        'properly_paired_reads': int(prefilter.get('properly_paired_reads', prop_paired)) if prefilter else prop_paired,
        'properly_paired_rate': prop_rate,
        'mean_read_len': round(float(sn.get('average length', 0.0) or 0.0), 2),
        'insert_size_mean': round(float(sn.get('insert size average', 0.0) or 0.0), 2),
        'insert_size_sd': round(float(sn.get('insert size standard deviation', 0.0) or 0.0), 2),
        'error_rate': round(float(sn.get('error rate', 0.0) or 0.0), 6),
        'mq0_reads': mq0_reads,
        'mq0_rate': round(mq0_reads / float(mapped_reads), 4) if mapped_reads > 0 else 0.0,
        'bases_mapped_cigar': int(sn.get('bases mapped (cigar)', 0) or 0),
        'total_ref_bp': int(total_ref_bp),
        'n_contigs': int(n_contigs),
        'covered_bases': int(covered_bases),
        'covered_pct': round(100.0 * covered_bases / denom_bp, 2),
        'mean_depth': round(w_depth / denom_bp, 2) if total_ref_bp > 0 else cov_q.get('depth_mean_covered', 0.0),
        'mean_baseq': round(w_baseq / float(covered_bases), 2) if covered_bases > 0 else 0.0,
        'mean_mapq': round(w_mapq / float(covered_bases), 2) if covered_bases > 0 else 0.0,
        'bases_covered_ge_1x': int(bases_ge_1x),
        'bases_covered_ge_min_depth': int(bases_ge_min),
        'pct_covered_ge_min_depth': round(100.0 * bases_ge_min / denom_bp, 2),
        'pct_covered_gt_max_depth': round(100.0 * bases_gt_max / denom_bp, 2),
        'min_mq_threshold': int(min_mq),
    }
    metrics.update(cov_q)
    metrics['_cache_key'] = cache_key
    if skip_markdup:
        metrics['markdup_skipped'] = True
    else:
        dup_info = parse_markdup_stats(markdup_stats_path)
        if dup_info:
            metrics.update(dup_info)

    if cache_path and stats_ok and cov_ok:
        try:
            os.makedirs(os.path.dirname(os.path.abspath(cache_path)), exist_ok=True)
            with open(cache_path, 'w') as fh:
                json.dump(metrics, fh, indent=2)
        except OSError:
            pass
    return metrics


def compute_window_qc(snp_df, win_df, window_kb, tool='qtlseq', include_indel=False):
    """Summarize variants-per-window density and index distribution across sliding_window.tsv."""
    if snp_df.empty or win_df.empty:
        return {}
    use_df = snp_df if include_indel else snp_df[snp_df['variant'] == 'snp']
    if use_df.empty:
        return {}

    window_bp = int(window_kb) * 1000
    half_win = window_bp / 2.0
    snp_by_chr = {c: np.sort(g['POSI'].to_numpy(dtype=np.int64)) for c, g in use_df.groupby('CHROM', sort=False)}
    counts_all = []

    for chr_name, chr_win in win_df.groupby('CHROM', sort=False):
        centers = chr_win['POSI'].to_numpy(dtype=np.float64)
        positions = snp_by_chr.get(chr_name)
        if positions is None or positions.size == 0:
            counts_all.append(np.zeros(centers.size, dtype=np.int64))
            continue
        if centers.size == 1 and int(positions[-1]) <= window_bp:
            counts_all.append(np.array([positions.size], dtype=np.int64))
            continue
        edges = np.rint(centers + half_win).astype(np.int64)
        starts = edges - window_bp
        left = np.searchsorted(positions, starts, side='right')
        left = np.where(starts <= 0, 0, left)
        right = np.searchsorted(positions, edges, side='right')
        counts_all.append(right - left)

    counts = np.concatenate(counts_all) if counts_all else np.array([], dtype=np.int64)
    n_win = int(counts.size)
    n_nonempty = int((counts > 0).sum()) if n_win > 0 else 0
    if n_win > 0:
        p10_v, med_v, p90_v = np.percentile(counts, [10, 50, 90])
        mean_v = float(counts.mean())
    else:
        p10_v = med_v = p90_v = mean_v = 0.0

    idx_col = 'delta_SNPindex' if tool == 'qtlseq' else 'SNPindex'
    vals = use_df[idx_col].to_numpy(dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    idx_stats = {}
    if vals.size > 0:
        ip5, imed, ip95 = np.percentile(vals, [5, 50, 95])
        idx_stats = {
            'index_column': idx_col,
            'index_mean': round(float(vals.mean()), 4),
            'index_median': round(float(imed), 4),
            'index_p5': round(float(ip5), 4),
            'index_p95': round(float(ip95), 4),
        }

    out = {
        'window_kb': int(window_kb),
        'n_windows': n_win,
        'n_nonempty_windows': n_nonempty,
        'pct_empty_windows': round(100.0 * (n_win - n_nonempty) / float(max(1, n_win)), 2),
        'mean_variants_per_window': round(mean_v, 2),
        'median_variants_per_window': round(float(med_v), 2),
        'p10_variants_per_window': round(float(p10_v), 2),
        'p90_variants_per_window': round(float(p90_v), 2),
    }
    out.update(idx_stats)
    return out


def _extract_fastp_min_len(trim_params):
    if not trim_params:
        return 50
    tokens = shlex.split(str(trim_params))
    for i, tok in enumerate(tokens):
        if tok in ('-l', '--length_required') and i + 1 < len(tokens):
            try:
                return int(tokens[i + 1])
            except ValueError:
                pass
    return 50


def _safe_int(val, default):
    if val is None or (isinstance(val, str) and val.strip().lower() == 'auto'):
        return default
    try:
        return int(val)
    except (TypeError, ValueError):
        return default


def diagnose_parameters(qc_metrics, params, tool='qtlseq', auto_meta=None):
    """Inspect collected QC metrics against CLI parameters and emit tuning suggestions."""
    warnings_out = []
    min_depth = _safe_int(params.get('min_depth'), 8)
    max_depth = _safe_int(params.get('max_depth'), 250)
    min_mq = _safe_int(params.get('min_mq'), 40)
    trim_enabled = bool(params.get('trim', False))
    fastp_min_len = _extract_fastp_min_len(params.get('trim_params'))
    auto_recs = (auto_meta or {}).get('auto_recommendations') or {}

    # 1. FASTQ checks
    for fq in qc_metrics.get('fastq', []):
        sid = fq.get('sample_id', fq.get('label', 'sample'))
        if fq.get('mode') == 'fastp':
            ret = float(fq.get('retention_rate', 1.0))
            mean_len = min(
                float(fq.get('before_read1_mean_len', 0.0) or 0.0),
                float(fq.get('before_read2_mean_len', 0.0) or 0.0),
            )
            sample_min_len = _extract_fastp_min_len(fq.get('trim_params') or params.get('trim_params'))
            if ret < 0.50:
                non_len_loss = (
                    'non-length quality loss' in str(fq.get('trim_reason') or '')
                    or (fq.get('too_short_rate') is not None and float(fq['too_short_rate']) < 0.30)
                )
                if non_len_loss or sample_min_len <= 25:
                    warnings_out.append({
                        'severity': 'warning',
                        'stage': 'fastq',
                        'sample': sid,
                        'parameter': '--trim-params',
                        'message': (
                            'fastp kept only {:.1f}% of reads at -l {} bp '
                            '(mean raw len {:.1f} bp); severe read-quality decay is present.'.format(
                                ret * 100.0, sample_min_len, mean_len
                            )
                        ),
                        'suggested_value': None,
                    })
                else:
                    sug_l = (
                        max(25, min(sample_min_len - 5, int(mean_len * 0.5)))
                        if mean_len > 0 else max(25, sample_min_len - 10)
                    )
                    warnings_out.append({
                        'severity': 'warning',
                        'stage': 'fastq',
                        'sample': sid,
                        'parameter': '--trim-params',
                        'message': (
                            'fastp kept only {:.1f}% of reads (mean len {:.1f} bp vs -l {}); '
                            'lower "-l" if short reads are being dropped.'.format(
                                ret * 100.0, mean_len, sample_min_len
                            )
                        ),
                        'suggested_value': '-q 20 -l {}'.format(sug_l) if sug_l != sample_min_len else None,
                    })
            elif ret < 0.65:
                after_q30 = float(fq.get('after_q30_rate', 0.0) or 0.0) * 100.0
                warnings_out.append({
                    'severity': 'info',
                    'stage': 'fastq',
                    'sample': sid,
                    'parameter': '--trim-params',
                    'message': (
                        'fastp retained {:.1f}% of reads at -l {} bp '
                        '(moderate trimming loss; post-trim Q30={:.1f}%).'.format(
                            ret * 100.0, sample_min_len, after_q30
                        )
                    ),
                    'suggested_value': None,
                })
            elif 0 < mean_len <= sample_min_len + 10:
                warnings_out.append({
                    'severity': 'info',
                    'stage': 'fastq',
                    'sample': sid,
                    'parameter': '--trim-params',
                    'message': 'Raw read length ({:.1f} bp) is close to fastp -l {} threshold.'.format(
                        mean_len, sample_min_len
                    ),
                    'suggested_value': None,
                })
        elif fq.get('mode') == 'sampled':
            q30 = float(fq.get('q30_rate', 1.0))
            if not trim_enabled and q30 < 0.75:
                warnings_out.append({
                    'severity': 'warning',
                    'stage': 'fastq',
                    'sample': sid,
                    'parameter': '-T / --trim',
                    'message': 'Sampled Q30 rate is {:.1f}% without trimming; consider enabling "-T".'.format(q30 * 100.0),
                    'suggested_value': '-T',
                })

    # 2. BAM checks
    bam_dict = qc_metrics.get('bam', {})
    sample_medians = []
    sample_p95s = []
    sample_p99s = []
    for label, bm in bam_dict.items():
        stats_ok = bm.get('stats_ok', True)
        raw_mapped = bm.get('mapped_rate')
        raw_prop = bm.get('properly_paired_rate')
        dup_rate = bm.get('duplicate_rate')
        mean_mapq = bm.get('mean_mapq')
        mq0_rate = float(bm.get('mq0_rate', 0.0))

        if stats_ok is False or raw_mapped is None or raw_prop is None:
            warnings_out.append({
                'severity': 'warning',
                'stage': 'bam',
                'sample': label,
                'parameter': 'samtools',
                'message': 'BAM alignment stats could not be collected (samtools stats failed or returned empty output).',
                'suggested_value': None,
            })
        else:
            mapped_rate = float(raw_mapped)
            prop_rate = float(raw_prop)
            if mapped_rate < 0.70 or prop_rate < 0.60:
                warnings_out.append({
                    'severity': 'warning',
                    'stage': 'bam',
                    'sample': label,
                    'parameter': '-r / --ref',
                    'message': (
                        'Low alignment quality (mapped={:.1f}%, properly_paired={:.1f}%); '
                        'verify reference genome or read quality.'.format(mapped_rate * 100.0, prop_rate * 100.0)
                    ),
                    'suggested_value': None,
                })
        if dup_rate is not None and float(dup_rate) > 0.30:
            dup_pct = float(dup_rate) * 100.0
            if float(dup_rate) > 0.70:
                warnings_out.append({
                    'severity': 'warning',
                    'stage': 'bam',
                    'sample': label,
                    'parameter': '--no-markdup',
                    'message': (
                        'High PCR duplicate rate ({:.1f}%) removed by markdup; '
                        'if using amplicon / dpMIG-seq / RAD-seq reads, rerun with --no-markdup.'.format(dup_pct)
                    ),
                    'suggested_value': '--no-markdup',
                })
            else:
                warnings_out.append({
                    'severity': 'warning',
                    'stage': 'bam',
                    'sample': label,
                    'parameter': 'library',
                    'message': 'High PCR duplicate rate ({:.1f}%) removed by markdup.'.format(dup_pct),
                    'suggested_value': None,
                })
        if (mean_mapq is not None and float(mean_mapq) < min_mq - 5) or mq0_rate > 0.20:
            warnings_out.append({
                'severity': 'warning',
                'stage': 'bam',
                'sample': label,
                'parameter': '-q / --min-MQ',
                'message': (
                    'Mean MAPQ is {:.1f} (MQ0={:.1f}%) against -q {}; '
                    'repetitive reference or high multi-mapping may lower variant density.'.format(
                        float(mean_mapq or 0.0), mq0_rate * 100.0, min_mq
                    )
                ),
                'suggested_value': str(max(20, min_mq - 10)),
            })
        if bm.get('depth_median_covered') is not None:
            sample_medians.append(float(bm['depth_median_covered']))
        if bm.get('depth_p95') is not None:
            sample_p95s.append(float(bm['depth_p95']))
        if bm.get('depth_p99') is not None:
            sample_p99s.append(float(bm['depth_p99']))

    # 3. Variant depth & filter checks
    fstats = qc_metrics.get('filter_summary', {})
    vqc = (qc_metrics.get('variant') or {})
    depth_qc = vqc.get('depths', {}) if isinstance(vqc, dict) else {}
    for sname, dinfo in depth_qc.items():
        if dinfo.get('median') is not None:
            sample_medians.append(float(dinfo['median']))
        if dinfo.get('p95') is not None:
            sample_p95s.append(float(dinfo['p95']))
        if dinfo.get('p99') is not None:
            sample_p99s.append(float(dinfo['p99']))

    total_rec = int(fstats.get('total_vcf_records', 0) or 0)
    discards = fstats.get('discard_reasons', {}) if isinstance(fstats, dict) else {}
    depth_disc = int(discards.get('depth', 0) or 0)
    depth_disc_frac = depth_disc / float(total_rec) if total_rec > 0 else 0.0

    rec_range = None
    if sample_medians:
        min_med = min(sample_medians)
        max_med = max(sample_medians)
        max_p95 = max(sample_p95s) if sample_p95s else max_med
        max_p99 = max(sample_p99s) if sample_p99s else max_p95
        rec_min = auto_recs.get('rec_min_depth')
        if rec_min is None:
            rec_min = max(3, min(8, int(math.floor(min_med * 0.5 + 0.5))))
        rec_max = auto_recs.get('rec_max_depth')
        if rec_max is None:
            rec_max = max(50, int(math.floor(max(max_med * 3.0, max_p99 * 1.5) + 0.5)))
        rec_range = [int(rec_min), int(rec_max)]
        if min_med < min_depth * 1.5 or depth_disc_frac > 0.30:
            sug_d = str(int(rec_min)) if int(rec_min) != int(min_depth) else None
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'all',
                'parameter': '-d / --min-depth',
                'message': (
                    'Lowest sample median depth is {:.1f}x and {:.1f}% of VCF sites failed -d/-D ({}..{}).'.format(
                        min_med, depth_disc_frac * 100.0, min_depth, max_depth
                    )
                ),
                'suggested_value': sug_d,
            })
        elif min_med >= 8.0 and min_depth < 3:
            sug_d = str(int(rec_min)) if int(rec_min) != int(min_depth) else None
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'all',
                'parameter': '-d / --min-depth',
                'message': (
                    'Minimum depth -d {} is very low for sample median depth {:.1f}x; '
                    'low-depth noise may inflate SNP-index variance.'.format(min_depth, min_med)
                ),
                'suggested_value': sug_d,
            })
        if max_p95 > max_depth:
            cand_max = max(max_depth, int(rec_max))
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'all',
                'parameter': '-D / --max-depth',
                'message': '95th-percentile sample depth ({:.1f}x) exceeds -D {}.'.format(max_p95, max_depth),
                'suggested_value': str(cand_max) if cand_max != max_depth else None,
            })
        elif max_med > 0 and max_depth > max(120, int(rec_max) * 3):
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'all',
                'parameter': '-D / --max-depth',
                'message': (
                    'Maximum depth -D {} is much higher than observed depth (max median {:.1f}x, recommended {}x) '
                    'and may retain collapsed repeat alignments.'.format(max_depth, max_med, int(rec_max))
                ),
                'suggested_value': str(int(rec_max)) if int(rec_max) != max_depth else None,
            })

    if total_rec > 0:
        het_frac = int(discards.get('not_homozygous', 0) or 0) / float(total_rec)
        sb_frac = int(discards.get('strand_bias', 0) or 0) / float(total_rec)
        if het_frac > 0.50:
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'parent',
                'parameter': 'parental input',
                'message': '{:.1f}% of sites were discarded because the parent genotype was not homozygous (0/0 or 1/1).'.format(
                    het_frac * 100.0
                ),
                'suggested_value': None,
            })
        if sb_frac > 0.25:
            warnings_out.append({
                'severity': 'warning',
                'stage': 'variant',
                'sample': 'parent',
                'parameter': '-S / --strand-bias',
                'message': '{:.1f}% of sites were discarded by strand bias (-S); relax -S or set "-S 0" if single-end/amplicon.'.format(
                    sb_frac * 100.0
                ),
                'suggested_value': '0',
            })

    # 4. Window density & contig checks
    wqc = qc_metrics.get('window') or {}
    win_kb = _safe_int(params.get('window'), 2000)
    step_kb = _safe_int(params.get('step'), 100)
    if step_kb > win_kb:
        warnings_out.append({
            'severity': 'warning',
            'stage': 'window',
            'sample': tool,
            'parameter': '-s / --step',
            'message': 'Step size -s {} kb exceeds window size -w {} kb, leaving gaps between sliding windows.'.format(
                step_kb, win_kb
            ),
            'suggested_value': str(max(1, win_kb // 20)),
        })

    ref_scale_bp = (
        auto_recs.get('contig_n50_bp')
        or qc_metrics.get('contig_n50_bp')
        or auto_recs.get('median_chr_bp')
        or qc_metrics.get('median_chr_bp')
    )
    if ref_scale_bp:
        ref_scale_kb = float(ref_scale_bp) / 1000.0
        if ref_scale_kb >= 20.0 and win_kb > ref_scale_kb * 0.5:
            cand_w = auto_recs.get('rec_window_kb') or max(1, int(round(ref_scale_kb * 0.25)))
            warnings_out.append({
                'severity': 'warning',
                'stage': 'window',
                'sample': tool,
                'parameter': '-w / --window',
                'message': (
                    'Window size -w {} kb exceeds 50% of contig N50 ({:.1f} kb) '
                    'and may over-smooth peaks.'.format(win_kb, ref_scale_kb)
                ),
                'suggested_value': str(int(cand_w)) if int(cand_w) < win_kb else None,
            })

    if wqc:
        med_w = float(wqc.get('median_variants_per_window', 0.0) or 0.0)
        pct_empty = float(wqc.get('pct_empty_windows', 0.0) or 0.0)
        low_depth_root = bool(sample_medians and min(sample_medians) < 4.0)
        rec_win = auto_recs.get('rec_window_kb')
        if pct_empty > 30.0 and low_depth_root:
            warnings_out.append({
                'severity': 'warning',
                'stage': 'window',
                'sample': tool,
                'parameter': '-w / --window',
                'message': (
                    'Sparse sliding windows (median {:.1f} variants/window, {:.1f}% empty at -w {} kb), '
                    'likely driven by low sequencing depth ({:.1f}x) rather than window size.'.format(
                        med_w, pct_empty, win_kb, min(sample_medians)
                    )
                ),
                'suggested_value': None,
            })
        elif pct_empty > 30.0 or med_w < 3.0 or (med_w < 5.0 and (rec_win is None or win_kb < int(rec_win))):
            cand_w = int(rec_win) if (rec_win and int(rec_win) > win_kb) else (win_kb * 2)
            if ref_scale_bp and cand_w > int(float(ref_scale_bp) / 1000.0):
                sug_sparse_w = None
            else:
                sug_sparse_w = str(cand_w) if cand_w != win_kb else None
            warnings_out.append({
                'severity': 'warning',
                'stage': 'window',
                'sample': tool,
                'parameter': '-w / --window',
                'message': (
                    'Sparse sliding windows (median {:.1f} variants/window, {:.1f}% empty at -w {} kb); '
                    'consider increasing "-w".'.format(med_w, pct_empty, win_kb)
                ),
                'suggested_value': sug_sparse_w,
            })
        elif med_w > 500.0:
            cand_w = auto_recs.get('rec_window_kb') or max(200, win_kb // 2)
            warnings_out.append({
                'severity': 'info',
                'stage': 'window',
                'sample': tool,
                'parameter': '-w / --window',
                'message': 'High variant density (median {:.1f} variants/window); "-w" can be narrowed for sharper peaks.'.format(
                    med_w
                ),
                'suggested_value': str(int(cand_w)) if int(cand_w) < win_kb else None,
            })

        kept_vars = int(fstats.get('kept_variants', 0) or 0) if isinstance(fstats, dict) else 0
        if min_depth <= 4 and (med_w >= 20.0 or kept_vars >= 5000):
            warnings_out.append({
                'severity': 'info',
                'stage': 'variant',
                'sample': tool,
                'parameter': '-d / --min-depth',
                'message': (
                    'Low minimum depth (-d {}) preserves low-coverage candidate variants, but abundant '
                    'low-depth sites raise sliding-window p95 thresholds and can mask broad QTL peaks; '
                    'inspect -d 6..8 (e.g. via qtlplot -d 8 or the Tune panel in report.html) to check '
                    'peak sensitivity.'.format(min_depth)
                ),
                'suggested_value': None,
            })

    n_contigs = qc_metrics.get('n_contigs') or max((int(bm.get('n_contigs', 0) or 0) for bm in bam_dict.values()), default=0)
    assembly_level = auto_recs.get('assembly_level')
    if assembly_level == 'scaffold-level' or (not assembly_level and n_contigs >= 100):
        warnings_out.append({
            'severity': 'warning',
            'stage': 'window',
            'sample': tool,
            'parameter': '--window',
            'message': (
                'Fragmented scaffold-level assembly ({} contigs): multiple testing across short scaffolds '
                'can produce false-positive candidate intervals in the absence of linkage; '
                'inspect N_P99_SNPS and N_HIGH_MOD closely.'.format(n_contigs)
            ),
            'suggested_value': None,
        })
    rec_mcl = auto_recs.get('rec_min_contig_len')
    mcl_val = params.get('min_contig_len')
    if mcl_val == 0 and rec_mcl and int(rec_mcl) > 0 and n_contigs > 20:
        warnings_out.append({
            'severity': 'warning',
            'stage': 'plot',
            'sample': tool,
            'parameter': '--min-contig-len',
            'message': (
                'Plotting with --min-contig-len 0 across {} contigs includes small scaffolds individually; '
                'consider {} bp (or default "auto").'.format(n_contigs, int(rec_mcl))
            ),
            'suggested_value': str(int(rec_mcl)),
        })

    return {
        'warnings': warnings_out,
        'recommended_depth_range': rec_range,
    }


def write_qc_outputs(out_dir, qc_data):
    """Write qc_metrics.json and flat qc_summary.tsv to out_dir, and log warnings."""
    os.makedirs(out_dir, exist_ok=True)
    json_path = os.path.join(out_dir, 'qc_metrics.json')
    with open(json_path, 'w') as fh:
        json.dump(qc_data, fh, indent=2)

    rows = []
    for fq in qc_data.get('fastq', []):
        sid = fq.get('sample_id', fq.get('label', 'sample'))
        mode = fq.get('mode', 'unknown')
        if mode == 'fastp':
            rows.append(('fastq', sid, 'before_reads', fq.get('before_reads'), 'raw fastp total reads'))
            rows.append(('fastq', sid, 'after_reads', fq.get('after_reads'), 'trimmed fastp total reads'))
            rows.append(('fastq', sid, 'retention_rate', fq.get('retention_rate'), 'after / before reads'))
            rows.append(('fastq', sid, 'before_read1_mean_len', fq.get('before_read1_mean_len'), 'bp'))
            rows.append(('fastq', sid, 'after_q30_rate', fq.get('after_q30_rate'), 'Q30 fraction after trimming'))
            if fq.get('trim_params'):
                rows.append(('fastq', sid, 'trim_params', fq.get('trim_params'), fq.get('trim_reason', '')))
            if fq.get('est_trimmed_coverage') is not None:
                rows.append(('fastq', sid, 'est_trimmed_coverage', fq.get('est_trimmed_coverage'), 'trimmed bases / ref bp'))
        else:
            rows.append(('fastq', sid, 'r1_mean_len', fq.get('r1_mean_len'), 'sampled bp'))
            rows.append(('fastq', sid, 'q30_rate', fq.get('q30_rate'), 'sampled Q30 fraction'))
            rows.append(('fastq', sid, 'gc_content', fq.get('gc_content'), 'sampled GC fraction'))

    for label, bm in (qc_data.get('bam') or {}).items():
        if bm.get('markdup_skipped'):
            rows.append(('bam', label, 'markdup', 'skipped', '--no-markdup'))
        for metric in (
            'total_reads', 'mapped_rate', 'properly_paired_rate', 'duplicate_rate',
            'insert_size_mean', 'mq0_rate', 'mean_mapq', 'mean_depth',
            'depth_median_covered', 'depth_p95', 'covered_pct', 'pct_covered_ge_min_depth',
        ):
            if metric in bm:
                rows.append(('bam', label, metric, bm[metric], ''))

    vqc = qc_data.get('variant') or {}
    mq_stats = vqc.get('mq') or {}
    if mq_stats:
        rows.append(('variant', 'vcf', 'info_mq_median', mq_stats.get('median'), 'pre-depth biallelic INFO/MQ'))
        rows.append(('variant', 'vcf', 'info_mq_p5', mq_stats.get('p5'), '5th percentile INFO/MQ'))
    for sname, dinfo in (vqc.get('depths') or {}).items():
        if dinfo:
            rows.append(('variant', sname, 'ad_depth_median', dinfo.get('median'), 'pre-depth biallelic AD sum'))
            rows.append(('variant', sname, 'ad_depth_p95', dinfo.get('p95'), '95th percentile AD sum'))

    wqc = qc_data.get('window') or {}
    for metric in ('n_windows', 'pct_empty_windows', 'mean_variants_per_window', 'median_variants_per_window'):
        if metric in wqc:
            rows.append(('window', 'all', metric, wqc[metric], ''))

    diag = qc_data.get('diagnostics') or {}
    if diag.get('recommended_depth_range'):
        lo, hi = diag['recommended_depth_range']
        rows.append(('diagnostic', 'all', 'recommended_depth_range', '{}-{}'.format(lo, hi), 'suggested -d..-D'))
    reasons = qc_data.get('auto_parameter_reasons') or {}
    for key, val in (qc_data.get('resolved_parameters') or {}).items():
        rows.append(('parameter', 'resolved', key, val, reasons.get(key, '')))
    for item in diag.get('warnings', []):
        rows.append((
            'diagnostic',
            item.get('sample', 'all'),
            item.get('parameter', ''),
            item.get('severity', 'warning'),
            item.get('message', ''),
        ))

    tsv_path = os.path.join(out_dir, 'qc_summary.tsv')
    with open(tsv_path, 'w') as fh:
        fh.write('STAGE\tSAMPLE\tMETRIC\tVALUE\tNOTE\n')
        for stage, sample, metric, val, note in rows:
            val_str = '' if val is None else str(val)
            fh.write('{}\t{}\t{}\t{}\t{}\n'.format(stage, sample, metric, val_str, note))

    for item in diag.get('warnings', []):
        if item.get('severity') == 'warning':
            print(
                '{} QC Notice [{} -> {}]: {}'.format(
                    timestamp(), item.get('sample', 'all'), item.get('parameter', ''), item.get('message', '')
                ),
                flush=True,
            )
