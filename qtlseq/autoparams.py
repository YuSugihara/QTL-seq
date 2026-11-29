"""Automatic QC-driven parameter resolution and reproducibility helpers for QTL-seq."""

import json
import math
import os
import shlex
import subprocess
import sys
import tempfile

import numpy as np

from qtlseq.index import (
    MAX_QC_SAMPLES,
    VariantFilter,
    _append_qc_cap,
    _open_vcf,
    _parse_ad_sum,
    _parse_format_positions,
    _summarize_vals,
)
from qtlseq.preprocess import DEFAULT_FASTP_PARAMS
from qtlseq.qc import _sample_single_fastq

CLASSIC_DEFAULTS = {
    'min_depth': 8,
    'max_depth': 250,
    'window': 2000,
    'step': 100,
    'min_contig_len': 0,
}

WINDOW_GRID_KB = (
    1, 2, 5, 10, 20, 50, 100, 200, 250, 500, 1000, 2000, 3000, 4000, 5000, 10000, 15000, 20000, 50000
)
STEP_GRID_KB = (1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000)
CONTIG_LEN_GRID_BP = (
    10_000, 50_000, 100_000, 250_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000, 50_000_000
)
FASTP_MIN_LEN_LADDER = (100, 75, 65, 50, 35)
FASTP_ADAPTER_ONLY_PARAMS = '-Q -L'


def is_auto(val):
    """Return True when a parameter value requests automatic resolution."""
    return val is None or (isinstance(val, str) and val.strip().lower() == 'auto')


def _round_half_up(val):
    return int(math.floor(float(val) + 0.5))


def _snap_log_grid(val, grid, lo=None, hi=None):
    """Snap positive numeric value to the nearest grid point in log space within [lo, hi]."""
    in_range = [
        g for g in grid
        if (lo is None or g >= lo) and (hi is None or g <= hi)
    ]
    cands = in_range if in_range else list(grid)
    target = max(1e-6, float(val))
    return min(cands, key=lambda g: (abs(math.log(float(g)) - math.log(target)), g))


def _format_fastp_params(min_len):
    return '-q 20 -l {} --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 15'.format(int(min_len))


def _probe_fastp_retention(r1, r2, min_len, adapter=None, max_reads=20000):
    """Run a fast QC-only fastp probe on a read subset to measure retention and drop causes."""
    if not (r1 and r2 and os.path.isfile(r1) and os.path.isfile(r2)):
        return None
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            json_path = os.path.join(tmpdir, 'probe.json')
            html_path = os.path.join(tmpdir, 'probe.html')
            cmd = [
                'fastp',
                '-w', '2',
                '-i', r1,
                '-I', r2,
                '-j', json_path,
                '-h', html_path,
                '--reads_to_process', str(int(max_reads)),
            ]
            if adapter:
                cmd.extend(['--adapter_fasta', adapter])
            else:
                cmd.append('--detect_adapter_for_pe')
            cmd.extend(shlex.split(_format_fastp_params(min_len)))
            res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=30)
            if res.returncode != 0 or not os.path.isfile(json_path):
                return {'error': 'failed'}
            with open(json_path, 'r') as fh:
                data = json.load(fh)
            summary = data.get('summary') or {}
            before_reads = int((summary.get('before_filtering') or {}).get('total_reads', 0) or 0)
            if before_reads <= 0:
                return {'error': 'failed'}
            after_reads = int((summary.get('after_filtering') or {}).get('total_reads', 0) or 0)
            fr = data.get('filtering_result') or {}
            too_short = int(fr.get('too_short_reads', 0) or 0)
            low_qual = int(fr.get('low_quality_reads', 0) or 0)
            return {
                'retention': after_reads / float(before_reads),
                'too_short_frac': too_short / float(before_reads),
                'low_qual_frac': low_qual / float(before_reads),
                'before_reads': before_reads,
            }
    except subprocess.TimeoutExpired:
        return {'error': 'timeout'}
    except Exception:
        return {'error': 'failed'}


def resolve_fastp_params(r1, r2, requested_trim_params, no_auto_params=False, adapter=None):
    """Resolve fastp CLI parameter string via strict-first subset probing."""
    if requested_trim_params is not None:
        return str(requested_trim_params), 'user-specified'
    if no_auto_params:
        return DEFAULT_FASTP_PARAMS, 'classic default (--no-auto-params)'

    lens = []
    for path in (r1, r2):
        if path and os.path.isfile(path):
            try:
                stats = _sample_single_fastq(path, max_reads=2000)
                if stats.get('mean_len', 0.0) > 0:
                    lens.append(float(stats['mean_len']))
            except Exception:
                pass

    if not lens:
        return DEFAULT_FASTP_PARAMS, 'auto fallback (could not sample raw read length)'

    mean_len = min(lens)
    l_start = max(25, min(120, int(5 * _round_half_up((mean_len * 0.65) / 5.0))))
    probe0 = _probe_fastp_retention(r1, r2, l_start, adapter=adapter)
    if probe0 is None or 'error' in probe0:
        err_kind = probe0.get('error') if isinstance(probe0, dict) else 'unavailable'
        if err_kind == 'timeout':
            sys.stderr.write(
                'Warning: fastp retention probe timed out after 30s on "{}"; using length-derived -l {}.\n'.format(
                    os.path.basename(r1), l_start
                )
            )
            return _format_fastp_params(l_start), (
                'auto fallback (fastp probe timed out; raw mean length {:.1f} bp -> -l {})'.format(mean_len, l_start)
            )
        if err_kind == 'failed':
            sys.stderr.write(
                'Warning: fastp retention probe failed on "{}"; using length-derived -l {}.\n'.format(
                    os.path.basename(r1), l_start
                )
            )
            return _format_fastp_params(l_start), (
                'auto fallback (fastp probe failed; raw mean length {:.1f} bp -> -l {})'.format(mean_len, l_start)
            )
        return _format_fastp_params(l_start), 'auto from raw read mean length {:.1f} bp -> -l {}'.format(mean_len, l_start)

    target_retention = 0.50
    too_short_trigger = 0.30
    if probe0['retention'] >= target_retention:
        return _format_fastp_params(l_start), (
            'auto fastp probe ({} reads, mean {:.1f} bp): -l {} retained {:.1f}%'.format(
                probe0['before_reads'], mean_len, l_start, probe0['retention'] * 100.0
            )
        )
    if probe0['too_short_frac'] < too_short_trigger:
        return _format_fastp_params(l_start), (
            'auto fastp probe ({} reads, mean {:.1f} bp): -l {} retained {:.1f}% (non-length quality loss; kept strict)'.format(
                probe0['before_reads'], mean_len, l_start, probe0['retention'] * 100.0
            )
        )

    best_l = l_start
    best_p = probe0
    for cand_l in [c for c in FASTP_MIN_LEN_LADDER if c < l_start]:
        p = _probe_fastp_retention(r1, r2, cand_l, adapter=adapter)
        if p is None or 'error' in p:
            continue
        if p['retention'] > best_p['retention']:
            best_l = cand_l
            best_p = p
        if p['retention'] >= target_retention:
            best_l = cand_l
            best_p = p
            break

    if best_l != l_start and best_p['retention'] >= target_retention:
        return _format_fastp_params(best_l), (
            'auto fastp probe ({} reads, mean {:.1f} bp): -l {} retained {:.1f}% ({:.1f}% too_short) -> relaxed to -l {} ({:.1f}% retained)'.format(
                probe0['before_reads'],
                mean_len,
                l_start,
                probe0['retention'] * 100.0,
                probe0['too_short_frac'] * 100.0,
                best_l,
                best_p['retention'] * 100.0,
            )
        )
    return FASTP_ADAPTER_ONLY_PARAMS, (
        'auto fastp probe ({} reads, mean {:.1f} bp): quality trimming retained only {:.1f}% at -l {} ({:.1f}% too_short at -l {}) -> switched to adapter-only trimming ("-Q -L") to preserve aligner-safe read length'.format(
            probe0['before_reads'],
            mean_len,
            best_p['retention'] * 100.0,
            best_l,
            probe0['too_short_frac'] * 100.0,
            l_start,
        )
    )


def resolve_mpileup_max_depth(requested_max_depth, bam_qc_dict, no_auto_params=False):
    """Resolve upper depth cap for bcftools mpileup (-d) from BAM coverage quantiles."""
    if not is_auto(requested_max_depth):
        return int(requested_max_depth)
    if no_auto_params:
        return CLASSIC_DEFAULTS['max_depth']

    medians = []
    p99s = []
    for bm in (bam_qc_dict or {}).values():
        if bm.get('depth_median_covered') is not None:
            medians.append(float(bm['depth_median_covered']))
        if bm.get('depth_p99') is not None:
            p99s.append(float(bm['depth_p99']))

    if not medians and not p99s:
        return CLASSIC_DEFAULTS['max_depth']

    max_med = max(medians) if medians else 0.0
    max_p99 = max(p99s) if p99s else 0.0
    return max(250, _round_half_up(max(max_med * 3.0, max_p99 * 1.5)))


def scan_vcf_depth_stats(vcf_path, has_parent2=False, max_samples=MAX_QC_SAMPLES):
    """Quick single-pass scan of biallelic VCF AD sums for auto-depth resolution."""
    min_cols = 13 if has_parent2 else 12
    vf = VariantFilter(1, 10**9, 0.0, 0, has_parent2=has_parent2)
    gt_pos = ad_pos = None
    last_fmt = None

    snp_p1, snp_p2, snp_b1, snp_b2 = [], [], [], []
    info_p1, info_p2, info_b1, info_b2 = [], [], [], []
    all_p1, all_p2, all_b1, all_b2 = [], [], [], []
    seen_snp = 0
    seen_info = 0
    seen_all = 0

    try:
        with _open_vcf(vcf_path) as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < min_cols or ',' in cols[4]:
                    continue
                if cols[8] != last_fmt or gt_pos is None:
                    try:
                        gt_pos, ad_pos, _, _ = _parse_format_positions(cols[8])
                    except ValueError:
                        continue
                    last_fmt = cols[8]

                p1_fields = cols[9].split(':')
                if has_parent2:
                    p2_fields = cols[10].split(':')
                    b1_fields = cols[11].split(':')
                    b2_fields = cols[12].split(':')
                else:
                    p2_fields = None
                    b1_fields = cols[10].split(':')
                    b2_fields = cols[11].split(':')

                if len(p1_fields) <= max(gt_pos, ad_pos):
                    continue
                if has_parent2 and len(p2_fields) <= max(gt_pos, ad_pos):
                    continue
                if len(b1_fields) <= ad_pos or len(b2_fields) <= ad_pos:
                    continue

                p1_dp = _parse_ad_sum(p1_fields[ad_pos])
                b1_dp = _parse_ad_sum(b1_fields[ad_pos])
                b2_dp = _parse_ad_sum(b2_fields[ad_pos])
                p2_dp = _parse_ad_sum(p2_fields[ad_pos]) if has_parent2 else None
                if p1_dp is not None and b1_dp is not None and b2_dp is not None and (not has_parent2 or p2_dp is not None):
                    seen_all += 1
                    _append_qc_cap(all_p1, p1_dp, seen_all)
                    _append_qc_cap(all_b1, b1_dp, seen_all)
                    _append_qc_cap(all_b2, b2_dp, seen_all)
                    if has_parent2:
                        _append_qc_cap(all_p2, p2_dp, seen_all)

                rec = vf.filter_genotypes(
                    p1_fields[gt_pos],
                    b1_fields[ad_pos],
                    b2_fields[ad_pos],
                    parent2_gt=p2_fields[gt_pos] if has_parent2 else None,
                )
                if rec['type'] == 'keep' and p1_dp is not None and (not has_parent2 or p2_dp is not None):
                    seen_info += 1
                    b1_kdp = rec['bulk1_ref_AD'] + rec['bulk1_alt_AD']
                    b2_kdp = rec['bulk2_ref_AD'] + rec['bulk2_alt_AD']
                    _append_qc_cap(info_p1, p1_dp, seen_info)
                    _append_qc_cap(info_b1, b1_kdp, seen_info)
                    _append_qc_cap(info_b2, b2_kdp, seen_info)
                    if has_parent2:
                        _append_qc_cap(info_p2, p2_dp, seen_info)
                    if len(cols[3]) == 1 and len(cols[4]) == 1:
                        seen_snp += 1
                        _append_qc_cap(snp_p1, p1_dp, seen_snp)
                        _append_qc_cap(snp_b1, b1_kdp, seen_snp)
                        _append_qc_cap(snp_b2, b2_kdp, seen_snp)
                        if has_parent2:
                            _append_qc_cap(snp_p2, p2_dp, seen_snp)
    except OSError:
        return {}

    if seen_snp >= 20:
        p1_vals, p2_vals, b1_vals, b2_vals = snp_p1, snp_p2, snp_b1, snp_b2
    elif seen_info >= 20:
        p1_vals, p2_vals, b1_vals, b2_vals = info_p1, info_p2, info_b1, info_b2
    else:
        p1_vals, p2_vals, b1_vals, b2_vals = all_p1, all_p2, all_b1, all_b2
    out = {
        'parent': _summarize_vals(p1_vals),
        'bulk1': _summarize_vals(b1_vals),
        'bulk2': _summarize_vals(b2_vals),
    }
    if has_parent2 and p2_vals:
        out['parent2'] = _summarize_vals(p2_vals)
    return {k: v for k, v in out.items() if v}


def resolve_depth_bounds(requested_min, requested_max, depth_stats, no_auto_params=False):
    """Resolve (-d/--min-depth, -D/--max-depth) from VCF AD distributions."""
    medians = []
    p95s = []
    p99s = []
    for dinfo in (depth_stats or {}).values():
        if isinstance(dinfo, dict) and dinfo.get('median') is not None:
            medians.append(float(dinfo['median']))
            if dinfo.get('p95') is not None:
                p95s.append(float(dinfo['p95']))
            if dinfo.get('p99') is not None:
                p99s.append(float(dinfo['p99']))

    if medians:
        min_med = min(medians)
        max_med = max(medians)
        max_p99 = max(p99s) if p99s else (max(p95s) if p95s else max_med)
        # Floor at 5: D <= 4 yields p99=1.0 for F2/Fn/RIL and inflates sliding-window thresholds.
        rec_min = max(5, min(8, _round_half_up(min_med * 0.5)))
        rec_max = max(50, _round_half_up(max(max_med * 3.0, max_p99 * 1.5)))
    else:
        min_med = max_med = max_p99 = None
        rec_min = CLASSIC_DEFAULTS['min_depth']
        rec_max = CLASSIC_DEFAULTS['max_depth']

    min_is_auto = is_auto(requested_min)
    max_is_auto = is_auto(requested_max)

    if not min_is_auto:
        res_min = int(requested_min)
        reason_min = 'user-specified'
    elif no_auto_params:
        res_min = CLASSIC_DEFAULTS['min_depth']
        reason_min = 'classic default (--no-auto-params)'
    else:
        res_min = rec_min
        if min_med is not None:
            reason_min = 'auto from lowest sample VCF median depth {:.1f}x'.format(min_med)
        else:
            reason_min = 'auto fallback (no VCF depth stats)'

    if not max_is_auto:
        res_max = int(requested_max)
        reason_max = 'user-specified'
    elif no_auto_params:
        res_max = CLASSIC_DEFAULTS['max_depth']
        reason_max = 'classic default (--no-auto-params)'
    else:
        res_max = rec_max
        if max_med is not None:
            reason_max = 'auto from max sample VCF median {:.1f}x / p99 {:.1f}x'.format(max_med, max_p99)
        else:
            reason_max = 'auto fallback (no VCF depth stats)'

    if min_is_auto and not max_is_auto and res_min > res_max:
        res_min = res_max
        reason_min += ' (clamped <= -D {})'.format(res_max)
    if max_is_auto and not min_is_auto and res_max < res_min:
        res_max = res_min
        reason_max += ' (clamped >= -d {})'.format(res_min)

    rec_meta = {
        'rec_min_depth': rec_min,
        'rec_max_depth': rec_max,
        'min_median_depth': round(min_med, 2) if min_med is not None else None,
        'max_median_depth': round(max_med, 2) if max_med is not None else None,
        'max_p99_depth': round(max_p99, 2) if max_p99 is not None else None,
    }
    return res_min, reason_min, res_max, reason_max, rec_meta


def compute_recommended_min_contig_len(contig_lengths):
    """Identify a clean cutoff separating primary chromosomes from unplaced short scaffolds."""
    lengths = [int(v) for v in (contig_lengths or {}).values() if v and int(v) > 0]
    total_n = len(lengths)
    total_bp = sum(lengths)
    if total_n <= 1 or total_bp <= 0:
        return 0, total_n, total_n, total_bp

    raw_thresh = 0.005 * total_bp
    below = [g for g in CONTIG_LEN_GRID_BP if g <= raw_thresh]
    if not below:
        return 0, total_n, total_n, total_bp

    snapped = max(below)
    kept = [L for L in lengths if L >= snapped]
    kept_n = len(kept)
    kept_bp = sum(kept)
    if kept_n == 0 or kept_n == total_n or kept_bp < 0.50 * total_bp:
        return 0, total_n, total_n, total_bp
    return snapped, kept_n, total_n, total_bp


def resolve_min_contig_len(requested_min_contig_len, contig_lengths, no_auto_params=False):
    """Resolve --min-contig-len (bp) for separating main chromosomes from small contigs."""
    rec_len, kept_n, total_n, total_bp = compute_recommended_min_contig_len(contig_lengths)
    if not is_auto(requested_min_contig_len):
        return int(requested_min_contig_len), 'user-specified', rec_len
    if no_auto_params:
        return CLASSIC_DEFAULTS['min_contig_len'], 'classic default (--no-auto-params)', rec_len
    if total_n == 0:
        return 0, 'auto fallback (no contig lengths in VCF/FAI)', 0
    if rec_len > 0:
        reason = 'auto: {}/{} contigs >= 0.5% of {:.1f} Mb genome ({} smaller grouped in Other)'.format(
            kept_n, total_n, total_bp / 1e6, total_n - kept_n
        )
    else:
        reason = 'auto: all {} contigs retained (no small-scaffold tail)'.format(total_n)
    return rec_len, reason, rec_len


def _compute_n50_l50(lengths):
    """Return (n50_bp, l50) for positive contig lengths."""
    vals = sorted((int(x) for x in lengths if x and int(x) > 0), reverse=True)
    if not vals:
        return 0.0, 0
    half = sum(vals) / 2.0
    acc = 0
    for idx, length in enumerate(vals, start=1):
        acc += length
        if acc >= half:
            return float(length), idx
    return float(vals[-1]), len(vals)


def _compute_n50(lengths):
    return _compute_n50_l50(lengths)[0]


def _choose_step_kb(resolved_window_kb):
    """Choose a clean step size (~window/20) preferring exact divisors of resolved_window_kb."""
    target = max(1.0, float(resolved_window_kb) / 20.0)
    cands = [g for g in STEP_GRID_KB if 1 <= g <= int(resolved_window_kb)]
    if not cands:
        return max(1, int(resolved_window_kb))
    divisors = [
        g for g in cands
        if int(resolved_window_kb) % g == 0 and (g / target <= 1.5 and target / g <= 1.5)
    ]
    pool = divisors if divisors else cands
    return min(pool, key=lambda g: (abs(math.log(float(g)) - math.log(target)), g))


def resolve_window_and_step(
    requested_window,
    requested_step,
    snp_df,
    contig_lengths,
    tool='qtlseq',
    include_indel=False,
    no_auto_params=False,
):
    """Resolve (-w/--window, -s/--step) in kb from assembly N50/scale & variant density."""
    if snp_df is not None and not snp_df.empty:
        used_df = snp_df if include_indel else snp_df[snp_df['variant'] == 'snp']
        if used_df.empty:
            used_df = snp_df
    else:
        used_df = snp_df

    all_lens = [int(v) for v in (contig_lengths or {}).values() if v and int(v) > 0]
    if not all_lens and used_df is not None and not used_df.empty:
        all_lens = [int(v) for v in used_df.groupby('CHROM')['POSI'].max().tolist() if v > 0]

    total_bp = float(sum(all_lens)) if all_lens else 2_000_000.0
    n50_bp, l50 = _compute_n50_l50(all_lens) if all_lens else (2_000_000.0, 1)
    true_median_bp = float(np.median(all_lens)) if all_lens else 2_000_000.0
    is_scaffold_level = (l50 > 50) or (len(all_lens) > 50 and n50_bp < 2_000_000.0)
    n_vars = int(len(used_df)) if used_df is not None else 0

    if is_scaffold_level:
        n50_kb = max(1.0, n50_bp / 1000.0)
        max_phys_kb = max(1, _round_half_up(n50_kb * 0.50))
        min_phys_kb = min(max_phys_kb, max(5, _round_half_up(n50_kb * 0.10)))
    else:
        scale_bp = n50_bp if all_lens else 2_000_000.0
        min_phys_kb = max(1, _round_half_up((scale_bp / 1000.0) * 0.025))
        max_phys_kb = max(min_phys_kb, _round_half_up((scale_bp / 1000.0) * 0.09))

    target_vars = 10.0 if tool == 'mutmap' else 30.0
    vars_per_kb = (n_vars / max(1.0, total_bp / 1000.0)) if n_vars > 0 else 0.0
    raw_kb = (target_vars / vars_per_kb) if vars_per_kb > 0 else float(max_phys_kb)
    clamped_kb = max(float(min_phys_kb), min(float(max_phys_kb), raw_kb))
    rec_window_kb = _snap_log_grid(clamped_kb, WINDOW_GRID_KB, lo=min_phys_kb, hi=max_phys_kb)

    win_is_auto = is_auto(requested_window)
    step_is_auto = is_auto(requested_step)

    if not win_is_auto:
        res_window = int(requested_window)
        reason_w = 'user-specified'
    elif no_auto_params:
        res_window = CLASSIC_DEFAULTS['window']
        reason_w = 'classic default (--no-auto-params)'
    else:
        res_window = rec_window_kb
        if is_scaffold_level:
            reason_w = 'auto from scaffold-level assembly ({:.1f} Mb total, N50 {:.2f} Mb, L50={}) & {:.1f} variants/Mb'.format(
                total_bp / 1e6, n50_bp / 1e6, l50, vars_per_kb * 1000.0
            )
        else:
            reason_w = 'auto from contig N50 {:.2f} Mb & {:.1f} variants/Mb'.format(
                n50_bp / 1e6, vars_per_kb * 1000.0
            )

    if win_is_auto and not step_is_auto and res_window < int(requested_step):
        res_window = int(requested_step)
        reason_w += ' (raised >= -s {})'.format(requested_step)

    rec_step_kb = _choose_step_kb(res_window)
    if not step_is_auto:
        res_step = int(requested_step)
        reason_s = 'user-specified'
    elif no_auto_params:
        res_step = CLASSIC_DEFAULTS['step']
        reason_s = 'classic default (--no-auto-params)'
    else:
        res_step = rec_step_kb
        reason_s = 'auto (~window/20 for -w {} kb)'.format(res_window)

    rec_meta = {
        'rec_window_kb': rec_window_kb,
        'rec_step_kb': rec_step_kb,
        'median_chr_bp': int(round(true_median_bp)),
        'contig_n50_bp': int(round(n50_bp)),
        'contig_l50': int(l50),
        'assembly_level': 'scaffold-level' if is_scaffold_level else 'chromosome-scale',
        'variants_per_mb': round(vars_per_kb * 1000.0, 2),
    }
    return res_window, reason_w, res_step, reason_s, rec_meta


def build_reproducible_command(cfg, resolved_params):
    """Build a copy-pasteable qtlplot command with all concrete resolved numeric parameters."""
    parts = [
        'qtlplot',
        '-v', shlex.quote(str(cfg.vcf)),
        '-o', shlex.quote(str(cfg.out)),
    ]
    if getattr(cfg, 'ref', None):
        parts.extend(['-r', shlex.quote(str(cfg.ref))])
    if getattr(cfg, 'gff', None):
        parts.extend(['-g', shlex.quote(str(cfg.gff))])
    elif getattr(cfg, 'snpEff', None):
        parts.extend(['-e', shlex.quote(str(cfg.snpEff))])
    if getattr(cfg, 'has_parent2', False):
        parts.append('--has-parent2')
    null_method = str(getattr(cfg, 'null_method', 'exact') or 'exact').strip().lower()
    parts.extend([
        '-n1', str(cfg.n_bulk1),
        '-n2', str(cfg.n_bulk2),
        '-F', str(cfg.filial),
        '--pop', str(cfg.pop),
        '-d', str(resolved_params['min_depth']),
        '-D', str(resolved_params['max_depth']),
        '-w', str(resolved_params['window']),
        '-s', str(resolved_params['step']),
        '--min-contig-len', str(resolved_params['min_contig_len']),
        '-m', str(cfg.min_snpindex),
        '-S', str(cfg.strand_bias),
        '--null-method', null_method,
    ])
    if null_method == 'sim':
        parts.extend([
            '-N', str(cfg.n_rep),
            '--seed', str(resolved_params['seed']),
        ])
    if getattr(cfg, 'indel', False):
        parts.append('--indel')
    return ' '.join(parts)
