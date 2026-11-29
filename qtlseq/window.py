"""Vectorized sliding-window smoothing, candidate interval detection, and exports."""

import gzip
import os
import re

import numpy as np
import pandas as pd

from qtlseq.exec import timestamp

VALUE_COLS = ['p99', 'p95', 'bulk1_SNPindex', 'bulk2_SNPindex', 'delta_SNPindex']
WIN_COLS = ['CHROM', 'POSI', 'mean_p99', 'mean_p95', 'mean_bulk1_SNPindex', 'mean_bulk2_SNPindex', 'mean_delta_SNPindex']

ANN_RE = re.compile(r'(?:^|;)ANN=([^;]+)')
IMPACT_ORDER = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}


def snp_index_columns(has_annotation=False):
    if has_annotation:
        return ['CHROM', 'POSI', 'variant', 'impact', 'bulk1_depth', 'bulk2_depth'] + VALUE_COLS
    return ['CHROM', 'POSI', 'variant', 'bulk1_depth', 'bulk2_depth'] + VALUE_COLS


def load_tables(out_dir, has_annotation=False):
    """Load snp_index.tsv and sliding_window.tsv into typed DataFrames."""
    snp_path = os.path.join(out_dir, 'snp_index.tsv')
    win_path = os.path.join(out_dir, 'sliding_window.tsv')
    na_kw = {'keep_default_na': False, 'na_values': ['', 'nan', 'NaN', 'NAN']}
    snp_df = pd.read_csv(snp_path, sep='\t', names=snp_index_columns(has_annotation), dtype={'CHROM': str}, **na_kw)
    win_df = pd.read_csv(win_path, sep='\t', names=WIN_COLS, dtype={'CHROM': str}, **na_kw)
    return snp_df, win_df


def _smooth_contig(chr_name, chrom_df, window_bp, step_bp):
    positions = chrom_df['POSI'].to_numpy(dtype=np.int64)
    values = chrom_df[VALUE_COLS].to_numpy(dtype=np.float64)
    if positions.size == 0:
        return []

    if positions.size > 1 and np.any(positions[1:] < positions[:-1]):
        order = np.argsort(positions, kind='mergesort')
        positions = positions[order]
        values = values[order]

    max_posi = int(positions[-1])
    if max_posi <= window_bp:
        means = values.mean(axis=0)
        return ['{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(chr_name, int(max_posi / 2), *means)]

    win_edges = np.arange(window_bp, max_posi + 1, step_bp, dtype=np.int64)
    if win_edges[-1] < max_posi:
        win_edges = np.append(win_edges, win_edges[-1] + step_bp)

    win_starts = win_edges - window_bp
    left = np.searchsorted(positions, win_starts, side='right')
    left = np.where(win_starts <= 0, 0, left)
    right = np.searchsorted(positions, win_edges, side='right')
    counts = right - left

    csum = np.zeros((values.shape[0] + 1, values.shape[1]), dtype=np.float64)
    np.cumsum(values, axis=0, out=csum[1:])

    half_win = window_bp / 2.0
    lines = []
    for idx, win_edge in enumerate(win_edges):
        center = int(win_edge - half_win)
        count = counts[idx]
        if count == 0:
            lines.append('{}\t{}\tnan\tnan\tnan\tnan\tnan\n'.format(chr_name, center))
        else:
            means = (csum[right[idx]] - csum[left[idx]]) / float(count)
            lines.append('{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(chr_name, center, *means))
    return lines


def compute_sliding_windows(out_dir, window_kb=2000, step_kb=100, include_indel=False, has_annotation=False):
    """Compute O(N + W) sliding-window averages and write sliding_window.tsv."""
    print(timestamp(), 'Smoothing SNP-index.', flush=True)
    window_bp = int(window_kb) * 1000
    step_bp = int(step_kb) * 1000
    snp_path = os.path.join(out_dir, 'snp_index.tsv')
    win_path = os.path.join(out_dir, 'sliding_window.tsv')

    with open(win_path, 'w') as out_fh:
        try:
            snp_df = pd.read_csv(
                snp_path, sep='\t', names=snp_index_columns(has_annotation), dtype={'CHROM': str},
                keep_default_na=False, na_values=['', 'nan', 'NaN', 'NAN'],
            )
        except pd.errors.EmptyDataError:
            print(timestamp(), 'SNP-index smoothing completed (empty input).', flush=True)
            return False

        if not include_indel:
            snp_df = snp_df[snp_df['variant'] == 'snp']
        if snp_df.empty:
            print(timestamp(), 'SNP-index smoothing completed (no matching variants).', flush=True)
            return False

        for chr_name, chrom_df in snp_df.groupby('CHROM', sort=False):
            lines = _smooth_contig(chr_name, chrom_df, window_bp, step_bp)
            if lines:
                out_fh.writelines(lines)

    print(timestamp(), 'SNP-index smoothing completed successfully.', flush=True)
    return True


def detect_candidate_regions(
    out_dir, snp_df, win_df, window_kb, contig_lengths=None,
    include_indel=False, min_window_variants=None,
):
    """Merge contiguous p95-exceeding windows into candidate regions and write candidate_regions.tsv."""
    win_bp = max(1000, int(window_kb) * 1000)
    half_win = win_bp // 2
    regions = []
    if snp_df is not None and not snp_df.empty and 'variant' in snp_df.columns and not include_indel:
        used_snp_df = snp_df[snp_df['variant'] == 'snp']
        if used_snp_df.empty:
            used_snp_df = snp_df
    else:
        used_snp_df = snp_df

    if min_window_variants is not None:
        eff_min_vars = max(1, int(min_window_variants))
    else:
        eff_min_vars = 3 if (used_snp_df is not None and len(used_snp_df) >= 20) else 1

    snp_by_chr = dict(tuple(used_snp_df.groupby('CHROM', sort=False))) if (used_snp_df is not None and not used_snp_df.empty) else {}
    all_by_chr = dict(tuple(snp_df.groupby('CHROM', sort=False))) if (snp_df is not None and not snp_df.empty) else {}
    pos_by_chr = (
        {str(k): np.sort(g['POSI'].to_numpy(dtype=np.int64)) for k, g in used_snp_df.groupby('CHROM', sort=False)}
        if (used_snp_df is not None and not used_snp_df.empty) else {}
    )
    max_snp_pos = snp_df.groupby('CHROM', sort=False)['POSI'].max().to_dict() if (snp_df is not None and not snp_df.empty) else {}

    for chr_name, chr_win in win_df.groupby('CHROM', sort=False):
        chr_limit = (contig_lengths or {}).get(chr_name) or max_snp_pos.get(chr_name)
        chr_pos_arr = pos_by_chr.get(str(chr_name))
        cur = None
        for _, row in chr_win.iterrows():
            val = float(row['mean_delta_SNPindex'])
            p95 = float(row['mean_p95'])
            p99 = float(row['mean_p99'])
            if not np.isfinite(val):
                if cur is not None:
                    regions.append(cur)
                    cur = None
                continue
            pos = int(row['POSI'])
            w_start = max(1, pos - half_win + 1)
            w_end = max(w_start, pos + half_win)
            if chr_limit is not None and int(chr_limit) >= w_start:
                w_end = min(w_end, int(chr_limit))
            if chr_pos_arr is not None and len(chr_pos_arr) > 0:
                n_in_win = int(
                    np.searchsorted(chr_pos_arr, w_end, side='right')
                    - np.searchsorted(chr_pos_arr, w_start - 1, side='right')
                )
            else:
                n_in_win = 0
            abs_val = abs(val)
            passes_sig = (n_in_win >= eff_min_vars) and (abs_val > abs(p95) + 1e-12)
            if passes_sig:
                is_p99 = abs_val > abs(p99) + 1e-12
                if cur is None and regions and regions[-1]['CHROM'] == chr_name and w_start <= regions[-1]['END']:
                    cur = regions.pop()
                if cur is None or w_start > cur['END']:
                    if cur is not None:
                        regions.append(cur)
                    cur = {
                        'CHROM': chr_name,
                        'START': w_start,
                        'END': w_end,
                        'PEAK_POS': pos,
                        'PEAK_DELTA_SNPINDEX': val,
                        '_peak_abs': abs_val,
                        'PEAK_P95': p95,
                        'PEAK_P99': p99,
                        'SIGNIFICANCE': 'p99' if is_p99 else 'p95',
                    }
                else:
                    cur['END'] = max(cur['END'], w_end)
                    if abs_val > cur['_peak_abs']:
                        cur['_peak_abs'] = abs_val
                        cur['PEAK_POS'] = pos
                        cur['PEAK_DELTA_SNPINDEX'] = val
                        cur['PEAK_P95'] = p95
                        cur['PEAK_P99'] = p99
                    if is_p99:
                        cur['SIGNIFICANCE'] = 'p99'
            elif cur is not None:
                regions.append(cur)
                cur = None
        if cur is not None:
            regions.append(cur)

        chr_snps = snp_by_chr.get(chr_name)
        chr_all = all_by_chr.get(chr_name)
        for reg in regions:
            if reg['CHROM'] != chr_name or '_counted' in reg:
                continue
            if chr_snps is not None and not chr_snps.empty:
                sub = chr_snps[(chr_snps['POSI'] >= reg['START']) & (chr_snps['POSI'] <= reg['END'])]
                abs_d = sub['delta_SNPindex'].abs()
                reg['N_P95_SNPS'] = int((abs_d > sub['p95'].abs() + 1e-12).sum())
                reg['N_P99_SNPS'] = int((abs_d > sub['p99'].abs() + 1e-12).sum())
            else:
                reg['N_P95_SNPS'] = 0
                reg['N_P99_SNPS'] = 0
            if chr_all is not None and not chr_all.empty and 'impact' in chr_all.columns:
                all_sub = chr_all[(chr_all['POSI'] >= reg['START']) & (chr_all['POSI'] <= reg['END'])]
                reg['N_HIGH_MOD'] = int(all_sub['impact'].isin(['HIGH', 'MODERATE']).sum())
            else:
                reg['N_HIGH_MOD'] = 0
            reg['SPAN_KB'] = round((reg['END'] - reg['START'] + 1) / 1000.0, 1)
            reg['_counted'] = True

    regions.sort(key=lambda r: (0 if r['SIGNIFICANCE'] == 'p99' else 1, -r['_peak_abs']))

    cols = [
        'CHROM', 'START', 'END', 'SPAN_KB', 'PEAK_POS',
        'PEAK_DELTA_SNPINDEX', 'PEAK_P95', 'PEAK_P99', 'SIGNIFICANCE',
        'N_P95_SNPS', 'N_P99_SNPS', 'N_HIGH_MOD',
    ]
    out_path = os.path.join(out_dir, 'candidate_regions.tsv')
    clean_regions = [{k: reg[k] for k in cols} for reg in regions]
    pd.DataFrame(clean_regions, columns=cols).to_csv(out_path, sep='\t', index=False)
    return clean_regions


def _extract_vcf_annotations(vcf_path, target_keys):
    """Read REF, ALT, PARENT_GT, GENE, EFFECT, IMPACT, HGVS_C, HGVS_P from VCF for target (chrom, pos, variant)."""
    if not vcf_path or not os.path.isfile(vcf_path) or not target_keys:
        return {}
    opener = gzip.open if (vcf_path.endswith('.gz') or vcf_path.endswith('.bgz')) else open
    meta = {}
    remaining = set(target_keys)
    with opener(vcf_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\r\n').split('\t')
            if len(cols) < 8:
                continue
            ref = cols[3]
            alt = cols[4].split(',')[0]
            var_type = 'snp' if (len(ref) == 1 and len(alt) == 1) else 'indel'
            key = (cols[0], int(cols[1]), var_type)
            if key not in remaining:
                continue
            parent_gt = ''
            if len(cols) >= 10:
                fmt_parts = cols[8].split(':')
                if 'GT' in fmt_parts:
                    gt_idx = fmt_parts.index('GT')
                    s1_parts = cols[9].split(':')
                    if len(s1_parts) > gt_idx:
                        parent_gt = s1_parts[gt_idx].replace('|', '/')
            gene = ''
            effect = ''
            impact = ''
            hgvs_c = ''
            hgvs_p = ''
            m = ANN_RE.search(cols[7])
            if m and m.group(1):
                best_rank = 99
                for entry in m.group(1).split(','):
                    parts = entry.split('|')
                    imp = parts[2] if len(parts) > 2 and parts[2] else 'MODIFIER'
                    rank = IMPACT_ORDER.get(imp, 99)
                    if rank < best_rank:
                        best_rank = rank
                        effect = parts[1] if len(parts) > 1 else ''
                        impact = imp
                        gene = (parts[3] if len(parts) > 3 and parts[3] else (parts[4] if len(parts) > 4 else ''))
                        hgvs_c = parts[9] if len(parts) > 9 else ''
                        hgvs_p = parts[10] if len(parts) > 10 else ''
            meta[key] = (ref, alt, parent_gt, gene, effect, impact, hgvs_c, hgvs_p)
            remaining.discard(key)
            if not remaining:
                break
    return meta


def write_candidate_variants(out_dir, snp_df, vcf_path, has_annotation=False):
    """Write prioritized p95-exceeding candidate variants enriched with alleles & annotations."""
    sig_df = snp_df[snp_df['delta_SNPindex'].abs() > (snp_df['p95'].abs() + 1e-12)].copy()
    cols = [
        'CHROM', 'POSI', 'REF', 'ALT', 'PARENT_GT', 'VARIANT', 'IMPACT', 'EFFECT', 'GENE',
        'HGVS_C', 'HGVS_P', 'BULK1_DEPTH', 'BULK2_DEPTH',
        'BULK1_SNPINDEX', 'BULK2_SNPINDEX', 'DELTA_SNPINDEX', 'P95', 'P99', 'SIGNIFICANCE',
    ]
    out_path = os.path.join(out_dir, 'candidate_variants.tsv')
    if sig_df.empty:
        pd.DataFrame(columns=cols).to_csv(out_path, sep='\t', index=False)
        return []

    target_keys = {(str(r['CHROM']), int(r['POSI']), str(r['variant'])) for _, r in sig_df.iterrows()}
    vcf_meta = _extract_vcf_annotations(vcf_path, target_keys)

    rows = []
    for _, row in sig_df.iterrows():
        chrom = str(row['CHROM'])
        pos = int(row['POSI'])
        vtype = str(row['variant'])
        ref, alt, parent_gt, gene, effect, vcf_imp, hgvs_c, hgvs_p = vcf_meta.get(
            (chrom, pos, vtype), ('', '', '', '', '', '', '', '')
        )
        imp = str(row['impact']) if ('impact' in sig_df.columns and pd.notna(row['impact'])) else (vcf_imp or '')
        delta = float(row['delta_SNPindex'])
        p95 = float(row['p95'])
        p99 = float(row['p99'])
        sig = 'p99' if abs(delta) > (abs(p99) + 1e-12) else 'p95'
        rows.append({
            'CHROM': chrom,
            'POSI': pos,
            'REF': ref,
            'ALT': alt,
            'PARENT_GT': parent_gt,
            'VARIANT': str(row['variant']),
            'IMPACT': imp,
            'EFFECT': effect,
            'GENE': gene,
            'HGVS_C': hgvs_c,
            'HGVS_P': hgvs_p,
            'BULK1_DEPTH': int(row['bulk1_depth']),
            'BULK2_DEPTH': int(row['bulk2_depth']),
            'BULK1_SNPINDEX': float(row['bulk1_SNPindex']),
            'BULK2_SNPINDEX': float(row['bulk2_SNPindex']),
            'DELTA_SNPINDEX': delta,
            'P95': p95,
            'P99': p99,
            'SIGNIFICANCE': sig,
        })

    rows.sort(
        key=lambda r: (
            0 if r['SIGNIFICANCE'] == 'p99' else 1,
            IMPACT_ORDER.get(r['IMPACT'], 99),
            -abs(r['DELTA_SNPINDEX']),
        )
    )
    pd.DataFrame(rows, columns=cols).to_csv(out_path, sep='\t', index=False)
    return rows[:25]


def write_igv_tracks(out_dir, snp_df, win_df):
    """Write IGV-compatible track files for variants and sliding windows."""
    snp_igv = pd.DataFrame({
        'CHROM': snp_df['CHROM'],
        'Start': snp_df['POSI'] - 1,
        'End': snp_df['POSI'],
        'Feature': (
            snp_df['CHROM'].astype(str) + ':' + snp_df['POSI'].astype(str) + ':'
            + snp_df['variant'].astype(str) + ':' + snp_df['p99'].astype(str) + ':'
            + snp_df['p95'].astype(str)
        ),
        'delta_SNPindex': snp_df['delta_SNPindex'],
    })
    snp_igv.to_csv(os.path.join(out_dir, 'snp_index.igv'), sep='\t', index=False)

    win_igv = pd.DataFrame({
        'CHROM': win_df['CHROM'],
        'Start': win_df['POSI'] - 1,
        'End': win_df['POSI'],
        'Feature': (
            win_df['CHROM'].astype(str) + ':' + win_df['POSI'].astype(str) + ':'
            + win_df['mean_p99'].astype(str) + ':' + win_df['mean_p95'].astype(str)
        ),
        'mean_SNPindex': win_df['mean_delta_SNPindex'],
    })
    win_igv.to_csv(os.path.join(out_dir, 'sliding_window.igv'), sep='\t', index=False)
