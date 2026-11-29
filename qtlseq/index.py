"""Biallelic variant filtering, exact analytical PMF & null simulation, and SNP-index computation."""

from functools import lru_cache
import gzip
import math
from multiprocessing import Pool
import os
import re
import sys

import numpy as np

from qtlseq.exec import timestamp

ANN_RE = re.compile(r'(?:^|;)ANN=([^;]+)')
MQ_RE = re.compile(r'(?:^|;)MQ=([0-9]+(?:\.[0-9]+)?)')
MAX_QC_SAMPLES = 200_000

FILTER_REASON_LABELS = (
    ('non_biallelic', 'Non-biallelic / multi-allelic'),
    ('missing_ad', 'Missing AD field'),
    ('not_homozygous', 'Parent not homozygous (0/0 or 1/1)'),
    ('parent2_mismatch', 'Parent 2 not opposite homozygote'),
    ('monomorphic', 'Monomorphic across bulks'),
    ('depth', 'Out of depth range (-d/-D)'),
    ('min_snpindex', 'Below --min-SNPindex in both bulks'),
    ('strand_bias', 'Parent strand bias (-S)'),
)


def natural_chrom_key(name):
    """Sort key producing natural order (chr1, chr2, ..., chr10) instead of lexicographic."""
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r'(\d+)', str(name))]


def _append_qc_cap(buf, val, seen_count):
    if val is None:
        return
    if len(buf) < MAX_QC_SAMPLES:
        buf.append(val)
    elif seen_count % max(2, seen_count // MAX_QC_SAMPLES) == 0:
        buf[seen_count % MAX_QC_SAMPLES] = val


def _summarize_vals(vals):
    if not vals:
        return {}
    arr = np.asarray(vals, dtype=np.float64)
    p5, p25, med, p75, p95, p99 = np.percentile(arr, [5, 25, 50, 75, 95, 99])
    return {
        'n_sampled': int(arr.size),
        'mean': round(float(arr.mean()), 2),
        'p5': round(float(p5), 2),
        'p25': round(float(p25), 2),
        'median': round(float(med), 2),
        'p75': round(float(p75), 2),
        'p95': round(float(p95), 2),
        'p99': round(float(p99), 2),
    }


def _parse_ad_sum(ad_str):
    parts = ad_str.split(',')
    if len(parts) != 2 or '.' in parts:
        return None
    try:
        return int(parts[0]) + int(parts[1])
    except ValueError:
        return None


def _norm_hom_gt(gt):
    if gt in ('0/0', '0|0'):
        return '0/0'
    if gt in ('1/1', '1|1'):
        return '1/1'
    return None


class VariantFilter:
    """Strictly biallelic QTL-seq variant filter (1-parent or 2-parent mode)."""

    def __init__(self, min_depth, max_depth, min_snpindex, strand_bias, has_parent2=False):
        self.min_depth = min_depth
        self.max_depth = max_depth
        self.min_snpindex = min_snpindex
        self.strand_bias = strand_bias
        self.has_parent2 = has_parent2

    def filter_genotypes(self, parent_gt, bulk1_ad, bulk2_ad, parent2_gt=None):
        b1_ads = bulk1_ad.split(',')
        b2_ads = bulk2_ad.split(',')
        if len(b1_ads) != 2 or len(b2_ads) != 2:
            return {'type': 'discard', 'reason': 'non_biallelic'}
        if '.' in b1_ads or '.' in b2_ads:
            return {'type': 'discard', 'reason': 'missing_ad'}

        p1_gt = _norm_hom_gt(parent_gt)
        if p1_gt is None:
            return {'type': 'discard', 'reason': 'not_homozygous'}

        if self.has_parent2:
            p2_gt = _norm_hom_gt(parent2_gt)
            if p2_gt is None or p2_gt == p1_gt:
                return {'type': 'discard', 'reason': 'parent2_mismatch'}

        if p1_gt == '0/0':
            b1_ref, b1_alt = int(b1_ads[0]), int(b1_ads[1])
            b2_ref, b2_alt = int(b2_ads[0]), int(b2_ads[1])
        else:
            b1_ref, b1_alt = int(b1_ads[1]), int(b1_ads[0])
            b2_ref, b2_alt = int(b2_ads[1]), int(b2_ads[0])

        if (b1_ref == 0 and b2_ref == 0) or (b1_alt == 0 and b2_alt == 0):
            return {'type': 'discard', 'reason': 'monomorphic'}

        return {
            'type': 'keep',
            'parent_GT': p1_gt,
            'parent2_GT': _norm_hom_gt(parent2_gt) if self.has_parent2 else None,
            'bulk1_ref_AD': b1_ref,
            'bulk1_alt_AD': b1_alt,
            'bulk2_ref_AD': b2_ref,
            'bulk2_alt_AD': b2_alt,
        }

    def filter_depth(self, record, parent_ad, parent2_ad=None):
        p_ads = parent_ad.split(',')
        if len(p_ads) != 2 or '.' in p_ads:
            record['type'] = 'discard'
            record['reason'] = 'non_biallelic' if len(p_ads) != 2 else 'missing_ad'
            return record

        p_depth = int(p_ads[0]) + int(p_ads[1])
        b1_depth = record['bulk1_ref_AD'] + record['bulk1_alt_AD']
        b2_depth = record['bulk2_ref_AD'] + record['bulk2_alt_AD']
        record['parent_depth'] = p_depth
        record['bulk1_depth'] = b1_depth
        record['bulk2_depth'] = b2_depth

        if not (self.min_depth <= p_depth <= self.max_depth):
            record['type'] = 'discard'
            record['reason'] = 'depth'
            return record
        if not (self.min_depth <= b1_depth <= self.max_depth):
            record['type'] = 'discard'
            record['reason'] = 'depth'
            return record
        if not (self.min_depth <= b2_depth <= self.max_depth):
            record['type'] = 'discard'
            record['reason'] = 'depth'
            return record

        if self.has_parent2:
            p2_ads = parent2_ad.split(',')
            if len(p2_ads) != 2 or '.' in p2_ads:
                record['type'] = 'discard'
                record['reason'] = 'non_biallelic' if len(p2_ads) != 2 else 'missing_ad'
                return record
            p2_depth = int(p2_ads[0]) + int(p2_ads[1])
            record['parent2_depth'] = p2_depth
            if not (self.min_depth <= p2_depth <= self.max_depth):
                record['type'] = 'discard'
                record['reason'] = 'depth'
                return record

        return record

    def filter_index(self, record):
        b1_idx = record['bulk1_alt_AD'] / record['bulk1_depth']
        b2_idx = record['bulk2_alt_AD'] / record['bulk2_depth']
        record['bulk1_SNPindex'] = b1_idx
        record['bulk2_SNPindex'] = b2_idx
        if b1_idx < self.min_snpindex and b2_idx < self.min_snpindex:
            record['type'] = 'discard'
            record['reason'] = 'min_snpindex'
        else:
            record['delta_SNPindex'] = b2_idx - b1_idx
        return record

    def _passes_strand_bias(self, gt_str, adfr):
        if self.strand_bias <= 0 or adfr is None:
            return True
        adf_parts = adfr[0].split(',')
        adr_parts = adfr[1].split(',')
        idx = 0 if gt_str == '0/0' else 1
        if len(adf_parts) <= idx or len(adr_parts) <= idx:
            return True
        if adf_parts[idx] == '.' or adr_parts[idx] == '.':
            return True
        p_adf = int(adf_parts[idx])
        p_adr = int(adr_parts[idx])
        return not (
            (p_adf == 0 and p_adr > self.strand_bias)
            or (p_adr == 0 and p_adf > self.strand_bias)
        )

    def filter_strand_bias(self, record, adfr, parent2_adfr=None):
        if not self._passes_strand_bias(record['parent_GT'], adfr):
            record['type'] = 'discard'
            record['reason'] = 'strand_bias'
            return record
        if self.has_parent2 and not self._passes_strand_bias(record['parent2_GT'], parent2_adfr):
            record['type'] = 'discard'
            record['reason'] = 'strand_bias'
            return record
        return record

    def apply(self, parent_gt, parent_ad, bulk1_ad, bulk2_ad, adfr,
              parent2_gt=None, parent2_ad=None, parent2_adfr=None):
        record = self.filter_genotypes(parent_gt, bulk1_ad, bulk2_ad, parent2_gt=parent2_gt)
        if record['type'] != 'keep':
            return record
        record = self.filter_depth(record, parent_ad, parent2_ad=parent2_ad)
        if record['type'] != 'keep':
            return record
        record = self.filter_index(record)
        if record['type'] != 'keep':
            return record
        return self.filter_strand_bias(record, adfr, parent2_adfr=parent2_adfr)


VALID_NULL_METHODS = ('exact', 'sim')


@lru_cache(maxsize=512)
def _log_factorial_array(n):
    return np.array([math.lgamma(i + 1) for i in range(n + 1)], dtype=np.float64)


def _log_comb_vec(n):
    k = np.arange(n + 1, dtype=np.int64)
    lg = _log_factorial_array(n)
    return lg[n] - lg[k] - lg[n - k]


def _convolve_power(base, n):
    """Exact n-fold self-convolution via binary exponentiation."""
    res = np.array([1.0], dtype=np.float64)
    cur = np.asarray(base, dtype=np.float64)
    exp = int(n)
    while exp > 0:
        if exp & 1:
            res = np.convolve(res, cur)
            s = float(res.sum())
            if s > 0.0:
                res /= s
        exp >>= 1
        if exp > 0:
            cur = np.convolve(cur, cur)
            s = float(cur.sum())
            if s > 0.0:
                cur /= s
    return res


@lru_cache(maxsize=1024)
def _stage1_allele_pmf(n_bulk, filial=2, pop='Fn'):
    """Exact stage-1 bulk allele frequency grid and PMF for F2, Fn, or BCk."""
    n_bulk = int(n_bulk)
    filial = int(filial)
    pop_norm = (pop or 'Fn').upper()
    m = 2 * n_bulk
    if pop_norm == 'BC':
        k_bc = max(1, filial - 1)
        p_het = 0.5 ** k_bc
        if p_het <= 0.0:
            return np.array([0.0], dtype=np.float64), np.array([1.0], dtype=np.float64)
        k = np.arange(n_bulk + 1, dtype=np.int64)
        lc = _log_comb_vec(n_bulk)
        pk = np.exp(lc + k * math.log(p_het) + (n_bulk - k) * math.log(1.0 - p_het))
        f = k / float(m)
    elif filial == 2:
        k = np.arange(m + 1, dtype=np.int64)
        pk = np.exp(_log_comb_vec(m) - m * math.log(2.0))
        f = k / float(m)
    else:
        p_het = 0.5 ** (filial - 1)
        p_hom = 0.5 * (1.0 - p_het)
        base = np.array([p_hom, p_het, p_hom], dtype=np.float64)
        pk = _convolve_power(base, n_bulk)
        k = np.arange(m + 1, dtype=np.int64)
        f = k / float(m)
    pk /= pk.sum()
    return f, pk


@lru_cache(maxsize=16384)
def _exact_bulk_pmf(depth, n_bulk, filial=2, pop='Fn'):
    """Exact Binomial-mixture read-count PMF over x=0..depth for a bulk."""
    depth = int(depth)
    f, pk = _stage1_allele_pmf(int(n_bulk), int(filial), str(pop or 'Fn').upper())
    x = np.arange(depth + 1, dtype=np.int64)[:, None]
    lc_d = _log_comb_vec(depth)[:, None]
    out = np.zeros(depth + 1, dtype=np.float64)
    if np.any(f == 0.0):
        out[0] += float(pk[f == 0.0].sum())
    if np.any(f == 1.0):
        out[depth] += float(pk[f == 1.0].sum())
    mid = (f > 0.0) & (f < 1.0)
    if np.any(mid):
        fm = f[mid][None, :]
        pkm = pk[mid]
        log_b = lc_d + x * np.log(fm) + (depth - x) * np.log(1.0 - fm)
        out += np.exp(log_b) @ pkm
    out /= out.sum()
    return out


def _weighted_quantile(values, probs, quantiles=(0.99, 0.95)):
    """Compute discrete weighted quantiles from probability mass values."""
    if len(values) == 0 or len(probs) == 0:
        raise ValueError('Empty distribution for quantile computation.')
    total = float(probs.sum())
    if not math.isfinite(total) or total <= 0.0:
        raise ValueError('Zero probability mass under filtering constraints.')
    probs = probs / total
    order = np.argsort(values, kind='mergesort')
    v_sorted = values[order]
    cdf = np.cumsum(probs[order])
    res = []
    for q in quantiles:
        idx = min(int(np.searchsorted(cdf, q - 1e-12, side='left')), len(v_sorted) - 1)
        res.append(float(v_sorted[idx]))
    return tuple(res)


def exact_fn_pair(depth1, depth2, n_bulk1, n_bulk2, filial, min_snpindex, pop='Fn'):
    """Exact analytical QTL-seq Fn or BC null threshold (p99, p95) for |s2 - s1|."""
    d1, d2 = int(depth1), int(depth2)
    q1 = _exact_bulk_pmf(d1, n_bulk1, filial=filial, pop=pop)
    q2 = _exact_bulk_pmf(d2, n_bulk2, filial=filial, pop=pop)
    x1 = np.arange(d1 + 1, dtype=np.int64)[:, None]
    x2 = np.arange(d2 + 1, dtype=np.int64)[None, :]
    s1 = x1.astype(np.float64) / float(d1)
    s2 = x2.astype(np.float64) / float(d2)
    joint = np.outer(q1, q2)
    mask = (
        ((s1 >= min_snpindex) | (s2 >= min_snpindex))
        & ~((x1 == 0) & (x2 == 0))
        & ~((x1 == d1) & (x2 == d2))
    )
    if not np.any(mask) or float(joint[mask].sum()) <= 0.0:
        raise ValueError(
            'Exact null distribution has zero probability mass for depth=({}, {}) '
            'with --min-SNPindex {}. Please lower --min-SNPindex.'.format(depth1, depth2, min_snpindex)
        )
    diffs = np.abs(s2 - s1)[mask]
    return _weighted_quantile(diffs, joint[mask], (0.99, 0.95))


def _exact_all_depths(unique_pairs, n_bulk1, n_bulk2, filial, min_snpindex, pop='Fn'):
    if not unique_pairs:
        return {}
    return {
        (int(d1), int(d2)): exact_fn_pair(
            int(d1), int(d2), n_bulk1, n_bulk2, filial, min_snpindex, pop=pop
        )
        for d1, d2 in unique_pairs
    }


def simulate_fn_pair(rng, depth1, depth2, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop='Fn'):
    """Vectorized closed-form QTL-seq Fn or BC null simulation returning (p99, p95)."""
    p99_idx = min(max(int(0.99 * n_rep) - 1, 0), n_rep - 1)
    p95_idx = min(max(int(0.95 * n_rep) - 1, 0), n_rep - 1)
    chunks = []
    collected = 0
    total_drawn = 0
    batch = max(int(n_rep * 1.25) + 64, 256)
    max_draws = max(n_rep * 2000, 5_000_000)

    pop_norm = (pop or 'Fn').upper()
    if pop_norm == 'BC':
        # Backcross BC_k (where filial=2 -> BC1, k=1): heterozygote carrier prob = 0.5**k
        k_bc = max(1, int(filial) - 1)
        p_het_bc = 0.5 ** k_bc
        denom1 = 2.0 * n_bulk1
        denom2 = 2.0 * n_bulk2
    elif filial == 2:
        n1_alleles = 2 * n_bulk1
        n2_alleles = 2 * n_bulk2
        denom1 = float(n1_alleles)
        denom2 = float(n2_alleles)
    else:
        p_het = 0.5 ** (filial - 1)
        p_hom = 0.5 * (1.0 - p_het)
        probs = (p_hom, p_het, p_hom)
        denom1 = 2.0 * n_bulk1
        denom2 = 2.0 * n_bulk2

    while collected < n_rep:
        if total_drawn >= max_draws:
            raise ValueError(
                'Simulation could not collect {} replicates for depth=({}, {}) '
                'with --min-SNPindex {}. Please lower --min-SNPindex.'.format(
                    n_rep, depth1, depth2, min_snpindex
                )
            )
        if pop_norm == 'BC':
            f1 = rng.binomial(n_bulk1, p_het_bc, size=batch) / denom1
            f2 = rng.binomial(n_bulk2, p_het_bc, size=batch) / denom2
        elif filial == 2:
            f1 = rng.binomial(n1_alleles, 0.5, size=batch) / denom1
            f2 = rng.binomial(n2_alleles, 0.5, size=batch) / denom2
        else:
            g1 = rng.multinomial(n_bulk1, probs, size=batch)
            g2 = rng.multinomial(n_bulk2, probs, size=batch)
            f1 = (g1[:, 1] + 2 * g1[:, 2]) / denom1
            f2 = (g2[:, 1] + 2 * g2[:, 2]) / denom2

        x1 = rng.binomial(depth1, f1)
        x2 = rng.binomial(depth2, f2)
        s1 = x1 / float(depth1)
        s2 = x2 / float(depth2)
        mask = (
            ((s1 >= min_snpindex) | (s2 >= min_snpindex))
            & ~((x1 == 0) & (x2 == 0))
            & ~((x1 == depth1) & (x2 == depth2))
        )
        diffs = np.abs(s2[mask] - s1[mask])
        if diffs.size > 0:
            chunks.append(diffs)
            collected += diffs.size
        total_drawn += batch
        remaining = n_rep - collected
        if remaining > 0:
            pass_rate = max(collected / float(total_drawn), 1e-4)
            batch = min(max(int(remaining / pass_rate * 1.2) + 64, 256), 200_000)

    reps = np.concatenate(chunks)[:n_rep]
    kth = sorted({p95_idx, p99_idx})
    part = np.partition(reps, kth)
    return float(part[p99_idx]), float(part[p95_idx])


def _simulate_worker(task):
    pairs_chunk, seed, fallback_seed, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop = task
    out = {}
    fallback_rng = None if seed is not None else np.random.default_rng(fallback_seed)
    for d1, d2 in pairs_chunk:
        rng = (
            np.random.default_rng(np.random.SeedSequence([int(seed), int(d1), int(d2)]))
            if seed is not None
            else fallback_rng
        )
        out[(d1, d2)] = simulate_fn_pair(rng, d1, d2, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop=pop)
    return out


def _simulate_all_depths(unique_pairs, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, threads,
                         pop='Fn', seed=None):
    if not unique_pairs:
        return {}
    if len(unique_pairs) >= 200 and threads > 1:
        n_workers = min(threads, len(unique_pairs))
        chunks = [
            [(int(d1), int(d2)) for d1, d2 in c]
            for c in np.array_split(np.array(unique_pairs, dtype=np.int64), n_workers)
            if len(c) > 0
        ]
        root_ss = np.random.SeedSequence(seed)
        fallback_seeds = root_ss.spawn(len(chunks))
        tasks = [
            (chunks[i], seed, fallback_seeds[i], n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop)
            for i in range(len(chunks))
        ]
        thresholds = {}
        with Pool(len(chunks)) as pool:
            for partial in pool.map(_simulate_worker, tasks):
                thresholds.update(partial)
        return thresholds

    if seed is not None:
        return {
            (d1, d2): simulate_fn_pair(
                np.random.default_rng(np.random.SeedSequence([int(seed), int(d1), int(d2)])),
                d1, d2, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop=pop,
            )
            for d1, d2 in unique_pairs
        }
    rng = np.random.default_rng()
    return {
        (d1, d2): simulate_fn_pair(rng, d1, d2, n_bulk1, n_bulk2, filial, n_rep, min_snpindex, pop=pop)
        for d1, d2 in unique_pairs
    }


def _open_vcf(vcf_path):
    if vcf_path.endswith('.gz') or vcf_path.endswith('.bgz'):
        return gzip.open(vcf_path, 'rt')
    return open(vcf_path, 'r')


def _parse_format_positions(format_str):
    fields = format_str.split(':')
    try:
        gt_pos = fields.index('GT')
    except ValueError as exc:
        raise ValueError('No GT field in FORMAT column "{}"!'.format(format_str)) from exc
    try:
        ad_pos = fields.index('AD')
    except ValueError as exc:
        raise ValueError('No AD field in FORMAT column "{}"!'.format(format_str)) from exc
    if 'ADF' in fields and 'ADR' in fields:
        return gt_pos, ad_pos, fields.index('ADF'), fields.index('ADR')
    return gt_pos, ad_pos, None, None


def _parse_impact(info_str):
    matches = ANN_RE.findall(info_str)
    if not matches or matches[0] == '':
        return 'MODIFIER', False
    impacts = []
    for gene in matches[0].split(','):
        fields = gene.split('|')
        if len(fields) > 2 and fields[2]:
            impacts.append(fields[2])
    if not impacts:
        return 'MODIFIER', False
    for level in ('HIGH', 'MODERATE', 'LOW'):
        if level in impacts:
            return level, True
    return 'MODIFIER', True


def _write_filter_summary(out_dir, stats):
    total = max(1, stats['total_vcf_records'])
    summary_path = os.path.join(out_dir, 'filter_summary.tsv')
    rows = [
        ('total_vcf_records', stats['total_vcf_records']),
        ('kept_variants', stats['kept_variants']),
        ('kept_snps', stats['kept_snps']),
        ('kept_indels', stats['kept_indels']),
    ]
    for key, label in FILTER_REASON_LABELS:
        rows.append(('discard_' + key, stats['discard_reasons'].get(key, 0)))

    with open(summary_path, 'w') as fh:
        fh.write('stage\tcount\tpercent\n')
        for stage, count in rows:
            pct = (100.0 * count) / float(total)
            fh.write('{}\t{}\t{:.2f}\n'.format(stage, count, pct))

    print(
        '{} Filter summary: {} total VCF -> {} kept ({} SNPs, {} INDELs); '
        'discarded [non-biallelic={}, missing_AD={}, not_hom={}, p2_mismatch={}, mono={}, depth={}, min_idx={}, strand={}].'.format(
            timestamp(),
            stats['total_vcf_records'],
            stats['kept_variants'],
            stats['kept_snps'],
            stats['kept_indels'],
            stats['discard_reasons'].get('non_biallelic', 0),
            stats['discard_reasons'].get('missing_ad', 0),
            stats['discard_reasons'].get('not_homozygous', 0),
            stats['discard_reasons'].get('parent2_mismatch', 0),
            stats['discard_reasons'].get('monomorphic', 0),
            stats['discard_reasons'].get('depth', 0),
            stats['discard_reasons'].get('min_snpindex', 0),
            stats['discard_reasons'].get('strand_bias', 0),
        ),
        flush=True,
    )


def compute_snp_index(
    vcf_path,
    out_dir,
    filial=2,
    n_bulk1=20,
    n_bulk2=20,
    n_rep=5000,
    min_depth=8,
    max_depth=250,
    min_snpindex=0.3,
    strand_bias=7,
    has_annotation=False,
    threads=2,
    has_parent2=False,
    pop='Fn',
    seed=None,
    null_method='exact',
):
    """Filter VCF records, compute exact or simulated null thresholds, write snp_index.tsv & filter_summary.tsv."""
    method = str(null_method or 'exact').strip().lower()
    if method not in VALID_NULL_METHODS:
        raise ValueError('Unsupported null_method "{}"; choose one of {}.'.format(
            null_method, ', '.join(VALID_NULL_METHODS)
        ))
    print(timestamp(), 'Calculating SNP-index.', flush=True)
    min_cols = 13 if has_parent2 else 12
    expected_samples = 4 if has_parent2 else 3
    sample_desc = 'parent1, parent2, bulk1, bulk2' if has_parent2 else 'parent, bulk1, bulk2'

    has_header = False
    gt_pos = ad_pos = adf_pos = adr_pos = None

    with _open_vcf(vcf_path) as vcf:
        for line in vcf:
            if line.startswith('#CHROM'):
                has_header = True
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < min_cols:
                    sys.stderr.write(
                        '{} Error: VCF must include at least {} samples ({}).\n\n'.format(
                            timestamp(), expected_samples, sample_desc
                        )
                    )
                    sys.exit(1)
                if len(cols) - 9 > expected_samples:
                    sys.stderr.write(
                        '{} Warning: VCF has {} samples; using the first {} ({}).\n'.format(
                            timestamp(), len(cols) - 9, expected_samples, sample_desc
                        )
                    )
            elif not line.startswith('#'):
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < min_cols:
                    sys.stderr.write(
                        '{} Error: VCF record has fewer than {} columns.\n\n'.format(
                            timestamp(), min_cols
                        )
                    )
                    sys.exit(1)
                gt_pos, ad_pos, adf_pos, adr_pos = _parse_format_positions(cols[8])
                if adf_pos is None or adr_pos is None:
                    sys.stderr.write(
                        '{} Warning: No ADF/ADR fields in VCF; strand bias filtering will be skipped.\n'.format(
                            timestamp()
                        )
                    )
                break

    if not has_header:
        sys.stderr.write('{} Error: No #CHROM header line found in "{}".\n\n'.format(timestamp(), vcf_path))
        sys.exit(1)
    if gt_pos is None:
        sys.stderr.write('{} Error: No variant records found in "{}".\n\n'.format(timestamp(), vcf_path))
        sys.exit(1)

    vf = VariantFilter(min_depth, max_depth, min_snpindex, strand_bias, has_parent2=has_parent2)
    kept_records = []
    unique_pairs = set()
    last_fmt = None
    ann_found = 0
    total_records = 0
    discard_counts = {}
    kept_snps = 0
    kept_indels = 0
    qc_mq = []
    qc_parent_dp = []
    qc_parent2_dp = []
    qc_bulk1_dp = []
    qc_bulk2_dp = []
    qc_seen = 0

    try:
        with _open_vcf(vcf_path) as vcf:
            for line in vcf:
                if line.startswith('#'):
                    continue
                total_records += 1
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < min_cols:
                    discard_counts['malformed'] = discard_counts.get('malformed', 0) + 1
                    continue
                if cols[8] != last_fmt:
                    gt_pos, ad_pos, adf_pos, adr_pos = _parse_format_positions(cols[8])
                    last_fmt = cols[8]

                if ',' in cols[4]:
                    discard_counts['non_biallelic'] = discard_counts.get('non_biallelic', 0) + 1
                    continue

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
                    raise ValueError('FORMAT/sample mismatch in parent column.')
                if has_parent2 and len(p2_fields) <= max(gt_pos, ad_pos):
                    raise ValueError('FORMAT/sample mismatch in parent2 column.')
                if len(b1_fields) <= ad_pos or len(b2_fields) <= ad_pos:
                    raise ValueError('FORMAT/sample mismatch in bulk column.')

                adfr = None
                if adf_pos is not None and adr_pos is not None and len(p1_fields) > max(adf_pos, adr_pos):
                    adfr = (p1_fields[adf_pos], p1_fields[adr_pos])

                p2_adfr = None
                if has_parent2 and adf_pos is not None and adr_pos is not None and len(p2_fields) > max(adf_pos, adr_pos):
                    p2_adfr = (p2_fields[adf_pos], p2_fields[adr_pos])

                rec = vf.filter_genotypes(
                    p1_fields[gt_pos],
                    b1_fields[ad_pos],
                    b2_fields[ad_pos],
                    parent2_gt=p2_fields[gt_pos] if has_parent2 else None,
                )
                if rec['type'] != 'keep':
                    reason = rec.get('reason', 'other')
                    discard_counts[reason] = discard_counts.get(reason, 0) + 1
                    continue

                # Collect raw pre-depth-filter QC depths and INFO/MQ on informative biallelic sites
                qc_seen += 1
                mq_m = MQ_RE.search(cols[7])
                if mq_m:
                    _append_qc_cap(qc_mq, float(mq_m.group(1)), qc_seen)
                _append_qc_cap(qc_parent_dp, _parse_ad_sum(p1_fields[ad_pos]), qc_seen)
                _append_qc_cap(qc_bulk1_dp, rec['bulk1_ref_AD'] + rec['bulk1_alt_AD'], qc_seen)
                _append_qc_cap(qc_bulk2_dp, rec['bulk2_ref_AD'] + rec['bulk2_alt_AD'], qc_seen)
                if has_parent2:
                    _append_qc_cap(qc_parent2_dp, _parse_ad_sum(p2_fields[ad_pos]), qc_seen)

                rec = vf.filter_depth(
                    rec,
                    p1_fields[ad_pos],
                    parent2_ad=p2_fields[ad_pos] if has_parent2 else None,
                )
                if rec['type'] == 'keep':
                    rec = vf.filter_index(rec)
                if rec['type'] == 'keep':
                    rec = vf.filter_strand_bias(rec, adfr, parent2_adfr=p2_adfr)
                if rec['type'] != 'keep':
                    reason = rec.get('reason', 'other')
                    discard_counts[reason] = discard_counts.get(reason, 0) + 1
                    continue

                variant = 'snp' if (len(cols[3]) == 1 and len(cols[4]) == 1) else 'indel'
                if variant == 'snp':
                    kept_snps += 1
                else:
                    kept_indels += 1

                d1, d2 = rec['bulk1_depth'], rec['bulk2_depth']
                if n_bulk1 == n_bulk2 and d2 < d1:
                    d1, d2 = d2, d1
                unique_pairs.add((d1, d2))

                if has_annotation:
                    impact, found = _parse_impact(cols[7])
                    if found:
                        ann_found += 1
                else:
                    impact = None

                kept_records.append((
                    cols[0], int(cols[1]), variant, impact,
                    rec['bulk1_depth'], rec['bulk2_depth'], d1, d2,
                    rec['bulk1_SNPindex'], rec['bulk2_SNPindex'], rec['delta_SNPindex'],
                ))
    except Exception as exc:
        sys.stderr.write('{} Error: Failed to parse VCF records: {}\n\n'.format(timestamp(), exc))
        sys.exit(1)

    depth_qc = {
        'parent': _summarize_vals(qc_parent_dp),
        'bulk1': _summarize_vals(qc_bulk1_dp),
        'bulk2': _summarize_vals(qc_bulk2_dp),
    }
    if has_parent2 and qc_parent2_dp:
        depth_qc['parent2'] = _summarize_vals(qc_parent2_dp)

    filter_stats = {
        'total_vcf_records': total_records,
        'kept_variants': len(kept_records),
        'kept_snps': kept_snps,
        'kept_indels': kept_indels,
        'discard_reasons': discard_counts,
        'variant_qc': {
            'mq': _summarize_vals(qc_mq),
            'depths': depth_qc,
        },
    }
    _write_filter_summary(out_dir, filter_stats)

    if has_annotation and kept_records and ann_found == 0:
        sys.stderr.write(
            '{} Warning: No ANN annotations found in kept variants; assigned "MODIFIER".\n'.format(
                timestamp()
            )
        )

    snp_path = os.path.join(out_dir, 'snp_index.tsv')
    if not kept_records:
        open(snp_path, 'w').close()
        print(timestamp(), 'SNP-index calculation completed (0 variants kept).', flush=True)
        return False, filter_stats

    try:
        if method == 'exact':
            print(timestamp(), 'Computing exact analytical null thresholds (--null-method exact).', flush=True)
            thresholds = _exact_all_depths(
                sorted(unique_pairs), n_bulk1, n_bulk2, filial, min_snpindex, pop=pop
            )
        else:
            print(
                timestamp(),
                'Simulating Monte Carlo null thresholds (--null-method sim, N_rep={}, seed={}).'.format(n_rep, seed),
                flush=True,
            )
            thresholds = _simulate_all_depths(
                sorted(unique_pairs), n_bulk1, n_bulk2, filial, n_rep, min_snpindex,
                threads, pop=pop, seed=seed,
            )
    except (ValueError, MemoryError) as exc:
        sys.stderr.write('{} Error: {}\n\n'.format(timestamp(), exc))
        sys.exit(1)

    kept_records.sort(key=lambda r: (natural_chrom_key(r[0]), r[1]))
    with open(snp_path, 'w') as out_fh:
        for (chrom, pos1, variant, impact, b1_dp, b2_dp, d1, d2, b1_idx, b2_idx, delta) in kept_records:
            p99, p95 = thresholds[(d1, d2)]
            if has_annotation:
                out_fh.write('{}\t{}\t{}\t{}\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(
                    chrom, pos1, variant, impact, b1_dp, b2_dp, p99, p95, b1_idx, b2_idx, delta
                ))
            else:
                out_fh.write('{}\t{}\t{}\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(
                    chrom, pos1, variant, b1_dp, b2_dp, p99, p95, b1_idx, b2_idx, delta
                ))

    print(timestamp(), 'SNP-index calculation completed successfully.', flush=True)
    return True, filter_stats
