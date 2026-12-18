"""End-to-end orchestration for qtlseq (reads -> VCF) and qtlplot (VCF -> plots)."""

from dataclasses import asdict, dataclass, field, replace
import json
import os
import sys

import pandas as pd

import qtlseq
from qtlseq.align import align_sample, prepare_bam
from qtlseq.annotate import run_gff_annotation, run_legacy_snpeff
from qtlseq.autoparams import (
    CLASSIC_DEFAULTS,
    build_reproducible_command,
    is_auto,
    resolve_depth_bounds,
    resolve_fastp_params,
    resolve_min_contig_len,
    resolve_mpileup_max_depth,
    resolve_window_and_step,
    scan_vcf_depth_stats,
)
from qtlseq.calling import call_variants
from qtlseq.exec import check_tools, collect_tool_versions, timestamp
from qtlseq.index import compute_snp_index
from qtlseq.plotting import read_contig_lengths, render_plots
from qtlseq.preprocess import index_reference, trim_fastqs
from qtlseq.qc import (
    collect_bam_metrics,
    collect_fastq_metrics,
    compute_window_qc,
    diagnose_parameters,
    write_qc_outputs,
)
from qtlseq.window import (
    compute_sliding_windows,
    detect_candidate_regions,
    load_tables,
    snp_index_columns,
    write_candidate_variants,
    write_igv_tracks,
)


@dataclass
class PlotConfig:
    vcf: str
    out: str
    ref: str = None
    gff: str = None
    snpEff: str = None
    filial: int = 2
    n_bulk1: int = 20
    n_bulk2: int = 20
    threads: int = 2
    window: object = 'auto'
    step: object = 'auto'
    max_depth: object = 'auto'
    min_depth: object = 'auto'
    n_rep: int = 5000
    min_snpindex: float = None
    strand_bias: int = 7
    line_colors: str = '#D55E00,#009E73,#0072B2'
    dot_colors: str = '#56B4E9,#E69F00,#7C9BB8'
    fig_width: float = 6.1
    fig_height: float = 2.7
    white_space: float = 0.9
    out_format: str = 'png'
    igv: bool = False
    indel: bool = False
    has_parent2: bool = False
    pop: str = 'Fn'
    seed: int = 42
    null_method: str = 'exact'
    chroms: str = None
    max_contigs: int = 50
    min_contig_len: object = 'auto'
    dpi: int = 150
    min_mq: int = 40
    trim: bool = False
    trim_params: str = None
    no_auto_params: bool = False
    html_report: bool = True

    def __post_init__(self):
        if self.min_snpindex is None:
            self.min_snpindex = 0.0 if str(self.pop).upper() == 'BC' else 0.3


@dataclass
class PipelineConfig:
    ref: str
    parent: list
    bulk1: list
    bulk2: list
    n_bulk1: int
    n_bulk2: int
    out: str
    parent2: list = field(default_factory=list)
    filial: int = 2
    pop: str = 'Fn'
    threads: int = 2
    window: object = 'auto'
    step: object = 'auto'
    max_depth: object = 'auto'
    min_depth: object = 'auto'
    n_rep: int = 5000
    min_snpindex: float = None
    strand_bias: int = 7
    trim: object = None
    adapter: str = None
    trim_params: str = None
    gff: str = None
    snpEff: str = None
    line_colors: str = '#D55E00,#009E73,#0072B2'
    dot_colors: str = '#56B4E9,#E69F00,#7C9BB8'
    mem: str = '1G'
    min_mq: int = 40
    min_bq: int = 18
    adjust_mq: int = 50
    aligner: str = 'minibwa'
    minibwa_low_mem: bool = False
    skip_indels: bool = False
    skip_markdup: bool = False
    fig_width: float = 6.1
    fig_height: float = 2.7
    white_space: float = 0.9
    out_format: str = 'png'
    igv: bool = False
    indel: bool = False
    seed: int = 42
    null_method: str = 'exact'
    resume: bool = False
    chroms: str = None
    max_contigs: int = 50
    min_contig_len: object = 'auto'
    dpi: int = 150
    no_auto_params: bool = False
    html_report: bool = True

    def __post_init__(self):
        if self.min_snpindex is None:
            self.min_snpindex = 0.0 if str(self.pop).upper() == 'BC' else 0.3


def _split_inputs(items):
    fastqs = []
    bams = []
    for item in (items or ()):
        if ',' in item:
            fastqs.append(item)
        else:
            bams.append(item)
    return fastqs, bams


def _symlink_if_needed(src, dst, label, resume=False):
    if resume and os.path.lexists(dst):
        return
    try:
        os.symlink(os.path.abspath(src), dst)
    except OSError as exc:
        sys.stderr.write(
            '{} Error: Failed to link {} ("{}" -> "{}"): {}\n\n'.format(
                timestamp(), label, src, dst, exc
            )
        )
        sys.exit(1)


def _nonempty(path):
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _read_ref_len(ref_fasta):
    fai = '{}.fai'.format(ref_fasta)
    if not os.path.isfile(fai):
        return None
    total = 0
    with open(fai, 'r') as fh:
        for line in fh:
            cols = line.rstrip('\r\n').split('\t')
            if len(cols) >= 2:
                try:
                    total += int(cols[1])
                except ValueError:
                    pass
    return total or None


def _ref_index_ready(aligner, sym_ref, aligner_needed=True):
    if not _nonempty(sym_ref + '.fai'):
        return False
    if not aligner_needed:
        return True
    if not _nonempty('{}.{}.done'.format(sym_ref, aligner)):
        return False
    if aligner == 'minibwa':
        return _nonempty(sym_ref + '.mbw') and _nonempty(sym_ref + '.l2b')
    if aligner == 'bwa':
        return _nonempty(sym_ref + '.sa') and _nonempty(sym_ref + '.bwt') and _nonempty(sym_ref + '.pac')
    if aligner == 'bwa-mem2':
        return (
            _nonempty(sym_ref + '.bwt.2bit.64')
            and _nonempty(sym_ref + '.pac')
            and _nonempty(sym_ref + '.0123')
        )
    return False


def _bam_ready(out_dir, label):
    bam = os.path.join(out_dir, 'bam', '{}.bam'.format(label))
    return _nonempty(bam) and (_nonempty(bam + '.bai') or _nonempty(bam + '.csi'))


def _vcf_ready(out_dir, prefix):
    vcf = os.path.join(out_dir, 'vcf', '{}.vcf.gz'.format(prefix))
    return _nonempty(vcf) and (_nonempty(vcf + '.tbi') or _nonempty(vcf + '.csi'))


def _file_fingerprint(path):
    """Return path/size/mtime_ns metadata dict for an existing file, or None."""
    if not path:
        return None
    try:
        st = os.stat(path)
    except OSError:
        return None
    return {
        'path': os.path.abspath(path),
        'size': int(st.st_size),
        'mtime_ns': int(st.st_mtime_ns),
    }


def _input_fingerprints(sample_groups):
    """Collect input FASTQ and BAM fingerprints keyed by sample group label."""
    out = {}
    for label, fastqs, bams in sample_groups:
        fq_fps = []
        for pair in fastqs:
            r1, r2 = pair.split(',')
            fq_fps.append([_file_fingerprint(r1), _file_fingerprint(r2)])
        bam_fps = [_file_fingerprint(b) for b in bams]
        out[label] = {'fastqs': fq_fps, 'bams': bam_fps}
    return out


def _invalidate_vcf_artifacts(out_dir, prefix):
    """Remove existing VCF and index files when upstream BAMs were rebuilt."""
    vcf_dir = os.path.join(out_dir, 'vcf')
    removed = False
    for name in (
        '{}.vcf.gz'.format(prefix),
        '{}.vcf.gz.tbi'.format(prefix),
        '{}.vcf.gz.csi'.format(prefix),
        '{}.annotated.vcf.gz'.format(prefix),
        '{}.annotated.vcf.gz.tbi'.format(prefix),
        '{}.annotated.vcf.gz.csi'.format(prefix),
    ):
        p = os.path.join(vcf_dir, name)
        if os.path.lexists(p):
            os.remove(p)
            removed = True
    return removed


def _check_and_save_resume_state(out_dir, state, has_fastqs, resume):
    state_path = os.path.join(out_dir, 'logs', '.cache', 'pipeline_state.json')
    os.makedirs(os.path.dirname(state_path), exist_ok=True)
    any_bam = any(
        os.path.isfile(os.path.join(out_dir, 'bam', '{}.bam'.format(lbl)))
        for lbl in ('parent', 'parent2', 'bulk1', 'bulk2')
    )
    has_vcf = _vcf_ready(out_dir, 'qtlseq')
    prev = {}
    if resume:
        if not os.path.isfile(state_path):
            if any_bam or has_vcf:
                sys.stderr.write(
                    '{} Error: Cannot --resume existing BAM/VCF outputs without "{}" (state file missing or corrupted). '
                    'Remove stale BAM/VCF files or use a new output directory.\n\n'.format(timestamp(), state_path)
                )
                sys.exit(1)
        else:
            try:
                with open(state_path, 'r') as fh:
                    prev = json.load(fh)
            except Exception:
                prev = {}
            if not isinstance(prev, dict) or not prev:
                if any_bam or has_vcf:
                    sys.stderr.write(
                        '{} Error: Cannot --resume existing BAM/VCF outputs with unreadable "{}". '
                        'Remove stale BAM/VCF files or use a new output directory.\n\n'.format(timestamp(), state_path)
                    )
                    sys.exit(1)
            else:
                if prev.get('mode') != state['mode']:
                    sys.stderr.write(
                        '{} Error: Cannot --resume with different sample layout ("{}" -> "{}"). '
                        'Use a new output directory.\n\n'.format(timestamp(), prev.get('mode'), state['mode'])
                    )
                    sys.exit(1)
                if 'ref' in prev and prev.get('ref') != state.get('ref'):
                    sys.stderr.write(
                        '{} Error: Cannot --resume with different reference FASTA. '
                        'Use a new output directory.\n\n'.format(timestamp())
                    )
                    sys.exit(1)
                if any_bam:
                    if 'inputs' in prev and prev.get('inputs') != state.get('inputs'):
                        sys.stderr.write(
                            '{} Error: Cannot --resume existing BAMs with modified or different input FASTQ/BAM files. '
                            'Remove stale BAMs or use a new output directory.\n\n'.format(timestamp())
                        )
                        sys.exit(1)
                    for trim_key in ('trim', 'trim_params', 'adapter', 'no_auto_params'):
                        if trim_key in prev and prev.get(trim_key) != state.get(trim_key):
                            sys.stderr.write(
                                '{} Error: Cannot --resume existing BAMs with changed "{}" ({} -> {}). '
                                'Remove stale BAMs or use a new output directory.\n\n'.format(
                                    timestamp(), trim_key, prev.get(trim_key), state.get(trim_key)
                                )
                            )
                            sys.exit(1)
                    if bool(prev.get('skip_markdup', False)) != bool(state.get('skip_markdup', False)):
                        sys.stderr.write(
                            '{} Error: Cannot --resume existing BAMs with changed "skip_markdup" ({} -> {}). '
                            'Remove stale BAMs or use a new output directory.\n\n'.format(
                                timestamp(), bool(prev.get('skip_markdup', False)), bool(state.get('skip_markdup', False))
                            )
                        )
                        sys.exit(1)
                if has_fastqs and any_bam and prev.get('aligner') != state['aligner']:
                    sys.stderr.write(
                        '{} Error: Cannot --resume existing BAMs with different --aligner ("{}" -> "{}").\n\n'.format(
                            timestamp(), prev.get('aligner'), state['aligner']
                        )
                    )
                    sys.exit(1)
                if has_vcf:
                    for key in ('min_mq', 'min_bq', 'adjust_mq', 'skip_indels', 'max_depth'):
                        if prev.get(key) != state.get(key):
                            sys.stderr.write(
                                '{} Error: Cannot --resume existing VCF with changed "{}" ({} -> {}). '
                                'Remove "vcf/qtlseq.vcf.gz*" or choose a new output directory.\n\n'.format(
                                    timestamp(), key, prev.get(key), state.get(key)
                                )
                            )
                            sys.exit(1)
                if 'resolved_trim_by_sample' in prev and 'resolved_trim_by_sample' not in state:
                    state['resolved_trim_by_sample'] = prev['resolved_trim_by_sample']

    with open(state_path, 'w') as fh:
        json.dump(state, fh, indent=2)
    return prev


def _assemble_qc(cfg, filter_stats, upstream_qc=None, window_qc=None, auto_meta=None):
    upstream = upstream_qc or {}
    meta = auto_meta or {}
    auto_recs = meta.get('auto_recommendations') or {}
    qc_data = {
        'ref_len_bp': upstream.get('ref_len_bp'),
        'n_contigs': meta.get('n_contigs'),
        'contig_n50_bp': auto_recs.get('contig_n50_bp'),
        'median_chr_bp': auto_recs.get('median_chr_bp'),
        'fastq': upstream.get('fastq', []),
        'bam': upstream.get('bam', {}),
        'resolved_parameters': meta.get('parameters_resolved', {}),
        'auto_parameter_reasons': meta.get('auto_parameter_reasons', {}),
        'filter_summary': {k: v for k, v in filter_stats.items() if k != 'variant_qc'},
        'variant': filter_stats.get('variant_qc', {}),
        'window': window_qc or {},
    }
    qc_data['diagnostics'] = diagnose_parameters(qc_data, asdict(cfg), tool='qtlseq', auto_meta=meta)
    return qc_data


def run_plot_pipeline(cfg: PlotConfig, upstream_qc=None):
    """Run downstream QTL-seq annotation, SNP-index, smoothing, candidate exports, and plots."""
    if cfg.snpEff is not None:
        check_tools(['snpEff'], 'QTL-plot')

    if upstream_qc is None and os.path.isdir(cfg.out):
        print(timestamp(), 'Output directory already exists: "{}"'.format(cfg.out), flush=True)

    tables_dir = os.path.join(cfg.out, 'tables')
    candidates_dir = os.path.join(cfg.out, 'candidates')
    plots_dir = os.path.join(cfg.out, 'plots')
    qc_dir = os.path.join(cfg.out, 'qc')
    vcf_dir = os.path.join(cfg.out, 'vcf')
    os.makedirs(cfg.out, exist_ok=True)
    os.makedirs(tables_dir, exist_ok=True)
    os.makedirs(qc_dir, exist_ok=True)

    active_vcf = cfg.vcf
    has_annotation = False
    ann_stats = {}
    if cfg.gff is not None:
        os.makedirs(vcf_dir, exist_ok=True)
        active_vcf = run_gff_annotation(cfg.vcf, cfg.ref, cfg.gff, vcf_dir, 'qtlseq', stats_out=ann_stats)
        has_annotation = True
    elif cfg.snpEff is not None:
        os.makedirs(vcf_dir, exist_ok=True)
        active_vcf = run_legacy_snpeff(cfg.vcf, cfg.snpEff, vcf_dir, 'qtlseq', log_root=cfg.out)
        has_annotation = True

    resolved_seed = 42 if cfg.seed is None else int(cfg.seed)
    reason_seed = 'auto default (42)' if cfg.seed is None else 'user-specified (default 42)' if resolved_seed == 42 else 'user-specified'

    pre_depth_stats = {}
    if (is_auto(cfg.min_depth) or is_auto(cfg.max_depth)) and not cfg.no_auto_params:
        pre_depth_stats = scan_vcf_depth_stats(active_vcf, has_parent2=cfg.has_parent2)
    res_min_depth, reason_min_d, res_max_depth, reason_max_d, _ = resolve_depth_bounds(
        cfg.min_depth, cfg.max_depth, pre_depth_stats, no_auto_params=cfg.no_auto_params
    )
    if is_auto(cfg.min_depth) and not cfg.no_auto_params:
        print(timestamp(), 'Auto-parameter: -d / --min-depth -> {} ({}).'.format(res_min_depth, reason_min_d), flush=True)
    if is_auto(cfg.max_depth) and not cfg.no_auto_params:
        print(timestamp(), 'Auto-parameter: -D / --max-depth -> {} ({}).'.format(res_max_depth, reason_max_d), flush=True)

    has_result, filter_stats = compute_snp_index(
        vcf_path=active_vcf,
        out_dir=tables_dir,
        filial=cfg.filial,
        n_bulk1=cfg.n_bulk1,
        n_bulk2=cfg.n_bulk2,
        n_rep=cfg.n_rep,
        min_depth=res_min_depth,
        max_depth=res_max_depth,
        min_snpindex=cfg.min_snpindex,
        strand_bias=cfg.strand_bias,
        has_annotation=has_annotation,
        threads=cfg.threads,
        has_parent2=cfg.has_parent2,
        pop=cfg.pop,
        seed=resolved_seed,
        null_method=cfg.null_method,
    )

    full_depth_stats = (filter_stats.get('variant_qc') or {}).get('depths') or pre_depth_stats
    _, _, _, _, full_depth_rec = resolve_depth_bounds('auto', 'auto', full_depth_stats, no_auto_params=False)
    contig_lengths = read_contig_lengths(active_vcf)
    res_mcl, reason_mcl, rec_mcl = resolve_min_contig_len(
        cfg.min_contig_len, contig_lengths, no_auto_params=cfg.no_auto_params
    )

    if has_result:
        snp_preview_path = os.path.join(tables_dir, 'snp_index.tsv')
        snp_preview_df = pd.read_csv(
            snp_preview_path,
            sep='\t',
            names=snp_index_columns(has_annotation),
            dtype={'CHROM': str},
            keep_default_na=False,
            na_values=['', 'nan', 'NaN', 'NAN'],
        )
        res_window, reason_w, res_step, reason_s, win_rec = resolve_window_and_step(
            cfg.window,
            cfg.step,
            snp_preview_df,
            contig_lengths,
            tool='qtlseq',
            include_indel=cfg.indel,
            no_auto_params=cfg.no_auto_params,
        )
        if is_auto(cfg.window) and not cfg.no_auto_params:
            print(timestamp(), 'Auto-parameter: -w / --window -> {} kb ({}).'.format(res_window, reason_w), flush=True)
        if is_auto(cfg.step) and not cfg.no_auto_params:
            print(timestamp(), 'Auto-parameter: -s / --step -> {} kb ({}).'.format(res_step, reason_s), flush=True)
        if is_auto(cfg.min_contig_len) and not cfg.no_auto_params:
            print(timestamp(), 'Auto-parameter: --min-contig-len -> {} ({}).'.format(res_mcl, reason_mcl), flush=True)
        has_windows = compute_sliding_windows(
            out_dir=tables_dir,
            window_kb=res_window,
            step_kb=res_step,
            include_indel=cfg.indel,
            has_annotation=has_annotation,
        )
    else:
        res_window = CLASSIC_DEFAULTS['window'] if (is_auto(cfg.window) or cfg.no_auto_params) else int(cfg.window)
        res_step = CLASSIC_DEFAULTS['step'] if (is_auto(cfg.step) or cfg.no_auto_params) else int(cfg.step)
        reason_w = reason_s = 'fallback (0 variants kept)'
        win_rec = {'rec_window_kb': res_window, 'rec_step_kb': res_step, 'median_chr_bp': None, 'variants_per_mb': 0.0}
        has_windows = False

    resolved_cfg = replace(
        cfg,
        min_depth=res_min_depth,
        max_depth=res_max_depth,
        window=res_window,
        step=res_step,
        min_contig_len=res_mcl,
        seed=resolved_seed,
    )
    trim_auto = (upstream_qc or {}).get('auto_trim') or {}
    requested_params = {
        'min_depth': cfg.min_depth,
        'max_depth': cfg.max_depth,
        'window': cfg.window,
        'step': cfg.step,
        'min_contig_len': cfg.min_contig_len,
        'seed': cfg.seed,
        'null_method': cfg.null_method,
        'trim': cfg.trim,
        'trim_params': cfg.trim_params,
        'no_auto_params': cfg.no_auto_params,
    }
    resolved_params = {
        'min_depth': res_min_depth,
        'max_depth': res_max_depth,
        'window': res_window,
        'step': res_step,
        'min_contig_len': res_mcl,
        'seed': resolved_seed,
        'null_method': cfg.null_method,
        'trim': bool(cfg.trim),
        'trim_params': trim_auto.get('trim_params', cfg.trim_params),
    }
    auto_reasons = {
        'min_depth': reason_min_d,
        'max_depth': reason_max_d,
        'window': reason_w,
        'step': reason_s,
        'min_contig_len': reason_mcl,
        'seed': reason_seed,
    }
    trim_by_sample = (upstream_qc or {}).get('trim_params_by_sample') or {}
    if trim_by_sample:
        resolved_params['trim_params_by_sample'] = {
            sid: info.get('trim_params', '')
            for sid, info in trim_by_sample.items()
        }
    unique_trim = {v.get('trim_params') for v in trim_by_sample.values() if v.get('trim_params')}
    if len(unique_trim) > 1:
        auto_reasons['trim_params'] = '; '.join(
            '{}: {} ({})'.format(sid, info.get('trim_params', ''), info.get('reason', ''))
            for sid, info in trim_by_sample.items()
        )
    elif trim_auto.get('reason'):
        auto_reasons['trim_params'] = trim_auto['reason']

    auto_recommendations = {}
    auto_recommendations.update(full_depth_rec)
    auto_recommendations.update(win_rec)
    auto_recommendations['rec_min_contig_len'] = rec_mcl

    repro_cmd = build_reproducible_command(resolved_cfg, resolved_params)
    auto_meta = {
        'n_contigs': len(contig_lengths),
        'parameters_requested': requested_params,
        'parameters_resolved': resolved_params,
        'auto_parameter_reasons': auto_reasons,
        'auto_recommendations': auto_recommendations,
        'reproducible_command': repro_cmd,
    }
    print(
        timestamp(),
        'Resolved parameters: -d {} -D {} -w {} -s {} --min-contig-len {} --null-method {} --seed {}.'.format(
            res_min_depth, res_max_depth, res_window, res_step, res_mcl, cfg.null_method, resolved_seed
        ),
        flush=True,
    )

    clean_filter_stats = {k: v for k, v in filter_stats.items() if k != 'variant_qc'}
    summary = {
        'tool': 'qtlseq',
        'version': qtlseq.__version__,
        'command': list(sys.argv),
        'parameters': asdict(resolved_cfg),
        'parameters_requested': requested_params,
        'parameters_resolved': resolved_params,
        'auto_parameter_reasons': auto_reasons,
        'reproducible_command': repro_cmd,
        'filter_summary': clean_filter_stats,
        'n_variants_kept': filter_stats['kept_variants'],
        'n_windows': 0,
        'candidate_regions': [],
        'top_candidates': [],
        'qc': {},
    }
    if (upstream_qc or {}).get('tool_versions'):
        summary['tool_versions'] = upstream_qc['tool_versions']
    if (upstream_qc or {}).get('upstream_parameters'):
        summary['upstream_parameters'] = upstream_qc['upstream_parameters']
    if ann_stats:
        summary['annotation_stats'] = ann_stats

    if not (has_result and has_windows):
        print(timestamp(), 'No variants passed filtering; skipping plot generation.', flush=True)
        qc_data = _assemble_qc(resolved_cfg, filter_stats, upstream_qc=upstream_qc, window_qc={}, auto_meta=auto_meta)
        write_qc_outputs(qc_dir, qc_data)
        summary['qc'] = qc_data
        with open(os.path.join(cfg.out, 'summary.json'), 'w') as fh:
            json.dump(summary, fh, indent=2)
        return summary

    snp_df, win_df = load_tables(tables_dir, has_annotation=has_annotation)
    if snp_df.empty or win_df.empty:
        print(timestamp(), 'No records remained after smoothing; skipping plot generation.', flush=True)
        qc_data = _assemble_qc(resolved_cfg, filter_stats, upstream_qc=upstream_qc, window_qc={}, auto_meta=auto_meta)
        write_qc_outputs(qc_dir, qc_data)
        summary['qc'] = qc_data
        with open(os.path.join(cfg.out, 'summary.json'), 'w') as fh:
            json.dump(summary, fh, indent=2)
        return summary

    summary['n_windows'] = int(len(win_df))

    # Write candidate tables and QC reports before rendering plots
    os.makedirs(candidates_dir, exist_ok=True)
    os.makedirs(plots_dir, exist_ok=True)
    summary['candidate_regions'] = detect_candidate_regions(
        candidates_dir, snp_df, win_df, res_window,
        contig_lengths=contig_lengths, include_indel=cfg.indel,
    )
    summary['top_candidates'] = write_candidate_variants(
        candidates_dir, snp_df, active_vcf, has_annotation=has_annotation
    )
    if cfg.igv:
        write_igv_tracks(tables_dir, snp_df, win_df)

    win_qc = compute_window_qc(snp_df, win_df, res_window, tool='qtlseq', include_indel=cfg.indel)
    qc_data = _assemble_qc(resolved_cfg, filter_stats, upstream_qc=upstream_qc, window_qc=win_qc, auto_meta=auto_meta)
    write_qc_outputs(qc_dir, qc_data)
    summary['qc'] = qc_data

    with open(os.path.join(cfg.out, 'summary.json'), 'w') as fh:
        json.dump(summary, fh, indent=2)

    print(timestamp(), 'Generating plots.', flush=True)
    try:
        render_plots(
            out_dir=plots_dir,
            vcf_path=active_vcf,
            snp_index_df=snp_df,
            sliding_window_df=win_df,
            line_colors=cfg.line_colors,
            dot_colors=cfg.dot_colors,
            fig_width=cfg.fig_width,
            fig_height=cfg.fig_height,
            white_space=cfg.white_space,
            out_format=cfg.out_format,
            include_indel=cfg.indel,
            has_annotation=has_annotation,
            chroms=cfg.chroms,
            min_contig_len=res_mcl,
            max_contigs=cfg.max_contigs,
            dpi=cfg.dpi,
        )
    except Exception as exc:
        sys.stderr.write('{} Error: Plot generation failed: {}\n\n'.format(timestamp(), exc))
        sys.exit(1)

    if cfg.html_report:
        try:
            from qtlseq._viewer.report import build_offline_html
            report_path = build_offline_html(
                out_dir=cfg.out,
                output_html=os.path.join(cfg.out, 'report.html'),
                gff_path=cfg.gff,
                vcf_path=active_vcf,
                contig_lengths=contig_lengths,
            )
            print(timestamp(), 'Interactive HTML report written to "{}".'.format(report_path), flush=True)
        except Exception as exc:
            sys.stderr.write('{} Warning: Failed to generate interactive report.html: {}\n'.format(timestamp(), exc))

    return summary


def run_full_pipeline(cfg: PipelineConfig):
    """Run full QTL-seq pipeline from reference indexing through plotting."""
    parent_fq, parent_bam = _split_inputs(cfg.parent)
    parent2_fq, parent2_bam = _split_inputs(cfg.parent2)
    bulk1_fq, bulk1_bam = _split_inputs(cfg.bulk1)
    bulk2_fq, bulk2_bam = _split_inputs(cfg.bulk2)
    has_parent2 = bool(parent2_fq or parent2_bam)
    has_fastqs = bool(parent_fq or parent2_fq or bulk1_fq or bulk2_fq)
    effective_trim = bool(has_fastqs) if cfg.trim is None else bool(cfg.trim and has_fastqs)

    required = ['samtools', 'bcftools', 'tabix']
    if has_fastqs:
        required.insert(0, cfg.aligner)
    if effective_trim and has_fastqs:
        required.append('fastp')
    if cfg.snpEff is not None:
        required.append('snpEff')
    check_tools(required, 'QTL-seq')

    dirs = [
        cfg.out,
        os.path.join(cfg.out, 'logs'),
        os.path.join(cfg.out, 'logs', '.cache'),
        os.path.join(cfg.out, 'ref'),
        os.path.join(cfg.out, 'bam'),
        os.path.join(cfg.out, 'vcf'),
    ]
    if effective_trim and has_fastqs:
        dirs.insert(3, os.path.join(cfg.out, 'fastq'))
        dirs.insert(4, os.path.join(cfg.out, 'qc', 'fastp'))
    for path in dirs:
        os.makedirs(path, exist_ok=True)

    bam_min_depth = 8 if is_auto(cfg.min_depth) else int(cfg.min_depth)
    bam_max_depth = 250 if is_auto(cfg.max_depth) else int(cfg.max_depth)

    sample_groups = [('parent', parent_fq, parent_bam)]
    if has_parent2:
        sample_groups.append(('parent2', parent2_fq, parent2_bam))
    sample_groups.extend([
        ('bulk1', bulk1_fq, bulk1_bam),
        ('bulk2', bulk2_fq, bulk2_bam),
    ])

    state = {
        'mode': '2-parent' if has_parent2 else '1-parent',
        'aligner': cfg.aligner,
        'ref': _file_fingerprint(cfg.ref),
        'inputs': _input_fingerprints(sample_groups),
        'trim': effective_trim,
        'trim_params': cfg.trim_params,
        'adapter': _file_fingerprint(cfg.adapter) if cfg.adapter else None,
        'no_auto_params': cfg.no_auto_params,
        'min_mq': cfg.min_mq,
        'min_bq': cfg.min_bq,
        'adjust_mq': cfg.adjust_mq,
        'skip_indels': cfg.skip_indels,
        'skip_markdup': bool(cfg.skip_markdup),
        'max_depth': cfg.max_depth,
    }
    prev_state = _check_and_save_resume_state(cfg.out, state, has_fastqs=has_fastqs, resume=cfg.resume)

    sym_ref = os.path.join(cfg.out, 'ref', os.path.basename(cfg.ref))
    _symlink_if_needed(cfg.ref, sym_ref, 'Reference FASTA', resume=cfg.resume)

    if cfg.resume and _ref_index_ready(cfg.aligner, sym_ref, aligner_needed=has_fastqs):
        print(timestamp(), 'Skipping reference indexing (--resume).', flush=True)
    else:
        idx_desc = cfg.aligner if has_fastqs else 'samtools faidx only'
        print(timestamp(), 'Indexing reference FASTA ({}).'.format(idx_desc), flush=True)
        index_reference(
            cfg.aligner,
            sym_ref,
            cfg.out,
            cfg.threads,
            low_mem=cfg.minibwa_low_mem,
            aligner_needed=has_fastqs,
        )

    ref_len_bp = _read_ref_len(sym_ref)
    final_bams = []
    fastq_qc_list = []
    bam_qc_dict = {}
    last_trim_info = {}
    trim_info_by_sample = {}
    saved_trim_map = (prev_state.get('resolved_trim_by_sample') or {}) if isinstance(prev_state, dict) else {}
    any_bam_rebuilt = False

    for label, fastqs, bams in sample_groups:
        out_bam = os.path.join(cfg.out, 'bam', '{}.bam'.format(label))
        bam_already_ready = cfg.resume and _bam_ready(cfg.out, label)

        if bam_already_ready:
            print(timestamp(), 'Skipping BAM preparation for {} (--resume).'.format(label), flush=True)
            for idx, pair in enumerate(fastqs):
                r1, r2 = pair.split(',')
                sample_id = '{}.0{:03d}'.format(label, idx)
                fjson = os.path.join(cfg.out, 'qc', 'fastp', '{}.json'.format(sample_id))
                fq_m = collect_fastq_metrics(
                    r1, r2, sample_id, label,
                    fastp_json=fjson if (effective_trim and os.path.isfile(fjson)) else None,
                    ref_len_bp=ref_len_bp,
                )
                if effective_trim:
                    saved = saved_trim_map.get(sample_id)
                    if isinstance(saved, dict) and saved.get('trim_params'):
                        tp = saved['trim_params']
                        tr = saved.get('reason', 'resumed from pipeline_state')
                    elif os.path.isfile(r1) and os.path.isfile(r2):
                        tp, tr = resolve_fastp_params(
                            r1, r2, cfg.trim_params, no_auto_params=cfg.no_auto_params, adapter=cfg.adapter
                        )
                    else:
                        tp = cfg.trim_params or ''
                        tr = 'resumed (original FASTQs unavailable)'
                    last_trim_info = {'trim_params': tp, 'reason': tr}
                    trim_info_by_sample[sample_id] = last_trim_info
                    fq_m['trim_params'] = tp
                    fq_m['trim_reason'] = tr
                fastq_qc_list.append(fq_m)
        else:
            any_bam_rebuilt = True
            chunk_bams = []
            for idx, bam in enumerate(bams):
                dst_bam = os.path.join(cfg.out, 'bam', '{}.1{:03d}.bam'.format(label, idx))
                _symlink_if_needed(bam, dst_bam, '{} BAM'.format(label), resume=cfg.resume)
                chunk_bams.append(dst_bam)

            for idx, pair in enumerate(fastqs):
                r1, r2 = pair.split(',')
                sample_id = '{}.0{:03d}'.format(label, idx)
                fjson = None
                if effective_trim:
                    eff_trim_params, trim_reason = resolve_fastp_params(
                        r1, r2, cfg.trim_params, no_auto_params=cfg.no_auto_params, adapter=cfg.adapter
                    )
                    last_trim_info = {'trim_params': eff_trim_params, 'reason': trim_reason}
                    trim_info_by_sample[sample_id] = last_trim_info
                    if cfg.trim_params is None and not cfg.no_auto_params:
                        print(
                            timestamp(),
                            'Auto-parameter: --trim-params ({}) -> "{}" ({}).'.format(
                                sample_id, eff_trim_params, trim_reason
                            ),
                            flush=True,
                        )
                    print(timestamp(), 'Trimming {} ({}) with fastp.'.format(label, sample_id), flush=True)
                    r1_t, r2_t = trim_fastqs(
                        r1, r2, cfg.out, sample_id, cfg.threads,
                        adapter=cfg.adapter, trim_params=eff_trim_params,
                    )
                    fjson = os.path.join(cfg.out, 'qc', 'fastp', '{}.json'.format(sample_id))
                    fq_m = collect_fastq_metrics(r1, r2, sample_id, label, fastp_json=fjson, ref_len_bp=ref_len_bp)
                    fq_m['trim_params'] = eff_trim_params
                    fq_m['trim_reason'] = trim_reason
                    fastq_qc_list.append(fq_m)
                    r1, r2 = r1_t, r2_t
                else:
                    fastq_qc_list.append(
                        collect_fastq_metrics(r1, r2, sample_id, label, fastp_json=None, ref_len_bp=ref_len_bp)
                    )
                print(timestamp(), 'Aligning {} ({}) with {}.'.format(label, sample_id, cfg.aligner), flush=True)
                chunk_bams.append(
                    align_sample(cfg.aligner, sym_ref, r1, r2, cfg.out, sample_id, cfg.threads, cfg.mem)
                )

            if cfg.skip_markdup:
                print(timestamp(), 'Preparing sorted BAM (skipping markdup) for {}.'.format(label), flush=True)
            else:
                print(timestamp(), 'Preparing sorted deduplicated BAM for {}.'.format(label), flush=True)
            out_bam = prepare_bam(
                cfg.out, label, cfg.threads, cfg.mem, chunk_bams=chunk_bams, skip_markdup=cfg.skip_markdup
            )

        final_bams.append(out_bam)
        bam_qc_dict[label] = collect_bam_metrics(
            out_bam,
            label,
            threads=cfg.threads,
            min_mq=cfg.min_mq,
            min_depth=bam_min_depth,
            max_depth=bam_max_depth,
            markdup_stats_path=None if cfg.skip_markdup else os.path.join(cfg.out, 'logs', '.cache', '{}.markdup.stats'.format(label)),
            prefilter_stats_path=os.path.join(cfg.out, 'logs', '.cache', '{}.prefilter.flagstat.json'.format(label)),
            cache_path=os.path.join(cfg.out, 'logs', '.cache', '{}.bam_qc.json'.format(label)),
            skip_markdup=cfg.skip_markdup,
        )

    if trim_info_by_sample:
        state['resolved_trim_by_sample'] = trim_info_by_sample
        state_path = os.path.join(cfg.out, 'logs', '.cache', 'pipeline_state.json')
        try:
            with open(state_path, 'w') as fh:
                json.dump(state, fh, indent=2)
        except OSError:
            pass

    mpileup_max_depth = resolve_mpileup_max_depth(cfg.max_depth, bam_qc_dict, no_auto_params=cfg.no_auto_params)
    vcf_path = os.path.join(cfg.out, 'vcf', 'qtlseq.vcf.gz')
    if any_bam_rebuilt and _vcf_ready(cfg.out, 'qtlseq'):
        print(timestamp(), 'Upstream BAM(s) rebuilt; invalidating stale VCF artifacts.', flush=True)
        _invalidate_vcf_artifacts(cfg.out, 'qtlseq')

    if cfg.resume and not any_bam_rebuilt and _vcf_ready(cfg.out, 'qtlseq'):
        print(timestamp(), 'Skipping variant calling (--resume).', flush=True)
    else:
        print(timestamp(), 'Calling biallelic variants with bcftools.', flush=True)
        vcf_path = call_variants(
            out_dir=cfg.out,
            ref_fasta=sym_ref,
            bam_inputs=final_bams,
            prefix='qtlseq',
            threads=cfg.threads,
            min_mq=cfg.min_mq,
            min_bq=cfg.min_bq,
            adjust_mq=cfg.adjust_mq,
            skip_indels=cfg.skip_indels,
            max_depth=mpileup_max_depth,
        )

    plot_cfg = PlotConfig(
        vcf=vcf_path,
        out=cfg.out,
        ref=sym_ref,
        gff=cfg.gff,
        snpEff=cfg.snpEff,
        filial=cfg.filial,
        n_bulk1=cfg.n_bulk1,
        n_bulk2=cfg.n_bulk2,
        threads=cfg.threads,
        window=cfg.window,
        step=cfg.step,
        max_depth=cfg.max_depth,
        min_depth=cfg.min_depth,
        n_rep=cfg.n_rep,
        min_snpindex=cfg.min_snpindex,
        strand_bias=cfg.strand_bias,
        line_colors=cfg.line_colors,
        dot_colors=cfg.dot_colors,
        fig_width=cfg.fig_width,
        fig_height=cfg.fig_height,
        white_space=cfg.white_space,
        out_format=cfg.out_format,
        igv=cfg.igv,
        indel=cfg.indel,
        has_parent2=has_parent2,
        pop=cfg.pop,
        seed=cfg.seed,
        null_method=cfg.null_method,
        chroms=cfg.chroms,
        max_contigs=cfg.max_contigs,
        min_contig_len=cfg.min_contig_len,
        dpi=cfg.dpi,
        min_mq=cfg.min_mq,
        trim=effective_trim,
        trim_params=last_trim_info.get('trim_params', cfg.trim_params),
        no_auto_params=cfg.no_auto_params,
        html_report=cfg.html_report,
    )
    upstream_qc = {
        'ref_len_bp': ref_len_bp,
        'fastq': fastq_qc_list,
        'bam': bam_qc_dict,
        'auto_trim': last_trim_info,
        'trim_params_by_sample': trim_info_by_sample,
        'tool_versions': collect_tool_versions(required),
        'upstream_parameters': {
            'aligner': cfg.aligner,
            'min_mq': cfg.min_mq,
            'min_bq': cfg.min_bq,
            'adjust_mq': cfg.adjust_mq,
            'skip_indels': cfg.skip_indels,
            'skip_markdup': bool(cfg.skip_markdup),
        },
    }
    return run_plot_pipeline(plot_cfg, upstream_qc=upstream_qc)
