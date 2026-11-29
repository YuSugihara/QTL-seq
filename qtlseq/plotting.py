"""Per-chromosome and genome-wide Manhattan plotting for QTL-seq."""

import gzip
import os
import re
import sys
import warnings

import matplotlib
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qtlseq.index import natural_chrom_key

VECTOR_FORMATS = {'pdf', 'svg', 'svgz', 'eps', 'ps', 'pgf'}
MAX_RASTER_DIM_PX = 28000


def read_contig_lengths(vcf_path):
    """Parse ##contig lengths from VCF header without scanning variant records."""
    if not vcf_path or not os.path.isfile(vcf_path):
        return {}
    opener = gzip.open if (vcf_path.endswith('.gz') or vcf_path.endswith('.bgz')) else open
    lengths = {}
    with opener(vcf_path, 'rt') as vcf_fh:
        for line in vcf_fh:
            if line.startswith('#CHROM') or not line.startswith('#'):
                break
            if line.startswith('##contig'):
                id_m = re.search(r'ID=([^,>]+)', line)
                len_m = re.search(r'length=(\d+)', line)
                if id_m and len_m:
                    lengths[id_m.group(1)] = int(len_m.group(1))
    return lengths


def filter_and_select_contigs(snp_df, win_df, vcf_path, chroms=None, min_contig_len=0, max_contigs=50):
    """Filter contigs by --chroms / --min-contig-len and cap to --max-contigs longest."""
    contig_lengths = read_contig_lengths(vcf_path)
    present = list(win_df['CHROM'].unique())
    max_pos_bp = (snp_df.groupby('CHROM', sort=False)['POSI'].max() * 1_000_000.0).to_dict()

    def est_len(c):
        return contig_lengths.get(c, float(max_pos_bp.get(c, 0.0) or 0.0))

    if chroms:
        requested = [c.strip() for c in chroms.split(',') if c.strip()] if isinstance(chroms, str) else list(chroms)
        present = [c for c in requested if c in set(present)]
        if not present:
            raise RuntimeError('None of the requested --chroms matched contigs in sliding_window.tsv.')

    if min_contig_len and min_contig_len > 0:
        present = [c for c in present if est_len(c) >= min_contig_len]
        if not present:
            raise RuntimeError('No contigs remained after applying --min-contig-len {}.'.format(min_contig_len))

    if max_contigs and len(present) > max_contigs:
        sys.stderr.write(
            '!!WARNING!! Plotting top {} longest contigs (of {} matching contigs).\n'.format(
                max_contigs, len(present)
            )
        )
        present = sorted(present, key=est_len, reverse=True)[:max_contigs]
        if not chroms:
            present = sorted(present, key=natural_chrom_key)

    keep = set(present)
    return present, snp_df[snp_df['CHROM'].isin(keep)], win_df[win_df['CHROM'].isin(keep)]


def _effective_dpi(fig, requested_dpi, is_vector):
    if is_vector:
        return None
    dpi = max(40, int(requested_dpi))
    w_in, h_in = fig.get_size_inches()
    max_in = max(float(w_in), float(h_in))
    if max_in * dpi > MAX_RASTER_DIM_PX:
        safe_dpi = max(40, int(MAX_RASTER_DIM_PX / max_in))
        sys.stderr.write(
            '!!WARNING!! Clamping DPI from {} to {} to prevent oversized image errors ({:.1f} in).\n'.format(
                dpi, safe_dpi, max_in
            )
        )
        return safe_dpi
    return dpi


def _grid_dims(n_chr):
    if n_chr == 1:
        return (1, 1)
    if n_chr == 2:
        return (1, 2)
    if n_chr % 2 == 0:
        return (2, n_chr // 2)
    return (2, n_chr // 2 + 1)


def _chr_label(chr_name):
    return 'Chr {}'.format(chr_name) if str(chr_name).isdigit() else str(chr_name)


def _style_chrom_axes(ax):
    ax.set_facecolor('#FFFFFF')
    for sp in ('left', 'bottom'):
        ax.spines[sp].set_color('#22272E')
        ax.spines[sp].set_linewidth(0.85)
    for sp in ('top', 'right'):
        ax.spines[sp].set_color('#CBD5E1')
        ax.spines[sp].set_linewidth(0.75)
    ax.grid(True, axis='both', linestyle='-', linewidth=0.5, color='#E8EDF2', zorder=0)
    ax.set_axisbelow(True)


def _style_manhattan_axes(ax):
    ax.set_facecolor('#FFFFFF')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.yaxis.grid(True, linestyle=':', linewidth=0.55, color='#E2E8F0', zorder=0)
    ax.set_axisbelow(True)


def _plot_dots(ax, x_vals, chr_snp_df, y_col, dot_color, has_annotation, is_vector, markersize=2.6, alpha=0.52):
    if not has_annotation or 'impact' not in chr_snp_df.columns:
        ax.plot(
            x_vals,
            chr_snp_df[y_col].to_numpy(),
            linestyle='None',
            marker='o',
            markersize=markersize,
            markeredgewidth=0,
            color=dot_color,
            alpha=alpha,
            zorder=2,
            rasterized=is_vector,
        )
        return

    for impact, marker, msize, mew, color, pt_alpha, zorder in (
        ('MODIFIER', 'o', markersize, 0, dot_color, alpha, 2),
        ('LOW', 'o', markersize, 0, dot_color, alpha, 2),
        ('MODERATE', '+', 4.6, 1.0, '#475569', 0.85, 3),
        ('HIGH', 'x', 5.4, 1.5, '#7A1E6B', 0.95, 7),
    ):
        mask = (chr_snp_df['impact'] == impact).to_numpy()
        if mask.any():
            ax.plot(
                x_vals[mask],
                chr_snp_df[y_col].to_numpy()[mask],
                linestyle='None',
                marker=marker,
                markersize=msize,
                markeredgewidth=mew,
                color=color,
                alpha=pt_alpha,
                zorder=zorder,
                rasterized=is_vector,
            )


def _line_style_for(win_col, line_colors):
    if win_col == 'mean_p95':
        return {'color': line_colors[1], 'linewidth': 1.35, 'linestyle': '--', 'alpha': 0.88, 'zorder': 4}
    if win_col == 'mean_p99':
        return {'color': line_colors[2], 'linewidth': 1.50, 'linestyle': '-', 'alpha': 0.90, 'zorder': 4}
    return {
        'color': line_colors[0],
        'linewidth': 2.7,
        'linestyle': '-',
        'alpha': 1.0,
        'zorder': 6,
        'path_effects': [pe.Stroke(linewidth=3.8, foreground='#FFFFFF', alpha=0.88), pe.Normal()],
    }


def _build_legend_handles(line_colors, include_ci, has_annotation):
    handles = [Line2D([0], [0], color=line_colors[0], linewidth=2.7, label='Mean')]
    if include_ci:
        handles.append(Patch(facecolor=line_colors[0], alpha=0.23, label='Peak (>p95)'))
        handles.append(Line2D([0], [0], color=line_colors[1], linewidth=1.35, linestyle='--', label='p95'))
        handles.append(Line2D([0], [0], color=line_colors[2], linewidth=1.50, linestyle='-', label='p99'))
    if has_annotation:
        handles.append(Line2D([0], [0], color='#7A1E6B', marker='x', markersize=5.8, markeredgewidth=1.5, linestyle='None', label='HIGH'))
        handles.append(Line2D([0], [0], color='#475569', marker='+', markersize=5.4, markeredgewidth=1.1, linestyle='None', label='MODERATE'))
    return handles


def _plot_track(
    out_dir,
    out_format,
    name,
    win_grouped,
    snp_by_chr,
    empty_snp,
    grid_rc,
    xmax,
    fig_width,
    fig_height,
    white_space,
    dpi,
    line_specs,
    line_colors,
    dot_col,
    dot_color,
    hline_y,
    ylabel,
    ylim,
    has_annotation,
):
    n_col, n_raw = grid_rc
    total_h = fig_height * n_raw
    fig = plt.figure(figsize=(fig_width * n_col, total_h), facecolor='#FFFFFF')
    is_vector = out_format.lower() in VECTOR_FORMATS
    include_ci = any(col in ('mean_p95', 'mean_p99') for col, _, _ in line_specs)
    yticks = [-1.0, -0.5, 0.0, 0.5, 1.0] if ylim[0] < 0 else [0.0, 0.25, 0.5, 0.75, 1.0]

    try:
        for idx, (chr_name, chr_win) in enumerate(win_grouped):
            chr_snp = snp_by_chr.get(chr_name, empty_snp)
            ax = fig.add_subplot(n_raw, n_col, idx + 1)
            _style_chrom_axes(ax)

            if not chr_snp.empty:
                _plot_dots(
                    ax,
                    chr_snp['POSI'].to_numpy(),
                    chr_snp,
                    dot_col,
                    dot_color,
                    has_annotation,
                    is_vector,
                )

            x_win = chr_win['POSI'].to_numpy()
            if include_ci and 'mean_delta_SNPindex' in chr_win.columns and 'mean_p95' in chr_win.columns:
                y_mean = chr_win['mean_delta_SNPindex'].to_numpy()
                y_p95 = chr_win['mean_p95'].to_numpy()
                valid = np.isfinite(x_win) & np.isfinite(y_mean) & np.isfinite(y_p95)
                ax.fill_between(
                    x_win, y_p95, y_mean,
                    where=valid & (y_mean >= y_p95),
                    interpolate=True, color=line_colors[0], alpha=0.20, linewidth=0, zorder=3.5,
                )
                ax.fill_between(
                    x_win, y_mean, -y_p95,
                    where=valid & (y_mean <= -y_p95),
                    interpolate=True, color=line_colors[0], alpha=0.20, linewidth=0, zorder=3.5,
                )

            for win_col, _, sign in line_specs:
                kw = _line_style_for(win_col, line_colors)
                ax.plot(x_win, chr_win[win_col].to_numpy() * sign, **kw)

            ax.axhline(hline_y, linestyle='--', linewidth=0.95, color='#334155', zorder=1.5)
            ax.set_xlabel('Position (Mbp)', fontsize=9.0, color='#22272E')
            ax.set_ylabel(ylabel, fontsize=9.0, color='#22272E')
            ax.set_xlim(-0.02 * xmax, xmax * 1.02)
            ax.set_ylim(*ylim)
            ax.set_yticks(yticks)
            ax.tick_params(labelsize=8.5, colors='#22272E')
            ax.set_title(_chr_label(chr_name), fontsize=11.0, fontweight='bold', color='#111111', pad=5)

        handles = _build_legend_handles(line_colors, include_ci=include_ci, has_annotation=has_annotation)
        fig.legend(
            handles=handles,
            loc='upper center',
            bbox_to_anchor=(0.5, 1.0 - 0.08 / max(total_h, 1.0)),
            ncol=len(handles),
            frameon=False,
            fontsize=9.6,
            handlelength=1.9,
            columnspacing=1.4,
        )
        top_frac = max(0.84, 1.0 - 0.62 / max(total_h, 1.0))
        fig.tight_layout(rect=(0.0, 0.0, 1.0, top_frac), h_pad=white_space, w_pad=1.0)

        eff_dpi = _effective_dpi(fig, dpi, is_vector)
        save_kw = {'bbox_inches': 'tight', 'pad_inches': 0.20, 'facecolor': '#FFFFFF'}
        if eff_dpi is not None:
            save_kw['dpi'] = eff_dpi
        fig.savefig(os.path.join(out_dir, '{}.{}'.format(name, out_format)), **save_kw)
    finally:
        plt.close(fig)


def plot_manhattan(
    out_dir,
    out_format,
    win_grouped,
    snp_by_chr,
    empty_snp,
    line_colors,
    delta_dot_color,
    fig_width,
    fig_height,
    dpi,
    has_annotation,
    unplaced_snp=None,
    contig_lengths=None,
):
    """Render side-by-side genome-wide Manhattan plot of delta(SNP-index)."""
    n_chr = len(win_grouped)
    spans = []
    for chr_name, chr_win in win_grouped:
        chr_snp = snp_by_chr.get(chr_name, empty_snp)
        max_s = float(chr_snp['POSI'].max()) if not chr_snp.empty else 0.0
        max_w = float(chr_win['POSI'].max()) if not chr_win.empty else 0.0
        spans.append(max(max_s, max_w, 1e-4))

    total_span = sum(spans)
    gap = (total_span * 0.015 / max(1, n_chr - 1)) if n_chr > 1 else 0.0
    fig, ax = plt.subplots(
        figsize=(max(fig_width * 2.2, 13.0), max(fig_height * 1.6, 4.4)),
        facecolor='#FFFFFF',
    )
    _style_manhattan_axes(ax)
    is_vector = out_format.lower() in VECTOR_FORMATS
    alt_dot_color = '#A8BCCF'

    try:
        offset = 0.0
        ticks = []
        labels = []

        for idx, (chr_name, chr_win) in enumerate(win_grouped):
            span = spans[idx]
            start = offset
            end = offset + span
            ticks.append((start + end) * 0.5)
            labels.append(chr_name)

            if idx % 2 == 1:
                ax.axvspan(
                    start,
                    end + (gap if idx < n_chr - 1 else 0.0),
                    color='#F4F7FA',
                    alpha=1.0,
                    zorder=0,
                )

            chr_snp = snp_by_chr.get(chr_name, empty_snp)
            if not chr_snp.empty:
                dot_col = delta_dot_color if (idx % 2 == 0) else alt_dot_color
                dot_alpha = 0.50 if (idx % 2 == 0) else 0.60
                _plot_dots(
                    ax,
                    chr_snp['POSI'].to_numpy() + offset,
                    chr_snp,
                    'delta_SNPindex',
                    dot_col,
                    has_annotation,
                    is_vector,
                    markersize=2.4,
                    alpha=dot_alpha,
                )

            x_win = chr_win['POSI'].to_numpy() + offset
            y_mean = chr_win['mean_delta_SNPindex'].to_numpy()
            y_p95 = chr_win['mean_p95'].to_numpy()
            valid = np.isfinite(x_win) & np.isfinite(y_mean) & np.isfinite(y_p95)
            ax.fill_between(
                x_win, y_p95, y_mean,
                where=valid & (y_mean >= y_p95),
                interpolate=True, color=line_colors[0], alpha=0.20, linewidth=0, zorder=3.5,
            )
            ax.fill_between(
                x_win, y_mean, -y_p95,
                where=valid & (y_mean <= -y_p95),
                interpolate=True, color=line_colors[0], alpha=0.20, linewidth=0, zorder=3.5,
            )
            for win_col, sign in (
                ('mean_p99', 1.0),
                ('mean_p95', 1.0),
                ('mean_p99', -1.0),
                ('mean_p95', -1.0),
                ('mean_delta_SNPindex', 1.0),
            ):
                kw = _line_style_for(win_col, line_colors)
                ax.plot(x_win, chr_win[win_col].to_numpy() * sign, **kw)

            offset = end + gap

        if unplaced_snp is not None and not unplaced_snp.empty:
            other_chroms = sorted(unplaced_snp['CHROM'].unique(), key=natural_chrom_key)
            other_grouped = dict(tuple(unplaced_snp.groupby('CHROM', sort=False)))
            other_spans = []
            for cname in other_chroms:
                cdf = other_grouped[cname]
                max_p = float(cdf['POSI'].max()) if not cdf.empty else 0.0
                clen_mbp = (float(contig_lengths[cname]) / 1_000_000.0) if (contig_lengths and cname in contig_lengths) else 0.0
                other_spans.append(max(clen_mbp, max_p, 0.05))
            raw_other_span = sum(other_spans)
            other_span = min(max(total_span * 0.06, raw_other_span), total_span * 0.14)
            scale = other_span / max(raw_other_span, 1e-6)

            other_start = offset + gap * 0.5
            other_end = other_start + other_span
            ax.axvline(offset + gap * 0.25, color='#94A3B8', linestyle=':', linewidth=1.0, zorder=2)
            ax.axvspan(other_start, other_end, color='#F1F5F9', alpha=0.85, zorder=0)

            local_off = 0.0
            for cname, cspan in zip(other_chroms, other_spans):
                cdf = other_grouped[cname]
                if not cdf.empty:
                    _plot_dots(
                        ax,
                        other_start + (local_off + cdf['POSI'].to_numpy()) * scale,
                        cdf,
                        'delta_SNPindex',
                        '#94A3B8',
                        has_annotation,
                        is_vector,
                        markersize=2.4,
                        alpha=0.60,
                    )
                local_off += cspan

            ticks.append((other_start + other_end) * 0.5)
            labels.append('Other\n({})'.format(len(other_chroms)))
            offset = other_end + gap

        total_x = max(offset - gap, 1e-4)
        ax.axhline(0.0, linestyle='--', linewidth=0.95, color='#334155', zorder=1.5)
        ax.set_xlim(-total_x * 0.008, total_x * 1.008)
        ax.set_ylim(-1.05, 1.05)
        ax.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
        max_lbl_len = max((len(str(l).splitlines()[0]) for l in labels), default=1)
        if n_chr > 20 or max_lbl_len > 6:
            min_dx = total_x * 0.020
            cand_pairs = list(zip(ticks, labels))
            has_other = bool(cand_pairs and str(cand_pairs[-1][1]).startswith('Other'))
            priority = ([cand_pairs[-1]] if has_other else []) + [cand_pairs[0]] + cand_pairs[1:(-1 if has_other else None)]
            kept_pairs = []
            for tk, lb in priority:
                if all(abs(tk - pk) >= min_dx for pk, _ in kept_pairs):
                    kept_pairs.append((tk, lb))
            kept_pairs.sort(key=lambda x: x[0])
            ax.set_xticks([pk for pk, _ in kept_pairs])
            ax.set_xticklabels([lb for _, lb in kept_pairs], rotation=45, ha='right', fontsize=9.5)
        else:
            ax.set_xticks(ticks)
            ax.set_xticklabels(labels, fontsize=10.5)
        ax.set_xlabel('Chromosome')
        ax.set_ylabel('$\\Delta$SNP-index')
        ax.set_title('Genome-wide $\\Delta$SNP-index', fontsize=13.5, fontweight='bold', color='#111111', loc='left', pad=12)

        handles = _build_legend_handles(line_colors, include_ci=True, has_annotation=has_annotation)
        ax.legend(
            handles=handles,
            loc='lower right',
            bbox_to_anchor=(1.0, 1.02),
            ncol=len(handles),
            frameon=False,
            fontsize=9.5,
            handlelength=1.8,
            columnspacing=1.2,
        )

        fig.tight_layout(pad=0.8)
        eff_dpi = _effective_dpi(fig, dpi, is_vector)
        save_kw = {'bbox_inches': 'tight', 'pad_inches': 0.25, 'facecolor': '#FFFFFF'}
        if eff_dpi is not None:
            save_kw['dpi'] = eff_dpi
        fig.savefig(os.path.join(out_dir, 'delta_snp_index_manhattan.{}'.format(out_format)), **save_kw)
    finally:
        plt.close(fig)


def render_plots(
    out_dir,
    vcf_path,
    snp_index_df,
    sliding_window_df,
    line_colors,
    dot_colors,
    fig_width=6.1,
    fig_height=2.7,
    white_space=0.9,
    out_format='png',
    include_indel=False,
    has_annotation=False,
    chroms=None,
    min_contig_len=0,
    max_contigs=50,
    dpi=150,
):
    """Generate per-chromosome QTL-seq plots and genome-wide Manhattan plot."""
    line_cols = [c.strip() for c in line_colors] if isinstance(line_colors, (list, tuple)) else [
        c.strip() for c in line_colors.split(',')
    ]
    dot_cols = [c.strip() for c in dot_colors] if isinstance(dot_colors, (list, tuple)) else [
        c.strip() for c in dot_colors.split(',')
    ]

    snp_df = snp_index_df.copy()
    win_df = sliding_window_df.copy()
    snp_df['CHROM'] = snp_df['CHROM'].astype(str)
    snp_df['POSI'] = pd.to_numeric(snp_df['POSI'], errors='coerce') / 1_000_000.0
    win_df['CHROM'] = win_df['CHROM'].astype(str)
    win_df['POSI'] = pd.to_numeric(win_df['POSI'], errors='coerce') / 1_000_000.0

    if not include_indel:
        snp_df = snp_df[snp_df['variant'] == 'snp']

    if snp_df.empty or win_df.empty:
        raise RuntimeError('No records are available for plotting.')

    raw_snp_df = snp_df
    contig_lengths = read_contig_lengths(vcf_path)
    selected_order, snp_df, win_df = filter_and_select_contigs(
        snp_df, win_df, vcf_path,
        chroms=chroms, min_contig_len=min_contig_len, max_contigs=max_contigs,
    )
    n_chr = len(selected_order)
    unplaced_snp = None if chroms else raw_snp_df[~raw_snp_df['CHROM'].isin(set(selected_order))]

    xmax = snp_df['POSI'].max()
    if pd.isna(xmax) or xmax <= 0:
        xmax = win_df['POSI'].max()
    if pd.isna(xmax) or xmax <= 0:
        raise RuntimeError('Failed to determine x-axis range from positions.')

    empty_snp = snp_df.iloc[0:0]
    snp_by_chr = dict(tuple(snp_df.groupby('CHROM', sort=False)))
    win_map = dict(tuple(win_df.groupby('CHROM', sort=False)))
    win_grouped = [(c, win_map[c]) for c in selected_order if c in win_map]
    grid_rc = _grid_dims(n_chr)

    if matplotlib.get_backend().lower() != 'agg':
        try:
            matplotlib.use('Agg')
        except Exception:
            pass

    rc_style = {
        'font.family': 'sans-serif',
        'font.sans-serif': ['Helvetica Neue', 'Helvetica', 'Arial', 'DejaVu Sans'],
        'mathtext.default': 'regular',
        'font.size': 10.5,
        'axes.edgecolor': '#22272E',
        'axes.linewidth': 0.85,
        'xtick.direction': 'out',
        'ytick.direction': 'out',
        'xtick.major.size': 3.5,
        'ytick.major.size': 3.5,
        'xtick.major.width': 0.75,
        'ytick.major.width': 0.75,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
    }
    with warnings.catch_warnings(), plt.rc_context(rc_style):
        warnings.simplefilter('ignore', UserWarning)
        _plot_track(
            out_dir, out_format, 'bulk1_snp_index', win_grouped, snp_by_chr, empty_snp, grid_rc, xmax,
            fig_width, fig_height, white_space, dpi,
            [('mean_bulk1_SNPindex', line_cols[0], 1.0)], line_cols,
            'bulk1_SNPindex', dot_cols[0], 0.5, 'SNP-index 1', (0, 1.05), has_annotation,
        )
        _plot_track(
            out_dir, out_format, 'bulk2_snp_index', win_grouped, snp_by_chr, empty_snp, grid_rc, xmax,
            fig_width, fig_height, white_space, dpi,
            [('mean_bulk2_SNPindex', line_cols[0], 1.0)], line_cols,
            'bulk2_SNPindex', dot_cols[1], 0.5, 'SNP-index 2', (0, 1.05), has_annotation,
        )
        _plot_track(
            out_dir, out_format, 'delta_snp_index', win_grouped, snp_by_chr, empty_snp, grid_rc, xmax,
            fig_width, fig_height, white_space, dpi,
            [
                ('mean_p99', line_cols[2], 1.0),
                ('mean_p95', line_cols[1], 1.0),
                ('mean_p99', line_cols[2], -1.0),
                ('mean_p95', line_cols[1], -1.0),
                ('mean_delta_SNPindex', line_cols[0], 1.0),
            ],
            line_cols,
            'delta_SNPindex', dot_cols[2], 0.0, '$\\Delta$SNP-index', (-1.05, 1.05), has_annotation,
        )
        plot_manhattan(
            out_dir, out_format, win_grouped, snp_by_chr, empty_snp,
            line_cols, dot_cols[2], fig_width, fig_height, dpi, has_annotation,
            unplaced_snp=unplaced_snp, contig_lengths=contig_lengths,
        )
