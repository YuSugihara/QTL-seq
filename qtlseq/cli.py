"""Command-line argument parsing, validation, and entry points for qtlseq & qtlplot."""

import argparse
from multiprocessing import set_start_method
import os
import re
import sys

from qtlseq import __version__
from qtlseq.autoparams import is_auto
from qtlseq.exec import timestamp
from qtlseq.pipeline import PipelineConfig, PlotConfig, run_full_pipeline, run_plot_pipeline
from qtlseq.preprocess import DEFAULT_FASTP_PARAMS


def _init_runtime():
    try:
        set_start_method('fork')
    except (RuntimeError, ValueError):
        pass
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
    os.environ.setdefault('USE_SIMPLE_THREADED_LEVEL3', '1')
    os.environ.setdefault('JAVA_TOOL_OPTIONS', '-Xmx4000m')


def resolve_threads(threads):
    max_cpu = os.cpu_count() or 1
    if threads > max_cpu:
        sys.stderr.write(
            '!!WARNING!! Up to {0} threads available; using {0} threads.\n'.format(max_cpu)
        )
        return max_cpu
    if threads < 1:
        return max_cpu
    return threads


def _fail(msg):
    sys.stderr.write('  Error: {}\n\n'.format(msg))
    sys.exit(1)


def _check_file(path, label):
    if not os.path.isfile(path):
        _fail('{} not found: "{}".'.format(label, path))


def validate_colors(line_colors_str, dot_colors_str):
    line_colors = [c.strip() for c in line_colors_str.split(',')]
    if len(line_colors) != 3 or '' in line_colors:
        _fail('"--line-colors" requires 3 comma-separated values (SNP-index,p95,p99).')
    dot_colors = [c.strip() for c in dot_colors_str.split(',')]
    if len(dot_colors) != 3 or '' in dot_colors:
        _fail('"--dot-colors" requires 3 comma-separated values (bulk1,bulk2,delta).')
    return ','.join(line_colors), ','.join(dot_colors)


def validate_inputs(input_list, label):
    n_fastq = 0
    cleaned = []
    for raw in input_list:
        val = raw.strip()
        n_comma = val.count(',')
        if n_comma == 0:
            if not val.lower().endswith('.bam'):
                _fail('"{}" is not a .bam file; separate paired FASTQs with a comma (R1,R2).'.format(val))
            _check_file(val, '{} BAM'.format(label))
            cleaned.append(val)
        elif n_comma == 1:
            r1, r2 = [p.strip() for p in val.split(',')]
            if not r1 or not r2:
                _fail('Paired FASTQ input must be "R1,R2": "{}".'.format(val))
            for fq in (r1, r2):
                if fq.lower().endswith('.bam'):
                    _fail('Pass BAM files separately (-{} bam1 -{} bam2): "{}".'.format(label, label, val))
                _check_file(fq, '{} FASTQ'.format(label))
            cleaned.append('{},{}'.format(r1, r2))
            n_fastq += 1
        else:
            _fail('Invalid input file specification: "{}".'.format(val))
    return cleaned, n_fastq


VALID_PLOT_FORMATS = {
    'png', 'pdf', 'svg', 'svgz', 'eps', 'ps', 'jpg', 'jpeg', 'tif', 'tiff', 'webp', 'pgf'
}


def _parse_int_or_auto(raw, flag, min_val=1):
    if is_auto(raw):
        return 'auto'
    try:
        val = int(str(raw).strip())
    except ValueError:
        _fail('"{}" must be "auto" or an integer >= {}.'.format(flag, min_val))
    if val < min_val:
        _fail('"{}" must be "auto" or an integer >= {}.'.format(flag, min_val))
    return val


def validate_common_args(args, is_plot=False):
    if args.N_bulk1 < 1 or args.N_bulk2 < 1:
        _fail('"--N-bulk1" and "--N-bulk2" must be >= 1.')
    if args.filial < 2:
        _fail('"--filial" must be > 1.')
    args.window = _parse_int_or_auto(args.window, '--window', min_val=1)
    args.step = _parse_int_or_auto(args.step, '--step', min_val=1)
    args.min_depth = _parse_int_or_auto(args.min_depth, '--min-depth', min_val=1)
    args.max_depth = _parse_int_or_auto(args.max_depth, '--max-depth', min_val=1)
    args.min_contig_len = _parse_int_or_auto(args.min_contig_len, '--min-contig-len', min_val=0)
    if args.N_rep < 1:
        _fail('"--N-rep" must be >= 1.')
    if args.min_depth != 'auto' and args.max_depth != 'auto' and args.max_depth < args.min_depth:
        _fail('"--max-depth" must be >= "--min-depth".')
    if args.min_SNPindex is None:
        args.min_SNPindex = 0.0 if (args.pop or 'Fn').upper() == 'BC' else 0.3
    if not (0 <= args.min_SNPindex < 1):
        _fail('"--min-SNPindex" must be >= 0 and < 1.')
    if (args.pop or 'Fn').upper() == 'BC' and args.min_SNPindex >= 0.3:
        sys.stderr.write(
            '!!WARNING!! "--min-SNPindex" >= 0.3 with "--pop BC" rejects many neutral markers; '
            'consider lowering "-m" (e.g., 0.0) and ensure "-p" is the recurrent parent.\n'
        )
    if args.strand_bias < 0:
        _fail('"--strand-bias" must be >= 0.')
    if args.fig_width <= 0 or args.fig_height <= 0 or args.white_space < 0:
        _fail('"--fig-width"/"--fig-height" must be > 0 and "--white-space" >= 0.')
    if args.max_contigs < 1 or args.dpi < 40:
        _fail('"--max-contigs" >= 1 and "--dpi" >= 40.')
    fmt_norm = (args.format or '').strip().lower()
    if fmt_norm not in VALID_PLOT_FORMATS:
        _fail('Unsupported "--format" "{}"; choose one of {}.'.format(
            args.format, ', '.join(sorted(VALID_PLOT_FORMATS))
        ))
    args.format = fmt_norm
    if args.gff is not None and args.snpEff is not None:
        _fail('Specify either "-g/--gff" or "-e/--snpEff", not both.')
    if args.gff is not None:
        args.gff = args.gff.strip()
        _check_file(args.gff, 'GFF/GTF annotation')

    if not is_plot:
        if args.indel and args.skip_indels:
            _fail('Cannot combine "--indel" and "--skip-indels" (INDEL calling is disabled).')
        if args.min_MQ < 0 or args.min_BQ < 0 or args.adjust_MQ < 0:
            _fail('"--min-MQ", "--min-BQ", and "--adjust-MQ" must be >= 0.')
        mem_val = args.mem.strip()
        if not re.match(r'^\d+[KMGkmg]$', mem_val):
            _fail('"--mem" must be an integer followed by K, M, or G (e.g., 1G).')
        args.mem = mem_val.upper()


def _add_shared_analysis_args(parser):
    parser.add_argument('-n1', '--N-bulk1', required=True, type=int, metavar='',
                        help='Number of individuals in bulk 1.')
    parser.add_argument('-n2', '--N-bulk2', required=True, type=int, metavar='',
                        help='Number of individuals in bulk 2.')
    parser.add_argument('-F', '--filial', default=2, type=int, metavar='',
                        help='Filial or backcross generation (>1; for BC, 2=BC1). [2]')
    parser.add_argument('--pop', choices=['Fn', 'BC'], default='Fn', type=str, metavar='',
                        help='Population type for null simulation (Fn or BC; -p must be recurrent parent in BC mode). [Fn]')
    parser.add_argument('-t', '--threads', default=2, type=int, metavar='',
                        help='Number of threads (<1 uses all CPUs). [2]')
    parser.add_argument('-w', '--window', default='auto', type=str, metavar='',
                        help='Sliding-window size (kb) or "auto". [auto]')
    parser.add_argument('-s', '--step', default='auto', type=str, metavar='',
                        help='Sliding-window step size (kb) or "auto". [auto]')
    parser.add_argument('-D', '--max-depth', default='auto', type=str, metavar='',
                        help='Maximum depth per sample or "auto". [auto]')
    parser.add_argument('-d', '--min-depth', default='auto', type=str, metavar='',
                        help='Minimum depth per sample or "auto". [auto]')
    parser.add_argument('--null-method', choices=['exact', 'sim'], default='exact', type=str, metavar='',
                        help='Null threshold method: "exact" (analytical PMF, default) or "sim" (Monte Carlo simulation). [exact]')
    parser.add_argument('-N', '--N-rep', default=5000, type=int, metavar='',
                        help='Monte Carlo replicates (used with --null-method sim). [5000]')
    parser.add_argument('-m', '--min-SNPindex', default=None, type=float, metavar='',
                        help='Minimum SNP-index cutoff [0, 1). [0.3 for Fn, 0.0 for BC]')
    parser.add_argument('-S', '--strand-bias', default=7, type=int, metavar='',
                        help='Strand bias cutoff (0 disables). [7]')
    parser.add_argument('--seed', default=42, type=int, metavar='',
                        help='Random seed for reproducible Monte Carlo simulations (--null-method sim). [42]')
    parser.add_argument('--no-auto-params', action='store_true', default=False,
                        help='Disable automatic parameter tuning; use classic fixed defaults (-d 8 -D 250 -w 2000 -s 100 --min-contig-len 0).')
    parser.add_argument('-g', '--gff', default=None, type=str, metavar='',
                        help='Built-in GFF3/GTF annotation (no Java/SnpEff required).')
    parser.add_argument('-e', '--snpEff', default=None, type=str, metavar='',
                        help='Optional legacy SnpEff database name.')
    parser.add_argument('--chroms', default=None, type=str, metavar='',
                        help='Comma-separated contig names to include in plots.')
    parser.add_argument('--max-contigs', default=50, type=int, metavar='',
                        help='Maximum contigs to display in plots. [50]')
    parser.add_argument('--min-contig-len', default='auto', type=str, metavar='',
                        help='Minimum contig length (bp) for plotting or "auto". [auto]')
    parser.add_argument('--dpi', default=150, type=int, metavar='',
                        help='Raster DPI for output plots (clamped automatically for huge figures). [150]')
    parser.add_argument('--line-colors', default='#D55E00,#009E73,#0072B2', type=str, metavar='',
                        help='Colors for SNP-index,p95,p99 lines.')
    parser.add_argument('--dot-colors', default='#56B4E9,#E69F00,#7C9BB8', type=str, metavar='',
                        help='Colors for bulk1,bulk2,delta dots.')
    parser.add_argument('--fig-width', default=6.1, type=float, metavar='',
                        help='Subplot width in inches. [6.1]')
    parser.add_argument('--fig-height', default=2.7, type=float, metavar='',
                        help='Subplot height in inches. [2.7]')
    parser.add_argument('--white-space', default=0.9, type=float, metavar='',
                        help='Vertical spacing between subplots. [0.9]')
    parser.add_argument('-f', '--format', default='png', type=str, metavar='',
                        help='Output image format (png/pdf/svg/...). [png]')
    parser.add_argument('--igv', action='store_true', default=False,
                        help='Write IGV track files (.igv).')
    parser.add_argument('--indel', action='store_true', default=False,
                        help='Include INDELs in sliding windows and plots.')
    parser.add_argument('--no-html-report', action='store_true', default=False,
                        help='Skip generating standalone interactive OUT_DIR/report.html.')


def build_qtlseq_parser():
    parser = argparse.ArgumentParser(
        description='QTL-seq version {}'.format(__version__),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument('-r', '--ref', required=True, type=str, metavar='', help='Reference FASTA file.')
    parser.add_argument('-p', '--parent', action='append', required=True, type=str, metavar='',
                        help='Parent 1 BAM or comma-separated R1,R2 FASTQs (repeatable; recurrent parent for --pop BC).')
    parser.add_argument('-p2', '--parent2', action='append', default=None, type=str, metavar='',
                        help='Optional Parent 2 BAM or R1,R2 FASTQs to enforce opposite homozygous parents.')
    parser.add_argument('-b1', '--bulk1', action='append', required=True, type=str, metavar='',
                        help='Bulk 1 BAM or comma-separated R1,R2 FASTQs (repeatable).')
    parser.add_argument('-b2', '--bulk2', action='append', required=True, type=str, metavar='',
                        help='Bulk 2 BAM or comma-separated R1,R2 FASTQs (repeatable).')
    parser.add_argument('-o', '--out', required=True, type=str, metavar='',
                        help='Output directory (must not exist unless --resume is set).')
    parser.add_argument('--resume', action='store_true', default=False,
                        help='Resume into an existing output directory, skipping completed steps.')
    parser.add_argument('-T', '--trim', action='store_true', default=None,
                        help='Trim paired-end FASTQs using fastp (enabled by default for FASTQ inputs).')
    parser.add_argument('--no-trim', action='store_true', default=False,
                        help='Skip fastp read trimming for FASTQ inputs.')
    parser.add_argument('-a', '--adapter', default=None, type=str, metavar='',
                        help='Adapter FASTA for fastp (--adapter_fasta).')
    parser.add_argument('--trim-params', default=None, type=str, metavar='',
                        help='Custom fastp arguments (replaces auto-scaled "-l" and default: "{}").'.format(DEFAULT_FASTP_PARAMS))
    parser.add_argument('--mem', default='1G', type=str, metavar='',
                        help='Memory per thread for samtools sort. [1G]')
    parser.add_argument('-q', '--min-MQ', default=40, type=int, metavar='',
                        help='Minimum mapping quality. [40]')
    parser.add_argument('-Q', '--min-BQ', default=18, type=int, metavar='',
                        help='Minimum base quality. [18]')
    parser.add_argument('-C', '--adjust-MQ', default=50, type=int, metavar='',
                        help='Mapping quality adjustment (-C). [50]')
    parser.add_argument('--aligner', choices=['minibwa', 'bwa', 'bwa-mem2'], default='minibwa',
                        type=str, metavar='', help='Read aligner (minibwa, bwa, bwa-mem2). [minibwa]')
    parser.add_argument('--minibwa-low-mem', action='store_true', default=False,
                        help='Use low-memory BWT indexing (minibwa index -l).')
    parser.add_argument('--skip-indels', action='store_true', default=False,
                        help='Skip INDEL calling in bcftools mpileup (-I).')
    parser.add_argument('--no-markdup', dest='skip_markdup',
                        action='store_true', default=False,
                        help='Skip PCR duplicate removal (samtools markdup -r); recommended for amplicon / dpMIG-seq / RAD-seq data.')
    _add_shared_analysis_args(parser)
    parser.add_argument('-v', '--version', action='version', version='%(prog)s {}'.format(__version__))
    return parser


def build_qtlplot_parser():
    parser = argparse.ArgumentParser(
        description='QTL-plot version {}'.format(__version__),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument('-v', '--vcf', required=True, type=str, metavar='',
                        help='Input VCF with parent[,parent2], bulk1, bulk2 columns.')
    parser.add_argument('-o', '--out', required=True, type=str, metavar='',
                        help='Output directory.')
    parser.add_argument('-r', '--ref', default=None, type=str, metavar='',
                        help='Reference FASTA (required with -g/--gff).')
    parser.add_argument('--has-parent2', action='store_true', default=False,
                        help='Input VCF has 4 sample columns: parent1, parent2, bulk1, bulk2.')
    _add_shared_analysis_args(parser)
    parser.add_argument('--version', action='version', version='%(prog)s {}'.format(__version__))
    return parser


def validate_qtlseq_args(args):
    args.out = args.out.strip()
    args.ref = args.ref.strip()
    if not args.out or not args.ref:
        _fail('Output directory and reference FASTA paths must not be empty.')
    if not args.resume and os.path.exists(args.out):
        _fail('Output directory already exists: "{}". Pass --resume to continue.'.format(args.out))
    _check_file(args.ref, 'Reference FASTA')
    args.threads = resolve_threads(args.threads)
    args.line_colors, args.dot_colors = validate_colors(args.line_colors, args.dot_colors)
    validate_common_args(args, is_plot=False)

    if args.trim is True and args.no_trim:
        _fail('Specify either "-T/--trim" or "--no-trim", not both.')
    if args.no_trim and (args.adapter is not None or args.trim_params is not None):
        _fail('Cannot combine "--no-trim" with "--adapter" or "--trim-params".')
    if args.adapter is not None:
        args.adapter = args.adapter.strip()
        _check_file(args.adapter, 'Adapter FASTA')

    args.parent, n_p = validate_inputs(args.parent, 'p')
    args.parent2, n_p2 = validate_inputs(args.parent2 or [], 'p2')
    args.bulk1, n_b1 = validate_inputs(args.bulk1, 'b1')
    args.bulk2, n_b2 = validate_inputs(args.bulk2, 'b2')
    has_fastqs = (n_p + n_p2 + n_b1 + n_b2) > 0
    if not has_fastqs:
        if args.trim is True or args.adapter is not None or args.trim_params is not None:
            _fail('"--trim" requires FASTQ inputs.')
        args.trim = False
    else:
        args.trim = not args.no_trim

    return PipelineConfig(
        ref=args.ref,
        parent=args.parent,
        parent2=args.parent2,
        bulk1=args.bulk1,
        bulk2=args.bulk2,
        n_bulk1=args.N_bulk1,
        n_bulk2=args.N_bulk2,
        out=args.out,
        filial=args.filial,
        pop=args.pop,
        threads=args.threads,
        window=args.window,
        step=args.step,
        max_depth=args.max_depth,
        min_depth=args.min_depth,
        n_rep=args.N_rep,
        min_snpindex=args.min_SNPindex,
        strand_bias=args.strand_bias,
        trim=args.trim,
        adapter=args.adapter,
        trim_params=args.trim_params,
        gff=args.gff,
        snpEff=args.snpEff,
        line_colors=args.line_colors,
        dot_colors=args.dot_colors,
        mem=args.mem,
        min_mq=args.min_MQ,
        min_bq=args.min_BQ,
        adjust_mq=args.adjust_MQ,
        aligner=args.aligner,
        minibwa_low_mem=args.minibwa_low_mem,
        skip_indels=args.skip_indels,
        skip_markdup=args.skip_markdup,
        fig_width=args.fig_width,
        fig_height=args.fig_height,
        white_space=args.white_space,
        out_format=args.format,
        igv=args.igv,
        indel=args.indel,
        seed=args.seed,
        null_method=args.null_method,
        resume=args.resume,
        chroms=args.chroms,
        max_contigs=args.max_contigs,
        min_contig_len=args.min_contig_len,
        dpi=args.dpi,
        no_auto_params=args.no_auto_params,
        html_report=not args.no_html_report,
    )


def validate_qtlplot_args(args):
    args.out = args.out.strip()
    args.vcf = args.vcf.strip()
    if not args.out or not args.vcf:
        _fail('Output directory and VCF paths must not be empty.')
    _check_file(args.vcf, 'VCF')
    if os.path.exists(args.out) and not os.path.isdir(args.out):
        _fail('"{}" exists and is not a directory.'.format(args.out))
    if args.gff is not None:
        if not args.ref:
            _fail('"-r/--ref" is required when using "-g/--gff" in qtlplot.')
        args.ref = args.ref.strip()
        _check_file(args.ref, 'Reference FASTA')
    args.threads = resolve_threads(args.threads)
    args.line_colors, args.dot_colors = validate_colors(args.line_colors, args.dot_colors)
    validate_common_args(args, is_plot=True)

    return PlotConfig(
        vcf=args.vcf,
        out=args.out,
        ref=args.ref,
        gff=args.gff,
        snpEff=args.snpEff,
        filial=args.filial,
        n_bulk1=args.N_bulk1,
        n_bulk2=args.N_bulk2,
        threads=args.threads,
        window=args.window,
        step=args.step,
        max_depth=args.max_depth,
        min_depth=args.min_depth,
        n_rep=args.N_rep,
        min_snpindex=args.min_SNPindex,
        strand_bias=args.strand_bias,
        line_colors=args.line_colors,
        dot_colors=args.dot_colors,
        fig_width=args.fig_width,
        fig_height=args.fig_height,
        white_space=args.white_space,
        out_format=args.format,
        igv=args.igv,
        indel=args.indel,
        has_parent2=args.has_parent2,
        pop=args.pop,
        seed=args.seed,
        null_method=args.null_method,
        chroms=args.chroms,
        max_contigs=args.max_contigs,
        min_contig_len=args.min_contig_len,
        dpi=args.dpi,
        no_auto_params=args.no_auto_params,
        html_report=not args.no_html_report,
    )


def main_qtlseq(argv=None):
    _init_runtime()
    parser = build_qtlseq_parser()
    raw_args = sys.argv[1:] if argv is None else argv
    args = parser.parse_args(['-h'] if not raw_args else raw_args)
    cfg = validate_qtlseq_args(args)
    print(timestamp(), 'Starting QTL-seq v{}.'.format(__version__), flush=True)
    run_full_pipeline(cfg)
    print(timestamp(), 'QTL-seq analysis completed successfully.\n', flush=True)


def main_qtlplot(argv=None):
    _init_runtime()
    parser = build_qtlplot_parser()
    raw_args = sys.argv[1:] if argv is None else argv
    args = parser.parse_args(['-h'] if not raw_args else raw_args)
    cfg = validate_qtlplot_args(args)
    print(timestamp(), 'Starting QTL-plot v{}.'.format(__version__), flush=True)
    run_plot_pipeline(cfg)
    print(timestamp(), 'QTL-plot completed successfully.\n', flush=True)
