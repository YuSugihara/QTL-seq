"""Preprocessing helpers: fastp read trimming and reference FASTA indexing."""

import os
import shlex
import subprocess as sbp
import sys

from qtlseq.exec import format_cmd, log_command, run_cmd, timestamp

DEFAULT_FASTP_PARAMS = (
    '-q 20 -l 50 --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 15'
)


def build_fastp_cmd(r1, r2, out_dir, sample_id, threads, adapter=None, trim_params=None):
    """Build a fastp paired-end trimming command and output FASTQ paths."""
    raw_params = (trim_params or DEFAULT_FASTP_PARAMS).strip()
    if ',' in raw_params:
        sys.stderr.write(
            '{} Error: Comma-separated Trimmomatic syntax is no longer supported in "--trim-params".\n'
            '{} QTL-seq v3 uses fastp for trimming. If you require Trimmomatic, please use QTL-seq <= 2.2.9.\n\n'.format(
                timestamp(), timestamp()
            )
        )
        sys.exit(1)

    extra_args = shlex.split(raw_params) if raw_params else []
    out1 = os.path.join(out_dir, 'fastq', '{}.1.trim.fastq.gz'.format(sample_id))
    out2 = os.path.join(out_dir, 'fastq', '{}.2.trim.fastq.gz'.format(sample_id))
    html_report = os.path.join(out_dir, 'qc', 'fastp', '{}.html'.format(sample_id))
    json_report = os.path.join(out_dir, 'qc', 'fastp', '{}.json'.format(sample_id))

    fastp_threads = str(min(max(1, int(threads)), 16))
    cmd = [
        'fastp',
        '-w', fastp_threads,
        '-i', r1,
        '-I', r2,
        '-o', out1,
        '-O', out2,
        '-h', html_report,
        '-j', json_report,
    ]
    if adapter:
        cmd.extend(['--adapter_fasta', adapter])
    else:
        cmd.append('--detect_adapter_for_pe')
    cmd.extend(extra_args)
    return cmd, out1, out2


def trim_fastqs(r1, r2, out_dir, sample_id, threads, adapter=None, trim_params=None):
    """Trim paired-end FASTQ files using fastp and return trimmed output paths."""
    cmd, out1, out2 = build_fastp_cmd(
        r1, r2, out_dir, sample_id, threads, adapter=adapter, trim_params=trim_params
    )
    os.makedirs(os.path.join(out_dir, 'qc', 'fastp'), exist_ok=True)
    fastp_log = os.path.join(out_dir, 'logs', 'fastp.log')
    start_offset = os.path.getsize(fastp_log) if os.path.isfile(fastp_log) else 0
    try:
        run_cmd(cmd, fastp_log, append=True)
    except sbp.CalledProcessError as exc:
        log_command(
            out_dir,
            'fastp',
            format_cmd(cmd),
            returncode=exc.returncode,
            hint='Please check fastp parameters or install fastp.',
        )
        sys.exit(1)

    if os.path.isfile(fastp_log):
        with open(fastp_log, 'r', errors='replace') as fh:
            fh.seek(start_offset)
            chunk_text = fh.read()
        if any(line.startswith('ERROR:') or 'Your FASTQ may be invalid' in line for line in chunk_text.splitlines()):
            for path in (out1, out2):
                if os.path.isfile(path):
                    os.remove(path)
            sys.stderr.write(
                '{} Error: fastp reported malformed or truncated FASTQ input for "{}".\n'
                '{} Check "{}" for details (and verify input FASTQ integrity).\n\n'.format(
                    timestamp(), sample_id, timestamp(), fastp_log
                )
            )
            sys.exit(1)
    return out1, out2


def build_index_cmd(aligner, ref_fasta, threads, low_mem=False):
    """Build reference indexing command for the configured aligner."""
    if aligner == 'minibwa':
        if low_mem:
            return ['minibwa', 'index', '-l', ref_fasta]
        return ['minibwa', 'index', '-t', str(threads), ref_fasta]
    if aligner == 'bwa':
        return ['bwa', 'index', ref_fasta]
    if aligner == 'bwa-mem2':
        return ['bwa-mem2', 'index', ref_fasta]
    raise ValueError('Unsupported aligner: {}'.format(aligner))


def index_reference(aligner, ref_fasta, out_dir, threads, low_mem=False, aligner_needed=True):
    """Build aligner index (when FASTQs are supplied) and samtools .fai index."""
    if aligner_needed:
        aligner_cmd = build_index_cmd(aligner, ref_fasta, threads, low_mem=low_mem)
        aligner_log = os.path.join(out_dir, 'logs', '{}.log'.format(aligner))
        try:
            run_cmd(aligner_cmd, aligner_log, append=True)
        except sbp.CalledProcessError as exc:
            log_command(out_dir, aligner, format_cmd(aligner_cmd), returncode=exc.returncode)
            sys.exit(1)
        done_marker = '{}.{}.done'.format(ref_fasta, aligner)
        with open(done_marker, 'w') as fh:
            fh.write('ok\n')

    fai_path = '{}.fai'.format(ref_fasta)
    if not (os.path.isfile(fai_path) and os.path.getsize(fai_path) > 0):
        samtools_cmd = ['samtools', 'faidx', ref_fasta]
        samtools_log = os.path.join(out_dir, 'logs', 'samtools.log')
        try:
            run_cmd(samtools_cmd, samtools_log, append=True)
        except sbp.CalledProcessError as exc:
            log_command(out_dir, 'samtools', format_cmd(samtools_cmd), returncode=exc.returncode)
            sys.exit(1)
