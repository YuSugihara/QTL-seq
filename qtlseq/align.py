"""Read alignment and BAM merging / duplicate marking / indexing."""

import glob
import json
import os
import re
import subprocess as sbp
import sys

from qtlseq.exec import format_cmd, format_pipeline, log_command, run_cmd, run_pipeline, timestamp


def build_align_pipeline(aligner, ref_fasta, r1, r2, threads, mem, sort_tmp, out_bam):
    """Construct the alignment -> fixmate -> coordinate sort command pipeline."""
    t_str = str(threads)
    if aligner == 'minibwa':
        map_cmd = ['minibwa', 'map', '-t', t_str, ref_fasta, r1, r2]
    elif aligner == 'bwa':
        map_cmd = ['bwa', 'mem', '-t', t_str, ref_fasta, r1, r2]
    elif aligner == 'bwa-mem2':
        map_cmd = ['bwa-mem2', 'mem', '-t', t_str, ref_fasta, r1, r2]
    else:
        raise ValueError('Unsupported aligner: {}'.format(aligner))

    fixmate_cmd = ['samtools', 'fixmate', '-u', '-m', '-@', t_str, '-', '-']
    sort_cmd = [
        'samtools', 'sort', '-u', '-m', mem, '-@', t_str, '-T', sort_tmp, '-o', out_bam, '-'
    ]
    return [map_cmd, fixmate_cmd, sort_cmd]


def align_sample(aligner, ref_fasta, r1, r2, out_dir, sample_id, threads, mem):
    """Align paired-end FASTQ reads to ref_fasta and write coordinate-sorted BAM."""
    out_bam = os.path.join(out_dir, 'bam', '{}.bam'.format(sample_id))
    sort_tmp = os.path.join(out_dir, 'bam', '{}.sort.tmp'.format(sample_id))
    cmds = build_align_pipeline(aligner, ref_fasta, r1, r2, threads, mem, sort_tmp, out_bam)
    aligner_log = os.path.join(out_dir, 'logs', '{}.log'.format(aligner))

    try:
        run_pipeline(cmds, aligner_log, append=True)
    except sbp.CalledProcessError as exc:
        log_command(out_dir, aligner, format_pipeline(cmds), returncode=exc.returncode)
        sys.exit(1)
    return out_bam


def _collect_prefilter_flagstat(bams, threads, out_json_path):
    """Record pre-filter mapped and properly-paired read counts via samtools flagstat."""
    total_reads = 0
    mapped_reads = 0
    prop_paired = 0
    ok_any = False
    t_str = str(max(1, int(threads)))
    for bam_path in bams:
        if not os.path.isfile(bam_path):
            continue
        try:
            proc = sbp.run(
                ['samtools', 'flagstat', '-@', t_str, bam_path],
                capture_output=True, text=True, check=False,
            )
        except OSError:
            return
        if proc.returncode != 0 or not proc.stdout:
            continue
        in_total = None
        secondary = 0
        supplementary = 0
        primary_mapped = None
        mapped_all = None
        prop = 0
        for line in proc.stdout.splitlines():
            m = re.match(r'^(\d+)\s+\+\s+(\d+)\s+(.*)$', line.strip())
            if not m:
                continue
            cnt = int(m.group(1)) + int(m.group(2))
            desc = m.group(3)
            if desc.startswith('in total'):
                in_total = cnt
            elif desc == 'secondary' or desc.startswith('secondary '):
                secondary = cnt
            elif desc == 'supplementary' or desc.startswith('supplementary '):
                supplementary = cnt
            elif desc.startswith('primary mapped'):
                primary_mapped = cnt
            elif desc.startswith('mapped ('):
                mapped_all = cnt
            elif desc.startswith('properly paired'):
                prop = cnt
        if in_total is not None and in_total > 0:
            prim_total = max(0, in_total - secondary - supplementary)
            prim_map = primary_mapped if primary_mapped is not None else (
                max(0, (mapped_all or 0) - secondary - supplementary)
            )
            total_reads += prim_total
            mapped_reads += min(prim_total, prim_map)
            prop_paired += min(prim_total, prop)
            ok_any = True
    if not ok_any or total_reads <= 0:
        return
    payload = {
        'total_reads': int(total_reads),
        'mapped_reads': int(mapped_reads),
        'properly_paired_reads': int(prop_paired),
        'mapped_rate': round(mapped_reads / float(total_reads), 4),
        'properly_paired_rate': round(prop_paired / float(total_reads), 4),
    }
    try:
        os.makedirs(os.path.dirname(os.path.abspath(out_json_path)), exist_ok=True)
        with open(out_json_path, 'w') as fh:
            json.dump(payload, fh, indent=2)
    except OSError:
        pass


def prepare_bam(out_dir, label, threads, mem, chunk_bams=None, skip_markdup=False):
    """Merge, optionally deduplicate via markdup, filter, sort if needed, and index BAMs."""
    t_str = str(threads)
    bam_dir = os.path.join(out_dir, 'bam')
    samtools_log = os.path.join(out_dir, 'logs', 'samtools.log')

    if chunk_bams is not None:
        bams = [p for p in chunk_bams if os.path.lexists(p)]
    else:
        chunk_re = re.compile(r'^{}\.\d+\.bam$'.format(re.escape(label)))
        bams = sorted(
            p for p in glob.glob(os.path.join(bam_dir, '{}.*.bam'.format(label)))
            if chunk_re.match(os.path.basename(p))
        )

    if not bams:
        sys.stderr.write(
            '{} Error: No BAM files found for "{}" in "{}".\n\n'.format(timestamp(), label, bam_dir)
        )
        sys.exit(1)

    out_bam = os.path.join(bam_dir, '{}.bam'.format(label))
    collate_tmp = os.path.join(bam_dir, '{}.collate.tmp'.format(label))
    sort_tmp = os.path.join(bam_dir, '{}.sort.tmp'.format(label))
    markdup_tmp = os.path.join(bam_dir, '{}.markdup.tmp'.format(label))
    markdup_stats = os.path.join(out_dir, 'logs', '.cache', '{}.markdup.stats'.format(label))
    os.makedirs(os.path.dirname(markdup_stats), exist_ok=True)

    aligned_re = re.compile(r'^{}\.0\d{{3}}\.bam$'.format(re.escape(label)))
    all_aligned = all(aligned_re.match(os.path.basename(p)) for p in bams)

    cmds = []
    if skip_markdup:
        if os.path.lexists(markdup_stats):
            os.remove(markdup_stats)
        if all_aligned:
            if len(bams) == 1:
                cmds.append([
                    'samtools', 'view', '-b', '-@', t_str, '-f', '2', '-F', '2048', '-o', out_bam, bams[0]
                ])
            else:
                cmds.append(['samtools', 'merge', '-u', '-@', t_str, '-'] + bams)
                cmds.append([
                    'samtools', 'view', '-b', '-@', t_str, '-f', '2', '-F', '2048', '-o', out_bam, '-'
                ])
        else:
            if len(bams) == 1:
                cmds.append([
                    'samtools', 'view', '-u', '-@', t_str, '-f', '2', '-F', '2048', bams[0]
                ])
            else:
                cmds.append(['samtools', 'merge', '-u', '-@', t_str, '-'] + bams)
                cmds.append([
                    'samtools', 'view', '-u', '-@', t_str, '-f', '2', '-F', '2048', '-'
                ])
            cmds.append([
                'samtools', 'sort', '-@', t_str, '-m', mem, '-T', sort_tmp, '-o', out_bam, '-'
            ])
    elif all_aligned:
        if len(bams) == 1:
            cmds.append([
                'samtools', 'markdup', '-u', '-r', '-f', markdup_stats,
                '-@', t_str, '-T', markdup_tmp, bams[0], '-'
            ])
        else:
            cmds.append(['samtools', 'merge', '-u', '-@', t_str, '-'] + bams)
            cmds.append([
                'samtools', 'markdup', '-u', '-r', '-f', markdup_stats,
                '-@', t_str, '-T', markdup_tmp, '-', '-'
            ])
        cmds.append(['samtools', 'view', '-b', '-@', t_str, '-f', '2', '-F', '2048', '-o', out_bam, '-'])
    else:
        if len(bams) == 1:
            cmds.append(['samtools', 'collate', '-u', '-O', '-@', t_str, '-T', collate_tmp, bams[0]])
        else:
            cmds.append(['samtools', 'merge', '-u', '-@', t_str, '-'] + bams)
            cmds.append(['samtools', 'collate', '-u', '-O', '-@', t_str, '-T', collate_tmp, '-'])
        cmds.extend([
            ['samtools', 'fixmate', '-u', '-m', '-@', t_str, '-', '-'],
            ['samtools', 'sort', '-u', '-m', mem, '-@', t_str, '-T', sort_tmp, '-'],
            ['samtools', 'markdup', '-u', '-r', '-f', markdup_stats, '-@', t_str, '-T', markdup_tmp, '-', '-'],
        ])
        cmds.append(['samtools', 'view', '-b', '-@', t_str, '-f', '2', '-F', '2048', '-o', out_bam, '-'])

    prefilter_json = os.path.join(out_dir, 'logs', '.cache', '{}.prefilter.flagstat.json'.format(label))
    _collect_prefilter_flagstat(bams, threads, prefilter_json)

    try:
        run_pipeline(cmds, samtools_log, append=True)
    except sbp.CalledProcessError as exc:
        log_command(out_dir, 'samtools', format_pipeline(cmds), returncode=exc.returncode)
        sys.exit(1)

    idx_cmd1 = ['samtools', 'index', '-@', t_str, out_bam]
    idx_cmd2 = ['samtools', 'index', '-c', '-@', t_str, out_bam]
    try:
        run_cmd(idx_cmd1, samtools_log, append=True)
    except sbp.CalledProcessError:
        try:
            run_cmd(idx_cmd2, samtools_log, append=True)
        except sbp.CalledProcessError as exc2:
            log_command(out_dir, 'samtools', format_cmd(idx_cmd2), returncode=exc2.returncode)
            sys.exit(1)

    for bam_path in bams:
        if os.path.lexists(bam_path):
            os.remove(bam_path)
    return out_bam
