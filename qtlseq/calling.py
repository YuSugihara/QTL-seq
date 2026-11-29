"""Parallel biallelic variant calling and indexing with bcftools and tabix."""

from multiprocessing import Pool
import os
import subprocess as sbp
import sys

from qtlseq.exec import format_cmd, format_pipeline, log_command, run_cmd, run_pipeline, timestamp


def read_contigs(ref_fasta):
    """Read contig names and lengths from <ref_fasta>.fai (or FASTA headers as fallback)."""
    fai_path = '{}.fai'.format(ref_fasta)
    contigs = []
    if os.path.isfile(fai_path):
        with open(fai_path, 'r') as fai:
            for line in fai:
                line = line.rstrip('\r\n')
                if not line:
                    continue
                cols = line.split('\t')
                contigs.append((cols[0], int(cols[1])))
    else:
        with open(ref_fasta, 'r') as ref:
            for line in ref:
                if line.startswith('>'):
                    header = line[1:].strip()
                    if header:
                        contigs.append((header.split()[0], 1))

    if not contigs:
        sys.stderr.write(
            '{} Error: No contig headers found in reference FASTA "{}".\n\n'.format(
                timestamp(), ref_fasta
            )
        )
        sys.exit(1)
    return contigs


def build_chunks(contigs, out_dir, prefix, threads):
    """Partition contigs into contiguous, load-balanced calling chunks."""
    total_bp = sum(length for _, length in contigs)
    target_bp = max(1, total_bp // max(1, int(threads) * 4))

    groups = []
    current_group = []
    current_bp = 0
    for name, length in contigs:
        if current_group and current_bp + length > target_bp:
            groups.append((current_group, current_bp))
            current_group = []
            current_bp = 0
        current_group.append((name, length))
        current_bp += length
    if current_group:
        groups.append((current_group, current_bp))

    chunk_log_dir = os.path.join(out_dir, 'logs', '.chunks')
    os.makedirs(chunk_log_dir, exist_ok=True)
    chunks = []
    for idx, (group_contigs, group_bp) in enumerate(groups):
        chunk_vcf = os.path.join(out_dir, 'vcf', '{}.{:05d}.vcf.gz'.format(prefix, idx))
        chunk_log = os.path.join(chunk_log_dir, 'bcftools.{:05d}.log'.format(idx))
        if len(group_contigs) == 1 and ':' not in str(group_contigs[0][0]):
            region_flag = '-r'
            region_val = group_contigs[0][0]
            bed_path = None
        else:
            bed_path = os.path.join(out_dir, 'vcf', '.chunk_{:05d}.bed'.format(idx))
            with open(bed_path, 'w') as bed_fh:
                for name, length in group_contigs:
                    bed_fh.write('{}\t0\t{}\n'.format(name, length))
            region_flag = '-R'
            region_val = bed_path

        chunks.append({
            'idx': idx,
            'total_bp': group_bp,
            'region_flag': region_flag,
            'region_val': region_val,
            'bed_path': bed_path,
            'chunk_vcf': chunk_vcf,
            'chunk_log': chunk_log,
        })
    return chunks


def _run_chunk(task):
    bam_inputs = task['bam_inputs']
    mpileup_cmd = [
        'bcftools', 'mpileup',
        '-a', 'AD,ADF,ADR',
        '-B',
        '-d', str(max(250, int(task.get('max_depth', 250)) * 2)),
        '-q', str(task['min_mq']),
        '-Q', str(task['min_bq']),
        '-C', str(task['adjust_mq']),
        '-O', 'u',
        '--ignore-RG',
    ]
    if task['skip_indels']:
        mpileup_cmd.append('-I')
    mpileup_cmd.extend([
        task['region_flag'], task['region_val'],
        '-f', task['ref_fasta'],
    ])
    mpileup_cmd.extend(bam_inputs)

    call_cmd = ['bcftools', 'call', '-vm', '-O', 'u']
    filter_cmd = [
        'bcftools', 'filter',
        '-i', 'INFO/MQ>={} && N_ALT==1'.format(task['min_mq']),
        '-O', 'z',
        '-o', task['chunk_vcf'],
    ]
    cmds = [mpileup_cmd, call_cmd, filter_cmd]
    try:
        run_pipeline(cmds, task['chunk_log'], append=False)
    except sbp.CalledProcessError as exc:
        log_command(
            task['out_dir'],
            'bcftools.{:05d}'.format(task['idx']),
            format_pipeline(cmds),
            returncode=exc.returncode,
        )
        raise RuntimeError('bcftools mpileup failed on chunk {:05d}'.format(task['idx'])) from exc


def _merge_logs(chunks, concat_log, out_dir):
    merged_log = os.path.join(out_dir, 'logs', 'bcftools.log')
    with open(merged_log, 'w') as out_fh:
        for chunk in chunks:
            log_path = chunk['chunk_log']
            if os.path.isfile(log_path):
                with open(log_path, 'r') as in_fh:
                    out_fh.write(in_fh.read())
        if os.path.isfile(concat_log):
            with open(concat_log, 'r') as in_fh:
                out_fh.write(in_fh.read())


def call_variants(
    out_dir,
    ref_fasta,
    bam_inputs,
    prefix,
    threads,
    min_mq=40,
    min_bq=18,
    adjust_mq=50,
    skip_indels=False,
    max_depth=250,
):
    """Run parallel per-chunk variant calling (biallelic-only) and index the output VCF."""
    contigs = read_contigs(ref_fasta)
    chunks = build_chunks(contigs, out_dir, prefix, threads)

    tasks = []
    for chunk in chunks:
        task = dict(chunk)
        task.update({
            'out_dir': out_dir,
            'ref_fasta': ref_fasta,
            'bam_inputs': bam_inputs,
            'min_mq': min_mq,
            'min_bq': min_bq,
            'adjust_mq': adjust_mq,
            'skip_indels': skip_indels,
            'max_depth': max_depth,
        })
        tasks.append(task)

    lpt_tasks = sorted(tasks, key=lambda c: (-c['total_bp'], c['idx']))
    n_workers = min(int(threads), len(lpt_tasks))

    try:
        with Pool(n_workers) as pool:
            for _ in pool.imap_unordered(_run_chunk, lpt_tasks, chunksize=1):
                pass
    except Exception as exc:
        sys.stderr.write(
            '{} Error: Variant calling failed: {}\n'
            '{} Please check "{}/logs/.chunks/bcftools.*.log".\n\n'.format(timestamp(), exc, timestamp(), out_dir)
        )
        sys.exit(1)

    list_file = os.path.join(out_dir, 'vcf', '.vcf_list.txt')
    with open(list_file, 'w') as fh:
        for chunk in chunks:
            if not os.path.isfile(chunk['chunk_vcf']):
                sys.stderr.write('{} Error: Missing chunk VCF "{}".\n\n'.format(timestamp(), chunk['chunk_vcf']))
                sys.exit(1)
            fh.write('{}\n'.format(chunk['chunk_vcf']))

    final_vcf = os.path.join(out_dir, 'vcf', '{}.vcf.gz'.format(prefix))
    concat_log = os.path.join(out_dir, 'logs', '.chunks', 'bcftools.concat.log')
    cmd_naive = ['bcftools', 'concat', '--naive', '-f', list_file, '-O', 'z', '-o', final_vcf]
    cmd_fallback = [
        'bcftools', 'concat', '--threads', str(threads), '-f', list_file, '-O', 'z', '-o', final_vcf
    ]

    try:
        run_cmd(cmd_naive, concat_log, append=False)
    except sbp.CalledProcessError:
        try:
            run_cmd(cmd_fallback, concat_log, append=True)
        except sbp.CalledProcessError as exc:
            _merge_logs(chunks, concat_log, out_dir)
            log_command(out_dir, 'bcftools', format_cmd(cmd_fallback), returncode=exc.returncode)
            sys.exit(1)

    _merge_logs(chunks, concat_log, out_dir)

    for chunk in chunks:
        for path in (chunk['chunk_vcf'], chunk['bed_path'], chunk['chunk_log']):
            if path and os.path.isfile(path):
                os.remove(path)
    for path in (list_file, concat_log):
        if os.path.isfile(path):
            os.remove(path)
    try:
        os.rmdir(os.path.join(out_dir, 'logs', '.chunks'))
    except OSError:
        pass

    tabix_log = os.path.join(out_dir, 'logs', 'tabix.log')
    idx1 = ['tabix', '-f', '-p', 'vcf', final_vcf]
    idx2 = ['tabix', '-f', '-C', '-p', 'vcf', final_vcf]
    try:
        run_cmd(idx1, tabix_log, append=True)
    except sbp.CalledProcessError:
        try:
            run_cmd(idx2, tabix_log, append=True)
        except sbp.CalledProcessError as exc2:
            log_command(out_dir, 'tabix', format_cmd(idx2), returncode=exc2.returncode)
            sys.exit(1)

    return final_vcf
