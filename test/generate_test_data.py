#!/usr/bin/env python3
"""Generate a compact, multi-contig synthetic QTL-seq test dataset.

Contigs:
- chr1 (300,000 bp): Gaussian linkage peak centered at 150,000 bp + 4 planted causal markers:
    * 150000: 0/0 causal SNP (Parent=A/A, Bulk1=A, Bulk2=G)
    * 150500: 1/1 reversion causal SNP (Ref=A, Parent=G/G, Bulk1=G, Bulk2=A)
    * 151000: Triallelic causal SNP (Ref=A, Parent=C/C, Bulk1=C, Bulk2=G -> ALT=C,G)
    * 151500: 1 bp deletion INDEL (Ref=AT, Parent=AT, Bulk1=AT, Bulk2=A)
- chr2 (200,000 bp): neutral segregating SNPs (no QTL peak)
- chr3 (60,000 bp): shorter than the 100 kb sliding window (tests short-contig smoothing)
- chr4 (20,000 bp): empty contig with zero reads (tests empty-contig handling)
"""

import gzip
import math
import os
import random

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
SEED = 42
READ_LEN = 100
INSERT_MEAN = 300
INSERT_SD = 25
COVERAGE = 30
ERR_RATE = 0.001

BASES = ('A', 'C', 'G', 'T')
ALT_BASE = {'A': 'G', 'C': 'T', 'G': 'A', 'T': 'C'}
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
QUAL_STR = 'I' * READ_LEN


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def random_seq(rng, length):
    return [rng.choice(BASES) for _ in range(length)]


def mutate_errors(rng, seq):
    if ERR_RATE <= 0:
        return seq
    chars = list(seq)
    for idx in range(len(chars)):
        if rng.random() < ERR_RATE:
            b = chars[idx]
            chars[idx] = rng.choice([x for x in BASES if x != b])
    return ''.join(chars)


def build_reference(rng):
    contigs = {
        'chr1': random_seq(rng, 300_000),
        'chr2': random_seq(rng, 200_000),
        'chr3': random_seq(rng, 60_000),
        'chr4': random_seq(rng, 20_000),
    }
    # Ensure exact clean bases & Gene01 codons at planted markers on chr1:
    # Gene01 CDS (+ strand): 150000..151799 (600 codons)
    chr1 = contigs['chr1']
    chr1[150000 - 1] = 'A'  # codon 1: ATG (A->G => GTG, start_lost HIGH)
    chr1[150001 - 1] = 'T'
    chr1[150002 - 1] = 'G'
    chr1[150498 - 1] = 'A'  # codon 167: ATA (A->G => ATG, missense_variant MODERATE)
    chr1[150499 - 1] = 'T'
    chr1[150500 - 1] = 'A'
    chr1[151000 - 1] = 'A'
    chr1[151500 - 1] = 'A'  # 1bp deletion inside CDS => frameshift_variant HIGH
    chr1[151501 - 1] = 'T'
    chr1[151502 - 1] = 'G'  # avoid TT homopolymer at deletion
    return {k: ''.join(v) for k, v in contigs.items()}


def build_variants(contigs):
    # Each entry: (pos_1based, parent_allele, bulk1_alt_prob, bulk2_alt_prob, is_del, alt_allele)
    # Using allele definitions directly per sample for clarity:
    # site_map[chrom][pos0] = (parent_base, non_parent_base, p_nonparent_bulk1, p_nonparent_bulk2, is_del)
    site_map = {'chr1': {}, 'chr2': {}, 'chr3': {}}

    # Planted causal markers on chr1 (1-based -> 0-based)
    site_map['chr1'][150000 - 1] = ('A', 'G', 0.0, 1.0, False)
    site_map['chr1'][150500 - 1] = ('G', 'A', 0.0, 1.0, False)
    site_map['chr1'][151000 - 1] = ('C', 'G', 0.0, 1.0, False)
    site_map['chr1'][151500 - 1] = ('T', '', 0.0, 1.0, True)  # delete 0-based index 151500 ('T')

    # Background SNPs on chr1 with Gaussian peak at 150,000
    for idx, pos1 in enumerate(range(1000, 299000, 1500)):
        if 149600 <= pos1 <= 151900:
            continue
        pos0 = pos1 - 1
        ref_b = contigs['chr1'][pos0]
        alt_b = ALT_BASE[ref_b]
        peak = math.exp(-0.5 * ((pos1 - 150000.0) / 30000.0) ** 2)
        p_b1 = 0.5 - 0.45 * peak
        p_b2 = 0.5 + 0.45 * peak
        if idx % 2 == 0:
            site_map['chr1'][pos0] = (ref_b, alt_b, p_b1, p_b2, False)
        else:
            site_map['chr1'][pos0] = (alt_b, ref_b, p_b1, p_b2, False)

    # Neutral SNPs on chr2 and chr3
    for chrom, max_len in (('chr2', 199000), ('chr3', 59000)):
        for idx, pos1 in enumerate(range(1000, max_len, 1500)):
            pos0 = pos1 - 1
            ref_b = contigs[chrom][pos0]
            alt_b = ALT_BASE[ref_b]
            if idx % 2 == 0:
                site_map[chrom][pos0] = (ref_b, alt_b, 0.5, 0.5, False)
            else:
                site_map[chrom][pos0] = (alt_b, ref_b, 0.5, 0.5, False)

    return site_map


def extract_fragment(rng, seq, start, frag_len, sorted_positions, site_map_chr, sample_kind):
    end = start + frag_len
    frag = list(seq[start:end])
    del_offset = 0
    for pos0 in sorted_positions:
        if pos0 < start:
            continue
        if pos0 >= end:
            break
        p_base, np_base, p_b1, p_b2, is_del = site_map_chr[pos0]
        if sample_kind == 'parent':
            use_non_parent = False
        elif sample_kind == 'bulk1':
            use_non_parent = (rng.random() < p_b1)
        else:
            use_non_parent = (rng.random() < p_b2)

        rel = pos0 - start - del_offset
        if rel < 0 or rel >= len(frag):
            continue
        if is_del:
            if use_non_parent:
                # delete the 'T' at 1-based 151501 (pos0 + 1)
                del_rel = (pos0 + 1) - start - del_offset
                if 0 <= del_rel < len(frag):
                    del frag[del_rel]
                    del_offset += 1
        else:
            frag[rel] = np_base if use_non_parent else p_base
    return ''.join(frag)


def write_sample_fastqs(rng, contigs, site_map, sample_kind, prefix):
    r1_path = os.path.join(OUT_DIR, '{}.1.fastq.gz'.format(prefix))
    r2_path = os.path.join(OUT_DIR, '{}.2.fastq.gz'.format(prefix))

    sorted_sites = {c: sorted(site_map[c].keys()) for c in site_map}
    active_chroms = ('chr1', 'chr2', 'chr3')

    with gzip.open(r1_path, 'wt', compresslevel=6) as f1, gzip.open(r2_path, 'wt', compresslevel=6) as f2:
        read_num = 0
        for chrom in active_chroms:
            seq = contigs[chrom]
            seq_len = len(seq)
            n_pairs = int(seq_len * COVERAGE / (2 * READ_LEN))
            pos_list = sorted_sites[chrom]
            for _ in range(n_pairs):
                frag_len = int(rng.gauss(INSERT_MEAN, INSERT_SD))
                if frag_len < READ_LEN + 20:
                    frag_len = READ_LEN + 20
                if frag_len > READ_LEN + 250:
                    frag_len = READ_LEN + 250
                # Extra +5 bp buffer in case of 1bp deletion inside fragment
                max_start = seq_len - frag_len - 5
                start = rng.randint(0, max_start)
                frag = extract_fragment(rng, seq, start, frag_len + 2, pos_list, site_map[chrom], sample_kind)
                if len(frag) < READ_LEN:
                    continue
                r1 = mutate_errors(rng, frag[:READ_LEN])
                r2 = mutate_errors(rng, revcomp(frag[-READ_LEN:]))
                read_num += 1
                qname = '@{}_{}_{}'.format(prefix, chrom, read_num)
                f1.write('{}/1\n{}\n+\n{}\n'.format(qname, r1, QUAL_STR))
                f2.write('{}/2\n{}\n+\n{}\n'.format(qname, r2, QUAL_STR))


def main():
    rng = random.Random(SEED)
    contigs = build_reference(rng)
    site_map = build_variants(contigs)

    ref_path = os.path.join(OUT_DIR, 'qtlseq_ref.fasta')
    with open(ref_path, 'w') as ref_fh:
        for chrom, seq in contigs.items():
            ref_fh.write('>{}\n'.format(chrom))
            for i in range(0, len(seq), 80):
                ref_fh.write(seq[i:i + 80] + '\n')

    gff_path = os.path.join(OUT_DIR, 'qtlseq_genes.gff3')
    with open(gff_path, 'w') as gff_fh:
        gff_fh.write('##gff-version 3\n')
        gff_fh.write('chr1\tsynthetic\tgene\t149800\t152000\t.\t+\t.\tID=Gene01;Name=Gene01\n')
        gff_fh.write('chr1\tsynthetic\tmRNA\t149800\t152000\t.\t+\t.\tID=Gene01.1;Parent=Gene01\n')
        gff_fh.write('chr1\tsynthetic\texon\t149800\t152000\t.\t+\t.\tID=Gene01.1.exon1;Parent=Gene01.1\n')
        gff_fh.write('chr1\tsynthetic\tCDS\t150000\t151799\t.\t+\t0\tID=Gene01.1.cds1;Parent=Gene01.1\n')

    for kind, prefix in (('parent', 'qtlseq_parent'),
                         ('bulk1', 'qtlseq_bulk1'),
                         ('bulk2', 'qtlseq_bulk2')):
        write_sample_fastqs(rng, contigs, site_map, kind, prefix)

    print('Generated QTL-seq test dataset in {}'.format(OUT_DIR))


if __name__ == '__main__':
    main()
