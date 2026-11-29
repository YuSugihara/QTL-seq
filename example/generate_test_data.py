#!/usr/bin/env python3
"""Generate a lightweight, multi-chromosome synthetic QTL-seq test dataset (~5 MB).

Contigs (283 kb total):
- chr1 (160,000 bp): Gaussian linkage peak centered at 80,000 bp + 4 planted markers inside Gene01:
    * 80000: 0/0 causal SNP (Parent=A/A, Bulk1=A, Bulk2=G -> start_lost HIGH)
    * 80500: 1/1 reversion causal SNP (Ref=A, Parent=G/G, Bulk1=G, Bulk2=A -> missense_variant MODERATE)
    * 81000: Triallelic causal SNP (Ref=A, Parent=C/C, Bulk1=C, Bulk2=G -> ALT=C,G; excluded by biallelic filter)
    * 81500: 1 bp deletion INDEL (Ref=AT, Parent=AT, Bulk1=AT, Bulk2=A -> frameshift_variant HIGH)
- chr2 (100,000 bp): neutral segregating SNPs (no QTL peak) + 4 multi-exon genes
- chr3 (8,000 bp): shorter than the auto sliding window (tests short-contig smoothing) + 2 genes
- chr4 (15,000 bp): empty contig with zero reads (tests empty-contig handling)
"""

import gzip
import math
import os
import random

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
SEED = 42
READ_LEN = 100
INSERT_MEAN = 280
INSERT_SD = 20
COVERAGE = 22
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
        'chr1': random_seq(rng, 160_000),
        'chr2': random_seq(rng, 100_000),
        'chr3': random_seq(rng, 8_000),
        'chr4': random_seq(rng, 15_000),
    }
    # Planted Gene01 CDS (+ strand): 80000..81799 (600 codons)
    chr1 = contigs['chr1']
    chr1[80000 - 1] = 'A'  # codon 1: ATG (A->G => GTG, start_lost HIGH)
    chr1[80001 - 1] = 'T'
    chr1[80002 - 1] = 'G'
    chr1[80498 - 1] = 'A'  # codon 167: ATA (A->G => ATG, missense_variant MODERATE)
    chr1[80499 - 1] = 'T'
    chr1[80500 - 1] = 'A'
    chr1[81000 - 1] = 'A'
    chr1[81500 - 1] = 'A'  # 1bp deletion inside CDS => frameshift_variant HIGH
    chr1[81501 - 1] = 'T'
    chr1[81502 - 1] = 'G'
    return {k: ''.join(v) for k, v in contigs.items()}


def build_variants(contigs):
    # site_map[chrom][pos0] = (parent_base, non_parent_base, p_nonparent_bulk1, p_nonparent_bulk2, is_del)
    site_map = {'chr1': {}, 'chr2': {}, 'chr3': {}}

    site_map['chr1'][80000 - 1] = ('A', 'G', 0.0, 1.0, False)
    site_map['chr1'][80500 - 1] = ('G', 'A', 0.0, 1.0, False)
    site_map['chr1'][81000 - 1] = ('C', 'G', 0.0, 1.0, False)
    site_map['chr1'][81500 - 1] = ('T', '', 0.0, 1.0, True)

    # Background SNPs on chr1 every 1,000 bp with Gaussian peak at 80,000
    for idx, pos1 in enumerate(range(1000, 159500, 1000)):
        if 79600 <= pos1 <= 81900:
            continue
        pos0 = pos1 - 1
        ref_b = contigs['chr1'][pos0]
        alt_b = ALT_BASE[ref_b]
        peak = math.exp(-0.5 * ((pos1 - 80000.0) / 20000.0) ** 2)
        p_b1 = 0.5 - 0.45 * peak
        p_b2 = 0.5 + 0.45 * peak
        if idx % 2 == 0:
            site_map['chr1'][pos0] = (ref_b, alt_b, p_b1, p_b2, False)
        else:
            site_map['chr1'][pos0] = (alt_b, ref_b, p_b1, p_b2, False)

    # Neutral SNPs on chr2 and chr3 every 1,000 bp
    for chrom, max_len in (('chr2', 99500), ('chr3', 7500)):
        for idx, pos1 in enumerate(range(1000, max_len, 1000)):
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

    with gzip.open(r1_path, 'wt', compresslevel=9) as f1, gzip.open(r2_path, 'wt', compresslevel=9) as f2:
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


def write_gff3(gff_path):
    genes = [
        ('chr1', 'Gene01', 79800, 82000, '+', [(79800, 82000)], [(80000, 81799)]),
        ('chr1', 'Gene02', 25000, 28000, '-', [(25000, 26000), (26800, 28000)], [(25200, 26000), (26800, 27800)]),
        ('chr1', 'Gene03', 52000, 56500, '+', [(52000, 53000), (53800, 54800), (55500, 56500)], [(52200, 53000), (53800, 54800), (55500, 56300)]),
        ('chr1', 'Gene04', 120000, 124000, '-', [(120000, 121200), (122200, 124000)], [(120200, 121200), (122200, 123600)]),
        ('chr2', 'Gene05', 12000, 15000, '+', [(12000, 13000), (13800, 15000)], [(12200, 13000), (13800, 14800)]),
        ('chr2', 'Gene06', 38000, 42500, '-', [(38000, 39200), (40000, 41000), (41600, 42500)], [(38200, 39200), (40000, 41000), (41600, 42300)]),
        ('chr2', 'Gene07', 64000, 67000, '+', [(64000, 65000), (65800, 67000)], [(64100, 65000), (65800, 66800)]),
        ('chr2', 'Gene08', 86000, 89000, '-', [(86000, 87100), (87900, 89000)], [(86200, 87100), (87900, 88800)]),
        ('chr3', 'Gene09', 1500, 3500, '+', [(1500, 2200), (2600, 3500)], [(1600, 2200), (2600, 3400)]),
        ('chr3', 'Gene10', 4800, 6800, '-', [(4800, 5600), (6000, 6800)], [(4900, 5600), (6000, 6700)]),
    ]
    with open(gff_path, 'w') as gff_fh:
        gff_fh.write('##gff-version 3\n')
        for chrom, gid, g_start, g_end, strand, exons, cdss in genes:
            gff_fh.write(f'{chrom}\tsynthetic\tgene\t{g_start}\t{g_end}\t.\t{strand}\t.\tID={gid};Name={gid}\n')
            gff_fh.write(f'{chrom}\tsynthetic\tmRNA\t{g_start}\t{g_end}\t.\t{strand}\t.\tID={gid}.1;Parent={gid}\n')
            for i, (s, e) in enumerate(exons, 1):
                gff_fh.write(f'{chrom}\tsynthetic\texon\t{s}\t{e}\t.\t{strand}\t.\tID={gid}.1.exon{i};Parent={gid}.1\n')
            for i, (s, e) in enumerate(cdss, 1):
                gff_fh.write(f'{chrom}\tsynthetic\tCDS\t{s}\t{e}\t.\t{strand}\t0\tID={gid}.1.cds{i};Parent={gid}.1\n')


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

    write_gff3(os.path.join(OUT_DIR, 'qtlseq_genes.gff3'))

    for kind, prefix in (('parent', 'qtlseq_parent'),
                         ('bulk1', 'qtlseq_bulk1'),
                         ('bulk2', 'qtlseq_bulk2')):
        write_sample_fastqs(rng, contigs, site_map, kind, prefix)

    print('Generated QTL-seq test dataset in {}'.format(OUT_DIR))


if __name__ == '__main__':
    main()
