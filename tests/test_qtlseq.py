import gzip
import json
import os
import shutil
import subprocess as sbp
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd

import qtlseq
from qtlseq import __version__ as _q_ver
from qtlseq.align import build_align_pipeline, prepare_bam
from qtlseq.annotate import VariantAnnotator
from qtlseq.autoparams import (
    CLASSIC_DEFAULTS,
    resolve_depth_bounds,
    resolve_fastp_params,
    resolve_min_contig_len,
    resolve_window_and_step,
)
from qtlseq.calling import build_chunks, read_contigs
from qtlseq.cli import build_qtlplot_parser, build_qtlseq_parser, validate_qtlplot_args, validate_qtlseq_args
from qtlseq.exec import run_pipeline
from qtlseq.index import VariantFilter, compute_snp_index, exact_fn_pair, natural_chrom_key, simulate_fn_pair
from qtlseq.pipeline import (
    PipelineConfig,
    PlotConfig,
    _check_and_save_resume_state,
    _file_fingerprint,
    _invalidate_vcf_artifacts,
    _ref_index_ready,
    run_plot_pipeline,
)
from qtlseq.plotting import _effective_dpi, filter_and_select_contigs, read_contig_lengths, render_plots
from qtlseq.preprocess import DEFAULT_FASTP_PARAMS, build_fastp_cmd, build_index_cmd, trim_fastqs
from qtlseq.qc import collect_bam_metrics, collect_fastq_metrics, diagnose_parameters, parse_markdup_stats, write_qc_outputs
from qtlseq.window import compute_sliding_windows, detect_candidate_regions, load_tables, write_candidate_variants


class TestQTLseqV3(unittest.TestCase):

    def test_library_api_exports(self):
        self.assertEqual(qtlseq.__version__, '3.0.1')
        self.assertIsNotNone(qtlseq.run_full_pipeline)
        self.assertIsNotNone(qtlseq.run_plot_pipeline)
        self.assertIsNotNone(qtlseq.PipelineConfig)
        self.assertIsNotNone(qtlseq.PlotConfig)

    def test_aligner_commands_minibwa_bwa_bwamem2(self):
        self.assertEqual(build_index_cmd('minibwa', 'ref.fa', 4), ['minibwa', 'index', '-t', '4', 'ref.fa'])
        self.assertEqual(build_index_cmd('bwa', 'ref.fa', 4), ['bwa', 'index', 'ref.fa'])
        self.assertEqual(build_index_cmd('bwa-mem2', 'ref.fa', 4), ['bwa-mem2', 'index', 'ref.fa'])

        self.assertEqual(
            build_align_pipeline('minibwa', 'ref.fa', 'r1.fq', 'r2.fq', 4, '1G', 'tmp', 'out.bam')[0][:3],
            ['minibwa', 'map', '-t'],
        )
        self.assertEqual(
            build_align_pipeline('bwa', 'ref.fa', 'r1.fq', 'r2.fq', 4, '1G', 'tmp', 'out.bam')[0][:2],
            ['bwa', 'mem'],
        )
        self.assertEqual(
            build_align_pipeline('bwa-mem2', 'ref.fa', 'r1.fq', 'r2.fq', 4, '1G', 'tmp', 'out.bam')[0][:2],
            ['bwa-mem2', 'mem'],
        )

    def test_strand_bias_zero_disables_filter(self):
        vf_zero = VariantFilter(8, 250, 0.3, 0)
        rec = vf_zero.apply('0/0', '20,0', '15,5', '5,15', ('0,0', '20,0'))
        self.assertEqual(rec['type'], 'keep')

        vf_seven = VariantFilter(8, 250, 0.3, 7)
        rec2 = vf_seven.apply('0/0', '20,0', '15,5', '5,15', ('0,0', '20,0'))
        self.assertEqual(rec2['type'], 'discard')
        self.assertEqual(rec2['reason'], 'strand_bias')

    def test_biallelic_and_two_parent_filtering(self):
        vf = VariantFilter(8, 250, 0.3, 7)
        self.assertEqual(vf.apply('1/1', '0,20,0', '0,20,0', '0,0,20', None)['reason'], 'non_biallelic')
        self.assertEqual(vf.apply('0/0', '20,0', '20,0', '20,0', None)['reason'], 'monomorphic')

        vf2 = VariantFilter(8, 250, 0.3, 7, has_parent2=True)
        # Opposite homozygous parents (0/0 and 1/1) -> kept
        rec_ok = vf2.apply('0/0', '20,0', '2,18', '18,2', None, parent2_gt='1/1', parent2_ad='0,20')
        self.assertEqual(rec_ok['type'], 'keep')
        # Same homozygous parents (0/0 and 0/0) -> discarded with parent2_mismatch
        rec_same = vf2.apply('0/0', '20,0', '2,18', '18,2', None, parent2_gt='0/0', parent2_ad='20,0')
        self.assertEqual(rec_same['reason'], 'parent2_mismatch')
        # Heterozygous parent2 (0/1) -> discarded with parent2_mismatch
        rec_het = vf2.apply('0/0', '20,0', '2,18', '18,2', None, parent2_gt='0/1', parent2_ad='10,10')
        self.assertEqual(rec_het['reason'], 'parent2_mismatch')

    def test_ann_filter_summary_seed_and_candidates_via_run_plot_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            seq = ['N'] * 2000
            for idx, b in enumerate('ATGGGTCCCTAA'):
                seq[100 + idx] = b  # chr1:101..112
            ref_fa = os.path.join(tmp, 'ref.fa')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\n' + ''.join(seq) + '\n')
            gff_path = os.path.join(tmp, 'genes.gff3')
            with open(gff_path, 'w') as fh:
                fh.write('##gff-version 3\n')
                fh.write('chr1\tsim\tgene\t90\t130\t.\t+\t.\tID=GeneA;Name=GeneA\n')
                fh.write('chr1\tsim\tmRNA\t90\t130\t.\t+\t.\tID=GeneA.1;Parent=GeneA\n')
                fh.write('chr1\tsim\texon\t90\t130\t.\t+\t.\tParent=GeneA.1\n')
                fh.write('chr1\tsim\tCDS\t101\t112\t.\t+\t0\tParent=GeneA.1\n')

            vcf_path = os.path.join(tmp, 'in.vcf')
            with open(vcf_path, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n')
                fh.write('##contig=<ID=chr1,length=2000>\n')
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tparent\tbulk1\tbulk2\n')
                fh.write('chr1\t101\t.\tA\tG\t50\t.\tDP=40\tGT:AD:ADF:ADR\t0/0:20,0:10,0:10,0\t0/0:20,0:10,0:10,0\t1/1:0,20:0,10:0,10\n')
                fh.write('chr1\t104\t.\tG\tC\t50\t.\tDP=40\tGT:AD\t0/0:20,0\t0/1:18,2\t1/1:2,18\n')
                # Monomorphic discarded site
                fh.write('chr1\t150\t.\tC\tT\t50\t.\tDP=40\tGT:AD\t0/0:20,0\t0/0:20,0\t0/0:20,0\n')

            out1 = os.path.join(tmp, 'out1')
            out2 = os.path.join(tmp, 'out2')
            cfg1 = PlotConfig(vcf=vcf_path, out=out1, ref=ref_fa, gff=gff_path, n_rep=500, window=50, step=10, seed=42, igv=True)
            cfg2 = PlotConfig(vcf=vcf_path, out=out2, ref=ref_fa, gff=gff_path, n_rep=500, window=50, step=10, seed=42)
            s1 = run_plot_pipeline(cfg1)
            s2 = run_plot_pipeline(cfg2)

            # Reproducibility with --seed 42
            with open(os.path.join(out1, 'tables', 'snp_index.tsv')) as f1, open(os.path.join(out2, 'tables', 'snp_index.tsv')) as f2:
                self.assertEqual(f1.read(), f2.read())

            for rel in (
                os.path.join('tables', 'snp_index.tsv'),
                os.path.join('tables', 'sliding_window.tsv'),
                os.path.join('tables', 'filter_summary.tsv'),
                os.path.join('tables', 'snp_index.igv'),
                os.path.join('candidates', 'candidate_regions.tsv'),
                os.path.join('candidates', 'candidate_variants.tsv'),
                os.path.join('qc', 'qc_metrics.json'),
                os.path.join('qc', 'qc_summary.tsv'),
                os.path.join('vcf', 'qtlseq.annotated.vcf.gz'),
                os.path.join('plots', 'delta_snp_index_manhattan.png'),
                'summary.json',
            ):
                self.assertTrue(os.path.isfile(os.path.join(out1, rel)), rel)

            fs_df = pd.read_csv(os.path.join(out1, 'tables', 'filter_summary.tsv'), sep='\t')
            fs_map = dict(zip(fs_df['stage'], fs_df['count']))
            self.assertEqual(fs_map['total_vcf_records'], 3)
            self.assertEqual(fs_map['kept_variants'], 2)
            self.assertEqual(fs_map['discard_monomorphic'], 1)

            cv_df = pd.read_csv(os.path.join(out1, 'candidates', 'candidate_variants.tsv'), sep='\t')
            self.assertEqual(cv_df.iloc[0]['IMPACT'], 'HIGH')
            self.assertEqual(cv_df.iloc[0]['GENE'], 'GeneA')
            self.assertEqual(cv_df.iloc[0]['EFFECT'], 'start_lost')

            with open(os.path.join(out1, 'summary.json')) as jf:
                loaded = json.load(jf)
            self.assertEqual(loaded['version'], '3.0.1')
            self.assertGreaterEqual(len(s1['candidate_regions']), 1)

    def test_vectorized_fn_and_bc_simulation(self):
        rng = np.random.default_rng(123)
        p99_fn, p95_fn = simulate_fn_pair(rng, 20, 40, 15, 25, 2, 4000, 0.3, pop='Fn')
        self.assertGreater(p99_fn, p95_fn)

        rng_bc = np.random.default_rng(123)
        p99_bc, p95_bc = simulate_fn_pair(rng_bc, 20, 40, 15, 25, 2, 4000, 0.3, pop='BC')
        self.assertGreaterEqual(p99_bc, p95_bc)
        self.assertTrue(0.0 < p95_bc <= 1.0)

    def test_smooth_vectorized_and_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = [
                ('chr1', 50000, 'snp', 20, 20, 0.5, 0.4, 0.1, 0.9, 0.8),
                ('chr1', 100000, 'snp', 20, 20, 0.5, 0.4, 0.2, 0.8, 0.6),
                ('chr1', 210000, 'snp', 20, 20, 0.5, 0.4, 0.3, 0.7, 0.4),
                ('chrS', 100000, 'snp', 20, 20, 0.4, 0.3, 0.2, 0.6, 0.4),
            ]
            pd.DataFrame(rows).to_csv(os.path.join(tmp, 'snp_index.tsv'), sep='\t', header=False, index=False)
            compute_sliding_windows(tmp, window_kb=100, step_kb=20, include_indel=False, has_annotation=False)
            win_df = pd.read_csv(os.path.join(tmp, 'sliding_window.tsv'), sep='\t', header=None)

            chr_s = win_df[win_df[0] == 'chrS']
            self.assertEqual(len(chr_s), 1)
            self.assertAlmostEqual(float(chr_s.iloc[0, 6]), 0.4, places=4)
            chr_1 = win_df[win_df[0] == 'chr1']
            self.assertEqual(int(chr_1.iloc[-1, 1]), 170000)

    def test_contig_selection_and_dpi_clamp(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf_path = os.path.join(tmp, 'many.vcf')
            with open(vcf_path, 'w') as vcf_fh:
                vcf_fh.write('##fileformat=VCFv4.2\n')
                for idx in range(55):
                    vcf_fh.write('##contig=<ID=c{:02d},length={},assembly=v1>\n'.format(idx, (idx + 1) * 10000))
                vcf_fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tparent\tbulk1\tbulk2\n')

            snp_rows = [('c{:02d}'.format(i), 1000, 'snp', 20, 20, 0.5, 0.4, 0.2, 0.8, 0.6) for i in range(55)]
            win_rows = [('c{:02d}'.format(i), 5000, 0.5, 0.4, 0.2, 0.8, 0.6) for i in range(55)]
            snp_df = pd.DataFrame(snp_rows, columns=[
                'CHROM', 'POSI', 'variant', 'bulk1_depth', 'bulk2_depth',
                'p99', 'p95', 'bulk1_SNPindex', 'bulk2_SNPindex', 'delta_SNPindex'
            ])
            win_df = pd.DataFrame(win_rows, columns=[
                'CHROM', 'POSI', 'mean_p99', 'mean_p95',
                'mean_bulk1_SNPindex', 'mean_bulk2_SNPindex', 'mean_delta_SNPindex'
            ])

            self.assertEqual(read_contig_lengths(vcf_path)['c54'], 550000)
            selected, _, _ = filter_and_select_contigs(
                snp_df.assign(POSI=snp_df['POSI'] / 1e6), win_df.assign(POSI=win_df['POSI'] / 1e6),
                vcf_path, chroms='c10,c05', min_contig_len=0, max_contigs=10,
            )
            self.assertEqual(selected, ['c10', 'c05'])

            # Giant figure height test: verify DPI clamping prevents SystemError
            render_plots(
                out_dir=tmp, vcf_path=vcf_path, snp_index_df=snp_df, sliding_window_df=win_df,
                line_colors='#C3310F,#009E72,#FDB003', dot_colors='#74D3AE,#FFBE0B,#B3B8DD',
                fig_width=7.5, fig_height=4.0, dpi=200, max_contigs=10, out_format='png',
            )
            self.assertTrue(os.path.isfile(os.path.join(tmp, 'delta_snp_index_manhattan.png')))

            import matplotlib.pyplot as plt
            huge_fig = plt.figure(figsize=(10, 300))
            try:
                clamped = _effective_dpi(huge_fig, 150, False)
                self.assertLessEqual(clamped * 300, 28000)
            finally:
                plt.close(huge_fig)

    def test_trim_fastp_command_and_legacy_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            cmd, t1, t2 = build_fastp_cmd('r1.fq.gz', 'r2.fq.gz', tmp, 'parent.0000', 32)
            self.assertEqual(cmd[0], 'fastp')
            self.assertIn('--detect_adapter_for_pe', cmd)
            self.assertEqual(cmd[cmd.index('-w') + 1], '16')
            self.assertTrue(cmd[cmd.index('-h') + 1].endswith(os.path.join('qc', 'fastp', 'parent.0000.html')))
            self.assertTrue(cmd[cmd.index('-j') + 1].endswith(os.path.join('qc', 'fastp', 'parent.0000.json')))
            self.assertTrue(t1.endswith('parent.0000.1.trim.fastq.gz'))
            self.assertTrue(t2.endswith('parent.0000.2.trim.fastq.gz'))

            with self.assertRaises(SystemExit):
                build_fastp_cmd('r1.fq', 'r2.fq', tmp, 'p.0000', 4, trim_params='33,adp:2:30:10')

    def test_trim_fastqs_catches_silent_fastp_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.makedirs(os.path.join(tmp, 'fastq'), exist_ok=True)
            os.makedirs(os.path.join(tmp, 'logs'), exist_ok=True)

            def fake_run_cmd(cmd, log_path, append=True):
                with open(log_path, 'a') as fh:
                    fh.write('ERROR: sequence and quality have different length:\n')
                with open(cmd[cmd.index('-o') + 1], 'wb') as o1, open(cmd[cmd.index('-O') + 1], 'wb') as o2:
                    o1.write(b'partial')
                    o2.write(b'partial')

            with mock.patch('qtlseq.preprocess.run_cmd', side_effect=fake_run_cmd):
                with self.assertRaises(SystemExit) as ctx:
                    trim_fastqs('r1.fq.gz', 'r2.fq.gz', tmp, 'bulk1.0000', 4)
            self.assertEqual(ctx.exception.code, 1)
            self.assertFalse(os.path.exists(os.path.join(tmp, 'fastq', 'bulk1.0000.1.trim.fastq.gz')))
            self.assertFalse(os.path.exists(os.path.join(tmp, 'fastq', 'bulk1.0000.2.trim.fastq.gz')))

    def test_run_pipeline_catches_upstream_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(sbp.CalledProcessError):
                run_pipeline(
                    [[sys.executable, '-c', 'import sys; sys.exit(2)'],
                     [sys.executable, '-c', 'import sys; sys.stdin.read(); sys.exit(0)']],
                    os.path.join(tmp, 'pipe.log'),
                )

    def test_calling_fai_chunking_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref = os.path.join(tmp, 'ref.fa')
            with open(ref + '.fai', 'w') as fh:
                fh.write('chrA\t500000\t0\t80\t81\n')
                fh.write('chrB\t100000\t0\t80\t81\n')
                fh.write('chrC\t100000\t0\t80\t81\n')
            os.makedirs(os.path.join(tmp, 'vcf'))
            contigs = read_contigs(ref)
            self.assertEqual(contigs[0], ('chrA', 500000))
            chunks = build_chunks(contigs, tmp, 'qtlseq', threads=2)
            self.assertGreaterEqual(len(chunks), 2)
            self.assertEqual(chunks[0]['region_flag'], '-r')

    def test_cli_validation_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = os.path.join(tmp, 'v.vcf')
            gff = os.path.join(tmp, 'g.gff3')
            open(vcf, 'w').close()
            open(gff, 'w').close()
            parser = build_qtlplot_parser()

            bad_min = parser.parse_args(['-v', vcf, '-n1', '20', '-n2', '20', '-o', tmp, '-m', '1.0'])
            with self.assertRaises(SystemExit):
                validate_qtlplot_args(bad_min)

            missing_ref = parser.parse_args(['-v', vcf, '-n1', '20', '-n2', '20', '-o', tmp, '-g', gff])
            with self.assertRaises(SystemExit):
                validate_qtlplot_args(missing_ref)

            seq_parser = build_qtlseq_parser()
            parsed = seq_parser.parse_args([
                '-r', vcf, '-p', 'p.bam', '-p2', 'p2.bam', '-b1', 'b1.bam', '-b2', 'b2.bam',
                '-n1', '20', '-n2', '20', '-o', tmp, '--pop', 'BC', '--seed', '42', '--resume',
            ])
            self.assertEqual(parsed.pop, 'BC')
            self.assertTrue(parsed.resume)
            self.assertEqual(parsed.seed, 42)
            self.assertEqual(parsed.parent2, ['p2.bam'])

    def test_variant_annotator_gff3_and_gtf_comprehensive(self):
        with tempfile.TemporaryDirectory() as tmp:
            seq = ['N'] * 10000
            for idx, b in enumerate('CCCCTTTTTT' + 'ATGAAACCT' + 'G'):
                seq[1000 + idx] = b
            for idx, b in enumerate('GTACGGGGAA'):
                seq[1020 + idx] = b
            for idx, b in enumerate('GTGAATAA' + 'AAAAAAA'):
                seq[1030 + idx] = b

            revcomp_target = 'TCATTTGGGCCCAAACAT'
            seq[3019] = 'A'
            for idx, b in enumerate(revcomp_target):
                seq[3001 + idx] = b

            ref_fa = os.path.join(tmp, 'ref.fa')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\n' + ''.join(seq) + '\n')

            gff_path = os.path.join(tmp, 'genes.gff3')
            with open(gff_path, 'w') as fh:
                fh.write('##gff-version 3\n')
                fh.write('chr1\tsim\tgene\t1001\t1045\t.\t+\t.\tID=G_POS;Name=G_POS\n')
                fh.write('chr1\tsim\tmRNA\t1001\t1045\t.\t+\t.\tID=G_POS.1;Parent=G_POS\n')
                fh.write('chr1\tsim\texon\t1001\t1020\t.\t+\t.\tParent=G_POS.1\n')
                fh.write('chr1\tsim\texon\t1031\t1045\t.\t+\t.\tParent=G_POS.1\n')
                fh.write('chr1\tsim\tCDS\t1011\t1020\t.\t+\t0\tParent=G_POS.1\n')
                fh.write('chr1\tsim\tCDS\t1031\t1038\t.\t+\t2\tParent=G_POS.1\n')
                fh.write('chr1\tsim\tgene\t3000\t3025\t.\t-\t.\tID=G_NEG;Name=G_NEG\n')
                fh.write('chr1\tsim\tmRNA\t3000\t3025\t.\t-\t.\tID=G_NEG.1;Parent=G_NEG\n')
                fh.write('chr1\tsim\texon\t3000\t3025\t.\t-\t.\tParent=G_NEG.1\n')
                fh.write('chr1\tsim\tCDS\t3002\t3020\t.\t-\t1\tParent=G_NEG.1\n')

            ann = VariantAnnotator(ref_fa, gff_path)
            self.assertIn('|start_lost|HIGH|G_POS|', ann.annotate_variant('chr1', 1011, 'A', 'G'))
            self.assertIn('|missense_variant|MODERATE|G_POS|', ann.annotate_variant('chr1', 1014, 'A', 'C'))
            self.assertIn('|synonymous_variant|LOW|G_POS|', ann.annotate_variant('chr1', 1016, 'A', 'G'))
            self.assertIn('|stop_gained|HIGH|G_POS|', ann.annotate_variant('chr1', 1033, 'G', 'T'))
            self.assertIn('|stop_lost|HIGH|G_POS|', ann.annotate_variant('chr1', 1036, 'T', 'C'))
            self.assertIn('|frameshift_variant|HIGH|G_POS|', ann.annotate_variant('chr1', 1014, 'AA', 'A'))
            self.assertIn('|inframe_deletion|MODERATE|G_POS|', ann.annotate_variant('chr1', 1013, 'GAAA', 'G'))
            self.assertIn('|splice_donor_variant|HIGH|G_POS|', ann.annotate_variant('chr1', 1021, 'G', 'A'))
            self.assertIn('|splice_acceptor_variant|HIGH|G_POS|', ann.annotate_variant('chr1', 1030, 'G', 'A'))
            self.assertIn('|5_prime_UTR_variant|MODIFIER|G_POS|', ann.annotate_variant('chr1', 1005, 'T', 'C'))
            self.assertIn('|3_prime_UTR_variant|MODIFIER|G_POS|', ann.annotate_variant('chr1', 1042, 'A', 'G'))
            self.assertIn('|upstream_gene_variant|MODIFIER|G_POS|', ann.annotate_variant('chr1', 500, 'N', 'A'))
            self.assertIn('|intergenic_region|MODIFIER|', ann.annotate_variant('chr1', 9000, 'N', 'A'))
            self.assertIn('|start_lost|HIGH|G_NEG|', ann.annotate_variant('chr1', 3019, 'T', 'C'))

            gtf_path = os.path.join(tmp, 'genes.gtf')
            with open(gtf_path, 'w') as fh:
                fh.write('chr1\tsim\texon\t1001\t1020\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1"; gene_name "SymG1";\n')
                fh.write('chr1\tsim\tCDS\t1011\t1020\t.\t+\t0\tgene_id "G1"; transcript_id "G1.1"; gene_name "SymG1";\n')
                fh.write('chr1\tsim\texon\t1031\t1045\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1"; gene_name "SymG1";\n')
                fh.write('chr1\tsim\tCDS\t1031\t1038\t.\t+\t2\tgene_id "G1"; transcript_id "G1.1"; gene_name "SymG1";\n')

            in_vcf = os.path.join(tmp, 'raw.vcf')
            out_vcf = os.path.join(tmp, 'ann.vcf.gz')
            with open(in_vcf, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n')
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tparent\tbulk1\tbulk2\n')
                fh.write('chr1\t1011\t.\tA\tG\t50\t.\tDP=30\tGT:AD\t0/0:20,0\t0/1:15,5\t1/1:0,20\n')

            VariantAnnotator(ref_fa, gtf_path).annotate_vcf(in_vcf, out_vcf)
            with gzip.open(out_vcf, 'rt') as gz_fh:
                body = [ln for ln in gz_fh if not ln.startswith('#')]
            self.assertIn('ANN=G|start_lost|HIGH|SymG1|G1|', body[0])

    def test_claude_review_fixes_qtlseq(self):
        # M2: --pop BC defaults -m to 0.0
        p = build_qtlplot_parser()
        with tempfile.TemporaryDirectory() as tmp:
            vcf = os.path.join(tmp, 'v.vcf')
            open(vcf, 'w').close()
            args_bc = p.parse_args(['-v', vcf, '-n1', '20', '-n2', '20', '-o', tmp, '--pop', 'BC'])
            cfg_bc = validate_qtlplot_args(args_bc)
            self.assertEqual(cfg_bc.min_snpindex, 0.0)
            args_fn = p.parse_args(['-v', vcf, '-n1', '20', '-n2', '20', '-o', tmp, '--pop', 'Fn'])
            self.assertEqual(validate_qtlplot_args(args_fn).min_snpindex, 0.3)

            # Invalid --format validation
            bad_fmt = p.parse_args(['-v', vcf, '-n1', '20', '-n2', '20', '-o', tmp, '-f', 'exe'])
            with self.assertRaises(SystemExit):
                validate_qtlplot_args(bad_fmt)

            # M7: minibwa -l command
            self.assertEqual(build_index_cmd('minibwa', 'r.fa', 4, low_mem=True), ['minibwa', 'index', '-l', 'r.fa'])
            self.assertIn('-l 50', DEFAULT_FASTP_PARAMS)

            # Natural sort & NA contig handling
            self.assertEqual(sorted(['chr10', 'chr2', 'chr1'], key=natural_chrom_key), ['chr1', 'chr2', 'chr10'])
            rows = [('NA', 100, 'snp', 20, 20, 0.5, 0.4, 0.1, 0.9, 0.8)]
            pd.DataFrame(rows).to_csv(os.path.join(tmp, 'snp_index.tsv'), sep='\t', header=False, index=False)
            compute_sliding_windows(tmp, window_kb=1, step_kb=1, include_indel=False, has_annotation=False)
            snp_df, win_df = load_tables(tmp, has_annotation=False)
            self.assertEqual(str(win_df.iloc[0]['CHROM']), 'NA')
            regions = detect_candidate_regions(tmp, snp_df, win_df, window_kb=2000, contig_lengths={'NA': 500})
            self.assertLessEqual(regions[0]['END'], 500)

            # Thread-independent --seed across >200 depth pairs
            v_multi = os.path.join(tmp, 'seed.vcf')
            with open(v_multi, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tb1\tb2\n')
                for idx in range(220):
                    d1 = 10 + (idx % 20)
                    d2 = 10 + (idx // 20)
                    fh.write('chr1\t{}\t.\tA\tG\t50\t.\tMQ=60\tGT:AD\t0/0:20,0\t0/1:{},{}\t1/1:{},{}\n'.format(
                        idx + 1, d1 // 2, d1 - d1 // 2, d2 // 2, d2 - d2 // 2
                    ))
            out_t1 = os.path.join(tmp, 't1')
            out_t2 = os.path.join(tmp, 't2')
            os.makedirs(out_t1)
            os.makedirs(out_t2)
            compute_snp_index(v_multi, out_t1, n_rep=200, min_depth=8, min_snpindex=0.0, threads=1, seed=99, null_method='sim')
            compute_snp_index(v_multi, out_t2, n_rep=200, min_depth=8, min_snpindex=0.0, threads=2, seed=99, null_method='sim')
            with open(os.path.join(out_t1, 'snp_index.tsv')) as a, open(os.path.join(out_t2, 'snp_index.tsv')) as b:
                self.assertEqual(a.read(), b.read())

            # M5: Co-located SNP + indel at identical CHROM, POS
            co_vcf = os.path.join(tmp, 'coloc.vcf')
            with open(co_vcf, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tb1\tb2\n')
                fh.write('chr1\t50\t.\tA\tG\t50\t.\tANN=G|missense_variant|MODERATE|GeneS|GeneS|\tGT:AD\t0/0:20,0\t0/0:20,0\t1/1:0,20\n')
                fh.write('chr1\t50\t.\tAT\tA\t50\t.\tANN=A|frameshift_variant|HIGH|GeneI|GeneI|\tGT:AD\t0/0:20,0\t0/0:20,0\t1/1:0,20\n')
            co_snp_df = pd.DataFrame([
                ('chr1', 50, 'snp', 'MODERATE', 20, 20, 0.8, 0.7, 0.0, 1.0, 1.0),
                ('chr1', 50, 'indel', 'HIGH', 20, 20, 0.8, 0.7, 0.0, 1.0, 1.0),
            ], columns=['CHROM', 'POSI', 'variant', 'impact', 'bulk1_depth', 'bulk2_depth', 'p99', 'p95', 'bulk1_SNPindex', 'bulk2_SNPindex', 'delta_SNPindex'])
            cands = write_candidate_variants(tmp, co_snp_df, co_vcf, has_annotation=True)
            by_var = {r['VARIANT']: r for r in cands}
            self.assertEqual(by_var['snp']['REF'], 'A')
            self.assertEqual(by_var['indel']['REF'], 'AT')

    def test_annotator_gtf_stop_splice_priority_minus_strand_and_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            # + strand transcript with exon ending at 20, intron 21..40, stop_codon outside CDS at 41..43
            # bases 1..20: ATGCCGAAAGGGCCCAAGTC ; 21..40: GTAGCCCCCCCCCCCCACAG ; 41..46: TAAAAT
            # CDS: ATG CCG AAA GGG CCC AAG TC + A ( wait: 15..20 is 6bp, 1..20 = 20bp; phase 0 needs multiple of 3 -> 1..21 = 21bp!)
            # Make exon1=1..18 (ATG CCG AAA GGG CCC AAG = 18bp), intron 19..38 (GT..AG), exon2=39..50 (CDS 39..41=GGC, stop_codon 42..44=TAA)
            # Minus-strand gene on chr1 200..220: exon=200..220, CDS=200..217 (18bp, phase=0)
            seq = ['A'] * 300
            for idx, b in enumerate('ATGCCGAAAGGGCCCAAG' + 'GT' + 'CCCCCCCCCCCCCCCC' + 'AG' + 'GGCTAA'):
                seq[0 + idx] = b  # 1-based pos 1..44
            # Minus-strand 1-based 201..218 -> revcomp of ATGCCGAAAGGGCCCTAA is TTAGGGCCCTTTCGGCAT
            for idx, b in enumerate('TTAGGGCCCTTTCGGCAT'):
                seq[200 + idx] = b
            ref_fa = os.path.join(tmp, 'ref.fa')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\n' + ''.join(seq) + '\n')

            gtf = os.path.join(tmp, 'test.gtf')
            with open(gtf, 'w') as fh:
                fh.write('chr1\tsim\texon\t1\t18\t.\t+\t.\tgene_id "GP"; transcript_id "GP.1"; gene_name "GP";\n')
                fh.write('chr1\tsim\tCDS\t1\t18\t.\t+\t0\tgene_id "GP"; transcript_id "GP.1";\n')
                fh.write('chr1\tsim\texon\t39\t50\t.\t+\t.\tgene_id "GP"; transcript_id "GP.1";\n')
                fh.write('chr1\tsim\tCDS\t39\t41\t.\t+\t0\tgene_id "GP"; transcript_id "GP.1";\n')
                fh.write('chr1\tsim\tstop_codon\t42\t44\t.\t+\t0\tgene_id "GP"; transcript_id "GP.1";\n')
                fh.write('chr1\tsim\texon\t201\t218\t.\t-\t.\tgene_id "GM"; transcript_id "GM.1"; gene_name "GM";\n')
                fh.write('chr1\tsim\tCDS\t201\t218\t.\t-\t0\tgene_id "GM"; transcript_id "GM.1";\n')

            ann = VariantAnnotator(ref_fa, gtf)
            # M3: GTF stop_codon outside CDS -> stop_lost (HIGH)
            self.assertIn('|stop_lost|HIGH|', ann.annotate_variant('chr1', 42, 'T', 'C'))
            # M3: Exon+splice-donor 3bp in-frame-length deletion spanning 18..20 -> splice_donor_variant (HIGH)
            self.assertIn('|splice_donor_variant|HIGH|', ann.annotate_variant('chr1', 17, 'AGGT', 'A'))
            # Minor: Minus-strand 3bp deletion at 212..214 (1-based CDS offsets: pos 218=0,217=1,216=2, 215=3, 214=4 -> disruptive!)
            # VCF pos 211 ref='TTTC' (211..214), alt='T' -> normalized deleted bases 212..214 -> CDS indices 4,5,6 -> first_idx=4 -> disruptive
            res_neg = ann.annotate_variant('chr1', 211, 'TTTC', 'T')
            self.assertIn('|disruptive_inframe_deletion|MODERATE|', res_neg)

            # QC helpers
            fq1 = os.path.join(tmp, 'r1.fq.gz')
            fq2 = os.path.join(tmp, 'r2.fq.gz')
            with gzip.open(fq1, 'wt') as f1, gzip.open(fq2, 'wt') as f2:
                f1.write('@r1\nACGTACGTAC\n+\nIIIIIIIIII\n')
                f2.write('@r1\nTGCATGCATG\n+\nIIIIIIIIII\n')
            fq_m = collect_fastq_metrics(fq1, fq2, 's0', 'parent')
            self.assertEqual(fq_m['mode'], 'sampled')
            self.assertEqual(fq_m['r1_mean_len'], 10.0)

            md_stats = os.path.join(tmp, 'm.stats')
            with open(md_stats, 'w') as fh:
                fh.write('EXAMINED: 100\nDUPLICATE TOTAL: 40\n')
            self.assertEqual(parse_markdup_stats(md_stats)['duplicate_rate'], 0.4)
            diag = diagnose_parameters(
                {'fastq': [], 'bam': {'parent': {'mapped_rate': 0.5, 'duplicate_rate': 0.4, 'depth_median_covered': 5}}},
                {'min_depth': 8, 'max_depth': 250, 'min_mq': 40, 'window': 2000},
                tool='qtlseq',
            )
            self.assertGreaterEqual(len(diag['warnings']), 2)

            # M6: resume state mismatch
            os.makedirs(os.path.join(tmp, 'res', 'logs'))
            _check_and_save_resume_state(os.path.join(tmp, 'res'), {'mode': '1-parent', 'aligner': 'minibwa'}, True, False)
            with self.assertRaises(SystemExit):
                _check_and_save_resume_state(os.path.join(tmp, 'res'), {'mode': '2-parent', 'aligner': 'minibwa'}, True, True)
            self.assertFalse(_ref_index_ready('bwa', ref_fa, aligner_needed=True))
            with open(ref_fa + '.fai', 'w') as fh:
                fh.write('chr1\t300\t0\t300\t301\n')
            self.assertTrue(_ref_index_ready('bwa', ref_fa, aligner_needed=False))
            self.assertIsNotNone(prepare_bam)

    def test_auto_params_trim_and_warnings(self):
        # 1. Auto depth bounds across low (7x), normal (30x), high (200x), plus single-side clamping
        dmin_lo, _, dmax_lo, _, _ = resolve_depth_bounds(
            'auto', 'auto', {'parent': {'median': 9, 'p99': 26}, 'bulk1': {'median': 7, 'p99': 17}}
        )
        self.assertEqual((dmin_lo, dmax_lo), (5, 50))
        dmin_vlo, _, _, _, _ = resolve_depth_bounds(
            'auto', 'auto', {'parent': {'median': 4, 'p99': 15}, 'bulk1': {'median': 6, 'p99': 18}}
        )
        self.assertEqual(dmin_vlo, 5)

        dmin_mid, _, dmax_mid, _, _ = resolve_depth_bounds(
            'auto', 'auto', {'parent': {'median': 30, 'p99': 55}, 'bulk1': {'median': 32, 'p99': 60}}
        )
        self.assertEqual((dmin_mid, dmax_mid), (8, 96))

        dmin_hi, _, dmax_hi, _, _ = resolve_depth_bounds(
            'auto', 'auto', {'parent': {'median': 200, 'p99': 310}, 'bulk1': {'median': 190, 'p99': 290}}
        )
        self.assertEqual((dmin_hi, dmax_hi), (8, 600))

        dmin_c, _, dmax_c, _, _ = resolve_depth_bounds('auto', 3, {'parent': {'median': 30, 'p99': 50}})
        self.assertEqual((dmin_c, dmax_c), (3, 3))

        # 2. Auto min_contig_len across rice-like, synthetic, and fragmented draft genomes
        rice_contigs = {'Chr{:02d}'.format(i): 30_000_000 for i in range(1, 13)}
        for i in range(50):
            rice_contigs['scaf_{}'.format(i)] = 50_000
        self.assertEqual(resolve_min_contig_len('auto', rice_contigs)[0], 1_000_000)

        synth_contigs = {'chr1': 300_000, 'chr2': 200_000, 'chr3': 60_000, 'chr4': 20_000}
        self.assertEqual(resolve_min_contig_len('auto', synth_contigs)[0], 0)

        frag_contigs = {'ctg_{}'.format(i): 100_000 for i in range(200)}
        self.assertEqual(resolve_min_contig_len('auto', frag_contigs)[0], 0)

        # 3. Auto window/step scaling across small and large genomes
        small_df = pd.DataFrame({
            'CHROM': ['chr1'] * 120,
            'POSI': np.linspace(1000, 299_000, 120, dtype=int),
            'variant': ['snp'] * 120,
        })
        w_sm, _, s_sm, _, _ = resolve_window_and_step('auto', 'auto', small_df, {'chr1': 300_000}, tool='qtlseq')
        self.assertEqual((w_sm, s_sm), (20, 1))

        rice_df = pd.DataFrame({
            'CHROM': ['Chr{:02d}'.format((i % 12) + 1) for i in range(30_000)],
            'POSI': [1 + (i * 1000) % 29_000_000 for i in range(30_000)],
            'variant': ['snp'] * 30_000,
        })
        w_lg, _, s_lg, _, _ = resolve_window_and_step('auto', 'auto', rice_df, rice_contigs, tool='qtlseq')
        self.assertEqual((w_lg, s_lg), (1000, 50))

        with tempfile.TemporaryDirectory() as tmp:
            # 4. Auto fastp -l scaling by raw read length (including 100/150/250+ bp)
            for rlen, exp_l in (
                (36, '-l 25'), (50, '-l 35'), (75, '-l 50'),
                (100, '-l 65'), (150, '-l 100'), (250, '-l 120'),
            ):
                fq1 = os.path.join(tmp, 'len_{}_1.fq.gz'.format(rlen))
                fq2 = os.path.join(tmp, 'len_{}_2.fq.gz'.format(rlen))
                seq1 = ('ACGTACGTAC' * ((rlen // 10) + 1))[:rlen]
                seq2 = ('TGCATGCATG' * ((rlen // 10) + 1))[:rlen]
                with gzip.open(fq1, 'wt') as f1, gzip.open(fq2, 'wt') as f2:
                    for idx in range(20):
                        f1.write('@r{}\n{}\n+\n{}\n'.format(idx, seq1, 'I' * rlen))
                        f2.write('@r{}\n{}\n+\n{}\n'.format(idx, seq2, 'I' * rlen))
                tp, _ = resolve_fastp_params(fq1, fq2, None)
                self.assertIn(exp_l, tp)

            # 4b. Degraded 150bp & 75bp FASTQ probing + non-length quality loss guard
            deg150_1 = os.path.join(tmp, 'deg150_1.fq.gz')
            deg150_2 = os.path.join(tmp, 'deg150_2.fq.gz')
            s150_1 = ('ACGTACGTAC' * 15)
            s150_2 = ('TGCATGCATG' * 15)
            q150_deg = ('I' * 82) + ('#' * 68)
            with gzip.open(deg150_1, 'wt') as f1, gzip.open(deg150_2, 'wt') as f2:
                for idx in range(200):
                    f1.write('@r{}\n{}\n+\n{}\n'.format(idx, s150_1, q150_deg))
                    f2.write('@r{}\n{}\n+\n{}\n'.format(idx, s150_2, 'I' * 150))

            deg75_1 = os.path.join(tmp, 'deg75_1.fq.gz')
            deg75_2 = os.path.join(tmp, 'deg75_2.fq.gz')
            s75_1 = ('ACGTACGTAC' * 8)[:75]
            s75_2 = ('TGCATGCATG' * 8)[:75]
            q75_deg = ('I' * 33) + ('#' * 42)
            with gzip.open(deg75_1, 'wt') as f1, gzip.open(deg75_2, 'wt') as f2:
                for idx in range(200):
                    f1.write('@r{}\n{}\n+\n{}\n'.format(idx, s75_1, q75_deg))
                    f2.write('@r{}\n{}\n+\n{}\n'.format(idx, s75_2, 'I' * 75))

            if shutil.which('fastp'):
                tp_d150, _ = resolve_fastp_params(deg150_1, deg150_2, None)
                self.assertIn('-l 75', tp_d150)
                tp_d75, r_d75 = resolve_fastp_params(deg75_1, deg75_2, None)
                self.assertEqual(tp_d75, '-Q -L', msg=tp_d75)
                self.assertIn('adapter-only', r_d75)

            fq1_clean = os.path.join(tmp, 'len_75_1.fq.gz')
            fq2_clean = os.path.join(tmp, 'len_75_2.fq.gz')
            with mock.patch(
                'qtlseq.autoparams._probe_fastp_retention',
                side_effect=[
                    {'retention': 0.25, 'too_short_frac': 0.70, 'low_qual_frac': 0.05, 'before_reads': 20000},
                    {'retention': 0.65, 'too_short_frac': 0.30, 'low_qual_frac': 0.05, 'before_reads': 20000},
                ],
            ):
                tp_relax, r_relax = resolve_fastp_params(fq1_clean, fq2_clean, None)
                self.assertIn('-l 35', tp_relax)
                self.assertIn('relaxed', r_relax)

            with mock.patch(
                'qtlseq.autoparams._probe_fastp_retention',
                return_value={'retention': 0.20, 'too_short_frac': 0.05, 'low_qual_frac': 0.75, 'before_reads': 20000},
            ):
                tp_nonlen, _ = resolve_fastp_params(fq1_clean, fq2_clean, None)
                self.assertIn('-l 50', tp_nonlen)

            with mock.patch('qtlseq.autoparams._probe_fastp_retention', return_value={'error': 'timeout'}):
                tp_to, r_to = resolve_fastp_params(fq1_clean, fq2_clean, None)
                self.assertIn('-l 50', tp_to)
                self.assertIn('timed out', r_to)

            with mock.patch('qtlseq.autoparams._probe_fastp_retention', return_value={'error': 'failed'}):
                tp_fail, r_fail = resolve_fastp_params(fq1_clean, fq2_clean, None)
                self.assertIn('-l 50', tp_fail)
                self.assertIn('failed', r_fail)

            # 4c. Scaffold-level draft assembly window sizing (without species info)
            scaf_contigs = {'scaf_big_{}'.format(i): 500_000 for i in range(200)}
            for i in range(1800):
                scaf_contigs['scaf_sm_{}'.format(i)] = 166_667
            for i in range(500):
                scaf_contigs['ctg_tiny_{}'.format(i)] = 20_000
            scaf_df = pd.DataFrame({
                'CHROM': ['scaf_big_{}'.format(i % 200) for i in range(40_000)],
                'POSI': [1 + (i * 10) % 490_000 for i in range(40_000)],
                'variant': ['snp'] * 40_000,
            })
            w_scaf, _, s_scaf, _, scaf_meta = resolve_window_and_step(
                'auto', 'auto', scaf_df, scaf_contigs, tool='qtlseq'
            )
            self.assertEqual(scaf_meta['assembly_level'], 'scaffold-level')
            self.assertGreaterEqual(w_scaf, 10)
            self.assertLessEqual(w_scaf, 100)

            # 4d. Sparse-window guard excludes 1-SNP spike from candidate_regions
            snp_rows = []
            for idx in range(24):
                snp_rows.append({
                    'CHROM': 'Chr01', 'POSI': 100_000 + idx * 350_000, 'variant': 'snp',
                    'bulk1_depth': 20, 'bulk2_depth': 20,
                    'p99': 0.85, 'p95': 0.65,
                    'bulk1_SNPindex': 0.5, 'bulk2_SNPindex': 0.5, 'delta_SNPindex': 0.0,
                })
            snp_rows.append({
                'CHROM': 'Chr01', 'POSI': 10_000_000, 'variant': 'snp',
                'bulk1_depth': 20, 'bulk2_depth': 20,
                'p99': 0.85, 'p95': 0.65,
                'bulk1_SNPindex': 1.0, 'bulk2_SNPindex': 0.0, 'delta_SNPindex': 1.0,
            })
            for idx in range(5):
                snp_rows.append({
                    'CHROM': 'Chr01', 'POSI': 25_000_000 + idx * 50_000, 'variant': 'snp',
                    'bulk1_depth': 20, 'bulk2_depth': 20,
                    'p99': 0.85, 'p95': 0.65,
                    'bulk1_SNPindex': 0.95, 'bulk2_SNPindex': 0.05, 'delta_SNPindex': 0.90,
                })
            sp_snp_df = pd.DataFrame(snp_rows).sort_values('POSI').reset_index(drop=True)
            sp_win_df = pd.DataFrame([
                {'CHROM': 'Chr01', 'POSI': 10_000_000, 'mean_p99': 0.85, 'mean_p95': 0.65,
                 'mean_bulk1_SNPindex': 1.0, 'mean_bulk2_SNPindex': 0.0, 'mean_delta_SNPindex': 1.0},
                {'CHROM': 'Chr01', 'POSI': 25_100_000, 'mean_p99': 0.85, 'mean_p95': 0.65,
                 'mean_bulk1_SNPindex': 0.95, 'mean_bulk2_SNPindex': 0.05, 'mean_delta_SNPindex': 0.90},
            ])
            guard_dir = os.path.join(tmp, 'guard')
            os.makedirs(guard_dir, exist_ok=True)
            guard_regs = detect_candidate_regions(guard_dir, sp_snp_df, sp_win_df, window_kb=1000)
            self.assertEqual(len(guard_regs), 1)
            self.assertEqual(guard_regs[0]['PEAK_POS'], 25_100_000)

            # 4e. diagnose_parameters does not suggest raising -l above 25 bp floor
            diag_floor = diagnose_parameters(
                {
                    'fastq': [{
                        'mode': 'fastp', 'sample_id': 'bulk1.0000', 'retention_rate': 0.45,
                        'before_read1_mean_len': 75.0, 'before_read2_mean_len': 75.0,
                        'trim_params': '-q 20 -l 25 --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 15',
                    }],
                    'bam': {}, 'filter_summary': {}, 'variant': {}, 'window': {},
                },
                {'trim': True, 'trim_params': '-q 20 -l 50'},
                tool='qtlseq',
            )
            trim_warns = [w for w in diag_floor['warnings'] if w['parameter'] == '--trim-params']
            self.assertEqual(len(trim_warns), 1)
            self.assertIsNone(trim_warns[0]['suggested_value'])

            diag_dense_lowd = diagnose_parameters(
                {
                    'fastq': [], 'bam': {},
                    'filter_summary': {'kept_variants': 582001, 'total_vcf_records': 1164649, 'discard_reasons': {}},
                    'variant': {},
                    'window': {'median_variants_per_window': 450.0, 'pct_empty_windows': 0.0},
                },
                {'min_depth': 3, 'max_depth': 50, 'window': 1000, 'step': 50},
                tool='qtlseq',
            )
            self.assertTrue(any(
                w['parameter'] == '-d / --min-depth' and 'Tune panel' in w['message']
                for w in diag_dense_lowd['warnings']
            ))

            diag_sparse_lowd = diagnose_parameters(
                {
                    'fastq': [], 'bam': {},
                    'filter_summary': {'kept_variants': 2500, 'total_vcf_records': 10000, 'discard_reasons': {}},
                    'variant': {},
                    'window': {'median_variants_per_window': 5.0, 'pct_empty_windows': 0.0},
                },
                {'min_depth': 4, 'max_depth': 50, 'window': 2000, 'step': 100},
                tool='qtlseq',
            )
            self.assertFalse(any(
                w['parameter'] == '-d / --min-depth' and 'Tune panel' in w['message']
                for w in diag_sparse_lowd['warnings']
            ))

            # 5. CLI trimming default-ON for FASTQ, --no-trim, BAM-only, and conflict errors
            ref = os.path.join(tmp, 'r.fa')
            fq = os.path.join(tmp, 's.fq.gz')
            bam = os.path.join(tmp, 's.bam')
            open(ref, 'w').close()
            open(fq, 'w').close()
            open(bam, 'w').close()
            sp = build_qtlseq_parser()

            cfg_fq = validate_qtlseq_args(sp.parse_args([
                '-r', ref, '-p', fq + ',' + fq, '-b1', fq + ',' + fq, '-b2', fq + ',' + fq,
                '-n1', '20', '-n2', '20', '-o', os.path.join(tmp, 'o1'),
            ]))
            self.assertTrue(cfg_fq.trim)
            self.assertEqual(cfg_fq.min_depth, 'auto')
            self.assertEqual(cfg_fq.seed, 42)

            cfg_notrim = validate_qtlseq_args(sp.parse_args([
                '-r', ref, '-p', fq + ',' + fq, '-b1', fq + ',' + fq, '-b2', fq + ',' + fq,
                '-n1', '20', '-n2', '20', '--no-trim', '-o', os.path.join(tmp, 'o2'),
            ]))
            self.assertFalse(cfg_notrim.trim)

            cfg_bam = validate_qtlseq_args(sp.parse_args([
                '-r', ref, '-p', bam, '-b1', bam, '-b2', bam,
                '-n1', '20', '-n2', '20', '-o', os.path.join(tmp, 'o3'),
            ]))
            self.assertFalse(cfg_bam.trim)

            with self.assertRaises(SystemExit):
                validate_qtlseq_args(sp.parse_args([
                    '-r', ref, '-p', fq + ',' + fq, '-b1', fq + ',' + fq, '-b2', fq + ',' + fq,
                    '-n1', '20', '-n2', '20', '-T', '--no-trim', '-o', os.path.join(tmp, 'o4'),
                ]))
            with self.assertRaises(SystemExit):
                validate_qtlseq_args(sp.parse_args([
                    '-r', ref, '-p', fq + ',' + fq, '-b1', fq + ',' + fq, '-b2', fq + ',' + fq,
                    '-n1', '20', '-n2', '20', '--no-trim', '-a', ref, '-o', os.path.join(tmp, 'o5'),
                ]))

            # 6. --no-auto-params fallback + out-of-band warnings + summary/qc recording
            vcf = os.path.join(tmp, 'auto.vcf')
            with open(vcf, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n')
                for idx in range(1, 25):
                    fh.write('##contig=<ID=Chr{:02d},length={}>\n'.format(idx, 30_000_000 if idx <= 12 else 50_000))
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tparent\tbulk1\tbulk2\n')
                for idx in range(30):
                    fh.write('Chr01\t{}\t.\tA\tG\t50\t.\tMQ=50\tGT:AD\t0/0:8,0\t0/1:4,3\t1/1:0,7\n'.format(1000 * (idx + 1)))

            out_noauto = os.path.join(tmp, 'noauto')
            s_noauto = run_plot_pipeline(PlotConfig(
                vcf=vcf, out=out_noauto, n_rep=200, no_auto_params=True
            ))
            self.assertEqual(s_noauto['parameters_resolved']['min_depth'], CLASSIC_DEFAULTS['min_depth'])
            self.assertEqual(s_noauto['parameters_resolved']['max_depth'], CLASSIC_DEFAULTS['max_depth'])
            self.assertEqual(s_noauto['parameters_resolved']['window'], CLASSIC_DEFAULTS['window'])
            self.assertEqual(s_noauto['parameters_resolved']['step'], CLASSIC_DEFAULTS['step'])
            self.assertEqual(s_noauto['parameters_resolved']['min_contig_len'], CLASSIC_DEFAULTS['min_contig_len'])
            self.assertTrue(os.path.isfile(os.path.join(out_noauto, 'summary.json')))

            diag_manual = diagnose_parameters(
                {
                    'n_contigs': 24,
                    'median_chr_bp': 300_000,
                    'fastq': [],
                    'bam': {},
                    'filter_summary': {'total_vcf_records': 30, 'discard_reasons': {'depth': 15}},
                    'variant': {'depths': {'parent': {'median': 10.0, 'p95': 20.0, 'p99': 25.0}}},
                    'window': {'median_variants_per_window': 30.0, 'pct_empty_windows': 0.0},
                },
                {'min_depth': 2, 'max_depth': 250, 'window': 2000, 'step': 3000, 'min_contig_len': 0},
                tool='qtlseq',
                auto_meta={'auto_recommendations': {'rec_min_depth': 5, 'rec_max_depth': 50, 'rec_window_kb': 50, 'rec_min_contig_len': 1_000_000, 'median_chr_bp': 300_000}},
            )
            warn_params = {w['parameter'] for w in diag_manual['warnings']}
            self.assertIn('-D / --max-depth', warn_params)
            self.assertIn('-w / --window', warn_params)
            self.assertIn('-s / --step', warn_params)
            self.assertIn('--min-contig-len', warn_params)

            out_auto = os.path.join(tmp, 'auto')
            s_auto = run_plot_pipeline(PlotConfig(vcf=vcf, out=out_auto, n_rep=200))
            self.assertEqual(s_auto['parameters_resolved']['min_depth'], 5)
            self.assertEqual(s_auto['parameters_resolved']['max_depth'], 50)
            self.assertEqual(s_auto['parameters_resolved']['min_contig_len'], 1_000_000)
            self.assertIn('qtlplot', s_auto['reproducible_command'])
            self.assertIn('-d 5 -D 50', s_auto['reproducible_command'])
            with open(os.path.join(out_auto, 'qc', 'qc_summary.tsv')) as qfh:
                qc_tsv = qfh.read()
            self.assertIn('parameter\tresolved\tmin_depth\t5\t', qc_tsv)

    def test_audit_h4_m1_m2_m3_m4_m6_bc_regressions(self):
        self.assertEqual(PlotConfig(vcf='v.vcf', out='o', pop='BC').min_snpindex, 0.0)
        self.assertEqual(PipelineConfig(ref='r.fa', parent=[], bulk1=[], bulk2=[], n_bulk1=20, n_bulk2=20, out='o', pop='BC').min_snpindex, 0.0)
        self.assertEqual(PlotConfig(vcf='v.vcf', out='o', pop='Fn').min_snpindex, 0.3)

        with tempfile.TemporaryDirectory() as tmp:
            # H4: --resume rejects changed ref, changed inputs, and invalidates stale VCF
            out_dir = os.path.join(tmp, 'resume_out')
            os.makedirs(os.path.join(out_dir, 'bam'), exist_ok=True)
            os.makedirs(os.path.join(out_dir, 'vcf'), exist_ok=True)
            ref1 = os.path.join(tmp, 'ref1.fa')
            ref2 = os.path.join(tmp, 'ref2.fa')
            fq1 = os.path.join(tmp, 'fq1.fq.gz')
            fq2 = os.path.join(tmp, 'fq2.fq.gz')
            for p in (ref1, ref2, fq1, fq2):
                with open(p, 'w') as fh:
                    fh.write(p)
            with open(os.path.join(out_dir, 'bam', 'parent.bam'), 'w') as fh:
                fh.write('bam')
            with open(os.path.join(out_dir, 'vcf', 'qtlseq.vcf.gz'), 'w') as fh:
                fh.write('vcf')
            with open(os.path.join(out_dir, 'vcf', 'qtlseq.vcf.gz.tbi'), 'w') as fh:
                fh.write('tbi')

            base_state = {
                'mode': '1-parent', 'aligner': 'minibwa',
                'ref': _file_fingerprint(ref1),
                'inputs': {'parent': {'fastqs': [[_file_fingerprint(fq1), _file_fingerprint(fq1)]], 'bams': []}},
                'trim': True, 'trim_params': None, 'adapter': None, 'no_auto_params': False,
                'min_mq': 40, 'min_bq': 18, 'adjust_mq': 50, 'skip_indels': False, 'max_depth': 'auto',
                'resolved_trim_by_sample': {'parent.0000': {'trim_params': '-l 50', 'reason': 'saved'}},
            }
            _check_and_save_resume_state(out_dir, dict(base_state), has_fastqs=True, resume=False)

            bad_ref_state = dict(base_state, ref=_file_fingerprint(ref2))
            with self.assertRaises(SystemExit):
                _check_and_save_resume_state(out_dir, bad_ref_state, has_fastqs=True, resume=True)

            bad_in_state = dict(base_state, inputs={'parent': {'fastqs': [[_file_fingerprint(fq2), _file_fingerprint(fq2)]], 'bams': []}})
            with self.assertRaises(SystemExit):
                _check_and_save_resume_state(out_dir, bad_in_state, has_fastqs=True, resume=True)

            prev = _check_and_save_resume_state(out_dir, dict(base_state), has_fastqs=True, resume=True)
            self.assertEqual(prev['resolved_trim_by_sample']['parent.0000']['trim_params'], '-l 50')
            self.assertTrue(_invalidate_vcf_artifacts(out_dir, 'qtlseq'))
            self.assertFalse(os.path.exists(os.path.join(out_dir, 'vcf', 'qtlseq.vcf.gz')))

            # M1 + M2: sparse window inside peak yields zero overlapping regions; indel counts respect include_indel
            reg_dir = os.path.join(tmp, 'regs')
            os.makedirs(reg_dir, exist_ok=True)
            rows = []
            for p in (2_500_000, 2_700_000, 2_900_000, 4_700_000, 4_900_000, 5_100_000):
                rows.append({'CHROM': 'chr1', 'POSI': p, 'variant': 'snp', 'bulk1_depth': 20, 'bulk2_depth': 20, 'p99': 0.70, 'p95': 0.55, 'delta_SNPindex': 0.85, 'impact': 'HIGH'})
            rows.append({'CHROM': 'chr1', 'POSI': 4_500_000, 'variant': 'indel', 'bulk1_depth': 20, 'bulk2_depth': 20, 'p99': 0.70, 'p95': 0.55, 'delta_SNPindex': 0.90, 'impact': 'HIGH'})
            for idx in range(20):
                rows.append({'CHROM': 'chr2', 'POSI': 100_000 + idx * 50_000, 'variant': 'snp', 'bulk1_depth': 20, 'bulk2_depth': 20, 'p99': 0.70, 'p95': 0.55, 'delta_SNPindex': 0.10, 'impact': 'LOW'})
            snp_df = pd.DataFrame(rows).sort_values(['CHROM', 'POSI']).reset_index(drop=True)
            win_df = pd.DataFrame([
                {'CHROM': 'chr1', 'POSI': 3_000_000, 'mean_p99': 0.70, 'mean_p95': 0.55, 'mean_delta_SNPindex': 0.85},
                {'CHROM': 'chr1', 'POSI': 3_600_000, 'mean_p99': 0.70, 'mean_p95': 0.55, 'mean_delta_SNPindex': 0.85},
                {'CHROM': 'chr1', 'POSI': 4_200_000, 'mean_p99': 0.70, 'mean_p95': 0.55, 'mean_delta_SNPindex': 0.85},
            ])
            regs_snp = detect_candidate_regions(reg_dir, snp_df, win_df, window_kb=2000, contig_lengths={'chr1': 7_000_000, 'chr2': 2_000_000}, include_indel=False)
            self.assertEqual(len(regs_snp), 1)
            for a, b in zip(regs_snp, regs_snp[1:]):
                if a['CHROM'] == b['CHROM']:
                    self.assertTrue(b['START'] > a['END'] or a['START'] > b['END'])
            regs_ind = detect_candidate_regions(reg_dir, snp_df, win_df, window_kb=2000, contig_lengths={'chr1': 7_000_000, 'chr2': 2_000_000}, include_indel=True)
            self.assertEqual(sum(r['N_P95_SNPS'] for r in regs_snp), 6)
            self.assertEqual(sum(r['N_P95_SNPS'] for r in regs_ind), 7)
            self.assertEqual(sum(r['N_HIGH_MOD'] for r in regs_snp), 7)
            self.assertEqual(sum(r['N_HIGH_MOD'] for r in regs_ind), 7)

            # M3: pure insertion stop_gained + HGVS on (+) and (-) strands + minus-strand disruptive
            gff_ins = os.path.join(tmp, 'ins.gff3')
            ref_ins = os.path.join(tmp, 'ins.fa')
            with open(ref_ins, 'w') as fh:
                fh.write('>chrP\nATGGGGTAA\n>chrM\nTTACCCCAT\n')
            with open(gff_ins, 'w') as fh:
                fh.write('##gff-version 3\n')
                fh.write('chrP\t.\tgene\t1\t9\t.\t+\t.\tID=gP;Name=GP\n')
                fh.write('chrP\t.\tmRNA\t1\t9\t.\t+\t.\tID=tP;Parent=gP\n')
                fh.write('chrP\t.\tCDS\t1\t9\t.\t+\t0\tParent=tP\n')
                fh.write('chrM\t.\tgene\t1\t9\t.\t-\t.\tID=gM;Name=GM\n')
                fh.write('chrM\t.\tmRNA\t1\t9\t.\t-\t.\tID=tM;Parent=gM\n')
                fh.write('chrM\t.\tCDS\t1\t9\t.\t-\t0\tParent=tM\n')
            ann = VariantAnnotator(ref_ins, gff_ins)
            ann_p = ann.annotate_variant('chrP', 3, 'G', 'GTAA')
            self.assertIn('|stop_gained|HIGH|', ann_p)
            self.assertIn('|c.3_4insTAA|', ann_p)
            ann_m_stop = ann.annotate_variant('chrM', 6, 'C', 'CTTA')
            self.assertIn('|stop_gained|HIGH|', ann_m_stop)
            self.assertIn('|c.3_4insTAA|', ann_m_stop)
            ann_m_dis = ann.annotate_variant('chrM', 5, 'C', 'CGGG')
            self.assertIn('|disruptive_inframe_insertion|MODERATE|', ann_m_dis)
            self.assertIn('|c.4_5insCCC|', ann_m_dis)

            # M4 + M6
            wheat_lens = {'Chr{}'.format(i): 700_000_000 for i in range(1, 22)}
            wheat_df = pd.DataFrame({'CHROM': ['Chr1'] * 20, 'POSI': [i * 1000 + 1 for i in range(20)], 'variant': ['snp'] * 20})
            _, _, _, _, wheat_meta = resolve_window_and_step('auto', 'auto', wheat_df, wheat_lens, tool='qtlseq')
            self.assertEqual(wheat_meta['assembly_level'], 'chromosome-scale')

            draft_lens = {'scf_{}'.format(i): 100_000 for i in range(5000)}
            draft_df = pd.DataFrame({'CHROM': ['scf_0'] * 10, 'POSI': [i * 1000 + 1 for i in range(10)], 'variant': ['snp'] * 10})
            w_draft, _, _, _, draft_meta = resolve_window_and_step('auto', 'auto', draft_df, draft_lens, tool='qtlseq')
            self.assertEqual(draft_meta['assembly_level'], 'scaffold-level')
            self.assertLessEqual(w_draft, 50)
            self.assertEqual(draft_meta['median_chr_bp'], 100_000)

            w_one, _, _, _, one_meta = resolve_window_and_step('auto', 'auto', pd.DataFrame(), {'Chr1': 1_000_000}, tool='qtlseq')
            self.assertEqual(one_meta['assembly_level'], 'chromosome-scale')
            self.assertGreaterEqual(w_one, 1)

            diag_same = diagnose_parameters(
                {
                    'contig_n50_bp': 500_000, 'fastq': [{
                        'mode': 'fastp', 'sample_id': 'b', 'retention_rate': 0.25, 'too_short_rate': 0.05,
                        'before_read1_mean_len': 150.0, 'before_read2_mean_len': 150.0, 'trim_params': '-q 20 -l 100',
                    }],
                    'bam': {'bulk1': {'stats_ok': False, 'mapped_rate': None, 'properly_paired_rate': None, 'mq0_rate': 0.0}},
                    'filter_summary': {'total_vcf_records': 100, 'discard_reasons': {'depth': 50}},
                    'variant': {'depths': {'bulk1': {'median': 3.0, 'p95': 20.0, 'p99': 30.0}}},
                    'window': {'median_variants_per_window': 1.0, 'pct_empty_windows': 40.0},
                },
                {'min_depth': 3, 'max_depth': 50, 'window': 2000, 'step': 100, 'trim': True},
                tool='qtlseq',
                auto_meta={'auto_recommendations': {'rec_min_depth': 3, 'rec_max_depth': 50, 'rec_window_kb': 50, 'contig_n50_bp': 500_000}},
            )
            for w_item in diag_same['warnings']:
                if w_item['parameter'] == '-d / --min-depth':
                    self.assertNotEqual(w_item.get('suggested_value'), '3')
                if w_item['parameter'] == '--trim-params':
                    self.assertIsNone(w_item.get('suggested_value'))
            self.assertTrue(any(w['parameter'] == 'samtools' for w in diag_same['warnings']))

            fail_proc = sbp.CompletedProcess(['samtools'], returncode=1, stdout='', stderr='err')
            with mock.patch('qtlseq.qc.sbp.run', return_value=fail_proc):
                bm_fail = collect_bam_metrics('/nonexistent.bam', 'bulk1')
            self.assertFalse(bm_fail['stats_ok'])
            self.assertIsNone(bm_fail['mapped_rate'])

    def test_auto_html_report_and_no_html_report_flag(self):
        import base64
        import gzip
        import json
        import re
        from qtlseq.cli import build_qtlplot_parser, validate_qtlplot_args
        from qtlseq.pipeline import PlotConfig, run_plot_pipeline

        with tempfile.TemporaryDirectory() as tmpdir:
            ref_fa = os.path.join(tmpdir, 'ref.fa')
            gff_path = os.path.join(tmpdir, 'genes.gff3')
            vcf_path = os.path.join(tmpdir, 'in.vcf')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\n' + 'ATG' * 400 + '\n')
            with open(gff_path, 'w') as fh:
                fh.write('##gff-version 3\n')
                fh.write('chr1\ttest\tgene\t1\t90\t.\t+\t.\tID=G1;Name=TestGene1\n')
                fh.write('chr1\ttest\tmRNA\t1\t90\t.\t+\t.\tID=G1.1;Parent=G1\n')
                fh.write('chr1\ttest\tCDS\t1\t90\t.\t+\t0\tID=G1.1.cds;Parent=G1.1\n')
            with open(vcf_path, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1200>\n')
                fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
                fh.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n')
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tparent\tbulk1\tbulk2\n')
                fh.write('chr1\t1\t.\tA\tG\t99\t.\t.\tGT:AD\t0/0:20,0\t0/0:20,0\t1/1:0,20\n')
                fh.write('chr1\t300\t.\tA\tG\t99\t.\t.\tGT:AD\t0/0:20,0\t0/1:10,10\t0/1:10,10\n')

            out_yes = os.path.join(tmpdir, 'out_yes')
            run_plot_pipeline(PlotConfig(vcf=vcf_path, out=out_yes, ref=ref_fa, gff=gff_path, n_rep=200, min_depth=4))
            rep_path = os.path.join(out_yes, 'report.html')
            self.assertTrue(os.path.isfile(rep_path))
            with open(rep_path, 'r', encoding='utf-8') as fh:
                html = fh.read()
            m = re.search(r'<script id="snpindex-embedded-data"[^>]*>([^<]+)</script>', html)
            self.assertIsNotNone(m)
            payload = json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode('utf-8'))
            self.assertEqual(payload['dataset']['genesCompact'][0][0], 'chr1')
            self.assertEqual(payload['dataset']['genesCompact'][0][1][0][1], 'TestGene1')

            out_no = os.path.join(tmpdir, 'out_no')
            args = build_qtlplot_parser().parse_args(['-v', vcf_path, '-o', out_no, '-n1', '20', '-n2', '20', '--no-html-report', '-N', '200', '-d', '4'])
            cfg_no = validate_qtlplot_args(args)
            self.assertFalse(cfg_no.html_report)
            run_plot_pipeline(cfg_no)
            self.assertFalse(os.path.exists(os.path.join(out_no, 'report.html')))

    def test_exact_pmf_null_method_and_cli_selection(self):
        rng = np.random.default_rng(2468)
        for d1, d2, n1, n2, filial, min_si, pop in (
            (15, 25, 20, 20, 2, 0.3, 'Fn'),
            (30, 40, 15, 25, 6, 0.3, 'Fn'),
            (20, 35, 20, 20, 2, 0.0, 'BC'),
            (25, 30, 20, 30, 3, 0.0, 'BC'),
        ):
            ex99, ex95 = exact_fn_pair(d1, d2, n1, n2, filial, min_si, pop=pop)
            s99, s95 = simulate_fn_pair(rng, d1, d2, n1, n2, filial, 10000, min_si, pop=pop)
            self.assertGreaterEqual(ex99, ex95)
            self.assertAlmostEqual(ex99, s99, delta=0.05)
            self.assertAlmostEqual(ex95, s95, delta=0.05)

        # Large N_bulk binary exponentiation convolution & extreme BC filial underflow safety
        ex_large = exact_fn_pair(30, 30, 200, 200, 6, 0.3, pop='Fn')
        self.assertGreaterEqual(ex_large[0], ex_large[1])
        with self.assertRaises(ValueError):
            exact_fn_pair(20, 20, 20, 20, 2000, 0.0, pop='BC')

        # Deterministic & zero-mass check
        self.assertEqual(exact_fn_pair(25, 25, 20, 20, 2, 0.3), exact_fn_pair(25, 25, 20, 20, 2, 0.3))
        with self.assertRaises(ValueError):
            exact_fn_pair(10, 10, 20, 20, 2, 1.1)

        with tempfile.TemporaryDirectory() as tmpdir:
            ref_fa = os.path.join(tmpdir, 'ref.fa')
            vcf_path = os.path.join(tmpdir, 'in.vcf')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\n' + 'ACGT' * 300 + '\n')
            with open(vcf_path, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1200>\n')
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tb1\tb2\n')
                fh.write('chr1\t100\t.\tA\tG\t50\t.\tMQ=60\tGT:AD\t0/0:25,0\t0/1:20,5\t1/1:5,20\n')
                fh.write('chr1\t200\t.\tC\tT\t50\t.\tMQ=60\tGT:AD\t0/0:25,0\t0/0:22,3\t1/1:2,23\n')

            with self.assertRaises(ValueError):
                compute_snp_index(vcf_path, os.path.join(tmpdir, 'bad'), null_method='invalid')

            qs_args = build_qtlseq_parser().parse_args([
                '-r', ref_fa, '-p', vcf_path, '-b1', vcf_path, '-b2', vcf_path,
                '-n1', '20', '-n2', '20', '-o', os.path.join(tmpdir, 'q_default'),
            ])
            self.assertEqual(qs_args.null_method, 'exact')

            out_exact = os.path.join(tmpdir, 'out_exact')
            qp_args = build_qtlplot_parser().parse_args([
                '-v', vcf_path, '-o', out_exact, '-n1', '20', '-n2', '20', '--no-html-report',
            ])
            cfg_exact = validate_qtlplot_args(qp_args)
            self.assertEqual(cfg_exact.null_method, 'exact')
            summary_exact = run_plot_pipeline(cfg_exact)
            self.assertEqual(summary_exact['parameters']['null_method'], 'exact')
            self.assertEqual(summary_exact['parameters_resolved']['null_method'], 'exact')
            self.assertIn('--null-method exact', summary_exact['reproducible_command'])
            self.assertNotIn('-N ', summary_exact['reproducible_command'])

            out_sim = os.path.join(tmpdir, 'out_sim')
            qp_sim = build_qtlplot_parser().parse_args([
                '-v', vcf_path, '-o', out_sim, '-n1', '20', '-n2', '20',
                '--null-method', 'sim', '-N', '200', '--seed', '99', '--no-html-report',
            ])
            cfg_sim = validate_qtlplot_args(qp_sim)
            self.assertEqual(cfg_sim.null_method, 'sim')
            summary_sim = run_plot_pipeline(cfg_sim)
            self.assertEqual(summary_sim['parameters']['null_method'], 'sim')
            self.assertEqual(summary_sim['parameters_resolved']['null_method'], 'sim')
            self.assertIn('--null-method sim -N 200 --seed 99', summary_sim['reproducible_command'])

    def test_claude_audit_regressions_h1_bc_null_m1_parent_gt_low_fixes(self):
        # H-1: BC null calibration with exact AND sim after monomorphic filtering
        rng = np.random.default_rng(777)
        for filial, depth in ((2, 10), (3, 10), (4, 10), (4, 30), (6, 10), (6, 30)):
            k_bc = filial - 1
            p_het = 0.5 ** k_bc
            ex99, ex95 = exact_fn_pair(depth, depth, 20, 20, filial, 0.0, pop='BC')
            s99, s95 = simulate_fn_pair(np.random.default_rng(100 + filial + depth), depth, depth, 20, 20, filial, 10000, 0.0, pop='BC')
            self.assertAlmostEqual(ex99, s99, delta=0.05)
            self.assertAlmostEqual(ex95, s95, delta=0.05)

            f1 = rng.binomial(20, p_het, size=40000) / 40.0
            f2 = rng.binomial(20, p_het, size=40000) / 40.0
            x1 = rng.binomial(depth, f1)
            x2 = rng.binomial(depth, f2)
            poly = ~((x1 == 0) & (x2 == 0)) & ~((x1 == depth) & (x2 == depth))
            deltas = np.abs(x2[poly] / float(depth) - x1[poly] / float(depth))
            self.assertLessEqual(float(np.mean(deltas > ex95 + 1e-12)), 0.05 + 0.005)
            self.assertLessEqual(float(np.mean(deltas > ex99 + 1e-12)), 0.01 + 0.003)

        # M-1: strict > keeps F2 (8, 8) null Type-I error <= 0.05
        ex99_f2, ex95_f2 = exact_fn_pair(8, 8, 20, 20, 2, 0.3, pop='Fn')
        f1 = rng.binomial(40, 0.5, size=40000) / 40.0
        f2 = rng.binomial(40, 0.5, size=40000) / 40.0
        x1 = rng.binomial(8, f1)
        x2 = rng.binomial(8, f2)
        s1 = x1 / 8.0
        s2 = x2 / 8.0
        kept = ((s1 >= 0.3) | (s2 >= 0.3)) & ~((x1 == 0) & (x2 == 0)) & ~((x1 == 8) & (x2 == 8))
        d_f2 = np.abs(s2[kept] - s1[kept])
        self.assertLessEqual(float(np.mean(d_f2 > ex95_f2 + 1e-12)), 0.05 + 0.005)
        self.assertLessEqual(float(np.mean(d_f2 > ex99_f2 + 1e-12)), 0.01 + 0.003)

        with tempfile.TemporaryDirectory() as tmpdir:
            # L-1: --resume fails when BAM/VCF exists without pipeline_state.json
            bad_res_dir = os.path.join(tmpdir, 'no_state')
            os.makedirs(os.path.join(bad_res_dir, 'bam'))
            open(os.path.join(bad_res_dir, 'bam', 'parent.bam'), 'w').close()
            with self.assertRaises(SystemExit):
                _check_and_save_resume_state(bad_res_dir, {'mode': '1-parent', 'aligner': 'minibwa'}, True, True)

            # L-2: BAM QC cache invalidates on parameter changes
            fake_bam = os.path.join(tmpdir, 'fake.bam')
            open(fake_bam, 'w').close()
            cache_file = os.path.join(tmpdir, 'bam_qc.json')
            with open(cache_file, 'w') as fh:
                json.dump({'label': 'bulk1', 'mean_depth': 88.0, '_cache_key': {'min_mq': 40, 'min_depth': 8, 'max_depth': 250}}, fh)
            hit = collect_bam_metrics(fake_bam, 'bulk1', min_mq=40, min_depth=8, max_depth=250, cache_path=cache_file)
            self.assertEqual(hit['mean_depth'], 88.0)
            with mock.patch('qtlseq.qc.sbp.run') as mock_run:
                mock_run.return_value = mock.Mock(returncode=1, stdout='')
                miss = collect_bam_metrics(fake_bam, 'bulk1', min_mq=20, min_depth=8, max_depth=250, cache_path=cache_file)
            self.assertFalse(miss['stats_ok'])

            # L-5: phase != 0 does not emit start_lost; symbolic ALT '*' safe; ref_mismatches tracked
            ref_fa = os.path.join(tmpdir, 'ann_ref.fa')
            gff_file = os.path.join(tmpdir, 'ann.gff3')
            ann_vcf = os.path.join(tmpdir, 'ann.vcf')
            out_ann_vcf = os.path.join(tmpdir, 'ann.out.vcf')
            with open(ref_fa, 'w') as fh:
                fh.write('>chr1\nNNNNN' + 'GCTATGGGTAAATGA' + 'NNNNN\n')
            with open(gff_file, 'w') as fh:
                fh.write('##gff-version 3\n')
                fh.write('chr1\tsim\tgene\t6\t20\t.\t+\t.\tID=G_inc\n')
                fh.write('chr1\tsim\tmRNA\t6\t20\t.\t+\t.\tID=T_inc;Parent=G_inc\n')
                fh.write('chr1\tsim\tCDS\t6\t20\t.\t+\t1\tParent=T_inc\n')
            with open(ann_vcf, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
                fh.write('chr1\t7\t.\tC\tA\t50\t.\t.\n')
                fh.write('chr1\t10\t.\tG\tT\t50\t.\t.\n')
            ann = VariantAnnotator(ref_fa, gff_file)
            self.assertNotIn('start_lost', ann.annotate_variant('chr1', 7, 'C', 'A'))
            self.assertIn('sequence_variant|MODIFIER', ann.annotate_variant('chr1', 10, 'G', '*'))
            st = {}
            ann.annotate_vcf(ann_vcf, out_ann_vcf, stats_out=st)
            self.assertGreater(st['ref_mismatches'], 0)

            # L-7 & L-9
            os.makedirs(os.path.join(tmpdir, 'vcf'), exist_ok=True)
            chunks = build_chunks([('HLA-A*01:01', 1000)], tmpdir, 'qtlseq', 1)
            self.assertEqual(chunks[0]['region_flag'], '-R')
            args_bad = build_qtlseq_parser().parse_args([
                '-r', ref_fa, '-p', ann_vcf, '-b1', ann_vcf, '-b2', ann_vcf,
                '-n1', '20', '-n2', '20', '-o', os.path.join(tmpdir, 'bad_combo'),
                '--indel', '--skip-indels',
            ])
            with mock.patch('qtlseq.cli.validate_inputs', return_value=([], 0)):
                with self.assertRaises(SystemExit):
                    validate_qtlseq_args(args_bad)

            # Parity: candidate_variants.tsv includes PARENT_GT
            v_par = os.path.join(tmpdir, 'par.vcf')
            with open(v_par, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1200>\n')
                fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tb1\tb2\n')
                fh.write('chr1\t100\t.\tA\tG\t50\t.\tMQ=60\tGT:AD\t1/1:0,25\t0/0:25,0\t1/1:0,25\n')
            out_par = os.path.join(tmpdir, 'out_par')
            s_par = run_plot_pipeline(PlotConfig(vcf=v_par, out=out_par, min_depth=4, window=50, step=10))
            cv_df = pd.read_csv(os.path.join(out_par, 'candidates', 'candidate_variants.tsv'), sep='\t')
            self.assertIn('PARENT_GT', cv_df.columns)
            self.assertEqual(cv_df.iloc[0]['PARENT_GT'], '1/1')

            # GFF3/GTF robustness: unsorted CDS-before-mRNA, direct gene->CDS symbol, .gff GTF, ##FASTA stop
            rob_fa = os.path.join(tmpdir, 'rob.fa')
            rob_gff = os.path.join(tmpdir, 'rob.gff')
            with open(rob_fa, 'w') as fh:
                fh.write('>chr1\n' + 'ATGTTTTAA' + ('A' * 91) + 'ATGAAATAA' + ('A' * 100) + '\n')
            with open(rob_gff, 'w') as fh:
                fh.write(
                    '##gff-version 3\n'
                    'chr1\tsrc\texon\t1\t9\t.\t+\t.\tID=e1;Parent=tx_unsort\n'
                    'chr1\tsrc\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=tx_unsort\n'
                    'chr1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=tx_unsort;Parent=g_unsort\n'
                    'chr1\tsrc\tgene\t1\t9\t.\t+\t.\tID=g_unsort;Name=UNSORTED1\n'
                    'chr1\tRefSeq\tgene\t101\t109\t.\t+\t.\tID=gene-b0001;Name=thrL;gene=thrL\n'
                    'chr1\tRefSeq\tCDS\t101\t109\t.\t+\t0\tID=cds-NP_1;Parent=gene-b0001;Name=NP_1;gene=thrL\n'
                    'chr1\tAUGUSTUS\tgene\t150\t165\t.\t+\t.\tg_aug\n'
                    'chr1\tAUGUSTUS\ttranscript\t150\t165\t.\t+\t.\tg_aug.t1\n'
                    'chr1\tAUGUSTUS\texon\t150\t165\t.\t+\t.\tgene_id "g_aug"; transcript_id "g_aug.t1"; product "A=B"; gene_name "AtGene";\n'
                    'chr1\tAUGUSTUS\tCDS\t150\t158\t.\t+\t0\tgene_id "g_aug"; transcript_id "g_aug.t1"; product "A=B"; gene_name "AtGene";\n'
                    '##FASTA\n'
                    '>chr1\n'
                    'ATGTTTTAA\n'
                )
            rob_ann = VariantAnnotator(rob_fa, rob_gff)
            self.assertIn('|UNSORTED1|', rob_ann.annotate_variant('chr1', 5, 'T', 'A'))
            self.assertIn('|thrL|', rob_ann.annotate_variant('chr1', 105, 'A', 'T'))
            self.assertIn('|AtGene|', rob_ann.annotate_variant('chr1', 152, 'A', 'T'))

            # M3: >9 columns + dot-strand mRNA inheriting '-' from CDS + protein_coding_gene
            ext_gff = os.path.join(tmpdir, 'ext.gff')
            with open(ext_gff, 'w') as fh:
                fh.write(
                    'chr1\tsrc\tprotein_coding_gene\t1\t9\t.\t.\t.\tID=g_neg;Name=NEG1\textra_col\n'
                    'chr1\tsrc\tmRNA\t1\t9\t.\t.\t.\tID=tx_neg;Parent=g_neg\ttrailing\n'
                    'chr1\tsrc\tCDS\t1\t9\t.\t-\t0\tID=c_neg;Parent=tx_neg\n'
                )
            ext_ann = VariantAnnotator(rob_fa, ext_gff)
            self.assertIn('|NEG1|', ext_ann.annotate_variant('chr1', 5, 'T', 'A'))
            self.assertEqual(ext_ann.loaded_transcripts, 1)

            # M2: zero-transcript GFF logs warning and records 0 transcripts in stats
            bad_gff = os.path.join(tmpdir, 'bad_spaces.gff')
            bad_vcf_in = os.path.join(tmpdir, 'in_bad.vcf')
            bad_vcf_out = os.path.join(tmpdir, 'out_bad.vcf')
            with open(bad_gff, 'w') as fh:
                fh.write('chr1 src gene 1 9 . + . ID=g1\n')
            with open(bad_vcf_in, 'w') as fh:
                fh.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\tb1\tb2\nchr1\t5\t.\tT\tA\t50\t.\t.\tGT:AD\t0/0:10,0\t1/1:0,10\t0/0:10,0\n')
            stats_bad = {}
            with mock.patch('sys.stderr') as mock_err:
                VariantAnnotator(rob_fa, bad_gff).annotate_vcf(bad_vcf_in, bad_vcf_out, stats_out=stats_bad)
            self.assertEqual(stats_bad['loaded_transcripts'], 0)
            self.assertTrue(mock_err.write.called)

            # M4: N_HIGH_MOD counts HIGH indels even when include_indel=False
            from qtlseq.window import detect_candidate_regions
            snp_q = pd.DataFrame({
                'CHROM': ['chr1', 'chr1', 'chr1', 'chr1'],
                'POSI': [10000, 20000, 30000, 35000],
                'variant': ['snp', 'snp', 'snp', 'indel'],
                'impact': ['MODIFIER', 'MODIFIER', 'MODIFIER', 'HIGH'],
                'p99': [0.55] * 4,
                'p95': [0.40] * 4,
                'delta_SNPindex': [0.67, 0.70, 0.65, 0.72],
            })
            win_q = pd.DataFrame({
                'CHROM': ['chr1'],
                'POSI': [25000],
                'mean_p99': [0.55],
                'mean_p95': [0.40],
                'mean_delta_SNPindex': [0.67],
            })
            regs_q = detect_candidate_regions(tmpdir, snp_q, win_q, 100, include_indel=False)
            self.assertEqual(len(regs_q), 1)
            self.assertEqual(regs_q[0]['N_HIGH_MOD'], 1)

    def test_skip_markdup_flag_pipeline_and_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref = os.path.join(tmp, 'r.fa')
            fq = os.path.join(tmp, 's.fq.gz')
            bam = os.path.join(tmp, 's.bam')
            for p in (ref, fq, bam):
                open(p, 'w').close()

            qp = build_qtlseq_parser()
            cfg_default = validate_qtlseq_args(qp.parse_args([
                '-r', ref, '-p', fq + ',' + fq, '-b1', fq + ',' + fq, '-b2', fq + ',' + fq,
                '-n1', '20', '-n2', '20', '-o', os.path.join(tmp, 'q_def'),
            ]))
            self.assertFalse(cfg_default.skip_markdup)

            cfg_nomd = validate_qtlseq_args(qp.parse_args([
                '-r', ref, '-p', bam, '-b1', bam, '-b2', bam,
                '-n1', '20', '-n2', '20', '--no-markdup', '-o', os.path.join(tmp, 'q_nomd'),
            ]))
            self.assertTrue(cfg_nomd.skip_markdup)

            with self.assertRaises(SystemExit):
                qp.parse_args([
                    '-r', ref, '-p', bam, '-b1', bam, '-b2', bam,
                    '-n1', '20', '-n2', '20', '--skip-markdup', '-o', os.path.join(tmp, 'q_old'),
                ])

            # prepare_bam with skip_markdup=True vs skip_markdup=False
            run_dir = os.path.join(tmp, 'run')
            for sub in ('bam', 'logs/.cache'):
                os.makedirs(os.path.join(run_dir, sub), exist_ok=True)
            stale_md = os.path.join(run_dir, 'logs', '.cache', 'parent.markdup.stats')
            with open(stale_md, 'w') as fh:
                fh.write('READ 100\n')
            c1 = os.path.join(run_dir, 'bam', 'parent.0000.bam')
            c2a = os.path.join(run_dir, 'bam', 'parent2.0000.bam')
            c2b = os.path.join(run_dir, 'bam', 'parent2.0001.bam')
            c_def = os.path.join(run_dir, 'bam', 'parent_def.0000.bam')
            ext1 = os.path.join(run_dir, 'bam', 'ext1.0.bam')
            ext2a = os.path.join(run_dir, 'bam', 'ext2.0.bam')
            ext2b = os.path.join(run_dir, 'bam', 'ext2.1.bam')
            for p in (c1, c2a, c2b, c_def, ext1, ext2a, ext2b):
                open(p, 'w').close()

            with mock.patch('qtlseq.align._collect_prefilter_flagstat', return_value=None), \
                 mock.patch('qtlseq.align.run_pipeline') as m_pipe, \
                 mock.patch('qtlseq.align.run_cmd') as m_cmd:
                # 1. Single aligned chunk BAM with skip_markdup=True
                prepare_bam(run_dir, 'parent', 2, '1G', chunk_bams=[c1], skip_markdup=True)
                self.assertFalse(os.path.exists(stale_md))
                stages_1 = m_pipe.call_args_list[0].args[0]
                flat_1 = [tok for st in stages_1 for tok in st]
                self.assertIn('-f', flat_1)
                self.assertIn('2', flat_1)
                self.assertIn('2048', flat_1)
                self.assertNotIn('markdup', flat_1)
                self.assertNotIn('collate', flat_1)
                self.assertNotIn('fixmate', flat_1)
                self.assertTrue(m_cmd.called)

                m_cmd.reset_mock()
                m_pipe.reset_mock()
                # 2. Multi aligned chunk BAMs with skip_markdup=True
                prepare_bam(run_dir, 'parent2', 2, '1G', chunk_bams=[c2a, c2b], skip_markdup=True)
                stages = m_pipe.call_args_list[0].args[0]
                flat = [tok for st in stages for tok in st]
                self.assertIn('merge', flat)
                self.assertIn('view', flat)
                self.assertIn('2048', flat)
                self.assertNotIn('markdup', flat)

                m_cmd.reset_mock()
                m_pipe.reset_mock()
                # 3. Single external BAM with skip_markdup=True
                prepare_bam(run_dir, 'ext1', 2, '1G', chunk_bams=None, skip_markdup=True)
                stages_ext = m_pipe.call_args_list[0].args[0]
                flat_ext = [tok for st in stages_ext for tok in st]
                self.assertEqual(stages_ext[0][1], 'view')
                self.assertEqual(stages_ext[-1][1], 'sort')
                self.assertNotIn('collate', flat_ext)
                self.assertNotIn('fixmate', flat_ext)
                self.assertNotIn('markdup', flat_ext)

                m_cmd.reset_mock()
                m_pipe.reset_mock()
                # 4. Multi external BAMs with skip_markdup=True
                prepare_bam(run_dir, 'ext2', 2, '1G', chunk_bams=None, skip_markdup=True)
                stages_extm = m_pipe.call_args_list[0].args[0]
                flat_extm = [tok for st in stages_extm for tok in st]
                self.assertIn('merge', flat_extm)
                self.assertIn('view', flat_extm)
                self.assertIn('sort', flat_extm)
                self.assertNotIn('markdup', flat_extm)

                m_cmd.reset_mock()
                m_pipe.reset_mock()
                # 5. Default skip_markdup=False still invokes markdup -r
                prepare_bam(run_dir, 'parent_def', 2, '1G', chunk_bams=[c_def], skip_markdup=False)
                stages_def = m_pipe.call_args_list[0].args[0]
                flat_def = [tok for st in stages_def for tok in st]
                self.assertIn('markdup', flat_def)
                self.assertIn('-r', flat_def)

            # Resume guard rejects toggling skip_markdup when BAM exists
            res_dir = os.path.join(tmp, 'resume_guard')
            os.makedirs(os.path.join(res_dir, 'bam'), exist_ok=True)
            open(os.path.join(res_dir, 'bam', 'parent.bam'), 'w').close()
            _check_and_save_resume_state(
                res_dir,
                {'mode': '2-parent', 'n1': 20, 'n2': 20, 'skip_markdup': False, 'trim': True, 'aligner': 'minibwa'},
                has_fastqs=True,
                resume=False,
            )
            with self.assertRaises(SystemExit):
                _check_and_save_resume_state(
                    res_dir,
                    {'mode': '2-parent', 'n1': 20, 'n2': 20, 'skip_markdup': True, 'trim': True, 'aligner': 'minibwa'},
                    has_fastqs=True,
                    resume=True,
                )

            # QC metrics + write_qc_outputs + diagnose_parameters
            bam_fake = os.path.join(tmp, 'metric.bam')
            open(bam_fake, 'w').close()
            with mock.patch('qtlseq.qc.sbp.run') as m_qc_run:
                m_qc_run.side_effect = [
                    sbp.CompletedProcess([], 0, stdout='SN\traw total sequences:\t100\nSN\treads properly paired:\t100\nSN\taverage quality:\t35.0\n', stderr=''),
                    sbp.CompletedProcess([], 0, stdout='#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\nchr1\t1\t1000\t100\t500\t50.0\t15.0\t35.0\t55.0\n', stderr=''),
                ]
                bm = collect_bam_metrics(bam_fake, 'parent', skip_markdup=True)
            self.assertTrue(bm['markdup_skipped'])
            self.assertIsNone(bm.get('duplicate_rate'))

            qc_out = os.path.join(tmp, 'qc_out')
            write_qc_outputs(qc_out, {'bam': {'parent': bm}, 'fastq': [], 'filter_summary': {}, 'variant': {}, 'window': {}, 'diagnostics': {'warnings': []}})
            with open(os.path.join(qc_out, 'qc_summary.tsv')) as qfh:
                self.assertIn('bam\tparent\tmarkdup\tskipped\t--no-markdup', qfh.read())

            diag_dup = diagnose_parameters(
                {
                    'fastq': [],
                    'bam': {'parent': {'label': 'parent', 'duplicate_rate': 0.85, 'properly_paired_rate': 0.98}},
                    'filter_summary': {'kept_variants': 1000, 'total_vcf_records': 1000, 'discard_reasons': {}},
                    'variant': {},
                    'window': {'median_variants_per_window': 10.0, 'pct_empty_windows': 0.0},
                },
                {'min_depth': 8, 'max_depth': 250, 'window': 2000, 'step': 100},
                tool='qtlseq',
            )
            self.assertTrue(any('--no-markdup' in w['message'] for w in diag_dup['warnings']))


if __name__ == '__main__':
    unittest.main()
