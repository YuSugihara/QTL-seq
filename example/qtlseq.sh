#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${SCRIPT_DIR}/qtlseq_out_$(date +%Y%m%d_%H%M%S)"

qtlseq -o "${OUT_DIR}" \
       -t 2 \
       -n1 20 \
       -n2 20 \
       -g "${SCRIPT_DIR}/qtlseq_genes.gff3" \
       -r "${SCRIPT_DIR}/qtlseq_ref.fasta" \
       -p "${SCRIPT_DIR}/qtlseq_parent.1.fastq.gz,${SCRIPT_DIR}/qtlseq_parent.2.fastq.gz" \
       -b1 "${SCRIPT_DIR}/qtlseq_bulk1.1.fastq.gz,${SCRIPT_DIR}/qtlseq_bulk1.2.fastq.gz" \
       -b2 "${SCRIPT_DIR}/qtlseq_bulk2.1.fastq.gz,${SCRIPT_DIR}/qtlseq_bulk2.2.fastq.gz" \
       "$@"

python3 - "${OUT_DIR}" "${SCRIPT_DIR}" <<'PY'
import base64
import csv
import gzip
import json
import os
import re
import sys

out_dir, script_dir = sys.argv[1], sys.argv[2]
vcf_dir = os.path.join(out_dir, 'vcf')
plots_dir = os.path.join(out_dir, 'plots')
tables_dir = os.path.join(out_dir, 'tables')
cand_dir = os.path.join(out_dir, 'candidates')
qc_dir = os.path.join(out_dir, 'qc')

assert os.path.isfile(os.path.join(vcf_dir, 'qtlseq.vcf.gz'))
assert os.path.isfile(os.path.join(vcf_dir, 'qtlseq.vcf.gz.tbi'))
assert os.path.isfile(os.path.join(vcf_dir, 'qtlseq.annotated.vcf.gz'))
allowed = {
    'qtlseq.vcf.gz', 'qtlseq.vcf.gz.tbi', 'qtlseq.vcf.gz.csi',
    'qtlseq.annotated.vcf.gz', 'qtlseq.annotated.vcf.gz.tbi', 'qtlseq.annotated.vcf.gz.csi',
}
leftover = [f for f in os.listdir(vcf_dir) if f not in allowed]
assert leftover == [], f'Unexpected leftover files in vcf/: {leftover}'

for img in ('bulk1_snp_index.png', 'bulk2_snp_index.png', 'delta_snp_index.png', 'delta_snp_index_manhattan.png'):
    p = os.path.join(plots_dir, img)
    assert os.path.isfile(p) and os.path.getsize(p) > 0, f'Missing plot: {p}'

with open(os.path.join(tables_dir, 'snp_index.tsv')) as fh:
    all_rows = [line.strip().split('\t') for line in fh if line.strip()]
all_keys = {(r[0], r[1]) for r in all_rows}
assert ('chr1', '81000') not in all_keys, 'Multiallelic site chr1:81000 should be excluded (biallelic-only)'

with open(os.path.join(tables_dir, 'sliding_window.tsv')) as fh:
    win_chroms = {line.split('\t')[0] for line in fh if line.strip()}
assert {'chr1', 'chr2', 'chr3'}.issubset(win_chroms), f'Missing contigs in sliding_window.tsv: {win_chroms}'

assert os.path.isfile(os.path.join(tables_dir, 'filter_summary.tsv'))
assert os.path.isfile(os.path.join(qc_dir, 'qc_summary.tsv'))
assert os.path.isfile(os.path.join(qc_dir, 'qc_metrics.json'))
assert os.path.isfile(os.path.join(out_dir, 'summary.json'))

with open(os.path.join(cand_dir, 'candidate_variants.tsv')) as fh:
    cand_vars = list(csv.DictReader(fh, delimiter='\t'))
by_key = {(r['CHROM'], r['POSI'], r['VARIANT']): r for r in cand_vars}
assert by_key[('chr1', '80000', 'snp')]['IMPACT'] == 'HIGH'
assert 'start_lost' in by_key[('chr1', '80000', 'snp')]['EFFECT']
assert by_key[('chr1', '80000', 'snp')]['GENE'] == 'Gene01'
assert by_key[('chr1', '80000', 'snp')]['SIGNIFICANCE'] == 'p99'

assert by_key[('chr1', '80500', 'snp')]['IMPACT'] == 'MODERATE'
assert 'missense_variant' in by_key[('chr1', '80500', 'snp')]['EFFECT']
assert by_key[('chr1', '80500', 'snp')]['GENE'] == 'Gene01'
assert by_key[('chr1', '80500', 'snp')]['SIGNIFICANCE'] == 'p99'

assert by_key[('chr1', '81500', 'indel')]['IMPACT'] == 'HIGH'
assert 'frameshift_variant' in by_key[('chr1', '81500', 'indel')]['EFFECT']
assert by_key[('chr1', '81500', 'indel')]['GENE'] == 'Gene01'
assert by_key[('chr1', '81500', 'indel')]['SIGNIFICANCE'] == 'p99'

with open(os.path.join(cand_dir, 'candidate_regions.tsv')) as fh:
    cand_regs = list(csv.DictReader(fh, delimiter='\t'))
assert any(
    r['CHROM'] == 'chr1' and int(r['START']) <= 80000 <= 80500 <= int(r['END']) and r['SIGNIFICANCE'] == 'p99'
    for r in cand_regs
), f'Expected chr1 p99 QTL region covering planted signal, got: {cand_regs}'

report_html = os.path.join(out_dir, 'report.html')
assert os.path.isfile(report_html) and os.path.getsize(report_html) > 50_000, 'Missing standalone report.html'
with open(report_html, 'r', encoding='utf-8') as fh:
    html = fh.read()
m = re.search(r'<script id="snpindex-embedded-data"[^>]*>([^<]+)</script>', html)
assert m is not None, 'Missing embedded data tag in report.html'
payload = json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode('utf-8'))
genes_compact = payload['dataset']['genesCompact']
gene_count = sum(len(pair[1]) for pair in genes_compact)
assert gene_count == 10, f'Expected 10 embedded GFF3 genes, got {gene_count}'
assert any(row[0] == 'Gene01' for row in genes_compact[0][1]), 'Gene01 missing in compact GFF payload'
summary_str = json.dumps(payload['dataset'].get('summary') or {})
assert script_dir not in summary_str, f'Local path leaked into report summary: {script_dir}'
print('All QTL-seq E2E assertions passed!')
PY

echo "QTL-seq test completed. Output: ${OUT_DIR}"
