#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${SCRIPT_DIR}/qtlseq_out_$(date +%Y%m%d_%H%M%S)"

qtlseq -o "${OUT_DIR}" \
       -t 2 \
       -n1 20 \
       -n2 20 \
       -w 100 \
       -s 20 \
       -r "${SCRIPT_DIR}/qtlseq_ref.fasta" \
       -p "${SCRIPT_DIR}/qtlseq_parent.1.fastq.gz,${SCRIPT_DIR}/qtlseq_parent.2.fastq.gz" \
       -b1 "${SCRIPT_DIR}/qtlseq_bulk1.1.fastq.gz,${SCRIPT_DIR}/qtlseq_bulk1.2.fastq.gz" \
       -b2 "${SCRIPT_DIR}/qtlseq_bulk2.1.fastq.gz,${SCRIPT_DIR}/qtlseq_bulk2.2.fastq.gz" \
       "$@"

python3 - "${OUT_DIR}" <<'PY'
import csv
import os
import sys

out_dir = sys.argv[1]
vcf_dir = os.path.join(out_dir, 'vcf')
plots_dir = os.path.join(out_dir, 'plots')
tables_dir = os.path.join(out_dir, 'tables')
cand_dir = os.path.join(out_dir, 'candidates')
qc_dir = os.path.join(out_dir, 'qc')

assert os.path.isfile(os.path.join(vcf_dir, 'qtlseq.vcf.gz'))
assert os.path.isfile(os.path.join(vcf_dir, 'qtlseq.vcf.gz.tbi'))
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
assert ('chr1', '151000') not in all_keys, 'Multiallelic site chr1:151000 should be excluded (biallelic-only)'

with open(os.path.join(tables_dir, 'sliding_window.tsv')) as fh:
    win_chroms = {line.split('\t')[0] for line in fh if line.strip()}
assert {'chr1', 'chr2', 'chr3'}.issubset(win_chroms), f'Missing contigs in sliding_window.tsv: {win_chroms}'

assert os.path.isfile(os.path.join(tables_dir, 'filter_summary.tsv'))
assert os.path.isfile(os.path.join(qc_dir, 'qc_summary.tsv'))
assert os.path.isfile(os.path.join(qc_dir, 'qc_metrics.json'))
assert os.path.isfile(os.path.join(out_dir, 'summary.json'))

with open(os.path.join(cand_dir, 'candidate_variants.tsv')) as fh:
    cand_vars = list(csv.DictReader(fh, delimiter='\t'))
by_key = {(r['CHROM'], r['POSI']): r for r in cand_vars}
for pos in ('150000', '150500'):
    assert ('chr1', pos) in by_key, f'Missing planted biallelic causal SNP chr1:{pos} in candidate_variants.tsv'
    assert by_key[('chr1', pos)]['VARIANT'] == 'snp', f'Expected VARIANT=snp at chr1:{pos}'
    assert by_key[('chr1', pos)]['SIGNIFICANCE'] == 'p99', f'Expected p99 at chr1:{pos}'

with open(os.path.join(cand_dir, 'candidate_regions.tsv')) as fh:
    cand_regs = list(csv.DictReader(fh, delimiter='\t'))
assert any(
    r['CHROM'] == 'chr1' and int(r['START']) <= 150500 <= int(r['END']) and r['SIGNIFICANCE'] == 'p99'
    for r in cand_regs
), 'Expected chr1 p99 QTL region covering planted signal'
print('All QTL-seq E2E assertions passed!')
PY

echo "QTL-seq test completed. Output: ${OUT_DIR}"
