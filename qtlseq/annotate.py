"""Pure-Python GFF3/GTF variant functional annotator (plus optional legacy SnpEff)."""

from collections import defaultdict
import gzip
import os
import re
import shutil
import subprocess as sbp
import sys
from urllib.parse import unquote

from qtlseq.exec import log_command, run_cmd, timestamp

ANN_HEADER = (
    '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: '
    "'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | "
    'Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA.pos / cDNA.length | '
    'CDS.pos / CDS.length | AA.pos / AA.length | Distance | ERRORS / WARNINGS / INFO">'
)

IMPACT_RANK = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}
UPSTREAM_DIST = 2000
SPLICE_REGION_EXON = 3
SPLICE_REGION_INTRON = 8
MAX_REF_CHECK = 1000
COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

AA3 = {
    'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
    'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
    'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
    'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
    '*': '*', 'X': 'Xaa',
}

_GTF_ATTR_RE = re.compile(r'([A-Za-z_][A-Za-z0-9_.-]*)\s+(?:"([^"]*)"|([^;\s"]+))')
_GFF3_ATTR_START_RE = re.compile(r'^\s*[A-Za-z_][A-Za-z0-9_.-]*=')
_GTF_ATTR_START_RE = re.compile(r'^\s*[A-Za-z_][A-Za-z0-9_.-]*\s+"')
_GENE_FTYPES = frozenset({'gene', 'ncrna_gene', 'pseudogene', 'protein_coding_gene', 'transposable_element_gene'})
_TX_FTYPES = frozenset({
    'mrna', 'transcript', 'lnc_rna', 'ncrna', 'trna', 'rrna',
    'snorna', 'snrna', 'mirna', 'primary_transcript', 'pseudogenic_transcript', 'mrna_te_gene',
})


def _is_gtf_attr_line(attr_str, default_is_gtf):
    s = attr_str.lstrip()
    if _GFF3_ATTR_START_RE.match(s):
        return False
    if _GTF_ATTR_START_RE.match(s):
        return True
    return default_is_gtf


def _open_text(path, mode='rt'):
    if path.endswith('.gz') or path.endswith('.bgz'):
        return gzip.open(path, mode)
    return open(path, mode)


def _revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def _translate_codon(codon):
    return CODON_TABLE.get(codon.upper(), 'X')


def _translate_seq(seq):
    n = (len(seq) // 3) * 3
    return [_translate_codon(seq[i:i + 3]) for i in range(0, n, 3)]


def _sanitize_ann(value):
    return str(value).replace('|', '_').replace(',', '_').replace(';', '_').replace('=', '_')


def _parse_attrs(attr_str, is_gtf):
    attrs = {}
    if is_gtf:
        for match in _GTF_ATTR_RE.finditer(attr_str):
            key = match.group(1)
            val = match.group(2) if match.group(2) is not None else match.group(3)
            attrs[key] = val
    else:
        for part in attr_str.split(';'):
            part = part.strip()
            if not part or '=' not in part:
                continue
            key, val = part.split('=', 1)
            attrs[key.strip()] = unquote(val.strip())
    return attrs


def _normalize_allele(pos, ref, alt):
    """Trim common suffix/prefix to locate minimal edit coordinates (1-based)."""
    ref = ref.upper()
    alt = alt.upper()
    while len(ref) > 0 and len(alt) > 0 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos += 1
    return pos, ref, alt


def _index_fasta_fai(fasta_path):
    """Read or build byte-offset FASTA index for uncompressed FASTA files."""
    if not fasta_path or fasta_path.endswith(('.gz', '.bgz')):
        return {}
    fai_path = fasta_path + '.fai'
    index = {}
    if os.path.isfile(fai_path) and os.path.getsize(fai_path) > 0:
        with open(fai_path, 'r') as fh:
            for line in fh:
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) >= 5:
                    index[cols[0]] = (int(cols[1]), int(cols[2]), int(cols[3]), int(cols[4]))
        return index

    cur_name = None
    cur_offset = 0
    cur_len = 0
    line_bases = 0
    line_width = 0
    with open(fasta_path, 'rb') as fh:
        while True:
            raw = fh.readline()
            if not raw:
                break
            if raw.startswith(b'>'):
                if cur_name is not None:
                    index[cur_name] = (cur_len, cur_offset, line_bases, line_width)
                cur_name = raw[1:].decode('utf-8', errors='replace').strip().split()[0]
                cur_offset = fh.tell()
                cur_len = 0
                line_bases = 0
                line_width = 0
            else:
                stripped = raw.rstrip(b'\r\n')
                if not stripped:
                    continue
                if line_bases == 0:
                    line_bases = len(stripped)
                    line_width = len(raw)
                cur_len += len(stripped)
        if cur_name is not None:
            index[cur_name] = (cur_len, cur_offset, max(1, line_bases), max(1, line_width))
    return index


def _fetch_fasta_subseq(fh, fai_entry, pos1, length):
    """Fetch upper-case substring [pos1, pos1 + length - 1] from an indexed FASTA file handle."""
    seq_len, offset, line_bases, line_width = fai_entry
    if pos1 < 1 or pos1 + length - 1 > seq_len or line_bases <= 0 or line_width <= 0:
        return None
    out = []
    remaining = length
    cur_pos0 = pos1 - 1
    while remaining > 0:
        line_idx = cur_pos0 // line_bases
        col_idx = cur_pos0 % line_bases
        take = min(remaining, line_bases - col_idx)
        fh.seek(offset + line_idx * line_width + col_idx)
        chunk = fh.read(take).decode('ascii', errors='replace').upper()
        if not chunk:
            return None
        out.append(chunk)
        remaining -= len(chunk)
        cur_pos0 += len(chunk)
    return ''.join(out)


def _iter_fasta_chroms(fasta_path):
    """Stream reference FASTA one chromosome at a time to bound peak memory."""
    cur_name = None
    chunks = []
    with _open_text(fasta_path, 'rt') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if cur_name is not None:
                    yield cur_name, ''.join(chunks)
                cur_name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
        if cur_name is not None:
            yield cur_name, ''.join(chunks)


class TranscriptModel:
    """Genomic structure and spliced CDS coordinates for a single transcript."""

    def __init__(self, chrom, tx_id, gene_id, gene_name, strand, start, end):
        self.chrom = chrom
        self.tx_id = tx_id
        self.gene_id = gene_id
        self.gene_name = gene_name
        self.strand = strand if strand in ('+', '-') else '+'
        self.start = start
        self.end = end
        self.exons = []       # [(start, end), ...]
        self.cds_list = []    # [(start, end, phase), ...]
        self.stop_codons = [] # [(start, end, phase), ...] for GTF stop_codon lines
        self.utr5 = []
        self.utr3 = []
        self.introns = []
        self.cds_seq = ''
        self.cds_len = 0
        self.first_phase = 0
        self.has_valid_start = False
        self._cds_tx_segs = []  # [(g_start, g_end, cds_offset_start, cds_offset_end), ...] in tx order

    def _append_uncovered_stop_codons(self):
        for s_start, s_end, s_phase in self.stop_codons:
            pieces = [(s_start, s_end)]
            for c_start, c_end, _ in self.cds_list:
                next_pieces = []
                for p_s, p_e in pieces:
                    if p_e < c_start or p_s > c_end:
                        next_pieces.append((p_s, p_e))
                    else:
                        if p_s < c_start:
                            next_pieces.append((p_s, c_start - 1))
                        if p_e > c_end:
                            next_pieces.append((c_end + 1, p_e))
                pieces = next_pieces
                if not pieces:
                    break
            for p_s, p_e in pieces:
                if p_s <= p_e:
                    self.cds_list.append((p_s, p_e, s_phase))

    def finalize(self, chrom_seq):
        self.exons.sort()
        self._append_uncovered_stop_codons()
        self.cds_list.sort(key=lambda x: (x[0], x[1]))

        if not self.exons and self.cds_list:
            self.exons = [(s, e) for s, e, _ in self.cds_list]

        if self.exons:
            self.start = min(self.start, self.exons[0][0])
            self.end = max(self.end, self.exons[-1][1])
            for idx in range(len(self.exons) - 1):
                i_start = self.exons[idx][1] + 1
                i_end = self.exons[idx + 1][0] - 1
                if i_start <= i_end:
                    self.introns.append((i_start, i_end))

        # Infer UTRs from exons outside CDS bounds when explicit UTR features are absent
        if self.cds_list and not (self.utr5 or self.utr3):
            cds_min = self.cds_list[0][0]
            cds_max = self.cds_list[-1][1]
            left_utr = []
            right_utr = []
            for ex_s, ex_e in self.exons:
                if ex_s < cds_min:
                    left_utr.append((ex_s, min(ex_e, cds_min - 1)))
                if ex_e > cds_max:
                    right_utr.append((max(ex_s, cds_max + 1), ex_e))
            if self.strand == '+':
                self.utr5 = left_utr
                self.utr3 = right_utr
            else:
                self.utr5 = right_utr
                self.utr3 = left_utr

        if not self.cds_list or chrom_seq is None:
            return

        # Order CDS segments in 5' -> 3' transcript direction
        ordered = list(self.cds_list) if self.strand == '+' else list(reversed(self.cds_list))
        phase = ordered[0][2] if ordered[0][2] in (0, 1, 2) else 0

        pieces = []
        tx_segs = []
        offset = 0
        seq_len = len(chrom_seq)
        for seg_idx, (g_s, g_e, _) in enumerate(ordered):
            if g_s < 1 or g_e > seq_len or g_s > g_e:
                return
            seg_seq = chrom_seq[g_s - 1:g_e]
            if self.strand == '-':
                seg_seq = _revcomp(seg_seq)

            if seg_idx == 0 and phase > 0:
                if phase >= len(seg_seq):
                    return
                seg_seq = seg_seq[phase:]
                if self.strand == '+':
                    adj_s, adj_e = g_s + phase, g_e
                else:
                    adj_s, adj_e = g_s, g_e - phase
            else:
                adj_s, adj_e = g_s, g_e

            seg_len = len(seg_seq)
            if seg_len > 0:
                pieces.append(seg_seq)
                tx_segs.append((adj_s, adj_e, offset, offset + seg_len))
                offset += seg_len

        self.cds_seq = ''.join(pieces)
        self.cds_len = len(self.cds_seq)
        self.first_phase = phase
        self.has_valid_start = self.cds_seq.startswith('ATG')
        self._cds_tx_segs = tx_segs

    def cds_offset_for_pos(self, pos1):
        """Return 0-based CDS index for 1-based genomic position, or None if non-coding."""
        for g_s, g_e, c_start, _ in self._cds_tx_segs:
            if g_s <= pos1 <= g_e:
                if self.strand == '+':
                    return c_start + (pos1 - g_s)
                return c_start + (g_e - pos1)
        return None

    def overlaps_cds(self, start1, end1):
        """Return True if 1-based inclusive interval [start1, end1] overlaps any CDS segment."""
        for g_s, g_e, _, _ in self._cds_tx_segs:
            if start1 <= g_e and end1 >= g_s:
                return True
        return False


class VariantAnnotator:
    """Fast low-memory pure-Python VCF functional annotator emitting SnpEff-style ANN tags."""

    BIN_SIZE = 50_000

    def __init__(self, ref_fasta, gff_path):
        self.ref_fasta = ref_fasta
        self.gff_path = gff_path
        self.fai_index = _index_fasta_fai(ref_fasta)
        self.fasta_chroms = set(self.fai_index.keys())
        self.gff_chroms = set()
        self.bins = self._load_annotations(gff_path)

    def _load_annotations(self, gff_path):
        default_is_gtf = '.gtf' in os.path.basename(gff_path).lower()
        genes = {}       # gene_id -> {'id', 'name', 'has_name', 'chrom', 'strand', 'start', 'end'}
        transcripts = {} # tx_id -> TranscriptModel

        with _open_text(gff_path, 'rt') as fh:
            for line in fh:
                if line.startswith('##FASTA'):
                    break
                if not line or line.startswith('#'):
                    continue
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < 9:
                    continue
                chrom, _, ftype, start_s, end_s, _, strand, phase_s, attr_s = cols[:9]
                self.gff_chroms.add(chrom)
                start, end = int(start_s), int(end_s)
                line_is_gtf = _is_gtf_attr_line(attr_s, default_is_gtf)
                attrs = _parse_attrs(attr_s, line_is_gtf)
                raw_attr = attr_s.strip()
                bare_id = raw_attr if (not attrs and raw_attr and not any(c in raw_attr for c in ' \t;="')) else None
                fl = ftype.lower()

                if fl in _GENE_FTYPES:
                    gid = attrs.get('ID') or attrs.get('gene_id') or bare_id or '{}:{}-{}'.format(chrom, start, end)
                    explicit_name = attrs.get('Name') or attrs.get('gene_name') or attrs.get('gene')
                    genes[gid] = {
                        'id': gid,
                        'name': explicit_name or gid,
                        'has_name': bool(explicit_name),
                        'chrom': chrom,
                        'strand': strand,
                        'start': start,
                        'end': end,
                    }
                elif fl in _TX_FTYPES:
                    tid = attrs.get('ID') or attrs.get('transcript_id') or bare_id or '{}:{}-{}'.format(chrom, start, end)
                    gid = attrs.get('Parent', '').split(',')[0].strip() or attrs.get('gene_id') or tid
                    ginfo = genes.get(gid, {})
                    if ginfo.get('has_name'):
                        gname = ginfo['name']
                    else:
                        gname = attrs.get('gene_name') or attrs.get('gene') or attrs.get('Name') or ginfo.get('name') or gid
                    if tid in transcripts:
                        tx = transcripts[tid]
                        tx.gene_id = gid
                        tx.gene_name = gname
                        tx.strand = strand if strand in ('+', '-') else tx.strand
                        tx.start = min(tx.start, start)
                        tx.end = max(tx.end, end)
                    else:
                        transcripts[tid] = TranscriptModel(chrom, tid, gid, gname, strand, start, end)
                elif fl in ('exon', 'cds', 'stop_codon', 'five_prime_utr', 'three_prime_utr', '5utr', '3utr'):
                    if line_is_gtf:
                        tid = attrs.get('transcript_id') or attrs.get('gene_id')
                        parents = [tid] if tid else []
                        gid = attrs.get('gene_id') or tid or ''
                        gname = attrs.get('gene_name') or attrs.get('gene') or gid
                    else:
                        raw_p = attrs.get('Parent', '')
                        parents = [p.strip() for p in raw_p.split(',') if p.strip()]
                        gid = attrs.get('gene_id') or ''
                        gname = attrs.get('gene_name') or attrs.get('gene') or ''

                    for tid in parents:
                        if tid not in transcripts:
                            tx_gid = tid if (tid in genes or not gid) else gid
                            ginfo = genes.get(tx_gid, {})
                            tx_gname = ginfo['name'] if ginfo.get('has_name') else (gname or ginfo.get('name') or tx_gid)
                            transcripts[tid] = TranscriptModel(
                                chrom, tid, tx_gid, tx_gname, strand, start, end
                            )
                        tx = transcripts[tid]
                        if tx.strand not in ('+', '-') and strand in ('+', '-'):
                            tx.strand = strand
                        if gid and tx.gene_id == tx.tx_id and tid != gid:
                            tx.gene_id = gid
                            tx.gene_name = genes.get(gid, {}).get('name') or gname or gid
                        if gname and (tx.gene_name == tx.gene_id or tx.gene_name == tx.tx_id):
                            tx.gene_name = gname
                        if fl == 'exon':
                            tx.exons.append((start, end))
                        elif fl == 'cds':
                            phase = int(phase_s) if phase_s in ('0', '1', '2') else 0
                            tx.cds_list.append((start, end, phase))
                        elif fl == 'stop_codon':
                            phase = int(phase_s) if phase_s in ('0', '1', '2') else 0
                            tx.stop_codons.append((start, end, phase))
                        elif fl in ('five_prime_utr', '5utr'):
                            tx.utr5.append((start, end))
                        elif fl in ('three_prime_utr', '3utr'):
                            tx.utr3.append((start, end))

        tx_by_chrom = defaultdict(list)
        for tx in transcripts.values():
            if tx.gene_id in genes and genes[tx.gene_id].get('has_name'):
                tx.gene_name = genes[tx.gene_id]['name']
            elif tx.tx_id in genes and genes[tx.tx_id].get('has_name'):
                tx.gene_id = tx.tx_id
                tx.gene_name = genes[tx.tx_id]['name']
            tx.gene_name = _sanitize_ann(tx.gene_name)
            tx.gene_id = _sanitize_ann(tx.gene_id)
            tx.tx_id = _sanitize_ann(tx.tx_id)
            tx_by_chrom[tx.chrom].append(tx)

        bins = defaultdict(lambda: defaultdict(list))
        finalized_chroms = set()
        for chrom, chrom_seq in _iter_fasta_chroms(self.ref_fasta):
            self.fasta_chroms.add(chrom)
            txs = tx_by_chrom.get(chrom)
            if txs:
                for tx in txs:
                    tx.finalize(chrom_seq)
                    b_start = max(0, (tx.start - UPSTREAM_DIST) // self.BIN_SIZE)
                    b_end = max(0, (tx.end + UPSTREAM_DIST) // self.BIN_SIZE)
                    for b in range(b_start, b_end + 1):
                        bins[tx.chrom][b].append(tx)
                finalized_chroms.add(chrom)

        for chrom, txs in tx_by_chrom.items():
            if chrom not in finalized_chroms:
                for tx in txs:
                    tx.finalize(None)
                    b_start = max(0, (tx.start - UPSTREAM_DIST) // self.BIN_SIZE)
                    b_end = max(0, (tx.end + UPSTREAM_DIST) // self.BIN_SIZE)
                    for b in range(b_start, b_end + 1):
                        bins[tx.chrom][b].append(tx)

        self.loaded_transcripts = len(transcripts)
        self.loaded_coding_transcripts = sum(1 for tx in transcripts.values() if tx.cds_list)
        if self.loaded_transcripts == 0:
            sys.stderr.write(
                '!!WARNING!! No transcripts or exon/CDS features were loaded from GFF/GTF "{}". '
                'Check tab-delimited format and Parent/transcript_id attributes.\n'.format(
                    os.path.basename(gff_path)
                )
            )
        elif self.loaded_coding_transcripts == 0:
            sys.stderr.write(
                '!!WARNING!! No coding CDS features were loaded from GFF/GTF "{}". '
                'Variants will not receive coding effects.\n'.format(
                    os.path.basename(gff_path)
                )
            )

        if self.gff_chroms and self.fasta_chroms and self.gff_chroms.isdisjoint(self.fasta_chroms):
            gff_sample = ', '.join(sorted(self.gff_chroms)[:5])
            fa_sample = ', '.join(sorted(self.fasta_chroms)[:5])
            sys.stderr.write(
                '!!WARNING!! None of the GFF/GTF contig names matched the reference FASTA '
                '(GFF: [{}]; FASTA: [{}]). Variants may be misannotated.\n'.format(
                    gff_sample, fa_sample
                )
            )

        return bins

    def _query_candidates(self, chrom, pos1, end1):
        chr_bins = self.bins.get(chrom)
        if not chr_bins:
            return []
        b0 = max(0, pos1 // self.BIN_SIZE)
        b1 = max(0, end1 // self.BIN_SIZE)
        seen = set()
        candidates = []
        for b in range(b0, b1 + 1):
            for tx in chr_bins.get(b, ()):
                if tx.tx_id not in seen:
                    seen.add(tx.tx_id)
                    candidates.append(tx)
        return candidates

    @staticmethod
    def _splice_core_hit(tx, span_start, span_end):
        for i_s, i_e in tx.introns:
            if span_end >= i_s and span_start <= i_e:
                if span_start <= i_s + 1 and span_end >= i_s:
                    return 'splice_donor_variant' if tx.strand == '+' else 'splice_acceptor_variant'
                if span_end >= i_e - 1 and span_start <= i_e:
                    return 'splice_acceptor_variant' if tx.strand == '+' else 'splice_donor_variant'
        return None

    def _classify_cds_snp(self, tx, pos1, alt_base, raw_alt):
        cds_idx = tx.cds_offset_for_pos(pos1)
        if cds_idx is None or cds_idx >= tx.cds_len:
            return None
        codon_idx = cds_idx // 3
        frame = cds_idx % 3
        c_start = codon_idx * 3
        if c_start + 3 > tx.cds_len:
            return None

        ref_codon = tx.cds_seq[c_start:c_start + 3]
        ref_base_tx = ref_codon[frame]
        alt_base_tx = alt_base if tx.strand == '+' else _revcomp(alt_base)
        alt_codon = ref_codon[:frame] + alt_base_tx + ref_codon[frame + 1:]

        ref_aa = _translate_codon(ref_codon)
        alt_aa = _translate_codon(alt_codon)
        aa_total = max(1, tx.cds_len // 3)
        pos_aa = codon_idx + 1

        if tx.has_valid_start and codon_idx == 0 and ref_aa != alt_aa:
            conseq, impact = 'start_lost', 'HIGH'
        elif ref_aa == '*' and alt_aa != '*':
            conseq, impact = 'stop_lost', 'HIGH'
        elif ref_aa == '*' and alt_aa == '*':
            conseq, impact = 'stop_retained_variant', 'LOW'
        elif alt_aa == '*' and ref_aa != '*':
            conseq, impact = 'stop_gained', 'HIGH'
        elif ref_aa == alt_aa:
            conseq, impact = 'synonymous_variant', 'LOW'
        else:
            conseq, impact = 'missense_variant', 'MODERATE'

        hgvs_c = 'c.{}{}>{}'.format(cds_idx + 1, ref_base_tx, alt_base_tx)
        hgvs_p = 'p.{}{}{}'.format(AA3.get(ref_aa, ref_aa), pos_aa, AA3.get(alt_aa, alt_aa))
        entry = (
            '{}|{}|{}|{}|{}|transcript|{}|protein_coding||'
            '{}|{}||{}/{}|{}/{}||'
        ).format(
            raw_alt, conseq, impact, tx.gene_name, tx.gene_id, tx.tx_id,
            hgvs_c, hgvs_p, cds_idx + 1, tx.cds_len, pos_aa, aa_total
        )
        return entry, impact, 0, True

    def _classify_cds_indel_or_mnv(self, tx, v_pos, v_ref, v_alt, raw_alt):
        ref_len = len(v_ref)
        alt_len = len(v_alt)
        delta = alt_len - ref_len
        alt_tx = v_alt if tx.strand == '+' else _revcomp(v_alt)
        aa_total = max(1, tx.cds_len // 3) if tx.cds_len else 0

        if ref_len == 0 and alt_len > 0:
            if tx.strand == '+':
                left_idx = tx.cds_offset_for_pos(v_pos - 1)
                right_idx = tx.cds_offset_for_pos(v_pos)
                ins_idx = (left_idx + 1) if left_idx is not None else right_idx
            else:
                five_idx = tx.cds_offset_for_pos(v_pos)
                three_idx = tx.cds_offset_for_pos(v_pos - 1)
                ins_idx = (five_idx + 1) if five_idx is not None else three_idx

            c_pos_str = '{}/{}'.format(max(1, ins_idx), tx.cds_len) if ins_idx is not None else ''
            aa_pos = (max(0, ins_idx - 1) // 3 + 1) if ins_idx is not None else None
            aa_pos_str = '{}/{}'.format(aa_pos, aa_total) if aa_pos is not None else ''
            hgvs_c = ''
            if ins_idx is not None and tx.cds_len > 0:
                if 0 < ins_idx < tx.cds_len:
                    hgvs_c = 'c.{}_{}ins{}'.format(ins_idx, ins_idx + 1, alt_tx)
                elif ins_idx == 0:
                    hgvs_c = 'c.-1_1ins{}'.format(alt_tx)
                else:
                    hgvs_c = 'c.{}_*1ins{}'.format(tx.cds_len, alt_tx)

            if alt_len % 3 != 0:
                conseq, impact = 'frameshift_variant', 'HIGH'
            elif ins_idx is not None and 0 <= ins_idx <= tx.cds_len and tx.cds_len >= 3:
                mut_cds = tx.cds_seq[:ins_idx] + alt_tx + tx.cds_seq[ins_idx:]
                ref_aas = _translate_seq(tx.cds_seq)
                mut_aas = _translate_seq(mut_cds)
                start_codon_hit = tx.has_valid_start and (0 < ins_idx < 3) and (not mut_aas or ref_aas[:1] != mut_aas[:1])
                ref_has_stop = bool(ref_aas and ref_aas[-1] == '*')
                mut_tail_stop = bool(mut_aas and mut_aas[-1] == '*')
                stop_codon_start = ((tx.cds_len // 3) - 1) * 3
                stop_hit = ref_has_stop and (ins_idx > stop_codon_start) and not mut_tail_stop
                codon_s = max(0, ins_idx - 1) // 3
                end_c = min(len(mut_aas), (ins_idx + alt_len + 2) // 3 + 1)
                mut_last_idx = len(mut_aas) - 1
                new_stop = any(
                    aa == '*'
                    for idx_c, aa in enumerate(mut_aas[codon_s:end_c], start=codon_s)
                    if not (ref_has_stop and idx_c == mut_last_idx)
                )
                if start_codon_hit:
                    conseq, impact = 'start_lost', 'HIGH'
                elif stop_hit:
                    conseq, impact = 'stop_lost', 'HIGH'
                elif new_stop:
                    conseq, impact = 'stop_gained', 'HIGH'
                elif ins_idx % 3 != 0:
                    conseq, impact = 'disruptive_inframe_insertion', 'MODERATE'
                else:
                    conseq, impact = 'inframe_insertion', 'MODERATE'
            else:
                disruptive = ins_idx is not None and (ins_idx % 3 != 0)
                conseq = 'disruptive_inframe_insertion' if disruptive else 'inframe_insertion'
                impact = 'MODERATE'

            entry = (
                '{}|{}|{}|{}|{}|transcript|{}|protein_coding||'
                '{}||{}|{}|{}||'
            ).format(
                raw_alt, conseq, impact, tx.gene_name, tx.gene_id, tx.tx_id,
                hgvs_c, '', c_pos_str, aa_pos_str
            )
            return entry, impact, 0, True

        cds_indices = []
        for p in range(v_pos, v_pos + max(1, ref_len)):
            idx = tx.cds_offset_for_pos(p)
            if idx is not None:
                cds_indices.append(idx)

        first_idx = min(cds_indices) if cds_indices else None
        last_idx = max(cds_indices) if cds_indices else None

        c_pos_str = '{}/{}'.format(first_idx + 1, tx.cds_len) if first_idx is not None else ''
        aa_pos = (first_idx // 3 + 1) if first_idx is not None else None
        aa_pos_str = '{}/{}'.format(aa_pos, aa_total) if aa_pos is not None else ''

        hgvs_c = ''
        if first_idx is not None and last_idx is not None:
            if alt_len == 0:
                if first_idx == last_idx:
                    hgvs_c = 'c.{}del'.format(first_idx + 1)
                else:
                    hgvs_c = 'c.{}_{}del'.format(first_idx + 1, last_idx + 1)
            else:
                hgvs_c = 'c.{}_{}delins{}'.format(first_idx + 1, last_idx + 1, alt_tx)

        # Evaluate consequence using spliced CDS translation when edit sits cleanly inside CDS
        conseq = None
        impact = None
        contiguous_cds = (
            first_idx is not None
            and last_idx is not None
            and ref_len > 0
            and len(cds_indices) == (last_idx - first_idx + 1)
            and tx.cds_len >= 3
        )
        if delta % 3 != 0:
            conseq, impact = 'frameshift_variant', 'HIGH'
        elif contiguous_cds:
            mut_cds = tx.cds_seq[:first_idx] + alt_tx + tx.cds_seq[last_idx + 1:]
            ref_aas = _translate_seq(tx.cds_seq)
            mut_aas = _translate_seq(mut_cds)
            start_codon_hit = tx.has_valid_start and first_idx < 3 and (not mut_aas or ref_aas[:1] != mut_aas[:1])
            ref_has_stop = tx.cds_len >= 3 and ref_aas and ref_aas[-1] == '*'
            mut_tail_stop = bool(mut_aas and mut_aas[-1] == '*')
            stop_codon_start = ((tx.cds_len // 3) - 1) * 3
            stop_hit = ref_has_stop and (last_idx >= stop_codon_start) and not mut_tail_stop
            # Check for internal stop gained in affected codon range
            codon_s = first_idx // 3
            end_c = min(len(mut_aas), (last_idx + max(0, delta)) // 3 + 1)
            old_end_c = min(len(ref_aas), last_idx // 3 + 1)
            new_stop = any(aa == '*' for aa in mut_aas[codon_s:end_c]) and not (
                old_end_c > len(ref_aas) - 1 and ref_has_stop and codon_s <= len(ref_aas) - 1 <= old_end_c - 1
            )
            if start_codon_hit:
                conseq, impact = 'start_lost', 'HIGH'
            elif stop_hit:
                conseq, impact = 'stop_lost', 'HIGH'
            elif new_stop:
                conseq, impact = 'stop_gained', 'HIGH'
            elif delta == 0:
                if ref_aas == mut_aas:
                    conseq, impact = 'synonymous_variant', 'LOW'
                else:
                    conseq, impact = 'missense_variant', 'MODERATE'
            elif delta > 0:
                conseq = 'disruptive_inframe_insertion' if (first_idx % 3 != 0) else 'inframe_insertion'
                impact = 'MODERATE'
            else:
                conseq = 'disruptive_inframe_deletion' if (first_idx % 3 != 0) else 'inframe_deletion'
                impact = 'MODERATE'
        else:
            if first_idx is not None and first_idx < 3 and ref_len > 0:
                conseq, impact = 'start_lost', 'HIGH'
            elif delta > 0:
                disruptive = first_idx is not None and (first_idx % 3 != 0)
                conseq = 'disruptive_inframe_insertion' if disruptive else 'inframe_insertion'
                impact = 'MODERATE'
            elif delta < 0:
                disruptive = first_idx is not None and (first_idx % 3 != 0)
                conseq = 'disruptive_inframe_deletion' if disruptive else 'inframe_deletion'
                impact = 'MODERATE'
            else:
                conseq, impact = 'missense_variant', 'MODERATE'

        entry = (
            '{}|{}|{}|{}|{}|transcript|{}|protein_coding||'
            '{}||{}|{}|{}||'
        ).format(
            raw_alt, conseq, impact, tx.gene_name, tx.gene_id, tx.tx_id,
            hgvs_c, '', c_pos_str, aa_pos_str
        )
        return entry, impact, 0, True

    def _classify_non_cds(self, tx, span_start, span_end):
        for i_s, i_e in tx.introns:
            if span_end >= i_s and span_start <= i_e:
                dist_5p = span_start - i_s
                dist_3p = i_e - span_end
                if span_start <= i_s + 1 and span_end >= i_s:
                    conseq = 'splice_donor_variant' if tx.strand == '+' else 'splice_acceptor_variant'
                    return conseq, 'HIGH', 0
                if span_end >= i_e - 1 and span_start <= i_e:
                    conseq = 'splice_acceptor_variant' if tx.strand == '+' else 'splice_donor_variant'
                    return conseq, 'HIGH', 0
                if dist_5p < SPLICE_REGION_INTRON or dist_3p < SPLICE_REGION_INTRON:
                    return 'splice_region_variant', 'LOW', 0

        for ex_s, ex_e in tx.exons:
            if span_end >= ex_s and span_start <= ex_e:
                near_left = ex_s > tx.start and (span_start - ex_s) < SPLICE_REGION_EXON
                near_right = ex_e < tx.end and (ex_e - span_end) < SPLICE_REGION_EXON
                if near_left or near_right:
                    return 'splice_region_variant', 'LOW', 0

        for u_s, u_e in tx.utr5:
            if span_end >= u_s and span_start <= u_e:
                return '5_prime_UTR_variant', 'MODIFIER', 0
        for u_s, u_e in tx.utr3:
            if span_end >= u_s and span_start <= u_e:
                return '3_prime_UTR_variant', 'MODIFIER', 0

        for i_s, i_e in tx.introns:
            if span_end >= i_s and span_start <= i_e:
                return 'intron_variant', 'MODIFIER', 0

        for ex_s, ex_e in tx.exons:
            if span_end >= ex_s and span_start <= ex_e:
                return 'non_coding_transcript_exon_variant', 'MODIFIER', 0

        if span_end < tx.start and (tx.start - span_end) <= UPSTREAM_DIST:
            dist = tx.start - span_end
            conseq = 'upstream_gene_variant' if tx.strand == '+' else 'downstream_gene_variant'
            return conseq, 'MODIFIER', dist
        if span_start > tx.end and (span_start - tx.end) <= UPSTREAM_DIST:
            dist = span_start - tx.end
            conseq = 'downstream_gene_variant' if tx.strand == '+' else 'upstream_gene_variant'
            return conseq, 'MODIFIER', dist
        return None

    def annotate_variant(self, chrom, pos1, raw_ref, raw_alt):
        """Return a comma-joined SnpEff-style ANN string for a single biallelic variant."""
        safe_alt = _sanitize_ann(raw_alt)
        alt_clean = raw_alt.strip()
        if alt_clean in ('*', '.') or (alt_clean.startswith('<') and alt_clean.endswith('>')):
            return '{}|sequence_variant|MODIFIER|||sequence_variant|{}|||||||||'.format(
                safe_alt, _sanitize_ann(chrom)
            )
        v_pos, v_ref, v_alt = _normalize_allele(pos1, raw_ref, raw_alt)
        span_start = v_pos
        span_end = v_pos + max(1, len(v_ref)) - 1
        candidates = self._query_candidates(chrom, span_start, span_end)

        ann_entries = []
        for tx in candidates:
            splice_core = self._splice_core_hit(tx, span_start, span_end)
            cds_res = None
            if len(v_ref) == 1 and len(v_alt) == 1 and tx.overlaps_cds(span_start, span_end):
                cds_res = self._classify_cds_snp(tx, span_start, v_alt, safe_alt)
            elif tx.cds_list and tx.overlaps_cds(span_start, span_end):
                cds_res = self._classify_cds_indel_or_mnv(tx, v_pos, v_ref, v_alt, safe_alt)

            if splice_core is not None and (cds_res is None or IMPACT_RANK[cds_res[1]] > IMPACT_RANK['HIGH']):
                biotype = 'protein_coding' if tx.cds_list else 'non_coding'
                entry = '{}|{}|HIGH|{}|{}|transcript|{}|{}||||||||'.format(
                    safe_alt, splice_core, tx.gene_name, tx.gene_id, tx.tx_id, biotype
                )
                ann_entries.append((entry, 'HIGH', 0, bool(tx.cds_list)))
                continue

            if cds_res is not None:
                ann_entries.append(cds_res)
                continue

            non_cds = self._classify_non_cds(tx, span_start, span_end)
            if non_cds is not None:
                conseq, impact, dist = non_cds
                dist_str = str(dist) if dist > 0 else ''
                biotype = 'protein_coding' if tx.cds_list else 'non_coding'
                entry = '{}|{}|{}|{}|{}|transcript|{}|{}|||||||{}|'.format(
                    safe_alt, conseq, impact, tx.gene_name, tx.gene_id, tx.tx_id, biotype, dist_str
                )
                ann_entries.append((entry, impact, dist, bool(tx.cds_list)))

        if not ann_entries:
            return '{}|intergenic_region|MODIFIER|||intergenic_region|{}|||||||||'.format(
                safe_alt, _sanitize_ann(chrom)
            )

        ann_entries.sort(key=lambda item: (IMPACT_RANK.get(item[1], 99), item[2], 0 if item[3] else 1))
        return ','.join(entry for entry, _, _, _ in ann_entries)

    def annotate_vcf(self, in_vcf, out_vcf_gz, stats_out=None):
        """Annotate all records in in_vcf and write gzipped/bgzipped VCF to out_vcf_gz."""
        os.makedirs(os.path.dirname(os.path.abspath(out_vcf_gz)), exist_ok=True)
        has_bgzip = shutil.which('bgzip') is not None
        has_tabix = shutil.which('tabix') is not None
        plain_out = out_vcf_gz[:-3] if (has_bgzip and out_vcf_gz.endswith('.gz')) else out_vcf_gz

        ann_header_written = False
        opener_out = open if (has_bgzip and out_vcf_gz.endswith('.gz')) else (
            gzip.open if out_vcf_gz.endswith('.gz') else open
        )

        ref_checked = 0
        ref_mismatches = 0
        ref_fh = open(self.ref_fasta, 'rb') if self.fai_index else None

        try:
            with _open_text(in_vcf, 'rt') as in_fh, opener_out(plain_out, 'wt') as out_fh:
                for line in in_fh:
                    if line.startswith('##'):
                        if line.startswith('##INFO=<ID=ANN,'):
                            ann_header_written = True
                        out_fh.write(line)
                        continue
                    if line.startswith('#CHROM'):
                        if not ann_header_written:
                            out_fh.write(ANN_HEADER + '\n')
                        out_fh.write(line)
                        continue

                    cols = line.rstrip('\r\n').split('\t')
                    if len(cols) < 8:
                        out_fh.write(line)
                        continue

                    chrom = cols[0]
                    pos1 = int(cols[1])
                    raw_ref = cols[3]
                    first_alt = cols[4].split(',')[0]

                    if ref_fh is not None and ref_checked < MAX_REF_CHECK and chrom in self.fai_index:
                        ref_checked += 1
                        expected = _fetch_fasta_subseq(ref_fh, self.fai_index[chrom], pos1, len(raw_ref))
                        if expected is not None and expected != raw_ref.upper():
                            ref_mismatches += 1

                    ann_val = self.annotate_variant(chrom, pos1, raw_ref, first_alt)

                    info_parts = [p for p in cols[7].split(';') if p and p != '.' and not p.startswith('ANN=')]
                    info_parts.append('ANN=' + ann_val)
                    cols[7] = ';'.join(info_parts)
                    out_fh.write('\t'.join(cols) + '\n')
        finally:
            if ref_fh is not None:
                ref_fh.close()

        if ref_mismatches > 0:
            sys.stderr.write(
                '!!WARNING!! {}/{} checked VCF REF alleles did not match reference FASTA "{}".\n'.format(
                    ref_mismatches, ref_checked, os.path.basename(self.ref_fasta)
                )
            )
        if isinstance(stats_out, dict):
            stats_out['ref_checked'] = int(ref_checked)
            stats_out['ref_mismatches'] = int(ref_mismatches)
            stats_out['loaded_transcripts'] = int(getattr(self, 'loaded_transcripts', 0))
            stats_out['loaded_coding_transcripts'] = int(getattr(self, 'loaded_coding_transcripts', 0))

        if has_bgzip and out_vcf_gz.endswith('.gz'):
            sbp.run(['bgzip', '-f', plain_out], check=True)
            if has_tabix:
                res = sbp.run(['tabix', '-f', '-p', 'vcf', out_vcf_gz], check=False)
                if res.returncode != 0:
                    sbp.run(['tabix', '-f', '-C', '-p', 'vcf', out_vcf_gz], check=False)

        return out_vcf_gz


def run_gff_annotation(in_vcf, ref_fasta, gff_path, out_dir, prefix, stats_out=None):
    """Run built-in pure-Python GFF3/GTF annotation and return path to annotated VCF."""
    os.makedirs(out_dir, exist_ok=True)
    out_vcf = os.path.join(out_dir, '{}.annotated.vcf.gz'.format(prefix))
    print(timestamp(), 'Annotating variants using GFF/GTF ({}).'.format(os.path.basename(gff_path)), flush=True)
    try:
        annotator = VariantAnnotator(ref_fasta, gff_path)
        annotator.annotate_vcf(in_vcf, out_vcf, stats_out=stats_out)
    except Exception as exc:
        sys.stderr.write(
            '{} Error: GFF/GTF variant annotation failed: {}\n\n'.format(timestamp(), exc)
        )
        sys.exit(1)
    print(timestamp(), 'Variant annotation completed successfully.', flush=True)
    return out_vcf


def run_legacy_snpeff(in_vcf, snpeff_db, out_dir, prefix, log_root=None):
    """Run optional external SnpEff annotation (-e/--snpEff) and return path to annotated VCF."""
    os.makedirs(out_dir, exist_ok=True)
    summary_file = os.path.join(out_dir, 'snpEff_summary.html')
    out_vcf = os.path.join(out_dir, '{}.snpEff.vcf'.format(prefix))
    log_base = log_root or out_dir
    snpeff_log = os.path.join(log_base, 'logs', 'snpEff.log')
    cmd = ['snpEff', 'ann', '-Xmx4g', '-s', summary_file, snpeff_db, in_vcf]

    print(timestamp(), 'Running SnpEff annotation.', flush=True)
    try:
        run_cmd(cmd, snpeff_log, append=False, stdout_path=out_vcf)
    except sbp.CalledProcessError as exc:
        log_command(log_base, 'snpEff', ' '.join(cmd), returncode=exc.returncode)
        sys.exit(1)
    print(timestamp(), 'SnpEff annotation completed successfully.', flush=True)
    return out_vcf
