#!/usr/bin/env python3
"""Local repair demo. Run from run_demo with run.sh.

Uses RAVEL predictions, never simulation truth. Based on bench6 extraction,
contig selection and exact-flank anchoring. No Venn/coverage preselection or
whole-genome QC dependencies. Coordinates in TSV files are 0-based half-open.
Requires pysam, hifiasm and minimap2 (extract-only needs only pysam).
Paired INVERSION intervals are reverse-complemented directly, without assembly.
Standalone CLIPs are jointly inspected for sequence-preserving split-read rejoining.
Remaining opposing CLIPs are locally assembled, including their clipped bases.
"""
import argparse
import csv
from collections import Counter, defaultdict
from bisect import bisect_left, bisect_right
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

MATCH = {0, 7, 8}
QUERY = {0, 1, 4, 7, 8}


def clip_bounds(aln, start, end):
    """Query offsets in BAM orientation. Include insertions anchored in [start,end)."""
    ref = aln.reference_start
    query = 0
    pieces = []
    for op, n in aln.cigartuples or []:
        if op in MATCH:
            lo, hi = max(start, ref), min(end, ref+n)
            if lo < hi:
                pieces.append((query+lo-ref, query+hi-ref))
            ref += n
            query += n
        elif op == 1:
            if start <= ref < end:
                pieces.append((query, query+n))
            query += n
        elif op in (2, 3):
            ref += n
        elif op == 4:
            query += n
        elif op not in (5, 6):
            raise ValueError(f'Unsupported CIGAR operation {op}')
    return (min(x[0] for x in pieces), max(x[1] for x in pieces)) if pieces else None


def revcomp(seq):
    return seq.translate(str.maketrans('ACGTRYMKBDHVNacgtrymkbdhvn','TGCAYRKMVHDBNtgcayrkmvhdbn'))[::-1]


def raw_slice(sequence, item):
    if len(sequence) != item['full_read_length']:
        raise ValueError(f"Raw read length/CIGAR mismatch for {item['read_name']}")
    lo, hi = item['full_q_start'], item['full_q_end']
    return revcomp(sequence[len(sequence)-hi:len(sequence)-lo]) if item['reverse'] else sequence[lo:hi]


def fasta_write(handle, name, sequence):
    handle.write('>'+name+'\n')
    for start in range(0, len(sequence), 80):
        handle.write(sequence[start:start+80]+'\n')


def gfa_to_fasta(gfa, fasta):
    contigs = []
    with gfa.open() as src, fasta.open('w') as dst:
        for line in src:
            fields = line.rstrip('\n').split('\t')
            if fields[0] != 'S':
                continue
            if len(fields) < 3 or fields[2] == '*':
                raise ValueError(f'GFA segment lacks sequence: {gfa}')
            fasta_write(dst, fields[1], fields[2])
            contigs.append({'contig':fields[1], 'length_bp':len(fields[2])})
    return contigs


def parse_hit(line):
    f=line.rstrip().split('\t')
    if len(f)<12:raise ValueError('Invalid PAF')
    tags={v.split(':',2)[0]:v.split(':',2)[2] for v in f[12:]}
    return dict(query=f[0],qlen=int(f[1]),qs=int(f[2]),qe=int(f[3]),strand=f[4],target=f[5],tlen=int(f[6]),
                ts=int(f[7]),te=int(f[8]),matches=int(f[9]),columns=int(f[10]),mapq=int(f[11]),
                primary=tags.get('tp')=='P',score=int(tags.get('AS','0')),cigar=tags.get('cg',''))


def exact_anchors(hit,original,oriented,event_start,event_end,min_anchor):
    """Verify =/X CIGAR; split exact runs at event edges to obtain flank-only anchors."""
    q=hit['qs'] if hit['strand']=='+' else hit['qlen']-hit['qe'];t=hit['ts']
    tokens=re.findall(r'(\d+)([=XID])',hit['cigar'])
    if ''.join(n+op for n,op in tokens)!=hit['cigar']:raise ValueError('Require minimap2 --eqx CIGAR')
    left=[];right=[]
    for size,op in tokens:
        n=int(size)
        if op=='=':
            if original[t:t+n]!=oriented[q:q+n]:raise ValueError('CIGAR exact-match verification failed')
            for which,lo,hi in [('left',t,min(t+n,event_start)),('right',max(t,event_end),t+n)]:
                if hi-lo>=min_anchor:
                    item=dict(target_start=lo,target_end=hi,query_start=q+lo-t,query_end=q+hi-t,length=hi-lo)
                    (left if which=='left' else right).append(item)
        elif op=='X':
            if any(a==b for a,b in zip(original[t:t+n],oriented[q:q+n])):raise ValueError('Invalid X operation')
        if op in '=XI':q+=n
        if op in '=XD':t+=n
    expected_q=hit['qe'] if hit['strand']=='+' else hit['qlen']-hit['qs']
    if t!=hit['te'] or q!=expected_q:raise ValueError('PAF/CIGAR endpoints disagree')
    if not left or not right:raise ValueError('No >=%d bp exact anchor on both sides of event'%min_anchor)
    # Longest exact run on each side; ties choose the run nearest the event.
    l=max(left,key=lambda a:(a['length'],a['target_end']))
    r=max(right,key=lambda a:(a['length'],-a['target_start']))
    if l['query_end']>r['query_start']:raise ValueError('Query anchor order inconsistent')
    return l,r


EVENT_FIELDS = [
    'event_id', 'contig', 'start', 'end', 'source_type', 'method', 'event_size_bp',
    'window_start', 'window_end', 'window_length_bp', 'retained_reads',
    'retained_read_bases', 'primary_contigs', 'selected_contig',
    'selected_length_bp', 'status', 'detail', 'event_directory',
]
PATCH_FIELDS = [
    'event_id', 'contig', 'method', 'original_start', 'original_end', 'inserted_bp',
    'removed_bp', 'length_delta_bp', 'left_anchor_bp', 'right_anchor_bp',
    'mapq', 'warnings', 'new_contig', 'new_strand', 'new_start', 'new_end',
]
REPAIR_FIELDS = [
    'applied', 'rejoin_operations', 'rejoin_connections', 'rejoin_decisions',
    'clip_gap_status', 'clip_gap_detail', 'clip_gap_group', 'handled_by',
    'left_cut', 'right_cut', 'left_clip_reads', 'right_clip_reads',
    'shared_clip_reads', 'left_extension_bp', 'right_extension_bp', 'unknown_gap_bp',
]
RESULT_FIELDS = list(dict.fromkeys(EVENT_FIELDS + PATCH_FIELDS + REPAIR_FIELDS))
READ_FIELDS = [
    'read_name', 'clipped_length_bp', 'query_start', 'query_end',
    'full_q_start', 'full_q_end', 'full_read_length', 'reverse', 'flag',
    'mapq', 'alignment_start', 'alignment_end', 'cigar',
]


def write_table(path, rows, fields):
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def write_results(path, events, patches, final_written=False):
    """One row per input BED record, including all skipped/unresolved records.

    Patch-specific coordinates are absent for non-replacements; rejoining uses
    oriented connection fields instead. Never write raw replacement sequences.
    """
    by_id = {patch['event_id']: patch for patch in patches}
    if len(by_id) != len(patches):
        raise ValueError('Multiple independent patches for one event')
    rows = []
    for event in events:
        row = dict(event)
        patch = by_id.get(event['event_id'])
        if patch is not None:
            row.update(patch)
        planned = patch is not None or event['status'] == 'REJOINED'
        row['applied'] = ('yes' if final_written else 'pending') if planned else 'no'
        rows.append({key: row.get(key) if row.get(key) is not None and row.get(key) != '' else '.'
                     for key in RESULT_FIELDS})
    write_table(path, rows, RESULT_FIELDS)


def read_fasta(path):
    import pysam
    records = {}
    with pysam.FastxFile(str(path)) as handle:
        for record in handle:
            if record.name in records:
                raise ValueError('Duplicate FASTA name: ' + record.name)
            records[record.name] = record.sequence.upper()
    if not records:
        raise ValueError('Empty FASTA: ' + str(path))
    return records


def load_events(path, assembly, chains):
    # Insertion length is NOT its one-base BED anchor span.
    lengths = {}
    if chains.is_file():
        with chains.open(newline='') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            for row in reader:
                if row.get('chain_type') != 'SINGLE_NODE':
                    continue
                length = row.get('effective_length', '.')
                if length == '.':
                    continue
                key = (row.get('#contig', row.get('contig')), int(row['start']), int(row['end']))
                kind = row['node_details'].rsplit('|', 1)[-1]
                lengths[key, kind] = max(int(length), lengths.get((key, kind), 0))
    events = []
    with path.open() as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) not in (4, 5):
                raise ValueError(f'{path}:{line_no}: expected contig/start/end/source_type/[final_type]')
            contig, start, end, kind = fields[:4]
            start, end = int(start), int(end)
            if contig not in assembly or not 0 <= start < end <= len(assembly[contig]):
                raise ValueError(f'{path}:{line_no}: invalid assembly interval')
            tokens = set(re.split(r'[;+|,\s]+', kind))
            event = dict(event_id=f'E{len(events)+1:04d}', contig=contig,
                         start=start, end=end, source_type=kind, status='PENDING', detail='')
            if tokens & {'CLIP', 'HCR', 'LCR', 'ERROR', 'TOLERATED_HIGH_VARIANT'}:
                event.update(status='SKIP_SOURCE_TYPE', detail='Excluded source label: ' + ','.join(sorted(tokens & {'CLIP', 'HCR', 'LCR', 'ERROR', 'TOLERATED_HIGH_VARIANT'})))
            size = end - start
            if event['status'] == 'PENDING' and tokens <= {'INSERTION', 'PAIRED_INS_CLIP'}:
                size = lengths.get(((contig, start, end), 'INSERTION'), 0)
                if not size:
                    event.update(status='SKIP_MISSING_INSERTION_LENGTH',
                                 detail='Matching SINGLE_NODE effective_length required in --chains')
            event['event_size_bp'] = size
            events.append(event)
    return events


def extract_reads(bam, event, flank, min_length, contig_length):
    lo = max(0, event['start'] - flank)
    hi = min(contig_length, event['end'] + flank)
    event.update(window_start=lo, window_end=hi, window_length_bp=hi-lo)
    chosen = {}
    for aln in bam.fetch(event['contig'], lo, hi):
        if aln.is_unmapped:
            continue
        bounds = clip_bounds(aln, lo, hi)
        if bounds is None or bounds[1] - bounds[0] <= min_length:
            continue
        qlo, qhi = bounds
        cigar = aln.cigartuples or []
        hard_left = cigar[0][1] if cigar and cigar[0][0] == 5 else 0
        full_length = sum(n for op, n in cigar if op in QUERY or op == 5)
        sequence = aln.query_sequence
        if sequence is not None:
            sequence = sequence[qlo:qhi]
            if len(sequence) != qhi-qlo:
                raise ValueError('BAM SEQ/CIGAR length mismatch: ' + aln.query_name)
        rank = (qhi-qlo, not aln.is_secondary and not aln.is_supplementary,
                aln.mapping_quality, sequence is not None)
        item = dict(read_name=aln.query_name, sequence=sequence, rank=rank,
                    clipped_length_bp=qhi-qlo, query_start=qlo, query_end=qhi,
                    full_q_start=hard_left+qlo, full_q_end=hard_left+qhi,
                    full_read_length=full_length, reverse=bool(aln.is_reverse),
                    flag=aln.flag, mapq=aln.mapping_quality,
                    alignment_start=aln.reference_start, alignment_end=aln.reference_end,
                    cigar=aln.cigarstring)
        if aln.query_name not in chosen or rank > chosen[aln.query_name]['rank']:
            chosen[aln.query_name] = item
    return chosen


def recover_sequences(plans, reads_path):
    import pysam
    missing = {}
    for event, chosen in plans:
        for item in chosen.values():
            if item['sequence'] is None:
                missing.setdefault(item['read_name'], []).append(item)
    if missing:
        print(f'Recovering {len(missing)} read sequences from {reads_path}', flush=True)
        with pysam.FastxFile(str(reads_path)) as handle:
            for read in handle:
                if read.name in missing:
                    for item in missing.pop(read.name):
                        item['sequence'] = raw_slice(read.sequence, item)
                if not missing:
                    break
        if missing:
            raise ValueError(f'Raw sequences missing for {len(missing)} reads; e.g. {next(iter(missing))}')


def select_contig(contigs, event):
    if not contigs:
        return 'NO_PRIMARY_CONTIG', None
    if event['source_type'] == 'CHAIN_SUPPORT_GAP' and len(contigs) != 1:
        return 'GAP_REQUIRES_SINGLE_CONTIG', None
    maximum = event['window_length_bp'] + event['event_size_bp']
    allowed = [(name, seq) for name, seq in contigs.items() if 5*len(seq) <= 6*maximum]
    if not allowed:
        return 'NO_CONTIG_WITHIN_LENGTH_LIMIT', None
    allowed.sort(key=lambda x: (abs(len(x[1])-event['window_length_bp']), -len(x[1]), x[0]))
    return 'SELECTED', allowed[0]


def plan_patch(event, directory, original, query, minimap2, threads, min_anchor):
    command = [minimap2, '-x', 'asm20', '-c', '--eqx', '--secondary=yes',
               '-t', str(threads), str(directory/'original_window.fa'), str(directory/'selected_contig.fa')]
    with (directory/'commands.sh').open('a') as handle:
        handle.write(shlex.join(command) + '\n')
    with (directory/'new_to_original.paf').open('w') as paf, (directory/'minimap2.log').open('w') as log:
        subprocess.run(command, stdout=paf, stderr=log, check=True)
    hits = [parse_hit(line) for line in (directory/'new_to_original.paf').read_text().splitlines() if line]
    primary = [h for h in hits if h['primary']]
    if not primary:
        raise ValueError('No primary alignment to original window')
    hit = max(primary, key=lambda h: (h['score'], h['matches'], h['qe']-h['qs'], h['mapq']))
    oriented = query if hit['strand'] == '+' else revcomp(query)
    ws = event['window_start']
    left, right = exact_anchors(hit, original, oriented, event['start']-ws, event['end']-ws, min_anchor)
    start, end = left['target_end'], right['target_start']
    if not 0 <= start <= event['start']-ws < event['end']-ws <= end <= len(original):
        raise ValueError('Anchors do not encompass the event')
    replacement = oriented[left['query_end']:right['query_start']]
    if replacement == original[start:end]:
        return None
    warnings = []
    if hit['mapq'] < 20:
        warnings.append('LOW_MAPQ')
    if len(primary) > 1:
        warnings.append('MULTIPLE_PRIMARY_ALIGNMENTS')
    if any(h is not hit and h['matches'] >= .95*hit['matches'] and
           (h['strand'] != hit['strand'] or abs(h['ts']-hit['ts']) > 1000) for h in hits):
        warnings.append('COMPETING_ALIGNMENTS')
    with (directory/'replacement.fa').open('w') as handle:
        fasta_write(handle, event['event_id'], replacement)
    return dict(event_id=event['event_id'], contig=event['contig'], method='LOCAL_REASSEMBLY',
                original_start=ws+start, original_end=ws+end, sequence=replacement,
                inserted_bp=len(replacement), removed_bp=end-start,
                length_delta_bp=len(replacement)-(end-start),
                left_anchor_bp=left['length'], right_anchor_bp=right['length'],
                mapq=hit['mapq'], warnings=';'.join(warnings) or '.')


def patches_overlap(a, b):
    if a['contig'] != b['contig']:
        return False
    # Filling a deleted interval can insert sequence at one original coordinate.
    if a['original_start'] == a['original_end']:
        return b['original_start'] <= a['original_start'] <= b['original_end']
    if b['original_start'] == b['original_end']:
        return a['original_start'] <= b['original_start'] <= a['original_end']
    return max(a['original_start'], b['original_start']) < min(a['original_end'], b['original_end'])


def plan_direct_inversions(events, assembly, extract_only=False):
    """Reserve paired CLIP boundaries before other local replacements."""
    patches = []
    for event in events:
        if event['status'] != 'PENDING' or event['source_type'] != 'INVERSION':
            continue
        event['method'] = 'DIRECT_INVERSION'
        if extract_only:
            event['status'] = 'SKIP_INVERSION_EXTRACT_ONLY'
            continue
        start, end = event['start'], event['end']
        original = assembly[event['contig']][start:end]
        replacement = revcomp(original)
        patch = dict(event_id=event['event_id'], contig=event['contig'],
                     method='DIRECT_INVERSION', original_start=start, original_end=end,
                     sequence=replacement, inserted_bp=end-start, removed_bp=end-start,
                     length_delta_bp=0, left_anchor_bp='.', right_anchor_bp='.',
                     mapq='.', warnings='.')
        if any(patches_overlap(patch, old) for old in patches):
            event['status'] = 'SKIP_OVERLAPPING_PATCH'
        elif original == replacement:
            event['status'] = 'NO_SEQUENCE_CHANGE'
        else:
            patches.append(patch)
            event.update(status='REPLACED', detail='Reverse-complemented paired CLIP interval')
        print(f"{event['event_id']}: {event['status']} (DIRECT_INVERSION)", flush=True)
    return patches


def write_corrected_assembly(assembly, patches, path):
    # Apply non-overlapping patches in original coordinates in one pass.
    # Unmapped window tails and all other contigs remain unchanged.
    temp = path.with_suffix('.fa.tmp')
    with temp.open('w') as handle:
        for contig, sequence in assembly.items():
            cursor, delta, pieces = 0, 0, []
            for patch in sorted((p for p in patches if p['contig'] == contig), key=lambda p: p['original_start']):
                start, end = patch['original_start'], patch['original_end']
                if start < cursor:
                    raise ValueError('Overlapping patches')
                pieces.extend([sequence[cursor:start], patch['sequence']])
                patch['new_start'] = start + delta
                patch['new_end'] = patch['new_start'] + patch['inserted_bp']
                patch.update(new_contig=contig, new_strand='+')
                cursor = end
                delta += patch['length_delta_bp']
            pieces.append(sequence[cursor:])
            fasta_write(handle, contig, ''.join(pieces))
    temp.replace(path)


def cleanup_replaced_events(events):
    """Remove generated intermediates only after final FASTA/index/audit succeed."""
    disposable = {
        'original_window.fa', 'reads.fa', 'reads.tsv', 'local_assembly.fa',
        'selected_contig.fa', 'replacement.fa',
    }
    removed, freed = 0, 0
    for event in events:
        if event['status'] != 'REPLACED' or not event.get('event_directory'):
            continue
        directory = Path(event['event_directory'])
        for path in directory.iterdir():
            assembler_output = path.name.startswith('hifiasm.') and path.name != 'hifiasm.log'
            if path.is_file() and (path.name in disposable or assembler_output):
                size = path.stat().st_size
                path.unlink()
                removed += 1
                freed += size
    return removed, freed



# Split-read breakpoint rejoining.
def segment(aln, min_mapq=1, min_length=500):
    if aln.is_unmapped or aln.is_secondary or aln.is_qcfail or aln.is_duplicate:
        return None
    cigar = aln.cigartuples or []
    if aln.mapping_quality < min_mapq or sum(n for op, n in cigar if op in (0, 7, 8)) < min_length:
        return None
    full = sum(n for op, n in cigar if op in (0, 1, 4, 5, 7, 8))
    left = right = 0
    for op, n in cigar:
        if op not in (4, 5):
            break
        left += n
    for op, n in reversed(cigar):
        if op not in (4, 5):
            break
        right += n
    qs, qe = left, full-right
    if aln.is_reverse:
        qs, qe = full-qe, full-qs
    if qs >= qe:
        return None
    return (aln.reference_name, aln.reference_start, aln.reference_end,
            bool(aln.is_reverse), qs, qe, full, aln.cigarstring)


def end_of(s, query_end):
    contig, start, end, reverse, *_ = s
    # Forward read exit: plus alignment's right end, minus alignment's left end.
    right = query_end != reverse
    return contig, end if right else start, 'L' if right else 'R'


def exact_boundary_options(a, b, assembly):
    """Resolve only sequence-identical microhomology in terminal M/=/X blocks.

    All possible allocations of the shared query bases are retained. The group
    solver must choose cuts consistent with BOTH connections at every cut.
    Positive query gaps require consensus and are deliberately not joined.
    """
    import re
    gap = b[4]-a[5]
    ca, pa, sa = end_of(a, True)
    cb, pb, sb = end_of(b, False)
    if gap == 0:
        return {(pa, pb, 0)}
    if not -100 <= gap < 0:
        return set()
    overlap = -gap
    def block(s, exit_end):
        ops = re.findall(r'(\d+)([MIDNSHP=X])', s[7])
        ops = [(int(n), op) for n, op in ops if op not in 'SH']
        n, op = ops[-1 if exit_end != s[3] else 0]
        return n if op in 'M=X' else 0
    if min(block(a, True), block(b, False)) < overlap:
        return set()
    complement = str.maketrans('ACGT', 'TGCA')
    tail = assembly[ca][pa-overlap:pa] if sa == 'L' else assembly[ca][pa:pa+overlap].translate(complement)[::-1]
    head = assembly[cb][pb:pb+overlap] if sb == 'R' else assembly[cb][pb-overlap:pb].translate(complement)[::-1]
    if len(tail) != overlap or tail != head or set(tail)-set('ACGT'):
        return set()
    da, db = (1 if sa == 'L' else -1), (1 if sb == 'R' else -1)
    return {(pa-da*trim, pb+db*(overlap-trim), 0) for trim in range(overlap+1)}


def collect_evidence(bam_path, assembly, events, tolerance, min_mapq, min_length):
    import pysam
    by_contig = defaultdict(list)
    for e in events:
        by_contig[e['contig']].append((e['start'], e['end'], e['event_id']))
    for values in by_contig.values():
        values.sort()
    starts = {c: [v[0] for v in values] for c, values in by_contig.items()}

    def locate(contig, position):
        values = by_contig.get(contig, [])
        begin = bisect_left(starts.get(contig, []), position-tolerance-1)
        finish = bisect_right(starts.get(contig, []), position+tolerance)
        found = [name for lo, hi, name in values[begin:finish]
                 if lo-tolerance <= position <= hi+tolerance]
        return found[0] if len(found) == 1 else None

    names = set()
    with pysam.AlignmentFile(str(bam_path), 'rb') as bam:
        for e in events:
            for aln in bam.fetch(e['contig'], max(0, e['start']-tolerance-1),
                                 min(bam.get_reference_length(e['contig']), e['end']+tolerance+1)):
                s = segment(aln, min_mapq, min_length)
                if s is not None and (s[4] > 0 or s[5] < s[6]):
                    names.add(aln.query_name)
    # One sequential pass retrieves actual remote supplementary records as well;
    # SA tags alone are not counted as independent observations.
    records = defaultdict(set)
    if names:
        with pysam.AlignmentFile(str(bam_path), 'rb') as bam:
            for aln in bam.fetch(until_eof=True):
                if aln.query_name in names:
                    s = segment(aln, min_mapq, min_length)
                    if s is not None:
                        records[aln.query_name].add(s)
    votes = defaultdict(lambda: defaultdict(set))
    external = defaultdict(set)
    for name, alignments in sorted(records.items()):
        ordered = sorted(alignments, key=lambda s: (s[4], s[5], s[:4]))
        if len({s[6] for s in ordered}) != 1:
            continue
        for a, b in zip(ordered, ordered[1:]):
            if not (a[4] < b[4] and a[5] < b[5]):
                continue
            ca, pa, sa = end_of(a, True)
            cb, pb, sb = end_of(b, False)
            ea, eb = locate(ca, pa), locate(cb, pb)
            if ea is None and eb is None:
                continue
            gap = b[4]-a[5]
            decision = ('SAME_CUT' if ea is not None and ea == eb else
                        'UNPREDICTED_PARTNER' if ea is None or eb is None else
                        'QUERY_GAP_OUT_OF_RANGE' if abs(gap) > 100 else
                        'EXACT_QUERY_JOIN' if gap == 0 else 'QUERY_GAP_OR_OVERLAP')
            options = exact_boundary_options(a, b, assembly) if abs(gap) <= 100 else set()
            if decision == 'QUERY_GAP_OR_OVERLAP' and options:
                decision = 'SEQUENCE_VERIFIED_MICROHOMOLOGY'
            if decision in ('SAME_CUT', 'QUERY_GAP_OUT_OF_RANGE'):
                continue
            if ea is None or eb is None:
                if ea is not None:
                    external[ea, sa].add(name)
                if eb is not None:
                    external[eb, sb].add(name)
                continue
            x, y = (ea, sa), (eb, sb)
            if x > y:
                x, y, pa, pb = y, x, pb, pa
                options = {(q, p, g) for p, q, g in options}
            # An empty set still counts this split read in the denominator.
            votes[x, y][name].update(options)
    return votes, external


def paths_for(assembly, joins):
    """Build oriented paths; every input base belongs to exactly one fragment."""
    cuts = defaultdict(set)
    for a, b in joins:
        for contig, cut, side in (a, b):
            if not 0 < cut < len(assembly[contig]):
                raise ValueError('Terminal/invalid rearrangement cut')
            cuts[contig].add(cut)
    fragments, ends = [], {}
    for contig, sequence in assembly.items():
        bounds = [0, *sorted(cuts[contig]), len(sequence)]
        for lo, hi in zip(bounds, bounds[1:]):
            fid = len(fragments)
            fragments.append((contig, lo, hi))
            ends[contig, lo, 'R'] = (fid, 'L')
            ends[contig, hi, 'L'] = (fid, 'R')
    links = {}
    for a, b in joins:
        x, y = ends[a], ends[b]
        if x == y or x in links or y in links:
            raise ValueError('Reused fragment end')
        links[x], links[y] = y, x
    for contig, positions in cuts.items():
        for p in positions:
            if any(ends[contig, p, side] not in links for side in ('L', 'R')):
                raise ValueError('Incomplete rearrangement: unpaired cut end')
    seen, paths = set(), []
    for fid in range(len(fragments)):
        for side in ('L', 'R'):
            if fid in seen or (fid, side) in links:
                continue
            path, current = [], (fid, side)
            while current is not None:
                node, entry = current
                if node in seen:
                    raise ValueError('Circular rearrangement')
                seen.add(node)
                path.append((*fragments[node], '+' if entry == 'L' else '-'))
                current = links.get((node, 'R' if entry == 'L' else 'L'))
            paths.append(path)
    if len(seen) != len(fragments):
        raise ValueError('Circular rearrangement')
    if len(paths) != len(assembly):
        raise ValueError('Unbalanced rearrangement')
    return paths


def same_path_sequences(assembly, first, second):
    """Exact comparison, preserving output path order and orientation.

    Skip identical input ranges without copying; compare differing ranges in
    bounded chunks. Equal length or a matching checksum alone is not proof.
    """
    if len(first) != len(second):
        return False
    complement = str.maketrans('ACGTRYMKBDHVN', 'TGCAYRKMVHDBN')
    for a, b in zip(first, second):
        if a == b:
            continue
        if sum(hi-lo for _, lo, hi, _ in a) != sum(hi-lo for _, lo, hi, _ in b):
            return False
        i = j = oi = oj = 0
        while i < len(a) and j < len(b):
            ca, la, ha, sa = a[i]
            cb, lb, hb, sb = b[j]
            n = min(ha-la-oi, hb-lb-oj)
            pa = la+oi if sa == '+' else ha-oi
            pb = lb+oj if sb == '+' else hb-oj
            if (ca, pa, sa) != (cb, pb, sb):
                n = min(n, 65536)
                qa = assembly[ca][pa:pa+n] if sa == '+' else assembly[ca][pa-n:pa].translate(complement)[::-1]
                qb = assembly[cb][pb:pb+n] if sb == '+' else assembly[cb][pb-n:pb].translate(complement)[::-1]
                if qa != qb:
                    return False
            oi += n; oj += n
            if oi == ha-la:
                i += 1; oi = 0
            if oj == hb-lb:
                j += 1; oj = 0
        if i != len(a) or j != len(b):
            return False
    return True


def plan_rearrangements(assembly, events, votes, external, spanning, min_reads=3,
                        min_fraction=.8, reserved=()):
    by_id = {e['event_id']: e for e in events}
    end_reads = defaultdict(set)
    for edge, reads in votes.items():
        for end in edge:
            end_reads[end].update(reads)
    for end, reads in external.items():
        end_reads[end].update(reads)
    candidates, audit = [], []
    for (x, y), reads in sorted(votes.items()):
        ex, ey = by_id[x[0]], by_id[y[0]]
        exact = Counter()
        for observations in reads.values():
            for pa, pb, gap in observations:
                if gap == 0:
                    exact[pa, pb] += 1
        pair, count = min(exact.items(), key=lambda kv: (-kv[1], kv[0])) if exact else ((None, None), 0)
        pa, pb = pair
        fx, fy = len(reads)/len(end_reads[x]), len(reads)/len(end_reads[y])
        nx = len(spanning.get((ex['contig'], pa), set()))
        ny = len(spanning.get((ey['contig'], pb), set()))
        row = dict(left_event=x[0], left_contig=ex['contig'], left_side=x[1], left_cut=pa if pa is not None else '.',
                   right_event=y[0], right_contig=ey['contig'], right_side=y[1], right_cut=pb if pb is not None else '.',
                   split_reads=len(reads), sequence_resolved_reads=sum(bool(v) for v in reads.values()), boundary_reads=count,
                   left_partner_fraction=f'{fx:.6f}',
                   right_partner_fraction=f'{fy:.6f}', left_spanning_reads=nx, right_spanning_reads=ny,
                   operation='.', coordinate_solutions=0, valid_solutions=0,
                   sequence_equivalent='.', decision='CANDIDATE')
        if len(reads) < min_reads:
            row['decision'] = 'LOW_SPLIT_SUPPORT'
        elif min(fx, fy) < min_fraction:
            row['decision'] = 'COMPETING_PARTNER'
        elif count < min_reads or count < min_fraction*len(reads):
            row['decision'] = 'UNRESOLVED_EXACT_BOUNDARY'
        else:
            options = {}
            for (pa, pb), support in exact.items():
                if support < min_reads or support < min_fraction*len(reads):
                    continue
                if not (0 < pa < len(assembly[ex['contig']]) and 0 < pb < len(assembly[ey['contig']])):
                    continue
                nx = len(spanning.get((ex['contig'], pa), set()))
                ny = len(spanning.get((ey['contig'], pb), set()))
                if min(support/(support+nx), support/(support+ny)) < min_fraction:
                    continue
                if any(p['contig'] == c and p['original_start'] <= pos <= p['original_end']
                       for c, pos in ((ex['contig'], pa), (ey['contig'], pb)) for p in reserved):
                    continue
                options[pa, pb] = support
            if options:
                candidates.append((x, y, ex['contig'], ey['contig'], options, row))
            else:
                row['decision'] = 'SPANNING_SUPPORT_OR_PATCH_CONFLICT'
        audit.append(row)
    # Group by cut identity: both sides of every cut must be supported. Never
    # perform one of the three transposition joins independently.
    neighbors = defaultdict(set)
    for x, y, *_ in candidates:
        neighbors[x[0]].add(y[0]); neighbors[y[0]].add(x[0])
    seen, joins, applied = set(), [], set()
    group_number = 0
    for root in sorted(neighbors):
        if root in seen:
            continue
        group, stack = set(), [root]
        while stack:
            e = stack.pop()
            if e not in group:
                group.add(e); stack.extend(neighbors[e]-group)
        seen.update(group)
        group_number += 1
        items = [i for i in candidates if i[0][0] in group]
        degree = Counter(end for item in items for end in item[:2])
        decision = 'APPLIED'
        if any(degree[e, side] != 1 for e in group for side in ('L', 'R')):
            decision = 'INCOMPLETE_OR_BRANCHING_GROUP'
        # Enumerate all consistent assignments within bounded work. Multiple
        # coordinate answers are acceptable only when every valid graph spells
        # exactly the same output sequences. An incomplete search never applies.
        solutions = []
        search_steps = 0
        def solve(remaining, assignment, chosen):
            nonlocal search_steps
            search_steps += 1
            if len(solutions) > 256 or search_steps > 100000:
                return
            if not remaining:
                solutions.append(chosen)
                return
            index = min(remaining, key=lambda i: len(items[i][4]))
            x, y, ca, cb, opts, row = items[index]
            for (pa, pb), support in sorted(opts.items()):
                if assignment.get(x[0], pa) != pa or assignment.get(y[0], pb) != pb:
                    continue
                solve(remaining-{index}, dict(assignment, **{x[0]:pa, y[0]:pb}), chosen+[(index, pa, pb, support)])
        if decision == 'APPLIED':
            if len(items) > 100:
                decision = 'GROUP_TOO_COMPLEX'
            else:
                solve(set(range(len(items))), {}, [])
                if search_steps > 100000 or len(solutions) > 256:
                    decision = 'GROUP_TOO_COMPLEX'
                elif not solutions:
                    decision = 'INCONSISTENT_CUT_COORDINATE'
        operation = f'J{group_number:04d}'
        valid = []
        equivalent = '.'
        if decision == 'APPLIED':
            baseline = None
            for solution in solutions:
                proposed = [((items[i][2], pa, items[i][0][1]),
                             (items[i][3], pb, items[i][1][1])) for i, pa, pb, _ in solution]
                try:
                    paths = paths_for(assembly, joins+proposed)
                except ValueError:
                    continue
                valid.append(solution)
                if baseline is None:
                    baseline = paths
                elif not same_path_sequences(assembly, baseline, paths):
                    equivalent = 'no'
            if not valid:
                decision = 'INVALID_FRAGMENT_GRAPH'
            elif equivalent == 'no':
                decision = 'AMBIGUOUS_RECONSTRUCTED_SEQUENCE'
            else:
                equivalent = 'yes' if len(valid) > 1 else '.'
                # Stable canonical choice: greatest summed unique-read support,
                # then lexicographically smallest cuts in event-ID order.
                def rank(solution):
                    positions = {}
                    for i, pa, pb, _ in solution:
                        positions[items[i][0][0]] = pa
                        positions[items[i][1][0]] = pb
                    return (-sum(v[3] for v in solution), tuple(sorted(positions.items())))
                selected_solution = min(valid, key=rank)
        if decision == 'APPLIED':
            proposed = []
            for index, pa, pb, support in selected_solution:
                x, y, ca, cb, _, row = items[index]
                proposed.append(((ca, pa, x[1]), (cb, pb, y[1])))
                row.update(left_cut=pa, right_cut=pb, boundary_reads=support,
                           left_spanning_reads=len(spanning.get((ca, pa), set())),
                           right_spanning_reads=len(spanning.get((cb, pb), set())))
            joins.extend(proposed); applied.update(group)
            if equivalent == 'yes':
                decision = 'APPLIED_EQUIVALENT_MICROHOMOLOGY'
        for *_, row in items:
            row['decision'] = decision
            row['operation'] = operation
            row['coordinate_solutions'] = len(solutions)
            row['valid_solutions'] = len(valid)
            row['sequence_equivalent'] = equivalent
    return joins, applied, audit


def find_rearrangements(bam_path, assembly, events, reserved,
                        tolerance=20, min_reads=3, min_fraction=.8, min_mapq=1):
    import pysam
    votes, external = collect_evidence(bam_path, assembly, events, tolerance, min_mapq, 500)
    # Require 100 bp of alignment on BOTH sides, so a 1-3 bp extension through
    # microhomology at a split endpoint is not mistaken for the original join.
    # A CIGAR D/N at the cut is not reference proof for that junction.
    positions = set()
    by_id = {e['event_id']: e for e in events}
    for (x, y), reads in votes.items():
        for obs in reads.values():
            for pa, pb, gap in obs:
                if gap == 0:
                    positions.add((by_id[x[0]]['contig'], pa))
                    positions.add((by_id[y[0]]['contig'], pb))
    spanning = defaultdict(set)
    with pysam.AlignmentFile(str(bam_path), 'rb') as bam:
        for contig, pos in sorted(positions):
            if not 0 < pos < len(assembly[contig]):
                continue
            for aln in bam.fetch(contig, pos-1, pos+1):
                if segment(aln, min_mapq, 500) is None:
                    continue
                if aln.reference_start > max(0, pos-100) or aln.reference_end < min(len(assembly[contig]), pos+100):
                    continue
                if any(lo < pos < hi for lo, hi in aln.get_blocks()):
                    spanning[contig, pos].add(aln.query_name)
    joins, applied, audit = plan_rearrangements(assembly, events, votes, external, spanning,
                                              min_reads, min_fraction, reserved)
    for e in events:
        e['method'] = 'SPLIT_READ_REJOIN'
        related = [r for r in audit if e['event_id'] in (r['left_event'], r['right_event'])]
        e['rejoin_operations'] = ';'.join(sorted({r['operation'] for r in related if r['operation'] != '.'})) or '.'
        e['rejoin_decisions'] = ';'.join(sorted({r['decision'] for r in related})) or 'NO_PAIRED_CLIP_EVIDENCE'
        connections = []
        for r in related:
            side, other = ('left', 'right') if r['left_event'] == e['event_id'] else ('right', 'left')
            connections.append(f"{r[side+'_side']}@{r[side+'_cut']}->{r[other+'_event']}:{r[other+'_contig']}:"
                               f"{r[other+'_cut']}:{r[other+'_side']}|split={r['split_reads']}|"
                               f"boundary_support={r['boundary_reads']}|decision={r['decision']}")
        e['rejoin_connections'] = ';'.join(connections) or '.'
        if e['event_id'] in applied:
            e.update(status='REJOINED', detail='Complete sequence-preserving split-read rearrangement')
        else:
            reasons = sorted({r['decision'] for r in audit if e['event_id'] in (r['left_event'], r['right_event'])})
            e.update(status='MISJOIN_NOT_RESOLVED', detail=';'.join(reasons) or 'NO_PAIRED_CLIP_EVIDENCE')
    return joins


def crosses_cut(patch, joins):
    return any(patch['contig'] == c and (patch['original_start'] < pos < patch['original_end'] or
               patch['original_start'] == patch['original_end'] == pos)
               for edge in joins for c, pos, side in edge)


def write_rearranged(assembly, patches, joins, path, fasta_write, revcomp):
    paths = paths_for(assembly, joins)
    used_names, used_patches = set(), set()
    temp = path.with_suffix('.fa.tmp')
    with temp.open('w') as handle:
        for number, fragments in enumerate(paths, 1):
            name = fragments[0][0]
            if name in used_names:
                name = f'rejoined_{number:04d}'
                while name in assembly or name in used_names:
                    name += '_rejoined'
            used_names.add(name)
            output, offset = [], 0
            for contig, lo, hi, strand in fragments:
                current = sorted((p for p in patches if p['contig'] == contig and lo <= p['original_start'] and p['original_end'] <= hi),
                                 key=lambda p: p['original_start'])
                pieces, cursor, delta = [], lo, 0
                patch_offsets = []
                for p in current:
                    if id(p) in used_patches or p['original_start'] < cursor:
                        raise ValueError('Overlapping/reused replacement')
                    used_patches.add(id(p))
                    pieces.extend([assembly[contig][cursor:p['original_start']], p['sequence']])
                    start = p['original_start']-lo+delta
                    patch_offsets.append((p, start, start+p['inserted_bp']))
                    delta += p['length_delta_bp']; cursor = p['original_end']
                pieces.append(assembly[contig][cursor:hi])
                seq = ''.join(pieces)
                if strand == '-':
                    seq = revcomp(seq)
                for p, start, end in patch_offsets:
                    if strand == '-':
                        start, end = len(seq)-end, len(seq)-start
                    p.update(new_contig=name, new_strand=strand, new_start=offset+start, new_end=offset+end)
                output.append(seq); offset += len(seq)
            fasta_write(handle, name, ''.join(output))
    if len(used_patches) != len(patches):
        temp.unlink(missing_ok=True)
        raise ValueError('Replacement crosses rearrangement cut')
    temp.replace(path)


# Opposing-CLIP assembly and partial gap extension.
def clip_sides(aln, lo, hi, tolerance=20):
    if aln.is_unmapped or aln.is_secondary or aln.is_duplicate or aln.is_qcfail or aln.mapping_quality < 1:
        return []
    cigar = aln.cigartuples or []
    if sum(n for op,n in cigar if op in (0,7,8)) < 500:
        return []
    result=[]
    for side, ops, pos in [('left', reversed(cigar), aln.reference_end),
                           ('right', iter(cigar), aln.reference_start)]:
        clipped=0
        for op,n in ops:
            if op not in (4,5):break
            clipped+=n
        if clipped >= 50 and lo-tolerance <= pos <= hi+tolerance:
            result.append((side,pos))
    return result


def pair_clips(bam, events, assembly, tolerance=20, min_reads=3):
    """Both directions may already be clustered in one RAVEL CLIP site."""
    eligible = sorted((e for e in events if e['status']=='MISJOIN_NOT_RESOLVED'),
                      key=lambda e:(e['contig'],e['start'],e['end']))
    groups=[]
    for e in eligible:
        if (not groups or groups[-1][0]['contig'] != e['contig'] or
                e['end']-groups[-1][0]['start'] > 2*tolerance+1):
            groups.append([])
        groups[-1].append(e)
    plans, audits=[],[]
    for members in groups:
        leader=members[0]; c=leader['contig']
        lo=min(e['start'] for e in members);hi=max(e['end'] for e in members)
        row=dict(event_id=leader['event_id'], member_events=','.join(e['event_id'] for e in members),
                 contig=c, left_cut='.', right_cut='.', left_clip_reads=0, right_clip_reads=0,
                 shared_clip_reads=0, status='NO_OPPOSING_CLIPS', detail='')
        audits.append(row)
        if any(e['detail'] != 'NO_PAIRED_CLIP_EVIDENCE' for e in members):
            row.update(status='DISTANT_PARTNER_UNRESOLVED', detail='Do not reinterpret an unresolved rearrangement as missing sequence')
            continue
        counts={side:defaultdict(set) for side in ('left','right')}
        for aln in bam.fetch(c,max(0,lo-tolerance-1),min(len(assembly[c]),hi+tolerance+1)):
            for side,pos in clip_sides(aln,lo,hi,tolerance):
                counts[side][pos].add(aln.query_name)
        chosen={}
        supports={}
        for side in counts:
            if not counts[side]:continue
            # Most-supported exact endpoint, with a bounded +/-tolerance cluster.
            center=min(counts[side],key=lambda p:(-len(counts[side][p]),p))
            chosen[side]=center
            supports[side]=set().union(*(names for p,names in counts[side].items() if abs(p-center)<=tolerance))
            row[side+'_cut']=center
            row[side+'_clip_reads']=len(supports[side])
        row['shared_clip_reads']=len(supports.get('left',set()) & supports.get('right',set()))
        if len(chosen)!=2 or min(row['left_clip_reads'],row['right_clip_reads'])<min_reads:
            continue
        if abs(chosen['left']-chosen['right'])>tolerance:
            row['status']='CLIP_ENDPOINTS_TOO_FAR';continue
        if not 0<min(chosen.values())<=max(chosen.values())<len(assembly[c]):
            row['status']='TERMINAL_CLIP';continue
        row['status']='PAIRED_FOR_ASSEMBLY'
        plans.append((leader,members,row))
    return plans,audits


def extract_gap_reads(bam, event, row, flank, min_length, contig_length):
    chosen=extract_reads(bam,event,flank,min_length,contig_length)
    lo,hi=event['window_start'],event['window_end']
    # Keep normal flanking reads plus full reads with a clip pointing into the
    # missing region. Hard-clipped bases are recovered from the supplied FASTA.
    for aln in bam.fetch(event['contig'],lo,hi):
        sides=clip_sides(aln,min(row['left_cut'],row['right_cut']),max(row['left_cut'],row['right_cut']))
        if not sides:continue
        cigar=aln.cigartuples or []
        full=sum(n for op,n in cigar if op in (0,1,4,5,7,8))
        if full<=min_length:continue
        hard=any(op==5 for op,n in cigar)
        seq=None if hard else aln.query_sequence
        if seq is not None and len(seq)!=full:raise ValueError('CLIP read SEQ/CIGAR length mismatch')
        item=dict(read_name=aln.query_name,sequence=seq,rank=(full,True,aln.mapping_quality,seq is not None),
                  clipped_length_bp=full,query_start=0,query_end=aln.query_length or 0,
                  full_q_start=0,full_q_end=full,full_read_length=full,reverse=bool(aln.is_reverse),
                  flag=aln.flag,mapq=aln.mapping_quality,alignment_start=aln.reference_start,
                  alignment_end=aln.reference_end,cigar=aln.cigarstring,includes_clip=True)
        previous=chosen.get(aln.query_name)
        if previous is None or not previous.get('includes_clip') or item['rank']>previous['rank']:
            chosen[aln.query_name]=item
    return chosen


def exact_runs(hit, original, oriented):
    q=hit['qs'] if hit['strand']=='+' else hit['qlen']-hit['qe'];t=hit['ts']
    tokens=re.findall(r'(\d+)([=XID])',hit['cigar'])
    if ''.join(n+op for n,op in tokens)!=hit['cigar']:raise ValueError('Missing/invalid --eqx CIGAR')
    runs=[]
    for text,op in tokens:
        n=int(text)
        if op in '=X':
            a,b=original[t:t+n],oriented[q:q+n]
            if len(a)!=n or len(b)!=n:raise ValueError('PAF outside sequence')
            if op=='=':
                if a!=b:raise ValueError('PAF exact anchor mismatch')
                runs.append((t,t+n,q,q+n))
            elif any(x==y for x,y in zip(a,b)):raise ValueError('Invalid PAF mismatch')
        if op in '=XI':q+=n
        if op in '=XD':t+=n
    if t!=hit['te'] or q!=(hit['qe'] if hit['strand']=='+' else hit['qlen']-hit['qs']):
        raise ValueError('PAF endpoints disagree')
    return runs


def choose_patch(event,row,original,contigs,hits,min_anchor,partial_mode='gap',gap_size=100):
    """Resolve unique full bridge, otherwise safe one-sided extension(s)."""
    ws=event['window_start']; lc=row['left_cut']-ws;rc=row['right_cut']-ws
    left_limit=min(lc,rc);right_limit=max(lc,rc)
    full=[]; partial={'left':[], 'right':[]}
    for name,seq in contigs.items():
        hs=[h for h in hits if h['query']==name and h['primary']]
        for strand in ('+','-'):
            selected=[h for h in hs if h['strand']==strand]
            if not selected:continue
            oriented=seq if strand=='+' else revcomp(seq)
            anchors={'left':[], 'right':[]}
            runs=[]
            for h in selected:
                if h['qlen']!=len(seq) or h['tlen']!=len(original):raise ValueError('PAF sequence length mismatch')
                runs.extend(exact_runs(h,original,oriented))
            for ts,te,qs,qe in runs:
                for side,lo,hi in [('left',ts,min(te,left_limit)),('right',max(ts,right_limit),te)]:
                    if hi-lo<min_anchor:continue
                    anchor=original[lo:hi]
                    # A repeated anchor inside the window does not uniquely
                    # identify a side, especially for collapse/CenSat candidates.
                    if original.find(anchor)!=lo or original.find(anchor,lo+1)!=-1:continue
                    anchors[side].append((lo,hi,qs+lo-ts,qs+hi-ts))
            for left in anchors['left']:
                for right in anchors['right']:
                    if left[3]>right[2]:continue
                    start,end=left[1],right[0]
                    replacement=oriented[left[3]:right[2]]
                    if len(replacement)-(end-start)<50:continue
                    # Normalize anchor span out of comparison, so equivalent
                    # reconstructions using different exact anchors agree.
                    rebuilt=original[:start]+replacement+original[end:]
                    full.append((rebuilt,name,start,end,replacement,left[1]-left[0],right[1]-right[0]))
            if anchors['left'] and anchors['right']:
                continue  # Never turn an inconsistent two-sided alignment into a partial repair.
            # Partial extensions must be anchored exactly to their own CLIP
            # endpoint. Exclude candidates that also align beyond the junction.
            if any(h['mapq']<20 for h in selected):continue
            for side,cut in [('left',lc),('right',rc)]:
                for ts,te,qs,qe in runs:
                    lo,hi=(ts,cut) if side=='left' else (cut,te)
                    if not ts<=cut<=te or hi-lo<min_anchor:continue
                    anchor=original[lo:hi]
                    if original.find(anchor)!=lo or original.find(anchor,lo+1)!=-1:continue
                    qp=qs+cut-ts
                    extension=oriented[qp:] if side=='left' else oriented[:qp]
                    if len(extension)<50 or 'N' in extension:continue
                    if side=='left' and any(h['te']>cut+20 for h in selected):continue
                    if side=='right' and any(h['ts']<cut-20 for h in selected):continue
                    partial[side].append((extension,name,hi-lo))
    if full:
        seqs={item[0] for item in full}
        if len(seqs)>1:return None,'AMBIGUOUS_FULL_BRIDGE'
        _,name,start,end,replacement,la,ra=max(full,key=lambda x:(x[5]+x[6],x[1]))
        event['selected_length_bp']=len(contigs[name])
        row.update(left_extension_bp='.',right_extension_bp='.',unknown_gap_bp=0)
        return _patch(event,ws+start,ws+end,replacement,la,ra,name,'CLIP_GAP_ASSEMBLY','.'),'REPLACED'
    chosen={}
    for side,items in partial.items():
        if not items:continue
        best=max(items,key=lambda x:(len(x[0]),x[2],x[1]))
        if any(not (best[0].startswith(x[0]) if side=='left' else best[0].endswith(x[0])) for x in items):
            continue
        chosen[side]=best
    if not chosen:return None,'NO_VALID_GAP_ANCHORS'
    if chosen.get('left',('',None))[1]==chosen.get('right',('',None))[1]:
        return None,'AMBIGUOUS_EXTENSION'
    left=chosen.get('left',('',None,0));right=chosen.get('right',('',None,0))
    row.update(left_extension_bp=len(left[0]),right_extension_bp=len(right[0]),unknown_gap_bp=gap_size)
    if partial_mode=='candidate':return None,'PARTIAL_EXTENSION_CANDIDATE'
    start,end=left_limit,right_limit
    # Staggered endpoints may overlap by a few bases. Keep the exact sequence
    # anchored on each side of the unknown gap instead of trimming it blindly.
    left_piece=original[start:lc]+left[0] if 'left' in chosen else original[start:rc]
    right_piece=right[0]+original[rc:end] if 'right' in chosen else original[lc:end]
    replacement=left_piece+'N'*gap_size+right_piece
    names=','.join(x[1] for x in chosen.values())
    event['selected_length_bp']=sum(len(contigs[x[1]]) for x in chosen.values())
    return _patch(event,ws+start,ws+end,replacement,left[2],right[2],names,
                  'CLIP_GAP_EXTENSION','UNKNOWN_LENGTH_GAP;PARTIAL_REPAIR'),'PARTIALLY_EXTENDED'


def _patch(event,start,end,sequence,la,ra,name,method,warnings):
    event['selected_contig']=name
    return dict(event_id=event['event_id'],contig=event['contig'],method=method,original_start=start,
                original_end=end,sequence=sequence,inserted_bp=len(sequence),removed_bp=end-start,
                length_delta_bp=len(sequence)-(end-start),left_anchor_bp=la,right_anchor_bp=ra,
                mapq='.',warnings=warnings)


def run_gap_repairs(args,assembly,events,patches,joins,hifiasm,minimap2):
    import pysam
    def record_outcomes(audits):
        by_id={e['event_id']:e for e in events}
        for row in audits:
            for member in row['member_events'].split(','):
                event=by_id[member]
                event.update(clip_gap_status=row['status'],clip_gap_detail=row['detail'],
                             clip_gap_group=row['member_events'])
                for key in ('left_cut','right_cut','left_clip_reads','right_clip_reads',
                            'shared_clip_reads','left_extension_bp','right_extension_bp','unknown_gap_bp'):
                    if key in row:event[key]=row[key]
                if member!=row['event_id']:event['handled_by']=row['event_id']
    with pysam.AlignmentFile(str(args.bam),'rb') as bam:
        plans,audits=pair_clips(bam,events,assembly,args.misjoin_clip_tolerance,args.misjoin_min_reads)
        prepared=[]
        for event,members,row in plans:
            event['method']='CLIP_GAP_ASSEMBLY'
            interval=dict(contig=event['contig'],original_start=min(row['left_cut'],row['right_cut']),
                          original_end=max(row['left_cut'],row['right_cut']))
            near_join=any(event['contig']==c and interval['original_start']-20<=p<=interval['original_end']+20
                          for edge in joins for c,p,side in edge)
            if any(patches_overlap(interval,p) for p in patches) or near_join:
                row['status']='SKIP_OVERLAPPING_PATCH';continue
            chosen=extract_gap_reads(bam,event,row,args.flank,args.min_read_length,len(assembly[event['contig']]))
            prepared.append((event,members,row,chosen))
    recover_sequences([(e,reads) for e,_,_,reads in prepared],args.reads)
    record_outcomes(audits)
    write_results(args.outdir/'replacements.tsv',events,patches)
    failures=0
    for event,members,row,chosen in prepared:
        directory=args.outdir/event['event_id'];directory.mkdir()
        event.update(event_directory=str(directory),retained_reads=len(chosen),
                     retained_read_bases=sum(x['clipped_length_bp'] for x in chosen.values()))
        row['retained_reads']=len(chosen)
        original=assembly[event['contig']][event['window_start']:event['window_end']]
        with (directory/'original_window.fa').open('w') as f:fasta_write(f,event['contig'],original)
        with (directory/'reads.fa').open('w') as f:
            for name,item in sorted(chosen.items()):fasta_write(f,name,item['sequence'])
        write_table(directory/'reads.tsv',chosen.values(),READ_FIELDS+['includes_clip'])
        try:
            if args.extract_only:row['status']='EXTRACTED'
            elif not chosen:row['status']='NO_READS_GT_THRESHOLD'
            else:
                command=[hifiasm,'--primary','-l0','-f0','-t',str(args.threads),'-o',str(directory/'hifiasm'),str(directory/'reads.fa')]
                (directory/'commands.sh').write_text('#!/bin/bash\nset -euo pipefail\n'+shlex.join(command)+'\n')
                print(f"Assembling paired CLIPs {event['event_id']}: left={row['left_clip_reads']}, right={row['right_clip_reads']}; full clipped reads retained",flush=True)
                with (directory/'hifiasm.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
                gfas=[p for p in (directory/'hifiasm.p_ctg.gfa',directory/'hifiasm.bp.p_ctg.gfa') if p.is_file()]
                if len(gfas)!=1:raise ValueError('Expected one primary-contig GFA')
                gfa_to_fasta(gfas[0],directory/'local_assembly.fa')
                contigs=read_fasta(directory/'local_assembly.fa') if (directory/'local_assembly.fa').stat().st_size else {}
                event['primary_contigs']=len(contigs)
                if not contigs:row['status']='NO_PRIMARY_CONTIG'
                else:
                    command=[minimap2,'-x','asm20','-c','--eqx','--secondary=yes','-t',str(args.threads),str(directory/'original_window.fa'),str(directory/'local_assembly.fa')]
                    with (directory/'commands.sh').open('a') as f:f.write(shlex.join(command)+'\n')
                    with (directory/'new_to_original.paf').open('w') as paf,(directory/'minimap2.log').open('w') as log:
                        subprocess.run(command,stdout=paf,stderr=log,check=True)
                    hits=[parse_hit(l) for l in (directory/'new_to_original.paf').read_text().splitlines() if l]
                    patch,status=choose_patch(event,row,original,contigs,hits,args.min_anchor_bp,args.clip_gap_partial_mode)
                    row['status']=status
                    if patch is not None:
                        if any(patches_overlap(patch,p) for p in patches):row['status']='SKIP_OVERLAPPING_PATCH'
                        elif crosses_cut(patch,joins):row['status']='SKIP_REARRANGEMENT_CUT'
                        else:
                            patches.append(patch)
                            event['method']=patch['method']
                            with (directory/'replacement.fa').open('w') as f:fasta_write(f,event['event_id'],patch['sequence'])
                            row['detail']=patch['warnings']
                            row['net_added_bp']=patch['length_delta_bp']
        except (OSError,ValueError,subprocess.CalledProcessError) as error:
            failures+=1;row.update(status='FAILED',detail=str(error))
        event.update(status=row['status'],detail=row['detail'])
        for other in members[1:]:
            other.update(status='GROUPED_CLIP_GAP',method='CLIP_GAP_ASSEMBLY',detail='See '+event['event_id'])
        chosen.clear()
        print(f"{event['event_id']}: {event['status']} (paired CLIPs)",flush=True)
        record_outcomes(audits)
        write_results(args.outdir/'replacements.tsv',events,patches)
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assembly', type=Path, default=Path('data/simulated_assembly.fa.gz'))
    parser.add_argument('--bam', type=Path, default=Path('data/simulated_assembly.hifi.15x.sort.bam'))
    parser.add_argument('--reads', type=Path, default=Path('data/chr17.30Mb.hifi.15x.fasta.gz'))
    parser.add_argument('--bed', type=Path, default=Path('ravel_output/ravel_output.misassembly.bed'))
    parser.add_argument('--chains', type=Path, default=Path('ravel_output/ravel_output.site_chains.txt'))
    parser.add_argument('--outdir', type=Path, default=Path('03_local_reassembly/results'))
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--flank', type=int, default=20000)
    parser.add_argument('--min-read-length', type=int, default=5000, help='Strictly greater than this after clipping')
    parser.add_argument('--min-anchor-bp', type=int, default=500)
    parser.add_argument('--limit', type=int, help='Process only the first N eligible events in BED order')
    parser.add_argument('--hifiasm', default='hifiasm')
    parser.add_argument('--minimap2', default='minimap2')
    parser.add_argument('--misjoin-only', action='store_true', help='Only inspect/rejoin standalone CLIPs; no hifiasm or raw reads required')
    parser.add_argument('--misjoin-min-reads', type=int, default=3, help='Minimum unique reads at exact split boundaries')
    parser.add_argument('--misjoin-min-fraction', type=float, default=.8, help='Minimum dominant-partner, exact-boundary and split-vs-spanning fractions')
    parser.add_argument('--misjoin-clip-tolerance', type=int, default=20, help='Maximum distance from a predicted CLIP to a split endpoint')
    parser.add_argument('--clip-gap-partial-mode', choices=('gap','candidate'), default='gap',
                        help='gap: apply partial extensions separated by 100 Ns (unknown gap length); candidate: audit only')
    parser.add_argument('--check-inputs', action='store_true', help='Validate inputs and executables without writing results')
    parser.add_argument('--extract-only', action='store_true', help='Extract reads without hifiasm or replacement')
    args = parser.parse_args()
    if min(args.threads, args.min_anchor_bp) < 1 or min(args.flank, args.min_read_length) < 0 or (args.limit is not None and args.limit < 1):
        parser.error('Invalid numeric parameter')
    if args.misjoin_min_reads < 1 or args.misjoin_clip_tolerance < 0 or not .5 < args.misjoin_min_fraction <= 1:
        parser.error('Invalid misjoin support/tolerance parameter (fraction must be >0.5 and <=1)')
    import pysam
    for path in (args.assembly, args.bed):
        if not path.is_file():
            raise ValueError('Missing input: ' + str(path))
    assembly = read_fasta(args.assembly)  # Ordinary gzip supported; demo is only 30 Mb.
    events = load_events(args.bed, assembly, args.chains)
    for event in events:
        if event['source_type'] == 'CLIP':
            event.update(status='PENDING', detail='', method='SPLIT_READ_REJOIN')
        elif args.misjoin_only and event['status'] == 'PENDING':
            event['status'] = 'SKIP_MISJOIN_ONLY'
    selected = 0
    for event in events:
        if event['status'] == 'PENDING':
            if args.limit is not None and selected >= args.limit:
                event['status'] = 'SKIP_LIMIT'
            else:
                selected += 1
    inversion_count = sum(e['status'] == 'PENDING' and e['source_type'] == 'INVERSION' for e in events)
    clip_events = [e for e in events if e['status'] == 'PENDING' and e['source_type'] == 'CLIP']
    assembly_events = [e for e in events if e['status'] == 'PENDING' and e['source_type'] not in ('INVERSION', 'CLIP')]
    hifiasm, minimap2 = None, None
    if assembly_events or (clip_events and not args.misjoin_only):
        for path in (args.bam, args.reads):
            if not path.is_file():
                raise ValueError('Missing input: ' + str(path))
        if not args.extract_only:
            hifiasm, minimap2 = shutil.which(args.hifiasm), shutil.which(args.minimap2)
            if not hifiasm or not minimap2:
                raise ValueError('hifiasm and minimap2 must be in PATH, or set --hifiasm/--minimap2')
    if assembly_events or clip_events:
        if not args.bam.is_file():
            raise ValueError('Missing input: ' + str(args.bam))
        with pysam.AlignmentFile(str(args.bam), 'rb') as bam:
            if not bam.has_index():
                raise ValueError('Indexed BAM required')
            for contig, sequence in assembly.items():
                if contig not in bam.references or bam.get_reference_length(contig) != len(sequence):
                    raise ValueError('BAM/assembly contig dictionary mismatch: ' + contig)
    print(f'Input events: {len(events)}; eligible for this run: {selected}; '
          f'direct inversions: {inversion_count}; CLIP rejoining candidates: {len(clip_events)}; '
          f'local assemblies: {len(assembly_events)}', flush=True)
    if args.check_inputs:
        print('Input checks passed; no repairs run.')
        return
    if args.outdir.exists() and any(args.outdir.iterdir()):
        raise ValueError('Output directory is not empty; use --outdir with a new directory')
    args.outdir.mkdir(parents=True, exist_ok=True)
    patches = plan_direct_inversions(events, assembly, args.extract_only)
    joins = []
    if clip_events and not args.extract_only:
        print('Checking split-read connections across all predicted CLIP ends...', flush=True)
        joins = find_rearrangements(args.bam, assembly, clip_events, patches,
                                    args.misjoin_clip_tolerance, args.misjoin_min_reads, args.misjoin_min_fraction)
        print(f'Rejoining: {len(joins)} supported connections; '
              f'{sum(e["status"] == "REJOINED" for e in clip_events)} repaired cut sites', flush=True)
    else:
        for event in clip_events:
            event.update(status='MISJOIN_NOT_RESOLVED',detail='NO_PAIRED_CLIP_EVIDENCE')
    failures = 0
    if clip_events and not args.misjoin_only:
        failures += run_gap_repairs(args,assembly,events,patches,joins,hifiasm,minimap2)
    plans = []
    if assembly_events:
        with pysam.AlignmentFile(str(args.bam), 'rb') as bam:
            for event in assembly_events:
                event['method'] = 'LOCAL_REASSEMBLY'
                interval = dict(contig=event['contig'], original_start=event['start'], original_end=event['end'])
                if any(patches_overlap(interval, patch) for patch in patches):
                    event.update(status='SKIP_OVERLAPPING_PATCH', detail='Overlaps an earlier accepted repair')
                    continue
                if crosses_cut(interval, joins):
                    event.update(status='SKIP_REARRANGEMENT_CUT', detail='Event crosses an accepted rejoining cut')
                    continue
                chosen = extract_reads(bam, event, args.flank, args.min_read_length, len(assembly[event['contig']]))
                plans.append((event, chosen))
                print(f"Extracted {event['event_id']}: {len(chosen)} unique reads >{args.min_read_length} bp", flush=True)
    recover_sequences(plans, args.reads)
    for event, chosen in plans:
        directory = args.outdir/event['event_id']
        directory.mkdir()
        event.update(event_directory=str(directory), retained_reads=len(chosen),
                     retained_read_bases=sum(i['clipped_length_bp'] for i in chosen.values()))
        original = assembly[event['contig']][event['window_start']:event['window_end']]
        with (directory/'original_window.fa').open('w') as handle:
            fasta_write(handle, event['contig'], original)
        reads = directory/'reads.fa'
        with reads.open('w') as handle:
            for name, item in sorted(chosen.items()):
                fasta_write(handle, name, item['sequence'])
        write_table(directory/'reads.tsv', chosen.values(), READ_FIELDS)
        chosen.clear()
        try:
            if not event['retained_reads']:
                event['status'] = 'NO_READS_GT_THRESHOLD'
            elif args.extract_only:
                event['status'] = 'EXTRACTED'
            else:
                command = [hifiasm, '--primary', '-l0', '-f0', '-t', str(args.threads),
                           '-o', str(directory/'hifiasm'), str(reads)]
                (directory/'commands.sh').write_text('#!/bin/bash\nset -euo pipefail\n' + shlex.join(command) + '\n')
                print(f"Assembling {event['event_id']} ({event['source_type']})", flush=True)
                with (directory/'hifiasm.log').open('w') as log:
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
                gfas = [p for p in (directory/'hifiasm.p_ctg.gfa', directory/'hifiasm.bp.p_ctg.gfa') if p.is_file()]
                if len(gfas) != 1:
                    raise ValueError('Expected one primary-contig GFA; see hifiasm.log')
                gfa_to_fasta(gfas[0], directory/'local_assembly.fa')
                # An empty GFA is a normal no-contig result, not a successful repair.
                contigs = read_fasta(directory/'local_assembly.fa') if (directory/'local_assembly.fa').stat().st_size else {}
                event['primary_contigs'] = len(contigs)
                status, selected_contig = select_contig(contigs, event)
                event['status'] = status
                if selected_contig:
                    name, query = selected_contig
                    event.update(selected_contig=name, selected_length_bp=len(query))
                    with (directory/'selected_contig.fa').open('w') as handle:
                        fasta_write(handle, name, query)
                    try:
                        patch = plan_patch(event, directory, original, query, minimap2,
                                           args.threads, args.min_anchor_bp)
                    except ValueError as error:
                        event.update(status='NO_VALID_ANCHORS', detail=str(error))
                    else:
                        if patch is None:
                            event['status'] = 'NO_SEQUENCE_CHANGE'
                        elif any(patches_overlap(patch, old) for old in patches):
                            event['status'] = 'SKIP_OVERLAPPING_PATCH'
                        elif crosses_cut(patch, joins):
                            event.update(status='SKIP_REARRANGEMENT_CUT', detail='Anchored replacement crosses an accepted rejoining cut')
                        else:
                            patches.append(patch)
                            event.update(status='REPLACED', detail=patch['warnings'])
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            failures += 1
            event.update(status='FAILED', detail=str(error))
            print(f"ERROR {event['event_id']}: {error}", file=sys.stderr)
        write_results(args.outdir/'replacements.tsv', events, patches)
        print(f"{event['event_id']}: {event['status']}", flush=True)
    write_results(args.outdir/'replacements.tsv', events, patches)
    if not args.extract_only:
        # With per-event failures, name the output explicitly as partial.
        output = args.outdir/('partial_assembly.fa' if failures else 'corrected_assembly.fa')
        if joins:
            write_rearranged(assembly, patches, joins, output, fasta_write, revcomp)
        else:
            write_corrected_assembly(assembly, patches, output)
        pysam.faidx(str(output))
        write_results(args.outdir/'replacements.tsv', events, patches, final_written=True)
        print(f'Applied replacements: {len(patches)}; rejoined connections: {len(joins)}; output: {output}')
        if not failures:
            removed, freed = cleanup_replaced_events(events)
            print(f'Cleaned successful replacements: {removed} intermediate files ({freed/1024**2:.2f} MiB)')
    print('Statuses: ' + ', '.join(f'{k}={v}' for k, v in sorted(Counter(e['status'] for e in events).items())))
    print('Results: ' + str(args.outdir/'replacements.tsv'))
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, ImportError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(1)
