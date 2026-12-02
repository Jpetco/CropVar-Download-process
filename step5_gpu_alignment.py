#!/usr/bin/env python3
"""CropVAR stage 05: production Parabricks 4.6.0-2 alignment."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

FIELDS = 'species sample reference_accession bam index status error'.split()
REF_SUFFIXES = ('amb', 'ann', 'bwt', 'pac', 'sa', 'fai')


def read(path, fields):
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(fields.split()) <= set(reader.fieldnames or []):
            raise ValueError(f'Invalid columns: {path}')
        return list(reader)


def key(r):
    k = r['species'], r['sample']
    if any(not re.fullmatch(r'[A-Za-z0-9_.-]+', x) or x in ('.', '..') for x in k):
        raise ValueError(f'Invalid sample key: {k}')
    return k


def unique(rows):
    out = {}
    for r in rows:
        k = key(r)
        if k in out:
            raise ValueError(f'Duplicate sample: {k}')
        out[k] = r
    return out


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def reference(ref, accession):
    d = ref.parent
    if (d / 'accession.txt').read_text().strip() != accession:
        raise ValueError('Reference accession mismatch')
    marker = json.loads((d / 'REFERENCE_COMPLETE').read_text())
    if marker['accession'] != accession:
        raise ValueError('Reference marker accession mismatch')
    for p in [ref, d / 'reference.dict'] + [Path(str(ref) + '.' + s) for s in REF_SUFFIXES]:
        if not p.is_file() or not p.stat().st_size:
            raise ValueError(f'Missing reference artifact: {p}')
        if digest(p) != marker['sha256'][p.name]:
            raise ValueError(f'Reference checksum mismatch: {p}')
    return marker['sha256']['reference.fa']


def pairs_for(ready, selected, rows):
    pairs = defaultdict(dict)
    total = 0
    for r in rows:
        run, mate = r['run'], r['mate']
        p = Path(r['path']).resolve()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', run) or mate not in ('1', '2'):
            raise ValueError('Invalid run or mate')
        if r['status'] not in ('VERIFIED', 'EXISTING') or p.name != f'{run}_{mate}.fastq.gz' or p.name != r['filename']:
            raise ValueError(f'Unverified FASTQ: {p}')
        if mate in pairs[run] or p.stat().st_size != int(r['bytes']) or Path(str(p) + '.ok').read_text().strip() != r['md5'].lower():
            raise ValueError(f'Invalid or duplicate FASTQ: {p}')
        pairs[run][mate] = p
        total += int(r['bytes'])
    if not pairs or any(set(m) != {'1', '2'} for m in pairs.values()):
        raise ValueError('Incomplete paired-end runs')
    if set(pairs) != set(ready['runs'].split(';')) or set(pairs) != set(selected['runs'].split(';')) or len(rows) != int(ready['files']) or total != int(ready['fastq_bytes']) or total != int(selected['fastq_bytes']):
        raise ValueError('FASTQ inventory mismatch')
    return sorted(pairs.items())


def command(prefix, ref, pairs, sample, work, gpus):
    cmd = prefix + ['fq2bam', '--ref', str(ref)]
    for run, mates in pairs:
        rg = rf'@RG\tID:{run}\tLB:{sample}\tPL:ILLUMINA\tSM:{sample}\tPU:{run}'
        cmd += ['--in-fq', str(mates['1']), str(mates['2']), rg]
    return cmd + ['--out-bam', str(work / 'sample.bam'), '--out-duplicate-metrics', str(work / 'duplicates.txt'), '--num-gpus', str(gpus), '--low-memory', '--tmp-dir', str(work / 'tmp')]


def run(cmd, **kwargs):
    return subprocess.run(cmd, check=True, text=True, **kwargs)


def validate(bam, ref, pairs, sample, samtools):
    idx = Path(str(bam) + '.bai')
    if not idx.is_file() or not idx.stat().st_size:
        raise ValueError('Missing BAM index')
    run([samtools, 'quickcheck', '-v', str(bam)])
    header = run([samtools, 'view', '-H', str(bam)], capture_output=True).stdout
    sq, rg = [], {}
    sorted_bam = False
    for line in header.splitlines():
        parts = line.split('\t')
        tags = dict(x.split(':', 1) for x in parts[1:] if ':' in x)
        if parts[0] == '@HD':
            sorted_bam = tags.get('SO') == 'coordinate'
        elif parts[0] == '@SQ':
            sq.append((tags['SN'], int(tags['LN'])))
        elif parts[0] == '@RG':
            if tags['ID'] in rg:
                raise ValueError('Duplicate BAM read group')
            rg[tags['ID']] = tags
    expected = [(x.split('\t')[0], int(x.split('\t')[1])) for x in Path(str(ref) + '.fai').read_text().splitlines()]
    if not sorted_bam or sq != expected:
        raise ValueError('BAM sort order or reference dictionary mismatch')
    if set(rg) != {r for r, _ in pairs} or any(any(tags.get(k) != v for k, v in dict(SM=sample, LB=sample, PL='ILLUMINA', PU=r).items()) for r, tags in rg.items()):
        raise ValueError('BAM read-group mismatch')
    # Explicit indexed region query (idxstats alone can fall back to scanning).
    run([samtools, 'view', '-c', str(bam), expected[0][0]], capture_output=True)


def align(a, k, selected, ready, rows, ref_cache):
    sp, sample = k
    ref = (a.references / sp / 'reference.fa').resolve()
    out = a.results / sp / sample
    out.mkdir(parents=True, exist_ok=True)
    bam = out / (sample + '.bam')
    idx = Path(str(bam) + '.bai')
    marker = out / 'BAM_COMPLETE'
    if Path(ready['reference']).resolve() != ref:
        raise ValueError('Ready reference path mismatch')
    cache_key = (ref, selected['reference'])
    if cache_key not in ref_cache:
        ref_cache[cache_key] = reference(*cache_key)
    pairs = pairs_for(ready, selected, rows)
    provenance = dict(reference=selected['reference'], reference_sha256=ref_cache[cache_key], fastqs=sorted((r['run'], r['mate'], r['md5'].lower(), int(r['bytes'])) for r in rows), parabricks='4.6.0-2', gpus=a.gpus)
    # JSON normalization converts tuples to lists for stable comparison.
    provenance = json.loads(json.dumps(provenance))
    if marker.exists():
        old = json.loads(marker.read_text())
        if old.get('provenance') != provenance:
            raise ValueError('Existing BAM provenance differs; manual review required')
        validate(bam, ref, pairs, sample, a.samtools)
        if old['bam_sha256'] != digest(bam) or old['index_sha256'] != digest(idx):
            raise ValueError('Existing BAM/index checksum mismatch')
        return 'EXISTING'
    if bam.exists() or idx.exists():
        raise ValueError('Unmarked BAM/index exists; manual review required')
    with tempfile.TemporaryDirectory(prefix='.alignment-', dir=out) as tmp:
        work = Path(tmp)
        (work / 'tmp').mkdir()
        prefix = [a.pbrun]
        if a.image:
            roots = {ref.parent, work, *(p.parent for _, m in pairs for p in m.values())}
            prefix = [a.apptainer, 'exec', '--nv']
            for root in sorted(roots):
                prefix += ['--bind', f'{root}:{root}']
            prefix += [str(a.image.resolve()), 'pbrun']
        cmd = command(prefix, ref, pairs, sample, work, a.gpus)
        with (out / 'alignment.log').open('w') as log:
            log.write(json.dumps(cmd) + '\n'); log.flush()
            run(cmd, stdout=log, stderr=subprocess.STDOUT)
        staged = work / 'sample.bam'
        run([a.samtools, 'quickcheck', '-v', str(staged)])
        run([a.samtools, 'index', '-@', str(a.threads), str(staged)])
        validate(staged, ref, pairs, sample, a.samtools)
        for name, args in [('flagstat.txt', ['flagstat', '-@', str(a.threads)]), ('coverage.tsv', ['coverage'])]:
            with (work / name).open('w') as f:
                run([a.samtools] + args + [str(staged)], stdout=f)
        if not (work / 'duplicates.txt').is_file():
            raise ValueError('Missing duplicate metrics')
        staged_idx = Path(str(staged) + '.bai')
        record = dict(provenance=provenance, bam_sha256=digest(staged), index_sha256=digest(staged_idx))
        for name in ('duplicates.txt', 'flagstat.txt', 'coverage.tsv'):
            (work / name).replace(out / name)
        staged.replace(bam)
        staged_idx.replace(idx)
        (work / 'BAM_COMPLETE').write_text(json.dumps(record) + '\n')
        (work / 'BAM_COMPLETE').replace(marker)
    return 'COMPLETE'


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--selected-samples', type=Path, default=Path('metadata/selection/selected_samples.tsv'))
    p.add_argument('--downloads', type=Path, default=Path('metadata/downloads'))
    p.add_argument('--references', type=Path, default=Path('references'))
    p.add_argument('--results', type=Path, default=Path('results'))
    p.add_argument('--out-dir', type=Path, default=Path('metadata/alignment'))
    p.add_argument('--gpus', type=int, default=1)
    p.add_argument('--threads', type=int, default=4, help='SAMtools threads; fq2bam retains original automatic CPU settings')
    p.add_argument('--pbrun', default='pbrun')
    p.add_argument('--samtools', default='samtools')
    p.add_argument('--apptainer', default='apptainer')
    p.add_argument('--image', type=Path, help='Local Parabricks 4.6.0-2 SIF; omit for native pbrun')
    a = p.parse_args(argv)
    if min(a.gpus, a.threads) < 1:
        p.error('GPU and thread counts must be positive')
    a.results = a.results.resolve()
    selected = unique(read(a.selected_samples, 'species sample reference runs fastq_bytes'))
    ready = unique(read(a.downloads / 'ready_samples.tsv', 'species sample reference runs files fastq_bytes'))
    groups = defaultdict(list)
    for r in read(a.downloads / 'download_status.tsv', 'species sample run mate path filename bytes md5 status'):
        groups[key(r)].append(r)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    report = a.out_dir / 'alignment_status.tsv'
    cache, failed = {}, False
    with report.open('w', newline='') as f:
        writer = csv.DictWriter(f, FIELDS, delimiter='\t'); writer.writeheader(); f.flush()
        for k in sorted(set(selected) | set(ready)):
            sp, sample = k
            bam = a.results / sp / sample / (sample + '.bam')
            row = dict(species=sp, sample=sample, reference_accession=selected.get(k, {}).get('reference', ''), bam=str(bam), index=str(bam)+'.bai', error='')
            try:
                if k not in selected or k not in ready:
                    raise ValueError('Sample missing from selection or readiness table')
                row['status'] = align(a, k, selected[k], ready[k], groups[k], cache)
            except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as e:
                row.update(status='FAILED', error=str(e)); failed = True
            writer.writerow(row); f.flush()
            print(sp, sample, row['status'], row['error'], flush=True)
    return int(failed or not selected)


if __name__ == '__main__':
    raise SystemExit(main())
