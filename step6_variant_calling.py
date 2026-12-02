#!/usr/bin/env python3
"""CropVAR 06: individual Parabricks 4.6.0-2 GVCF calling."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

FIELDS = 'species sample reference_accession bam gvcf index status error'.split()


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read(path, fields):
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(fields.split()) <= set(reader.fieldnames or []):
            raise ValueError(f'Invalid columns: {path}')
        rows = {}
        for r in reader:
            k = r['species'], r['sample']
            if any(not re.fullmatch(r'[A-Za-z0-9_.-]+', x) or x in ('.', '..') for x in k) or k in rows:
                raise ValueError(f'Invalid or duplicate sample: {k}')
            rows[k] = r
        return rows


def run(cmd, **kwargs):
    return subprocess.run(cmd, check=True, text=True, **kwargs)


def capture(cmd):
    return run(cmd, capture_output=True).stdout


def require(p):
    if not p.is_file() or not p.stat().st_size:
        raise ValueError(f'Missing or empty artifact: {p}')


def reference(ref, accession):
    d = ref.parent
    marker = json.loads((d / 'REFERENCE_COMPLETE').read_text())
    if marker['accession'] != accession or (d / 'accession.txt').read_text().strip() != accession:
        raise ValueError('Reference accession mismatch')
    for p in (ref, d / 'reference.dict', Path(str(ref) + '.fai')):
        require(p)
        if digest(p) != marker['sha256'][p.name]:
            raise ValueError(f'Reference checksum mismatch: {p}')
    contigs = [(x.split('\t')[0], int(x.split('\t')[1])) for x in Path(str(ref)+'.fai').read_text().splitlines()]
    if not contigs or dictionary((d/'reference.dict').read_text()) != contigs:
        raise ValueError('Reference dictionary mismatch')
    return marker['sha256']['reference.fa'], contigs


def tags(line):
    return dict(x.split(':', 1) for x in line.split('\t')[1:] if ':' in x)


def dictionary(header):
    return [(tags(x)['SN'], int(tags(x)['LN'])) for x in header.splitlines() if x.startswith('@SQ\t')]


def validate_bam(a, bam, idx, sample, selected, ref_hash, contigs):
    require(bam); require(idx)
    if idx != Path(str(bam)+'.bai'):
        raise ValueError('Expected Script 05 BAM index naming')
    marker = json.loads((bam.parent/'BAM_COMPLETE').read_text())
    prov = marker['provenance']
    if prov['reference'] != selected['reference'] or prov['reference_sha256'] != ref_hash:
        raise ValueError('BAM reference provenance mismatch')
    bh, ih = digest(bam), digest(idx)
    if bh != marker['bam_sha256'] or ih != marker['index_sha256']:
        raise ValueError('BAM/index checksum mismatch')
    run([a.samtools, 'quickcheck', '-v', str(bam)])
    header = capture([a.samtools, 'view', '-H', str(bam)])
    if dictionary(header) != contigs or not any(tags(x).get('SO') == 'coordinate' for x in header.splitlines() if x.startswith('@HD\t')):
        raise ValueError('BAM dictionary or sort order mismatch')
    rg = [tags(x) for x in header.splitlines() if x.startswith('@RG\t')]
    if not rg or any(x.get('SM') != sample for x in rg) or sorted(x['ID'] for x in rg) != sorted(selected['runs'].split(';')):
        raise ValueError('BAM sample or read-group mismatch')
    run([a.samtools, 'view', '-c', str(bam), contigs[0][0]], capture_output=True)
    return bh, ih


def command(prefix, ref, bam, work, gpus):
    return prefix + ['haplotypecaller', '--ref', str(ref), '--in-bam', str(bam), '--out-variants', str(work/'sample.g.vcf.gz'), '--gvcf', '--num-gpus', str(gpus), '--htvc-low-memory', '--tmp-dir', str(work/'tmp')]


def validate_gvcf(a, gvcf, ref, sample, contigs, log):
    require(gvcf); require(Path(str(gvcf)+'.tbi'))
    if capture([a.bcftools, 'query', '-l', str(gvcf)]).splitlines() != [sample]:
        raise ValueError('GVCF sample mismatch')
    if int(capture([a.bcftools, 'index', '-n', str(gvcf)]).strip()) <= 0:
        raise ValueError('Empty GVCF index')
    # Read every compressed record, including gzip CRC; do not modify calls.
    observed, confidence, records = [], False, 0
    with gzip.open(gvcf, 'rt') as f:
        for line in f:
            if line.startswith('##contig=<'):
                name = re.search(r'(?:<|,)ID=([^,>]+)', line)
                length = re.search(r'(?:<|,)length=(\d+)', line)
                if not name or not length:
                    raise ValueError('Invalid GVCF contig header')
                observed.append((name[1], int(length[1])))
            elif not line.startswith('#'):
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 10:
                    raise ValueError('Invalid single-sample GVCF record')
                records += 1
                confidence |= '<NON_REF>' in fields[4].split(',')
    if observed != contigs or not records or not confidence:
        raise ValueError('GVCF dictionary mismatch or missing reference confidence')
    run([a.bcftools, 'view', '-Ou', '-o', '/dev/null', str(gvcf)])
    # Exercise actual indexed retrieval, not just the index record count.
    run([a.bcftools, 'view', '-r', contigs[0][0], '-Ou', '-o', '/dev/null', str(gvcf)])
    java = '-Xmx12g' + (f' -XX:ActiveProcessorCount={a.threads}' if a.threads else '')
    with log.open('w') as f:
        run([a.gatk, '--java-options', java, 'ValidateVariants', '-R', str(ref), '-V', str(gvcf), '-gvcf'], stdout=f, stderr=subprocess.STDOUT)


def call(a, row, selected, cache):
    sp, sample = row['species'], row['sample']
    accession = row['reference_accession']
    if selected['reference'] != accession:
        raise ValueError('Selected reference accession mismatch')
    ref = (a.references/sp/'reference.fa').resolve()
    if (ref, accession) not in cache:
        cache[ref, accession] = reference(ref, accession)
    ref_hash, contigs = cache[ref, accession]
    bam, idx = Path(row['bam']).resolve(), Path(row['index']).resolve()
    bh, ih = validate_bam(a, bam, idx, sample, selected, ref_hash, contigs)
    out = a.results/sp/sample
    out.mkdir(parents=True, exist_ok=True)
    gvcf = out/(sample+'.g.vcf.gz'); index = Path(str(gvcf)+'.tbi')
    marker = out/'GVCF_COMPLETE'
    prov = dict(reference=accession, reference_sha256=ref_hash, bam_sha256=bh, bam_index_sha256=ih, parabricks='4.6.0-2', gpus=a.gpus)
    if marker.exists():
        old = json.loads(marker.read_text())
        if old['provenance'] != prov or old['gvcf_sha256'] != digest(gvcf) or old['index_sha256'] != digest(index):
            raise ValueError('Existing GVCF provenance or checksum mismatch')
        validate_gvcf(a, gvcf, ref, sample, contigs, out/'gvcf_validation.log')
        return 'EXISTING'
    if gvcf.exists() or index.exists():
        raise ValueError('Unmarked GVCF/index exists; manual review required')
    with tempfile.TemporaryDirectory(prefix='.calling-', dir=out) as tmp:
        work = Path(tmp); (work/'tmp').mkdir()
        prefix = [a.pbrun]
        if a.image:
            prefix = [a.apptainer, 'exec', '--nv']
            for root in sorted({ref.parent, bam.parent, work}):
                prefix += ['--bind', f'{root}:{root}']
            prefix += [str(a.image.resolve()), 'pbrun']
        cmd = command(prefix, ref, bam, work, a.gpus)
        with (out/'haplotypecaller.log').open('w') as log:
            log.write(json.dumps(cmd)+'\n'); log.flush()
            run(cmd, stdout=log, stderr=subprocess.STDOUT)
        staged = work/'sample.g.vcf.gz'; staged_idx = Path(str(staged)+'.tbi')
        run([a.bcftools, 'index', '-f', '-t', str(staged)])
        validate_gvcf(a, staged, ref, sample, contigs, out/'gvcf_validation.log')
        record = dict(provenance=prov, gvcf_sha256=digest(staged), index_sha256=digest(staged_idx))
        staged.replace(gvcf); staged_idx.replace(index)
        (work/'reference.sha256').write_text(f'{ref_hash}  {ref}\n')
        (work/'reference.sha256').replace(out/'reference.sha256')
        (work/'GVCF_COMPLETE').write_text(json.dumps(record)+'\n')
        (work/'GVCF_COMPLETE').replace(marker)
    return 'COMPLETE'


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name, default in [('alignment-status','metadata/alignment/alignment_status.tsv'), ('selected-samples','metadata/selection/selected_samples.tsv'), ('references','references'), ('results','results'), ('out-dir','metadata/variant_calling')]:
        p.add_argument('--'+name, type=Path, default=Path(default))
    for tool in ('pbrun','samtools','bcftools','gatk','apptainer'):
        p.add_argument('--'+tool, default=tool)
    p.add_argument('--image', type=Path, help='Local Parabricks 4.6.0-2 SIF')
    p.add_argument('--gpus', type=int, default=1)
    p.add_argument('--threads', type=int, default=0, help='Optional GATK JVM processor count; 0 preserves original automatic settings')
    a = p.parse_args(argv)
    if a.gpus < 1 or a.threads < 0:
        p.error('Invalid GPU or thread count')
    a.results = a.results.resolve()
    selected = read(a.selected_samples, 'species sample reference runs')
    aligned = read(a.alignment_status, 'species sample reference_accession bam index status error')
    a.out_dir.mkdir(parents=True, exist_ok=True)
    failed, cache = False, {}
    with (a.out_dir/'variant_calling_status.tsv').open('w', newline='') as f:
        writer = csv.DictWriter(f, FIELDS, delimiter='\t'); writer.writeheader(); f.flush()
        for k in sorted(set(selected) | set(aligned)):
            sp, sample = k; r = aligned.get(k, {})
            gvcf = a.results/sp/sample/(sample+'.g.vcf.gz')
            row = dict(species=sp, sample=sample, reference_accession=r.get('reference_accession', selected.get(k, {}).get('reference','')), bam=r.get('bam',''), gvcf=str(gvcf), index=str(gvcf)+'.tbi', error='')
            try:
                if k not in selected or r.get('status') not in ('COMPLETE','EXISTING'):
                    raise ValueError('Sample not selected or alignment not successful')
                row['status'] = call(a, r, selected[k], cache)
            except (OSError, ValueError, KeyError, EOFError, subprocess.CalledProcessError) as e:
                row.update(status='FAILED', error=str(e)); failed = True
            writer.writerow(row); f.flush()
            print(sp, sample, row['status'], row['error'], flush=True)
    return int(failed or not selected)


if __name__ == '__main__':
    raise SystemExit(main())
