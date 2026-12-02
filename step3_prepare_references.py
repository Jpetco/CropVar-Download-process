#!/usr/bin/env python3
"""Discover NCBI assemblies or prepare the exact CropVAR selected references."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import time
import zipfile
from pathlib import Path, PurePosixPath

FIELDS = ('species accession assembly level type release_date size_mb '
          'contig_n50_mb gap_percent annotated status genome_bp').split()
FILES = ['reference.fa', 'reference.dict'] + [
    'reference.fa.' + ext for ext in ('amb', 'ann', 'bwt', 'pac', 'sa', 'fai')]
OPTIONAL = ('genomic.gff', 'cds_from_genomic.fna', 'protein.faa')


def read(path, fields):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(fields).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: required columns {fields}')
        return list(reader)


def unique(rows):
    result = {}
    for row in rows:
        sp = row['species']
        if not re.fullmatch(r'[a-z0-9][a-z0-9_.-]*', sp) or sp in result:
            raise ValueError(f'Invalid or duplicate species: {sp}')
        result[sp] = row
    return result


def accession(value):
    if not re.fullmatch(r'GC[AF]_\d+\.\d+', value or ''):
        raise ValueError(f'Expected versioned assembly accession: {value!r}')
    return value


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='',
                                     dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def summary(kind, value):
    # Original NCBI Datasets command, including its JSON report format.
    raw = subprocess.check_output(['datasets', 'summary', 'genome', kind, value],
                                  text=True, timeout=180)
    data = json.loads(raw)
    if not isinstance(data.get('reports'), list):
        raise ValueError('NCBI response does not contain assembly reports')
    time.sleep(1)
    return data['reports']


def assembly_row(sp, r):
    a = r.get('assembly_info', {})
    s = r.get('assembly_stats', {})
    n = r.get('annotation_info', {})
    size = int(s.get('total_sequence_length') or 0)
    ungapped = int(s.get('total_ungapped_length') or 0)
    n50 = int(s.get('contig_n50') or 0)
    gaps = 100 * (size - ungapped) / size if size and ungapped else None
    level = a.get('assembly_level', '')
    kind = a.get('assembly_type', '')
    warnings = []
    if kind.lower() != 'haploid':
        warnings.append('ASSEMBLY_REPRESENTATION')
    if level not in ('Complete Genome', 'Chromosome'):
        warnings.append('ASSEMBLY_LEVEL')
    if n50 < 1_000_000:
        warnings.append('LOW_CONTIG_N50')
    if gaps is None:
        warnings.append('UNKNOWN_GAPS')
    elif gaps > 5:
        warnings.append('HIGH_GAP_CONTENT')
    return dict(species=sp, accession=r.get('accession'), assembly=a.get('assembly_name'),
                level=level, type=kind, release_date=a.get('release_date'),
                size_mb=round(size / 1e6, 3), contig_n50_mb=round(n50 / 1e6, 3),
                gap_percent=round(gaps, 4) if gaps is not None else '', annotated=bool(n),
                status=';'.join(warnings) if warnings else 'PROVISIONAL_PASS', genome_bp=size)


def rank(rows):
    return sorted(rows, key=lambda r: (r['status'] == 'PROVISIONAL_PASS',
                  r['type'].lower() == 'haploid',
                  r['level'] in ('Complete Genome', 'Chromosome'),
                  r['contig_n50_mb'], r['annotated']), reverse=True)


def candidates(sp, name, reports, alias=False):
    rows = []
    for r in reports:
        organism = r.get('organism', {}).get('organism_name', '').lower().split()
        # Original first-two-word match; explicit ENA alias fallback may be a subspecies.
        matches = organism[:len(name.split())] == name.lower().split() if alias else '_'.join(organism[:2]) == sp
        if matches and r.get('assembly_info', {}).get('assembly_status') == 'current':
            rows.append(assembly_row(sp, r))
    return rows


def discover(args):
    statuses = unique(read(args.discovery_dir / 'discovery_status.tsv', ['species', 'status']))
    overrides = unique(read(args.overrides, ['species', 'accession'])) if args.overrides else {}
    for sp, row in overrides.items():
        accession(row['accession'])
        if sp not in statuses or statuses[sp]['status'] != 'ok':
            raise ValueError(f'Override requires successful ENA discovery: {sp}')
    all_rows, selected, report = [], [], []
    for sp, state in sorted(statuses.items()):
        name = sp.replace('_', ' ')
        entry = dict(species=sp, accession='', status='failed', detail='')
        try:
            if state['status'] != 'ok':
                entry.update(status='skipped', detail='ENA discovery not successful')
                continue
            if sp in overrides:
                acc = overrides[sp]['accession']
                matches = [r for r in summary('accession', acc) if r.get('accession') == acc]
                if len(matches) != 1:
                    raise ValueError('Exact override accession not uniquely returned')
                rows = [assembly_row(sp, matches[0])]
                entry['detail'] = 'Explicit override; organism and current-status filters bypassed'
            else:
                rows = candidates(sp, name, summary('taxon', name))
                alias = state.get('queried_name', '')
                if not rows and alias and alias.lower() != name:
                    rows = candidates(sp, alias, summary('taxon', alias), alias=True)
                    entry['detail'] = f'ENA synonym fallback: {alias}'
            all_rows.extend(rows)
            if not rows:
                raise ValueError('No matching assembly')
            best = rank(rows)[0]
            accession(best['accession'])
            if best['genome_bp'] <= 0:
                raise ValueError('Preferred assembly has no positive genome size; review manually')
            selected.append(best)
            entry.update(accession=best['accession'], status='ok')
        except Exception as exc:
            entry['detail'] = str(exc)
        finally:
            report.append(entry)
            print(sp, entry['status'], entry['accession'], entry['detail'], flush=True)
    write(args.out_dir / 'all_reference_candidates.tsv', FIELDS, all_rows)
    write(args.out_dir / 'reference_registry.tsv', FIELDS, selected)
    write(args.out_dir / 'reference_discovery_status.tsv', ['species', 'accession', 'status', 'detail'], report)
    return int(not selected or any(r['status'] == 'failed' for r in report))


def fasta_records(path):
    """Scan unchanged FASTA; return ordered (name, length, uppercase sequence MD5)."""
    records, names = [], set()
    name, length, digest = None, 0, None
    with path.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    if not length:
                        raise ValueError(f'Empty sequence: {name}')
                    records.append((name, length, digest.hexdigest()))
                words = line[1:].split()
                if not words:
                    raise ValueError('Empty FASTA header')
                name = words[0].decode('ascii')
                if name in names:
                    raise ValueError(f'Duplicate FASTA sequence: {name}')
                names.add(name)
                length, digest = 0, hashlib.md5()
            else:
                seq = line.rstrip(b'\r\n')
                if not seq or name is None or not seq.isalpha() or not seq.isascii():
                    raise ValueError('Malformed FASTA sequence line')
                length += len(seq)
                digest.update(seq.upper())
    if name is None or not length:
        raise ValueError('Empty FASTA or empty final sequence')
    records.append((name, length, digest.hexdigest()))
    return records


def validate(directory, expected):
    for filename in FILES:
        if not (directory / filename).is_file() or not (directory / filename).stat().st_size:
            raise ValueError(f'Missing or empty reference artifact: {filename}')
    records = fasta_records(directory / 'reference.fa')
    pairs = [(name, length) for name, length, _ in records]
    if sum(length for _, length in pairs) != expected:
        raise ValueError('FASTA total length differs from registry')
    fai = [line.split('\t') for line in (directory / 'reference.fa.fai').read_text().splitlines()]
    if any(len(r) != 5 for r in fai) or [(r[0], int(r[1])) for r in fai] != pairs:
        raise ValueError('FASTA index sequence names/lengths mismatch')
    dictionary = []
    for line in (directory / 'reference.dict').read_text().splitlines():
        if line.startswith('@SQ\t'):
            tags = dict(t.split(':', 1) for t in line.split('\t')[1:])
            dictionary.append((tags['SN'], int(tags['LN']), tags.get('M5', '').lower()))
    if dictionary != records:
        raise ValueError('Sequence dictionary names, lengths or MD5 mismatch')
    ann = (directory / 'reference.fa.ann').read_text().splitlines()
    header = ann[0].split()
    if int(header[0]) != expected or int(header[1]) != len(pairs) or len(ann) != 1 + 2 * len(pairs):
        raise ValueError('BWA annotation header mismatch')
    offset = 0
    for i, (name, length) in enumerate(pairs):
        info, coords = ann[1+2*i].split(), ann[2+2*i].split()
        if info[1] != name or (int(coords[0]), int(coords[1])) != (offset, length):
            raise ValueError('BWA annotation coordinates mismatch')
        offset += length


def checksums(directory):
    result = {}
    for filename in FILES:
        digest = hashlib.sha256()
        with (directory / filename).open('rb') as f:
            for block in iter(lambda: f.read(1024 * 1024), b''):
                digest.update(block)
        result[filename] = digest.hexdigest()
    return result


def unpack(package, acc, stage):
    prefix = PurePosixPath('ncbi_dataset/data') / acc
    with zipfile.ZipFile(package) as z:
        names = [n for n in z.namelist() if PurePosixPath(n).parent == prefix]
        fastas = [n for n in names if PurePosixPath(n).name.startswith(acc + '_')
                  and n.endswith(('_genomic.fna', '_genomic.fna.gz'))]
        if len(fastas) != 1:
            raise ValueError(f'Expected one genomic FASTA for {acc}, found {len(fastas)}')
        with z.open(fastas[0]) as src, (stage / 'reference.fa').open('wb') as dst:
            if fastas[0].endswith('.gz'):
                with gzip.GzipFile(fileobj=src) as uncompressed:
                    shutil.copyfileobj(uncompressed, dst)
            else:
                shutil.copyfileobj(src, dst)
        for filename in OPTIONAL:
            member = str(prefix / filename)
            if member in names:
                with z.open(member) as src, (stage / filename).open('wb') as dst:
                    shutil.copyfileobj(src, dst)


def run(command):
    subprocess.run(command, check=True)


def prepare_one(out, sp, acc, expected):
    target = out / sp
    if target.exists():
        if (target / 'accession.txt').read_text().strip() != acc:
            raise ValueError('Existing reference accession differs; refusing replacement')
        marker = json.loads((target / 'REFERENCE_COMPLETE').read_text())
        if marker != dict(accession=acc, genome_bp=expected, sha256=checksums(target)):
            raise ValueError('Existing reference integrity check failed; review before rebuilding')
        return 'already_complete'
    # Build on the same filesystem, never publish an incomplete reference directory.
    with tempfile.TemporaryDirectory(prefix=f'.{sp}.', dir=out) as work:
        work = Path(work)
        stage = work / 'reference'
        stage.mkdir()
        package = work / 'genome.zip'
        run(['datasets', 'download', 'genome', 'accession', acc, '--include',
             'genome,gff3,cds,protein,seq-report', '--filename', str(package)])
        unpack(package, acc, stage)
        fasta = stage / 'reference.fa'
        run(['bwa', 'index', str(fasta)])
        run(['samtools', 'faidx', str(fasta)])
        run(['gatk', 'CreateSequenceDictionary', '-R', str(fasta), '-O', str(stage / 'reference.dict'), '--URI', (target / 'reference.fa').resolve().as_uri()])
        validate(stage, expected)
        (stage / 'accession.txt').write_text(acc + '\n')
        (stage / 'REFERENCE_COMPLETE').write_text(json.dumps(
            dict(accession=acc, genome_bp=expected, sha256=checksums(stage))) + '\n')
        # A concurrent writer must not be overwritten (valid targets are nonempty).
        stage.rename(target)
    return 'prepared'


def prepare(args):
    selected = unique(read(args.selected_populations, ['species', 'reference']))
    registry = unique(read(args.references, ['species', 'accession', 'genome_bp']))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    report = []
    for sp, row in sorted(selected.items()):
        entry = dict(species=sp, accession=row['reference'], status='failed', detail='')
        try:
            acc = accession(row['reference'])
            ref = registry[sp]
            if ref['accession'] != acc:
                raise ValueError('Selected accession differs from registry; rerun selection')
            expected = int(ref['genome_bp'])
            if expected <= 0:
                raise ValueError('Invalid registry genome size')
            entry['status'] = prepare_one(args.out_dir, sp, acc, expected)
        except Exception as exc:
            entry['detail'] = str(exc)
        report.append(entry)
        print(sp, entry['status'], entry['detail'], flush=True)
    write(args.out_dir / 'reference_preparation_status.tsv', ['species', 'accession', 'status', 'detail'], report)
    return int(any(r['status'] == 'failed' for r in report))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    d = modes.add_parser('discover', help='NCBI assembly metadata only')
    d.add_argument('--discovery-dir', type=Path, required=True)
    d.add_argument('--overrides', type=Path, help='TSV with species and versioned accession')
    d.add_argument('--out-dir', type=Path, default=Path('metadata/references'))
    p = modes.add_parser('prepare', help='Download and index exact selected assemblies')
    p.add_argument('--selected-populations', type=Path, required=True)
    p.add_argument('--references', type=Path, required=True, help='Registry used for Script 02')
    p.add_argument('--out-dir', type=Path, default=Path('references'))
    args = parser.parse_args(argv)
    try:
        return discover(args) if args.mode == 'discover' else prepare(args)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')


if __name__ == '__main__':
    raise SystemExit(main())
