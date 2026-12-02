#!/usr/bin/env python3
"""Select coherent CropVAR populations from Script 01 ENA metadata (offline)."""
import argparse
import csv
import math
import random
import re
import statistics
from collections import defaultdict, Counter
from pathlib import Path
from urllib.parse import urlsplit

POP = 'species project reference original_samples eligible_samples selected_samples fastq_bytes fastq_gb min_depth median_depth seed samples'.split()
SAMPLE = 'species project reference sample runs base_count fastq_bytes estimated_depth'.split()
MANIFEST = 'species sample filename url bytes md5 storage bioproject'.split()
REPORT = 'species project sample status reason detail'.split()
RUN = 'run_accession sample_accession secondary_sample_accession study_accession library_strategy library_layout instrument_platform base_count fastq_ftp fastq_bytes fastq_md5'.split()


def read(path, required):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(required).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: missing columns {set(required)-set(reader.fieldnames or [])}')
        rows = list(reader)
        if any(None in r or any(v is None for v in r.values()) for r in rows):
            raise ValueError(f'{path}: malformed row')
        return rows


def write(path, fields, rows):
    tmp = path.with_suffix('.tmp')
    with tmp.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def unique(rows, key):
    result = {}
    for r in rows:
        k = r[key]
        if k in result:
            raise ValueError(f'Duplicate {key}: {k}')
        result[k] = r
    return result


def safe_id(value):
    return bool(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value))


def sample_id(r):
    return r['secondary_sample_accession'] or r['sample_accession']


def reference(ref, profile, polyploid):
    if not ref:
        return None, 'NO_REFERENCE'
    accession = ref.get('accession') or ref.get('assembly', '')
    try:
        genome = float(ref['genome_bp']) if ref.get('genome_bp') else float(ref.get('size_mb') or ref['genome_mb']) * 1e6
        if not accession or not math.isfinite(genome) or genome <= 0:
            raise ValueError()
    except (ValueError, KeyError):
        return None, 'INVALID_REFERENCE'
    if profile != 'unrestricted':
        acceptable = ref.get('status') == 'PROVISIONAL_PASS'
        if profile == 'relaxed' and not acceptable:
            try:
                acceptable = (ref['level'] in ('Chromosome', 'Complete Genome')
                              and float(ref['contig_n50_mb']) >= .5
                              and float(ref['gap_percent']) <= 5
                              and ref['type'].lower() == 'haploid')
            except (KeyError, ValueError):
                acceptable = False
        if not acceptable:
            return None, 'REFERENCE_REVIEW'
        if polyploid:
            return None, 'PLOIDY_REVIEW'
    return (accession, genome), ''


def fastqs(r):
    """Original paired FASTQ metadata checks, plus URL syntax validation."""
    run = r['run_accession']
    links, sizes, md5s = (r[k].split(';') for k in ('fastq_ftp', 'fastq_bytes', 'fastq_md5'))
    if not (safe_id(run) and len(links) == len(sizes) == len(md5s) == 2
            and all(re.fullmatch(r'[0-9]+', x) and int(x) > 0 for x in sizes)
            and all(re.fullmatch(r'[0-9a-fA-F]{32}', x) for x in md5s)
            and re.fullmatch(r'[0-9]+', r['base_count'])):
        return None
    files = []
    for mate, (link, size, md5) in enumerate(zip(links, sizes, md5s), 1):
        url = link if '://' in link else 'https://' + link
        name = f'{run}_{mate}.fastq.gz'
        try:
            u = urlsplit(url)
            if (u.scheme not in ('http', 'https', 'ftp') or not u.hostname
                    or u.username or u.password or u.query or u.fragment
                    or any(c.isspace() for c in url) or not u.path.endswith('/' + name)):
                return None
        except ValueError:
            return None
        files.append(dict(filename=name, url=url, bytes=int(size), md5=md5.lower()))
    return files


def select(args):
    root = args.discovery_dir
    statuses = unique(read(root/'discovery_status.tsv', ['species', 'status']), 'species')
    summaries = defaultdict(dict)
    for r in read(root/'discovered_projects.tsv', ['species', 'project', 'biosamples']):
        if r['species'] in statuses and statuses[r['species']]['status'] == 'ok':
            if r['project'] in summaries[r['species']]:
                raise ValueError('Duplicate project summary')
            summaries[r['species']][r['project']] = int(r['biosamples'])
    refs = unique(read(args.references, ['species']), 'species')
    audits = unique(read(args.species_audit, ['species', 'status']), 'species') if args.species_audit else {}
    ranked, report, selected_samples, manifest = [], [], [], []
    details = {}

    def log(sp, reason, project='', sample='', status='rejected', detail=''):
        report.append(dict(species=sp, project=project, sample=sample, status=status, reason=reason, detail=detail))

    for sp in sorted(set(statuses) | {p.stem for p in (root/'population_search').glob('*.tsv')}):
        if not safe_id(sp):
            raise ValueError(f'Unsafe species label: {sp}')
        if statuses.get(sp, {}).get('status') != 'ok':
            log(sp, 'DISCOVERY_NOT_OK')
            continue
        path = root/'population_search'/f'{sp}.tsv'
        try:
            rows = read(path, RUN)
            observed = defaultdict(set)
            for r in rows:
                if sample_id(r):
                    observed[r['study_accession']].add(sample_id(r))
            if {p: len(s) for p, s in observed.items()} != summaries[sp]:
                raise ValueError('Project summary disagrees with raw metadata')
            status = statuses[sp]
            if any(status.get(k) not in (None, '') and int(status[k]) != n
                   for k, n in [('runs', len(rows)), ('projects', len(observed))]):
                raise ValueError('Discovery status counts disagree with raw metadata')
        except (OSError, ValueError) as e:
            log(sp, 'DISCOVERY_METADATA_ERROR', detail=str(e))
            continue
        ref, reason = reference(refs.get(sp), args.profile, 'POLYPLOID' in audits.get(sp, {}).get('status', ''))
        if reason:
            log(sp, reason)
            continue
        accession, genome = ref
        projects = defaultdict(lambda: defaultdict(dict))
        owners = defaultdict(set)
        invalid = set()
        for r in rows:
            project, sample, run = r['study_accession'], sample_id(r), r['run_accession']
            if (r['library_strategy'], r['instrument_platform'], r['library_layout']) != ('WGS', 'ILLUMINA', 'PAIRED'):
                log(sp, 'NOT_PAIRED_ILLUMINA_WGS', project, sample)
                continue
            if not project or not safe_id(sample):
                log(sp, 'MISSING_OR_INVALID_IDENTIFIERS', project, sample)
                continue
            runs = projects[project][sample]
            key = (project, sample)
            if not safe_id(run):
                invalid.add(key)
                log(sp, 'MISSING_OR_INVALID_RUN', project, sample)
                continue
            owners[run].add(key)
            # Exact duplicate runs count once; conflicting metadata cannot be trusted.
            if run in runs:
                if any(r[k] != runs[run][k] for k in ('base_count', 'fastq_ftp', 'fastq_bytes', 'fastq_md5')):
                    invalid.add(key)
                    log(sp, 'CONFLICTING_DUPLICATE_RUN', project, sample, detail=run)
                continue
            runs[run] = r
        for run, keys in owners.items():
            if len(keys) > 1:
                invalid.update(keys)
                for project, sample in sorted(keys):
                    log(sp, 'CONFLICTING_RUN_OWNER', project, sample, detail=run)
        if not projects:
            log(sp, 'NO_CANDIDATE_STUDIES')
        for project, samples in projects.items():
            if len(samples) < args.min_samples:
                log(sp, 'TOO_FEW_ORIGINAL_SAMPLES', project, detail=str(len(samples)))
                continue
            eligible = {}
            for sample, runs in samples.items():
                if (project, sample) in invalid:
                    continue
                bases, files = 0, []
                for r in runs.values():
                    pair = fastqs(r)
                    if pair is None:
                        log(sp, 'INVALID_FASTQ_OR_BASE_COUNT', project, sample, detail=r['run_accession'])
                        break
                    files.extend(pair)
                    bases += int(r['base_count'])
                else:
                    depth = bases/genome
                    if depth >= args.min_depth:
                        eligible[sample] = (sum(f['bytes'] for f in files), depth, bases, sorted(runs), files)
                    else:
                        log(sp, 'LOW_INDIVIDUAL_DEPTH', project, sample, detail=str(depth))
            if len(eligible) < args.min_samples:
                log(sp, 'TOO_FEW_ELIGIBLE_SAMPLES', project, detail=str(len(eligible)))
                continue
            # Identical seeded sampling to rank_expansion_unrestricted.py.
            rng = random.Random(f'{args.seed}:{sp}:{project}')
            chosen = sorted(rng.sample(sorted(eligible), min(args.cap, len(eligible))))
            depths = [eligible[s][1] for s in chosen]
            median = statistics.median(depths)
            if median < args.min_median_depth:
                log(sp, 'LOW_SELECTED_MEDIAN_DEPTH', project, detail=str(median))
                continue
            total = sum(eligible[s][0] for s in chosen)
            ranked.append(dict(species=sp, project=project, reference=accession,
                               original_samples=len(samples), eligible_samples=len(eligible), selected_samples=len(chosen),
                               fastq_bytes=total, fastq_gb=round(total/1e9, 2), min_depth=round(min(depths), 2),
                               median_depth=round(median, 2), seed=args.seed, samples=';'.join(chosen)))
            details[sp, project] = {s: eligible[s] for s in chosen}
    ranked.sort(key=lambda r: (r['species'], -r['selected_samples'], r['fastq_bytes']))
    best = {}
    for r in ranked:
        sp, project = r['species'], r['project']
        if sp in best:
            log(sp, 'LOWER_RANKED_STUDY', project, status='not_selected')
        else:
            best[sp] = r
            log(sp, 'TOP_RANKED_STUDY', project, status='selected')
    selected = sorted(best.values(), key=lambda r: r['fastq_bytes'])
    seen_samples, seen_files = {}, set()
    for r in selected:
        sp, project = r['species'], r['project']
        for sample, (size, depth, bases, runs, files) in details[sp, project].items():
            if sample in seen_samples and seen_samples[sample] != sp:
                raise ValueError(f'Sample {sample} shared across species; Batch 4 workers require globally unique sample IDs')
            seen_samples[sample] = sp
            selected_samples.append(dict(species=sp, project=project, reference=r['reference'], sample=sample,
                                         runs=';'.join(runs), base_count=bases, fastq_bytes=size, estimated_depth=depth))
            for f in sorted(files, key=lambda f: f['filename']):
                key = (sp, f['filename'])
                if key in seen_files:
                    raise ValueError(f'Duplicate FASTQ destination: {key}')
                seen_files.add(key)
                manifest.append(dict(species=sp, sample=sample, **f, storage=args.storage, bioproject=project))
    if sum(r['bytes'] for r in manifest) != sum(r['fastq_bytes'] for r in selected):
        raise ValueError('Manifest byte total disagrees with selection')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, fields, records in [('ranked_populations', POP, ranked), ('selected_populations', POP, selected),
                                  ('selected_samples', SAMPLE, selected_samples), ('manifest', MANIFEST, manifest),
                                  ('selection_report', REPORT, report)]:
        write(args.out_dir/f'{name}.tsv', fields, records)
    print(f'Selected {len(selected)} species, {len(selected_samples)} samples, {len(manifest)} FASTQs; {sum(r["bytes"] for r in manifest)/1e9:.3f} GB')
    print('Report:', dict(Counter(r['reason'] for r in report)))
    return 0 if selected else 1


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--discovery-dir', type=Path, required=True)
    p.add_argument('--references', type=Path, required=True, help='TSV: species, accession, size_mb (or genome_bp; historical assembly/genome_mb accepted)')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--profile', choices=['unrestricted', 'restricted', 'relaxed'], default='unrestricted')
    p.add_argument('--species-audit', type=Path, help='TSV: species, status; required for restricted/relaxed')
    p.add_argument('--min-samples', type=int, default=10)
    p.add_argument('--min-depth', type=float, default=3)
    p.add_argument('--min-median-depth', type=float, default=5)
    p.add_argument('--cap', type=int, default=200)
    p.add_argument('--seed', type=int, default=651)
    p.add_argument('--storage', choices=['dfs10', 'crsp'], default='dfs10', help='Legacy downloader routing label only; no paths used')
    args = p.parse_args(argv)
    if args.profile != 'unrestricted' and not args.species_audit:
        p.error('--species-audit is required for restricted and relaxed profiles')
    if not (1 <= args.min_samples <= args.cap and all(math.isfinite(x) and x >= 0 for x in (args.min_depth, args.min_median_depth))):
        p.error('Require 1 <= min-samples <= cap and finite nonnegative depths')
    try:
        return select(args)
    except (OSError, ValueError) as e:
        p.error(str(e))


if __name__ == '__main__':
    raise SystemExit(main())
