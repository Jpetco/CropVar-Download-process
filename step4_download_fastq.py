#!/usr/bin/env python3
"""CropVAR stage 04: acquire and verify selected compressed FASTQs."""
import argparse
import csv
import hashlib
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import urlsplit

FIELDS = 'species sample filename url bytes md5 storage bioproject'.split()
STATUS = FIELDS + 'run mate path status attempts present_bytes remaining_bytes error'.split()
READY = 'species sample reference runs files fastq_bytes'.split()
REF_FILES = ['REFERENCE_COMPLETE', 'reference.fa', 'reference.dict'] + [
    'reference.fa.' + x for x in ('amb', 'ann', 'bwt', 'pac', 'sa', 'fai')]


def safe_id(s):
    return bool(re.fullmatch(r'[A-Za-z0-9_.-]+', s)) and s not in ('.', '..')


def read_manifest(path):
    """Reject ambiguous manifests before starting any transfer."""
    groups, owners = defaultdict(list), {}
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(FIELDS).issubset(reader.fieldnames or []):
            raise ValueError('Missing required manifest columns')
        for n, row in enumerate(reader, 2):
            try:
                r = {k: row[k] for k in FIELDS}
                if not all(isinstance(v, str) for v in r.values()):
                    raise ValueError('missing value')
                if not all(safe_id(r[k]) for k in ('species', 'sample')):
                    raise ValueError('invalid species/sample identifier')
                match = re.fullmatch(r'([A-Za-z0-9_.-]+)_([12])\.fastq\.gz', r['filename'])
                if not match or not safe_id(match[1]):
                    raise ValueError('invalid run/mate filename')
                u = urlsplit(r['url'])
                if (u.scheme not in ('http', 'https', 'ftp') or not u.hostname
                        or u.username or u.password or u.query or u.fragment
                        or any(c.isspace() for c in r['url'])
                        or not u.path.endswith('/' + r['filename'])):
                    raise ValueError('invalid FASTQ URL')
                if not re.fullmatch(r'[0-9]+', r['bytes']) or int(r['bytes']) <= 0:
                    raise ValueError('invalid file size')
                if not re.fullmatch(r'[0-9a-fA-F]{32}', r['md5']):
                    raise ValueError('invalid MD5')
                r.update(bytes=int(r['bytes']), md5=r['md5'].lower(), run=match[1], mate=match[2])
                key = r['species'], r['filename']
                if key in owners:
                    if owners[key] != r:
                        raise ValueError('conflicting duplicate FASTQ')
                    continue  # Exact duplicates are harmless.
                owners[key] = r
                groups[r['species'], r['sample']].append(r)
            except (ValueError, TypeError) as e:
                raise ValueError(f'Manifest line {n}: {e}') from e
    # One run cannot belong to different samples, even if mates differ.
    run_owners = {}
    for key, rows in groups.items():
        for r in rows:
            if run_owners.setdefault(r['run'], key) != key:
                raise ValueError(f"Run assigned to multiple samples: {r['run']}")
    return groups


def md5(path):
    h = hashlib.md5()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def verified(path, r):
    return path.is_file() and path.stat().st_size == r['bytes'] and md5(path) == r['md5']


def atomic_text(path, text):
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(text, encoding='utf-8')
    tmp.replace(path)


def write_tsv(path, fields, rows):
    tmp = path.with_name(path.name + '.tmp')
    with tmp.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def path_for(args, r):
    return args.fastq_dir / r['species'] / r['filename']


def size(path):
    return path.stat().st_size if path.is_file() else 0


def result(args, r, status, attempts=0, error=''):
    p = path_for(args, r)
    present = min(r['bytes'], max(size(p), size(Path(str(p) + '.part'))))
    # Unverified bytes are not counted as verified progress.
    return dict(r, path=str(p), status=status, attempts=attempts,
                present_bytes=present, remaining_bytes=0 if status in ('VERIFIED', 'EXISTING') else r['bytes'], error=error)


def download(args, r):
    p = path_for(args, r)
    p.parent.mkdir(parents=True, exist_ok=True)
    part, marker = Path(str(p) + '.part'), Path(str(p) + '.ok')
    state = Path(str(part) + '.aria2')
    for x in (p, part, marker, state):
        if x.is_symlink():
            raise ValueError(f'Refusing symlink: {x}')
    if verified(p, r):
        atomic_text(marker, r['md5'] + '\n')
        return result(args, r, 'EXISTING')
    marker.unlink(missing_ok=True)
    # A bad final is left intact until a verified replacement is available.
    error = ''
    for attempt in range(1, args.retries + 1):
        try:
            if size(part) > r['bytes']:
                part.unlink()
                state.unlink(missing_ok=True)
            if not part.exists() and state.exists():
                state.unlink()
            partial_valid = verified(part, r)
            if not partial_valid:
                if size(part) == r['bytes'] and not state.exists():
                    part.unlink()  # Full-size but corrupt, restart from zero.
                cmd = [args.aria2c, '--continue=true', '--max-connection-per-server=1',
                       '--split=1', f'--max-tries={args.transfer_tries}',
                       f'--retry-wait={args.retry_wait}', '--connect-timeout=15', '--timeout=60',
                       '--file-allocation=none', '--auto-save-interval=1',
                       '--auto-file-renaming=false', '--allow-overwrite=false',
                       '--summary-interval=30', '--console-log-level=warn',
                       '--dir=' + str(part.parent), '--out=' + part.name, r['url']]
                subprocess.run(cmd, check=True)
            if size(part) != r['bytes']:
                # Transfer reported success but delivered the wrong length.
                part.unlink(missing_ok=True)
                state.unlink(missing_ok=True)
                raise ValueError('Size mismatch')
            if not partial_valid and not verified(part, r):
                part.unlink()
                state.unlink(missing_ok=True)
                raise ValueError('MD5 mismatch')
            part.replace(p)
            state.unlink(missing_ok=True)
            atomic_text(marker, r['md5'] + '\n')
            return result(args, r, 'VERIFIED', attempt)
        except (OSError, subprocess.SubprocessError, ValueError) as e:
            error = str(e)
            if attempt < args.retries:
                time.sleep(args.retry_wait)
    return result(args, r, 'FAILED', args.retries, error)


def reference_ready(ref):
    return all((ref / f).is_file() and (f == 'REFERENCE_COMPLETE' or (ref / f).stat().st_size > 0)
               for f in REF_FILES)


def run(args):
    args.fastq_dir = args.fastq_dir.resolve()
    args.references = args.references.resolve()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.fastq_dir.mkdir(parents=True, exist_ok=True)
    # Invalidate previous readiness before new validation starts.
    for name, fields in [('ready_samples.tsv', READY), ('download_status.tsv', STATUS), ('failed_downloads.tsv', STATUS)]:
        write_tsv(args.out_dir / name, fields, [])
    groups = read_manifest(args.manifest)
    total = sum(r['bytes'] for rows in groups.values() for r in rows)
    count = sum(map(len, groups.values()))
    results, ready = [], []
    verified_count = verified_bytes = failed = 0
    def worker(key):
        rows = groups[key]
        ref = args.references / key[0]
        pairs = defaultdict(set)
        for r in rows:
            pairs[r['run']].add(r['mate'])
        if any(m != {'1', '2'} for m in pairs.values()):
            return [result(args, r, 'BLOCKED', error='Missing paired-end mate') for r in rows], None
        if not reference_ready(ref):
            return [result(args, r, 'BLOCKED', error='Reference not ready') for r in rows], None
        out = []
        for r in sorted(rows, key=lambda r: (r['run'], r['mate'])):
            try:
                out.append(download(args, r))
            except (OSError, ValueError) as e:
                out.append(result(args, r, 'FAILED', error=str(e)))
        sample = None
        if all(r['status'] in ('VERIFIED', 'EXISTING') for r in out) and reference_ready(ref):
            sample = dict(species=key[0], sample=key[1], reference=str(ref / 'reference.fa'),
                          runs=';'.join(sorted(pairs)), files=len(rows), fastq_bytes=sum(r['bytes'] for r in rows))
        return out, sample
    # Original controller prioritizes samples requiring the least additional data.
    order = sorted(groups, key=lambda k: (sum(max(0, r['bytes'] - max(size(path_for(args, r)),
                    size(Path(str(path_for(args, r)) + '.part')))) for r in groups[k]), k))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(worker, key) for key in order]
        for future in as_completed(futures):
            out, sample = future.result()
            results.extend(out)
            if sample:
                ready.append(sample)
            done = [r for r in out if r['status'] in ('VERIFIED', 'EXISTING')]
            verified_count += len(done)
            verified_bytes += sum(r['bytes'] for r in done)
            failed += len(out) - len(done)
            print(f'Verified {verified_count}/{count}; failed/blocked {failed}; unverified bytes {total - verified_bytes}', flush=True)
    results.sort(key=lambda r: (r['species'], r['sample'], r['filename']))
    ready.sort(key=lambda r: (r['species'], r['sample']))
    failures = [r for r in results if r['status'] not in ('VERIFIED', 'EXISTING')]
    write_tsv(args.out_dir / 'download_status.tsv', STATUS, results)
    write_tsv(args.out_dir / 'failed_downloads.tsv', STATUS, failures)
    write_tsv(args.out_dir / 'ready_samples.tsv', READY, ready)
    print(f'Ready samples: {len(ready)}/{len(groups)}', flush=True)
    return int(bool(failures) or len(ready) != len(groups))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, required=True)
    p.add_argument('--references', type=Path, default=Path('references'))
    p.add_argument('--fastq-dir', type=Path, default=Path('fastq'))
    p.add_argument('--out-dir', type=Path, default=Path('metadata/downloads'))
    p.add_argument('--workers', type=int, default=4, help='Concurrent sample workers')
    p.add_argument('--retries', type=int, default=3, help='File validation/transfer attempts')
    p.add_argument('--transfer-tries', type=int, default=30, help='aria2c attempts per invocation')
    p.add_argument('--retry-wait', type=int, default=30)
    p.add_argument('--aria2c', default='aria2c')
    args = p.parse_args()
    if min(args.workers, args.retries, args.transfer_tries) < 1 or args.retry_wait < 0:
        p.error('Worker and retry counts must be positive; delay must be nonnegative')
    if not shutil.which(args.aria2c):
        p.error('aria2c not found; install it or supply --aria2c')
    try:
        return run(args)
    except (OSError, ValueError) as e:
        print(f'ERROR: {e}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
