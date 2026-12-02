#!/usr/bin/env python3
"""CropVAR: whole-contig population joint genotyping, retaining all sites."""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

OK = {'COMPLETE', 'EXISTING'}
FIELDS = 'species project reference_accession reference_sha256 expected_samples processed_samples vcf index bcf bcf_index status error'.split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def check(path, expected):
    require(digest(path) == expected, f'Checksum mismatch: {path}')


def read(path, keys):
    with open(path, newline='') as f:
        rows = csv.DictReader(f, delimiter='\t')
        result = {}
        for r in rows:
            k = tuple(r[x] for x in keys)
            require(k not in result, f'Duplicate key {k}: {path}')
            result[k] = r
        return result


def write(path, fields, rows):
    tmp = path.with_suffix(path.suffix + '.tmp')
    with tmp.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)
    tmp.replace(path)


def load(path):
    return json.loads(path.read_text())


def save(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2) + '\n'); tmp.replace(path)


def run(*args, log=None):
    cmd = list(map(str, args))
    if log:
        with log.open('a') as f:
            f.write(repr(cmd) + '\n'); f.flush()
            subprocess.run(cmd, stdout=f, stderr=f, check=True)
    else:
        subprocess.run(cmd, check=True)


def capture(*args):
    return subprocess.check_output(list(map(str, args)), text=True)


def groups(contigs):
    target = max(1, sum(n for _, n in contigs) // 16)
    result, group, size = [], [], 0
    for name, length in contigs:
        if group and size + length > target:
            result.append(group); group, size = [], 0
        group.append(name); size += length
    if group:
        result.append(group)
    return result


def dictionary(header):
    result = []
    for line in header.splitlines():
        if line.startswith('##contig=<'):
            name = re.search(r'(?:<|,)ID=([^,>]+)', line)
            length = re.search(r'(?:<|,)length=(\d+)', line)
            require(name and length, 'Incomplete VCF contig header')
            result.append((name[1], int(length[1])))
    return result


def validate_vcf(a, path, names, contigs):
    require(set(capture(a.bcftools, 'query', '-l', path).splitlines()) == set(names), 'VCF sample mismatch')
    require(len(capture(a.bcftools, 'query', '-l', path).splitlines()) == len(names), 'Duplicate VCF samples')
    require(dictionary(capture(a.bcftools, 'view', '-h', path)) == contigs, 'VCF dictionary mismatch')
    run(a.bcftools, 'view', '-Ou', '-o', os.devnull, path)
    require(int(capture(a.bcftools, 'index', '-n', path)) >= 0, 'Invalid VCF index')


def commands(a, ref, sample_map, d, java):
    intervals, db = d/'regions.intervals', d/'database'
    return ([a.gatk, '--java-options', java, 'GenomicsDBImport', '--sample-name-map', sample_map,
             '--genomicsdb-workspace-path', db, '--reader-threads', '1', '--batch-size', '25', '--tmp-dir', d/'tmp', '-L', intervals],
            [a.gatk, '--java-options', java, 'GenotypeGVCFs', '-R', ref, '-V', f'gendb://{db}', '-L', intervals,
             '--include-non-variant-sites', 'true', '-O', d/'calls.vcf.gz'])


def partition(a, ref, sample_map, d, names, contigs, samples, java):
    d.mkdir(parents=True, exist_ok=True)
    result = d/'calls.bcf'; index = Path(str(result)+'.csi'); done = d/'COMPLETE'
    intervals = d/'regions.intervals'; expected = '\n'.join(names)+'\n'
    if intervals.exists():
        require(intervals.read_text() == expected, 'Partition interval mismatch')
    if done.exists():
        m = load(done); check(result, m['bcf']); check(index, m['index'])
        validate_vcf(a, result, samples, contigs)
        return result
    intervals.write_text(expected)
    vcf = d/'calls.vcf.gz'; corrected = d/'corrected.vcf.gz'
    if not (d/'GENOTYPED').exists():
        if (d/'database').exists():
            shutil.rmtree(d/'database')
        for p in (vcf, Path(str(vcf)+'.tbi')):
            p.unlink(missing_ok=True)
        (d/'tmp').mkdir(exist_ok=True)
        imp, gen = commands(a, ref, sample_map, d, java)
        run(*imp, log=d/'import.log'); run(*gen, log=d/'genotype.log')
        save(d/'GENOTYPED', {'sha256': digest(vcf)})
    check(vcf, load(d/'GENOTYPED')['sha256'])
    run(a.bcftools, 'view', '-Ou', '-o', os.devnull, vcf)
    require(sorted(capture(a.bcftools, 'query', '-l', vcf).splitlines()) == sorted(samples), 'Partition sample mismatch')
    run(a.bcftools, '+fill-tags', vcf, '-Oz', '-o', corrected, '--', '-t', 'AC,AN,AF')
    run(a.bcftools, 'index', '-f', '-t', corrected)
    run(a.gatk, '--java-options', java, 'ValidateVariants', '-R', ref, '-V', corrected,
        '--validation-type-to-exclude', 'IDS', '--validation-type-to-exclude', 'ALLELES', log=d/'revalidation.log')
    run(a.bcftools, 'view', '-Ob', '-o', result, corrected)
    run(a.bcftools, 'index', '-f', result)
    validate_vcf(a, result, samples, contigs)
    save(done, {'bcf': digest(result), 'index': digest(index)})
    if (d/'database').exists():
        shutil.rmtree(d/'database')
    corrected.unlink(); Path(str(corrected)+'.tbi').unlink()
    return result


def representation(a, vcf, contigs, out):
    """Report missing record-start positions (not deletion spans or callable bases)."""
    gaps = out/'metadata/missing_positions.bed'; stats = []
    with gaps.open('w') as f, subprocess.Popen([a.bcftools, 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\n', str(vcf)], stdout=subprocess.PIPE, text=True) as p:
        it = iter(p.stdout); line = next(it, None)
        for chrom, length in contigs:
            last = records = starts = invariant = 0
            while line and line.split('\t', 1)[0] == chrom:
                _, pos, ref, alt = line.rstrip('\n').split('\t'); pos = int(pos)
                require(last <= pos <= length and pos > 0, 'Invalid VCF coordinate order')
                records += 1; invariant += alt == '.'
                if pos > last:
                    if pos > last+1:
                        f.write(f'{chrom}\t{last}\t{pos-1}\n')
                    starts += 1; last = pos
                line = next(it, None)
            if last < length:
                f.write(f'{chrom}\t{last}\t{length}\n')
            stats.append(dict(contig=chrom, length=length, records=records, represented_positions=starts, missing_positions=length-starts, invariant_records=invariant))
        require(line is None and p.wait() == 0, 'VCF query failed or contigs out of order')
    write(out/'metadata/site_representation.tsv', list(stats[0]), stats)


def process(a, pop, selected, registry, variants, archives, row):
    sp, project, acc = pop['species'], pop['project'], pop['reference']
    require(re.fullmatch(r'[A-Za-z0-9_.-]+', sp) and sp not in ('.','..'), 'Unsafe species')
    expected = sorted(pop['samples'].split(';'))
    require(len(expected) == len(set(expected)) == int(pop['selected_samples']) and all(expected), 'Invalid selected population sample list')
    subset = {k[1]: v for k,v in selected.items() if k[0] == sp}
    require(set(subset) == set(expected) and all(v['project']==project and v['reference']==acc for v in subset.values()), 'Selected sample table mismatch')
    require(registry[(sp,)]['accession'] == acc, 'Registry accession mismatch')
    missing = [s for s in expected if any(t.get((sp,s),{}).get('status') not in OK for t in (variants, archives))]
    require(not missing, 'Incomplete population: '+','.join(missing))
    ref = Path(archives[(sp,expected[0])]['reference']).resolve()
    rm = load(ref.parent/'REFERENCE_COMPLETE'); rh = rm['sha256']['reference.fa']
    require(rm['accession'] == acc and (ref.parent/'accession.txt').read_text().strip()==acc, 'Reference accession mismatch')
    for name in ('reference.fa','reference.fa.fai','reference.dict'):
        check(ref.parent/name, rm['sha256'][name])
    contigs = [(x.split('\t')[0],int(x.split('\t')[1])) for x in Path(str(ref)+'.fai').read_text().splitlines()]
    require(contigs and sum(n for _,n in contigs)==rm['genome_bp'], 'Reference length mismatch')
    require(int(registry[(sp,)]['genome_bp']) == rm['genome_bp'], 'Registry genome length mismatch')
    row['reference_sha256'] = rh
    inputs = []
    for s in expected:
        ar, vr = archives[(sp,s)], variants[(sp,s)]
        require(ar['reference_accession']==vr['reference_accession']==acc and ar['reference_sha256']==rh, f'Reference mismatch: {s}')
        g, gi = Path(ar['gvcf']).resolve(), Path(ar['gvcf_index']).resolve()
        require(gi == Path(str(g)+'.tbi'), 'Unexpected GVCF index path')
        vm, cm = load(g.parent/'GVCF_COMPLETE'), load(g.parent/'CRAM_COMPLETE')
        vp, cp = vm['provenance'], cm['provenance']
        require(vp['reference']==acc and vp['reference_sha256']==rh and cp['species']==sp and cp['sample']==s and cp['reference_accession']==acc and cp['reference_sha256']==rh, 'Marker provenance mismatch')
        for key, path, value in [('gvcf_sha256',g,vm['gvcf_sha256']),('gvcf_index_sha256',gi,vm['index_sha256'])]:
            require(ar[key]==cp[key]==value, 'GVCF provenance mismatch'); check(path,value)
        for key, field in [('cram_sha256','cram'),('crai_sha256','crai')]:
            require(ar[key]==cm[key], 'CRAM provenance mismatch'); check(Path(ar[field]),ar[key])
        require(ar['vcf_sample']==s, 'Unexpected VCF sample identifier')
        validate_vcf(a,g,[s],contigs)
        inputs.append(dict(ar, gvcf=str(g), gvcf_index=str(gi)))
        row['processed_samples'] = len(inputs)
    out = (a.results/sp).resolve(); meta = out/'metadata'; work = out/'work/gatk'; vd = out/'variants'
    for d in (meta,work,vd): d.mkdir(parents=True,exist_ok=True)
    parts = groups(contigs); workers = min(a.workers,a.cpus); java = f'-Xmx{a.heap_gb}g -XX:ActiveProcessorCount={max(1,a.cpus//workers)}'
    provenance = dict(species=sp,project=project,reference=acc,reference_sha256=rh, samples=[(s['sample'],s['gvcf_sha256'],s['gvcf_index_sha256']) for s in inputs],groups=parts,java=java,gatk=capture(a.gatk,'--version'),bcftools=capture(a.bcftools,'--version'))
    # JSON round-trip normalizes tuples for exact rerun comparison.
    provenance = json.loads(json.dumps(provenance)); pp = meta/'joint_provenance.json'
    if pp.exists(): require(load(pp)==provenance,'Existing population provenance differs')
    else:
        require(not any(work.iterdir()) and not any(vd.iterdir()), 'Untracked existing outputs'); save(pp,provenance)
    rd = out/'reference'; rd.mkdir(exist_ok=True)
    for name in ('reference.fa','reference.fa.fai','reference.dict','accession.txt'):
        dest = rd/name
        if not dest.exists():
            dest.symlink_to(ref.parent/name)
        check(dest, digest(ref.parent/name))
    save(rd/'provenance.json',dict(source=str(ref),reference_sha256=rh,genome_bp=rm['genome_bp'],contigs=len(contigs)))
    sample_map = meta/'sample_map.tsv'; sample_map.write_text(''.join(f"{s['sample']}\t{s['gvcf']}\n" for s in inputs))
    save(meta/'validated_inputs.json',inputs); write(meta/'samples.tsv',list(inputs[0]),inputs)
    save(meta/'population.json',dict(species=sp,project=project,reference=str(ref),reference_accession=acc,genome_bp=rm['genome_bp'],contigs=len(contigs),n_samples=len(inputs),inputs=inputs))
    write(meta/'intervals.tsv',['partition','contig'],[dict(partition=i,contig=n) for i,g in enumerate(parts) for n in g])
    bcf = vd/'all_sites.bcf'; vcf = vd/'all_sites.vcf.gz'; bi = Path(str(bcf)+'.csi'); vi = Path(str(vcf)+'.csi'); done = meta/'JOINT_COMPLETE'
    files = [bcf,bi,vcf,vi]
    if done.exists():
        hashes=load(done)
        for p in files: check(p,hashes[p.name])
        validate_vcf(a,bcf,expected,contigs); validate_vcf(a,vcf,expected,contigs); status='EXISTING'
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results=list(pool.map(lambda item: partition(a,ref,sample_map,work/f'{item[0]:04d}',item[1],contigs,expected,java),enumerate(parts)))
        listing=work/'parts.txt'; listing.write_text('\n'.join(map(str,results))+'\n')
        run(a.bcftools,'concat','--threads',max(0,a.cpus-1),'-f',listing,'-Ob','-o',bcf)
        run(a.bcftools,'index','-f',bcf)
        run(a.bcftools,'view','-Oz','-o',vcf,bcf); run(a.bcftools,'index','-f',vcf)
        validate_vcf(a,bcf,expected,contigs); validate_vcf(a,vcf,expected,contigs)
        representation(a,vcf,contigs,out)
        save(done,{p.name:digest(p) for p in files}); status='COMPLETE'
    row.update(vcf=str(vcf),index=str(vi),bcf=str(bcf),bcf_index=str(bi),status=status)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name,default in [('selected-populations','metadata/selection/selected_populations.tsv'),('selected-samples','metadata/selection/selected_samples.tsv'),('registry','metadata/references/reference_registry.tsv'),('variant-status','metadata/variant_calling/variant_calling_status.tsv'),('archive-status','metadata/cram_archive/cram_archive_status.tsv'),('results','processed'),('out-dir','metadata/joint_genotyping')]:
        p.add_argument('--'+name,type=Path,default=Path(default))
    p.add_argument('--cpus',type=int,default=14); p.add_argument('--workers',type=int,default=4); p.add_argument('--heap-gb',type=int,default=10)
    p.add_argument('--gatk',default='gatk'); p.add_argument('--bcftools',default='bcftools'); a=p.parse_args()
    require(min(a.cpus,a.workers,a.heap_gb)>0,'Resources must be positive')
    pops=read(a.selected_populations,['species']); selected=read(a.selected_samples,['species','sample']); registry=read(a.registry,['species']); variants=read(a.variant_status,['species','sample']); archives=read(a.archive_status,['species','sample'])
    a.out_dir.mkdir(parents=True,exist_ok=True); rows=[]
    for pop in pops.values():
        row=dict(species=pop['species'],project=pop['project'],reference_accession=pop['reference'],expected_samples=pop['selected_samples'],processed_samples=0,error='')
        try: process(a,pop,selected,registry,variants,archives,row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        rows.append(row); write(a.out_dir/'joint_genotyping_status.tsv',FIELDS,rows)
        print(row['species'],row['status'],row['error'],flush=True)
    if not rows: write(a.out_dir/'joint_genotyping_status.tsv',FIELDS,[])
    return int(any(r['status']=='FAILED' for r in rows))


if __name__=='__main__':
    raise SystemExit(main())
