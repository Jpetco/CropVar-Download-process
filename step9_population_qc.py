#!/usr/bin/env python3
"""CropVAR: original Mosdepth, population QC and BCFtools masking workflow."""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

OK = {'COMPLETE', 'EXISTING'}
SUFFIXES = ['.per-base.bed.gz', '.regions.bed.gz', '.thresholds.bed.gz', '.mosdepth.summary.txt']
FIELDS = 'species project reference_accession reference_sha256 sample_count reference coverage sample_qc raw_stats masked masked_index recounted recounted_index filtered filtered_index filtering_stats samples status error'.split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def check(p, expected):
    require(digest(p) == expected, f'Checksum mismatch: {p}')


def load(p):
    return json.loads(p.read_text())


def save(p, obj):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2) + '\n'); tmp.replace(p)


def read(p, keys):
    result = {}
    with open(p, newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            k = tuple(r[x] for x in keys)
            require(k not in result, f'Duplicate key {k}: {p}'); result[k] = r
    return result


def write(p, fields, rows):
    tmp = p.with_suffix(p.suffix + '.tmp')
    with tmp.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    tmp.replace(p)


def run(*args, log=None):
    cmd = list(map(str, args))
    print(*cmd, flush=True)
    if log:
        with open(log, 'w') as f:
            subprocess.run(cmd, stdout=f, check=True)
    else:
        subprocess.run(cmd, check=True)


def capture(*args):
    return subprocess.check_output(list(map(str, args)), text=True)


def dictionary(header, prefix):
    if prefix == 'VCF':
        return [(re.search(r'(?:<|,)ID=([^,>]+)', l)[1], int(re.search(r'(?:<|,)length=(\d+)', l)[1])) for l in header.splitlines() if l.startswith('##contig=<')]
    return [(dict(x.split(':',1) for x in l.split('\t')[1:])['SN'], int(dict(x.split(':',1) for x in l.split('\t')[1:])['LN'])) for l in header.splitlines() if l.startswith('@SQ\t')]


def validate_bcf(a, p, names, contigs):
    require(capture(a.bcftools, 'query', '-l', p).splitlines() == names, 'BCF sample order mismatch')
    require(dictionary(capture(a.bcftools, 'view', '-h', p), 'VCF') == contigs, 'BCF dictionary mismatch')
    run(a.bcftools, 'view', '-Ou', '-o', os.devnull, p)
    return int(capture(a.bcftools, 'index', '-n', p))


def coverage_command(a, ref, prefix, cram):
    return [a.mosdepth, '--threads', '1', '--fasta', ref, '--mapq', '20', '--by', '10000', '--thresholds', '1,5,10,20,30', prefix, cram]


def qc_commands(a, src, masked, recounted, filtered):
    t = str(max(0, a.cpus - 1)); b = a.bcftools
    return [[b, '+setGT', src, '--threads', t, '-Ob', '-o', masked, '--', '-t', 'q', '-n', '.', '-i', 'FMT/DP<5 | FMT/GQ<20'],
            [b, '+fill-tags', masked, '--threads', t, '-Ob', '-o', recounted, '--', '-t', 'AC,AN,AF,F_MISSING'],
            [b, 'view', '--threads', t, '-m2', '-M2', '-v', 'snps', '-i', 'AC>0 && AC<AN && F_MISSING<=0.2', '-Ob', '-o', filtered, recounted]]


def depth_row(sample, name, summary):
    total = next(l.split() for l in summary.read_text().splitlines() if l.split() and l.split()[0] == 'total')
    depth = float(total[3])
    require(0 <= depth < float('inf'), 'Invalid mean depth')
    return dict(sample=sample, vcf_sample=name, mean_depth=depth, status='REVIEW' if depth < 5 else 'PASS')


def verify_files(root, hashes):
    for name, h in hashes.items():
        check(root/name, h)


def coverage(a, out, ref, s):
    sample = s['sample']; d = out/'coverage'/sample; d.mkdir(parents=True, exist_ok=True)
    prefix = d/sample; done = d/'COMPLETE'
    if done.exists():
        verify_files(d, load(done))
    else:
        run(*coverage_command(a, ref, prefix, s['cram']), log=d/'mosdepth.log')
        for suffix in SUFFIXES:
            p = Path(str(prefix)+suffix); require(p.is_file() and p.stat().st_size, f'Missing coverage output: {p}')
        depth_row(sample, s['vcf_sample'], Path(str(prefix)+SUFFIXES[-1]))
        save(done, {p.name:digest(p) for p in d.glob(sample+'.*') if p.is_file()})
    return depth_row(sample, s['vcf_sample'], Path(str(prefix)+SUFFIXES[-1]))


def process(a, j, archives, row):
    sp = j['species']; acc = j['reference_accession']; rh = j['reference_sha256']
    require(j['status'] in OK, 'Joint genotyping not successful')
    src = Path(j['bcf']).resolve(); out = src.parent.parent; meta = out/'metadata'; vd = src.parent
    require(src.name == 'all_sites.bcf' and Path(j['bcf_index']).resolve() == Path(str(src)+'.csi'), 'Unexpected joint BCF paths')
    jm = load(meta/'JOINT_COMPLETE')
    for p in (src, Path(str(src)+'.csi')): check(p, jm[p.name])
    pop = load(meta/'population.json'); jp = load(meta/'joint_provenance.json')
    require(pop['species']==jp['species']==sp and pop['project']==jp['project']==j['project'] and pop['reference_accession']==jp['reference']==acc and jp['reference_sha256']==rh, 'Joint provenance mismatch')
    ref = (out/'reference/reference.fa').resolve(); rm = load(ref.parent/'REFERENCE_COMPLETE')
    require(rm['accession']==acc and rm['sha256']['reference.fa']==rh, 'Reference provenance mismatch')
    for n in ('reference.fa','reference.fa.fai','reference.dict'): check(ref.parent/n, rm['sha256'][n])
    contigs = [(l.split('\t')[0],int(l.split('\t')[1])) for l in Path(str(ref)+'.fai').read_text().splitlines()]
    require(sum(n for _,n in contigs)==rm['genome_bp'], 'Reference length mismatch')
    inputs = load(meta/'validated_inputs.json'); samples = [s['sample'] for s in inputs]
    require(len(samples)==len(set(samples))==int(j['expected_samples'])==int(j['processed_samples'])==pop['n_samples'] and set(samples)=={x[0] for x in jp['samples']}, 'Incomplete or inconsistent population')
    names = capture(a.bcftools,'query','-l',src).splitlines()
    require(len(names)==len(samples) and set(names)=={s['vcf_sample'] for s in inputs}, 'Population sample mismatch')
    count = validate_bcf(a,src,names,contigs)
    verified=[]
    for s in inputs:
        sample=s['sample']; require(re.fullmatch(r'[A-Za-z0-9_.-]+',sample) and sample not in ('.','..'), 'Unsafe sample name')
        ar=archives[(sp,sample)]
        require(ar['status'] in OK and ar['reference_accession']==acc and ar['reference_sha256']==rh and ar['vcf_sample']==s['vcf_sample'], 'Archive identity mismatch')
        cram=Path(ar['cram']).resolve(); crai=Path(ar['crai']).resolve(); cm=load(cram.parent/'CRAM_COMPLETE'); cp=cm['provenance']
        require(cp['species']==sp and cp['sample']==sample and cp['reference_accession']==acc and cp['reference_sha256']==rh, 'CRAM marker mismatch')
        require(crai==Path(str(cram)+'.crai'), 'Unexpected CRAI path')
        for k,p in [('cram_sha256',cram),('crai_sha256',crai)]:
            require(ar[k]==s[k]==cm[k], 'Archive checksum provenance mismatch'); check(p,ar[k])
        run(a.samtools,'quickcheck','-v',cram)
        header=capture(a.samtools,'view','-H','-T',ref,cram)
        require(dictionary(header,'SAM')==contigs,'CRAM dictionary mismatch')
        rg=[dict(x.split(':',1) for x in l.split('\t')[1:]) for l in header.splitlines() if l.startswith('@RG\t')]
        require(rg and {r.get('SM') for r in rg}=={sample}, 'CRAM sample mismatch')
        verified.append(dict(ar,cram=str(cram),crai=str(crai)))
    qc=out/'qc'; qc.mkdir(exist_ok=True); done=qc/'QC_COMPLETE'; pp=qc/'provenance.json'
    provenance=dict(reference=rh,accession=acc,project=j['project'],bcf=jm[src.name],index=jm[src.name+'.csi'],names=names,archives=[[s['sample'],s['cram_sha256'],s['crai_sha256']] for s in verified],bcftools=capture(a.bcftools,'--version'),mosdepth=capture(a.mosdepth,'--version'),samtools=capture(a.samtools,'--version'))
    masked,recounted,filtered=[vd/n for n in ('masked_all_sites.bcf','recounted_all_sites.bcf','filtered_snps.bcf')]
    if pp.exists(): require(load(pp)==provenance,'QC provenance changed; use a fresh output directory')
    else:
        require(not any(p.exists() for p in (masked,recounted,filtered,out/'coverage',done)), 'Untracked existing QC outputs'); save(pp,provenance)
    if done.exists():
        verify_files(out,load(done)); status='EXISTING'
    else:
        with ThreadPoolExecutor(max_workers=min(a.cpus,a.workers or max(1,a.cpus//2))) as pool:
            depths=list(pool.map(lambda s: coverage(a,out,ref,s),verified))
        write(qc/'sample_coverage.tsv',['sample','vcf_sample','mean_depth','status'],depths)
        (meta/'excluded_samples.tsv').write_text('sample\treason\n')
        run(a.bcftools,'stats','-s','-',src,log=qc/'raw_variant_stats.txt')
        stats=[]
        for cmd,p in zip(qc_commands(a,src,masked,recounted,filtered),(masked,recounted,filtered)):
            run(*cmd); run(a.bcftools,'index','-f',p)
            n=validate_bcf(a,p,names,contigs)
            require(n==count if p!=filtered else n<=count,'Unexpected record count')
            stats.append(dict(dataset=p.name,records=n))
        write(qc/'filtering_statistics.tsv',['dataset','records'],[dict(dataset=src.name,records=count)]+stats)
        for p in (recounted,filtered): run(a.bcftools,'stats','-s','-',p,log=qc/(p.stem+'_stats.txt'))
        files=[p for p in qc.iterdir() if p.is_file() and p!=done]+[meta/'excluded_samples.tsv']
        files += [q for p in (masked,recounted,filtered) for q in (p,Path(str(p)+'.csi'))]
        files += [p for p in (out/'coverage').rglob('*') if p.is_file()]
        save(done,{str(p.relative_to(out)):digest(p) for p in files}); status='COMPLETE'
    row.update(reference=str(ref),sample_count=len(samples),coverage=str(out/'coverage'),sample_qc=str(qc/'sample_coverage.tsv'),raw_stats=str(qc/'raw_variant_stats.txt'),masked=str(masked),masked_index=str(masked)+'.csi',recounted=str(recounted),recounted_index=str(recounted)+'.csi',filtered=str(filtered),filtered_index=str(filtered)+'.csi',filtering_stats=str(qc/'filtering_statistics.tsv'),samples=str(meta/'samples.tsv'),status=status)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--joint-status',type=Path,default=Path('metadata/joint_genotyping/joint_genotyping_status.tsv'))
    p.add_argument('--archive-status',type=Path,default=Path('metadata/cram_archive/cram_archive_status.tsv'))
    p.add_argument('--out-dir',type=Path,default=Path('metadata/population_qc'))
    p.add_argument('--cpus',type=int,default=14); p.add_argument('--workers',type=int,default=0,help='Coverage workers; 0 uses original CPUs/2')
    for tool in ('mosdepth','bcftools','samtools'): p.add_argument('--'+tool,default=tool)
    a=p.parse_args(); require(a.cpus>0 and a.workers>=0,'Invalid resource settings')
    archives=read(a.archive_status,['species','sample']); joints=read(a.joint_status,['species']); rows=[]; a.out_dir.mkdir(parents=True,exist_ok=True)
    for j in joints.values():
        row={k:j[k] for k in ('species','project','reference_accession','reference_sha256')}; row.update(error='',sample_count=j['expected_samples'])
        try: process(a,j,archives,row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        rows.append(row); write(a.out_dir/'population_qc_status.tsv',FIELDS,rows); print(row['species'],row['status'],row['error'],flush=True)
    if not rows: write(a.out_dir/'population_qc_status.tsv',FIELDS,[])
    return int(any(r['status']=='FAILED' for r in rows))


if __name__=='__main__':
    raise SystemExit(main())
