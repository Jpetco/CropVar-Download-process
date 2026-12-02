#!/usr/bin/env python3
"""CropVAR production DELLY discovery, merge and population genotyping."""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

OK = {'COMPLETE', 'EXISTING'}
FIELDS = 'species project reference_accession reference_sha256 expected_samples genotyped_samples candidate_sites population_sv sv index statistics status error'.split()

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


def command(a, ref, output, cram=None, sites=None, calls=None):
    if calls is not None:
        return [a.delly, 'merge', '-g', ref, '-o', output, *calls]
    return [a.delly, 'sr', '-h', '2', '--sex', 'none', '-g', ref, *(['-v', sites] if sites is not None else []), '-o', output, cram]


def merge_command(a, output, calls):
    return [a.bcftools, 'merge', '-m', 'none', '-Ob', '-o', output, *calls]


def index(p):
    return Path(str(p)+'.csi')


def validate(a, p, names, contigs):
    actual = capture(a.bcftools, 'query', '-l', p).splitlines()
    if names is not None:
        require(actual == names, f'Sample mismatch: {p}')
    header = dictionary(capture(a.bcftools, 'view', '-h', p), 'VCF')
    require(len(header)==len(dict(header)) and all(dict(contigs).get(k)==v for k,v in header), f'Dictionary mismatch: {p}')
    run(a.bcftools, 'view', '-Ou', '-o', os.devnull, p)
    return int(capture(a.bcftools, 'index', '-n', p))


def checkpoint(a, p, names, contigs, provenance, build):
    done = p.with_suffix('.done')
    if done.exists():
        m = load(done)
        require(m['provenance']==provenance, f'Changed provenance: {p}')
        check(p,m['bcf']); check(index(p),m['index'])
        return validate(a,p,names,contigs)
    # Unmarked files are never overwritten: they may be historical results.
    require(not p.exists() and not index(p).exists(), f'Untracked output: {p}')
    with tempfile.TemporaryDirectory(dir=p.parent, prefix='.delly-') as d:
        q=Path(d)/p.name
        cmd=build(q)
        with Path(str(p)+'.log').open('w') as log:
            log.write(repr(list(map(str,cmd)))+'\n'); log.flush()
            subprocess.run(list(map(str,cmd)),stdout=log,stderr=log,check=True)
        run(a.bcftools,'index','-f',q)
        n=validate(a,q,names,contigs)
        m=dict(provenance=provenance,bcf=digest(q),index=digest(index(q)),records=n)
        os.link(q,p); os.link(index(q),index(p)); save(done,m)
    return n


def statistics(a,p,dest):
    counts=Counter()
    with subprocess.Popen([a.bcftools,'query','-f','%INFO/SVTYPE\t%FILTER\n',str(p)],stdout=subprocess.PIPE,text=True) as proc:
        for line in proc.stdout:
            typ,filt=line.rstrip('\n').split('\t'); counts[typ,filt]+=1
        require(proc.wait()==0,'SV statistics query failed')
    write(dest,['svtype','filter','records'],[dict(svtype=t,filter=f,records=n) for (t,f),n in sorted(counts.items())])
    return sum(counts.values())


def process(a,q,j,archives,row):
    sp,acc,rh=q['species'],q['reference_accession'],q['reference_sha256']
    require(q['status'] in OK and j['status'] in OK,'Upstream QC or joint genotyping not successful')
    require(all(q[k]==j[k] for k in ('species','project','reference_accession','reference_sha256')),'Joint/QC identity mismatch')
    out=Path(q['samples']).resolve().parent.parent; meta=out/'metadata'
    qc=load(out/'qc/QC_COMPLETE'); check(out/'qc/provenance.json',qc['qc/provenance.json'])
    qp=load(out/'qc/provenance.json'); jp=load(meta/'joint_provenance.json'); pop=load(meta/'population.json')
    require(qp['reference']==rh and qp['accession']==acc and qp['project']==q['project'],'QC provenance mismatch')
    require(jp['species']==pop['species']==sp and jp['project']==pop['project']==q['project'] and jp['reference']==pop['reference_accession']==acc and jp['reference_sha256']==rh,'Population provenance mismatch')
    ref=Path(q['reference']).resolve(); rm=load(ref.parent/'REFERENCE_COMPLETE')
    require(rm['accession']==acc and rm['sha256']['reference.fa']==rh,'Reference provenance mismatch')
    for n in ('reference.fa','reference.fa.fai','reference.dict'): check(ref.parent/n,rm['sha256'][n])
    contigs=[(l.split('\t')[0],int(l.split('\t')[1])) for l in Path(str(ref)+'.fai').read_text().splitlines()]
    require(contigs and sum(n for _,n in contigs)==rm['genome_bp'],'Reference length mismatch')
    inputs=load(meta/'validated_inputs.json'); samples=[s['sample'] for s in inputs]; names=[s['vcf_sample'] for s in inputs]
    require(len(samples)==len(set(samples))==len(set(names))==int(q['sample_count'])==int(j['expected_samples'])==int(j['processed_samples'])==pop['n_samples'] and samples,'Incomplete population')
    require(set(samples)=={x[0] for x in jp['samples']} and set(names)==set(qp['names']),'Sample-set mismatch')
    require({(s['sample'],s['vcf_sample']) for s in read(Path(q['samples']),['sample']).values()}==set(zip(samples,names)),'Sample table mismatch')
    verified=[]
    for s in inputs:
        sample=s['sample']; require(re.fullmatch(r'[A-Za-z0-9_.-]+',sample) and sample not in ('.','..'),'Unsafe sample identifier')
        ar=archives[(sp,sample)]; require(ar['status'] in OK and ar['reference_accession']==acc and ar['reference_sha256']==rh and ar['vcf_sample']==s['vcf_sample'],'Archive identity mismatch')
        cram=Path(ar['cram']).resolve(); crai=Path(ar['crai']).resolve(); cm=load(cram.parent/'CRAM_COMPLETE'); cp=cm['provenance']
        require(cp['species']==sp and cp['sample']==sample and cp['reference_accession']==acc and cp['reference_sha256']==rh,'CRAM marker mismatch')
        require(crai==Path(str(cram)+'.crai'),'Unexpected CRAI path')
        for k,p in [('cram_sha256',cram),('crai_sha256',crai)]:
            require(ar[k]==s[k]==cm[k],'CRAM checksum provenance mismatch'); check(p,ar[k])
        run(a.samtools,'quickcheck','-v',cram)
        header=capture(a.samtools,'view','-H','-T',ref,cram)
        require(dictionary(header,'SAM')==contigs,'CRAM dictionary mismatch')
        rg=[dict(x.split(':',1) for x in l.split('\t')[1:]) for l in header.splitlines() if l.startswith('@RG\t')]
        require(rg and {r.get('SM') for r in rg}=={s['vcf_sample']},'CRAM sample mismatch')
        run(a.samtools,'view','-c','-T',ref,cram,contigs[0][0],log=os.devnull)
        verified.append(dict(sample=sample,name=s['vcf_sample'],cram=str(cram),sha=ar['cram_sha256'],index=ar['crai_sha256']))
    require({tuple(x) for x in qp['archives']}=={(s['sample'],s['sha'],s['index']) for s in verified},'QC archive set mismatch')
    work=out/'work/delly'; dest=out/'structural_variants'; work.mkdir(parents=True,exist_ok=True); dest.mkdir(exist_ok=True)
    prov=dict(species=sp,project=q['project'],accession=acc,reference=rh,samples=verified,delly=capture(a.delly,'--version'),bcftools=capture(a.bcftools,'--version'),samtools=capture(a.samtools,'--version'),parameters=['sr','-h','2','--sex','none','merge','-m','none'])
    pp=dest/'provenance.json'; final=dest/'delly.bcf'; done=dest/'DELLY_COMPLETE'; stats=dest/'sv_statistics.tsv'
    if pp.exists(): require(load(pp)==prov,'Changed DELLY provenance')
    else:
        require(not any(work.iterdir()) and not any(dest.iterdir()),'Untracked DELLY outputs'); save(pp,prov)
    def stage(s,sites=None):
        p=work/(s['sample']+('.discovery.bcf' if sites is None else '.genotyped.bcf'))
        key=dict(population=prov,stage='discovery' if sites is None else 'genotyping',sample=s['sample'],sites=None if sites is None else digest(sites))
        checkpoint(a,p,[s['name']],contigs,key,lambda target: command(a,ref,target,cram=s['cram'],sites=sites))
        return p
    with ThreadPoolExecutor(max_workers=min(a.cpus,a.workers)) as pool:
        calls=list(pool.map(stage,verified))
        sites=work/'candidate_sites.bcf'
        n=checkpoint(a,sites,None,contigs,dict(population=prov,discovery=[digest(p) for p in calls]),lambda target: command(a,ref,target,calls=calls))
        row['candidate_sites']=n
        # Retain the original genotyping and merge even for zero candidates.
        genotyped=list(pool.map(lambda s:stage(s,sites),verified))
    row['genotyped_samples']=len(genotyped)
    existing=done.exists()
    count=checkpoint(a,final,names,contigs,dict(population=prov,genotyped=[digest(p) for p in genotyped]),lambda target:merge_command(a,target,genotyped))
    if existing:
        m=load(done)
        for p in (final,index(final),stats,pp): check(p,m[p.name])
    else:
        require(statistics(a,final,stats)==count,'SV statistics count mismatch')
        save(done,{p.name:digest(p) for p in (final,index(final),stats,pp)})
    row.update(population_sv=count,sv=str(final),index=str(index(final)),statistics=str(stats),status='EXISTING' if existing else 'COMPLETE',error='')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name,default in [('qc-status','metadata/population_qc/population_qc_status.tsv'),('joint-status','metadata/joint_genotyping/joint_genotyping_status.tsv'),('archive-status','metadata/cram_archive/cram_archive_status.tsv'),('out-dir','metadata/delly')]: p.add_argument('--'+name,type=Path,default=Path(default))
    for tool in ('delly','bcftools','samtools'): p.add_argument('--'+tool,default=tool)
    p.add_argument('--cpus',type=int,default=14); p.add_argument('--workers',type=int,default=7)
    a=p.parse_args(); require(a.cpus>0 and a.workers>0,'Invalid CPU settings')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
    archives=read(a.archive_status,['species','sample']); joints=read(a.joint_status,['species']); qcs=read(a.qc_status,['species']); rows=[]
    a.out_dir.mkdir(parents=True,exist_ok=True)
    for k,q in qcs.items():
        row={x:q[x] for x in ('species','project','reference_accession','reference_sha256')}; row.update(expected_samples=q['sample_count'],genotyped_samples=0)
        try: process(a,q,joints[k],archives,row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        rows.append(row); write(a.out_dir/'delly_status.tsv',FIELDS,rows); print(row['species'],row['status'],row['error'],flush=True)
    if not rows: write(a.out_dir/'delly_status.tsv',FIELDS,[])
    return int(any(r['status']=='FAILED' for r in rows))


if __name__=='__main__':
    raise SystemExit(main())
