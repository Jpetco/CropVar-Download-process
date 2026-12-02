#!/usr/bin/env python3
"""CropVAR chromosome-level Beagle phasing; requires bcftools and Beagle."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from itertools import zip_longest
from collections import Counter

OK = {'COMPLETE', 'EXISTING'}
FIELDS = 'species project reference_accession reference_sha256 sample_count input phased index input_variants output_variants phased_chromosomes skipped_chromosomes status error'.split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def check(p, sha):
    require(digest(p) == sha, f'Checksum mismatch: {p}')


def load(p):
    return json.loads(p.read_text())


def save(p, data):
    tmp = p.with_suffix(p.suffix + '.tmp'); tmp.write_text(json.dumps(data, indent=2)+'\n'); tmp.replace(p)


def read(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(p, fields, rows):
    tmp = p.with_suffix(p.suffix+'.tmp')
    with tmp.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    tmp.replace(p)


def run(*cmd, log=None):
    cmd = list(map(str, cmd))
    if log:
        with open(log, 'a') as f:
            f.write('COMMAND: '+repr(cmd)+'\n'); f.flush()
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)
    else:
        subprocess.run(cmd, check=True)


def capture(*cmd):
    return subprocess.check_output(list(map(str, cmd)), text=True)


@contextmanager
def records(a, path, chrom=None):
    cmd = [a.bcftools, 'query'] + (['-r', chrom] if chrom is not None else []) + ['-f', '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n', str(path)]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    try:
        yield (line.rstrip('\n').split('\t') for line in p.stdout)
        require(p.wait() == 0, f'Query failed: {path}')
    finally:
        if p.poll() is None:
            p.kill(); p.wait()
        p.stdout.close()


def alleles(gt):
    return re.split(r'[/|]', gt)


def inspect_records(rows, names, chrom):
    n = 0
    for r in rows:
        require(len(r)==4+len(names) and r[0]==chrom, 'Unexpected record shape or contig')
        for gt in r[4:]:
            require(len(alleles(gt))==2, f'Non-diploid genotype: {chrom}:{r[1]} {gt}')
        n += 1
    return n


def compare(before, after, names):
    stats = Counter(input_variants=0, output_variants=0, input_missing=0, output_missing=0, input_phased=0, output_phased=0, inferred=0, unexpected_changes=0)
    for x,y in zip_longest(before,after):
        require(x is not None and y is not None and x[:4]==y[:4], 'Variant identity/order changed')
        require(len(x)==len(y)==4+len(names), 'Sample column mismatch')
        stats['input_variants']+=1; stats['output_variants']+=1
        for g,h in zip(x[4:],y[4:]):
            u,v=alleles(g),alleles(h)
            require(len(u)==len(v)==2, 'Non-diploid genotype')
            mi,mo='.' in u,'.' in v
            stats['input_missing']+=mi; stats['output_missing']+=mo
            stats['input_phased']+=not mi and '|' in g; stats['output_phased']+=not mo and '|' in h
            stats['inferred']+=mi and not mo
            changed = any(Counter(z for z in u if z!='.')[k]>Counter(v)[k] for k in set(u)-{'.'})
            stats['unexpected_changes']+=changed
            require(not changed, f'Called allele content changed: {x[:2]} {g} -> {h}')
            require(mo or '|' in h, 'Unphased called output genotype')
    return dict(stats)


def validate(a,p,names,contigs):
    require(capture(a.bcftools,'query','-l',p).splitlines()==names,'Sample order mismatch')
    header=capture(a.bcftools,'view','-h',p)
    observed=[]
    for l in header.splitlines():
        if l.startswith('##contig=<'):
            m=re.search(r'\bID=([^,>]+)',l); n=re.search(r'\blength=(\d+)',l)
            require(m and n,'Missing contig length'); observed.append([m[1],int(n[1])])
    require(observed==contigs,'Reference dictionary mismatch')
    return int(capture(a.bcftools,'index','-n',p).strip())


def beagle_command(a,vcf,prefix,threads):
    base=[a.java,f'-Xmx{a.heap_gb}g','-jar',str(a.jar)] if a.jar else [a.beagle,f'-Xmx{a.heap_gb}g']
    return base+[f'gt={vcf}',f'out={prefix}',f'nthreads={threads}','impute=false',f'seed={a.seed}']


def process(a,r,row):
    require(r['status'] in OK,'QC not complete')
    src=Path(r['filtered']).resolve(); out=src.parent.parent; meta=out/'metadata'; qc=out/'qc'
    idx=Path(str(src)+'.csi'); require(Path(r['filtered_index']).resolve()==idx,'Unexpected index')
    qm=load(qc/'QC_COMPLETE'); qp=load(qc/'provenance.json')
    for p in (src,idx,qc/'provenance.json'): check(p,qm[str(p.relative_to(out))])
    pop=load(meta/'population.json'); jp=load(meta/'joint_provenance.json'); jm=load(meta/'JOINT_COMPLETE')
    rh,acc=r['reference_sha256'],r['reference_accession']
    require(qp['reference']==jp['reference_sha256']==rh and qp['accession']==jp['reference']==pop['reference_accession']==acc,'Reference provenance mismatch')
    require(r['species']==pop['species']==jp['species'] and r['project']==qp['project']==jp['project']==pop['project'],'Population mismatch')
    require(qp['bcf']==jm['all_sites.bcf'] and qp['index']==jm['all_sites.bcf.csi'],'Joint provenance mismatch')
    ref=Path(r['reference']).resolve(); rm=load(ref.parent/'REFERENCE_COMPLETE'); fai=Path(str(ref)+'.fai')
    require(rm['accession']==acc and rm['sha256']['reference.fa']==rh,'Reference marker mismatch')
    check(ref,rh); check(fai,rm['sha256']['reference.fa.fai'])
    contigs=[[l.split('\t')[0],int(l.split('\t')[1])] for l in fai.read_text().splitlines()]
    names=qp['names']; samples=read(Path(r['samples']))
    require(len(names)==len(set(names))==len(samples)==int(r['sample_count'])==pop['n_samples'] and set(names)=={s['vcf_sample'] for s in samples} and {s['sample'] for s in samples}=={s[0] for s in jp['samples']},'Sample provenance mismatch')
    total=validate(a,src,names,contigs); row.update(input=str(src),input_variants=total)
    dest=out/'phased'; work=out/'work/beagle'; dest.mkdir(exist_ok=True); work.mkdir(parents=True,exist_ok=True)
    if len(names)<10:
        row.update(status='SKIPPED',error='Fewer than 10 individuals'); return
    workers=min(a.workers,a.cpus); threads=max(1,a.cpus//workers)
    # Capture the executable banner; historical version was not recorded.
    banner=subprocess.run([a.java,'-jar',str(a.jar)] if a.jar else [a.beagle],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True).stdout
    prov=dict(reference=rh,accession=acc,project=r['project'],names=names,input=digest(src),index=digest(idx),fai=digest(fai),seed=a.seed,heap=a.heap_gb,threads=threads,beagle=banner,jar_sha256=digest(a.jar) if a.jar else None,bcftools=capture(a.bcftools,'--version'))
    pp=dest/'provenance.json'; done=dest/'PHASE_COMPLETE'; final=dest/'phased.bcf'; fi=Path(str(final)+'.csi')
    if pp.exists(): require(load(pp)==prov,'Phasing provenance changed; use fresh directory')
    else:
        require(not any(work.iterdir()) and not any(dest.iterdir()),'Untracked phasing outputs'); save(pp,prov)
    def phase(task):
        i,(chrom,length)=task; prefix=work/f'{i:05d}'; part=prefix.with_suffix('.bcf'); pi=Path(str(part)+'.csi'); marker=prefix.with_suffix('.done')
        with records(a,src,chrom) as rr: n=inspect_records(rr,names,chrom)
        report=dict(chrom=chrom,input_variants=n,output_variants=0,status='SKIPPED',reason='Fewer than 2 SNPs')
        if n<2: return report,None
        if marker.exists():
            m=load(marker); check(part,m['bcf']); check(pi,m['index'])
        else:
            vcf=prefix.with_suffix('.vcf.gz'); phased=str(prefix)+'.phased'; fixed=Path(phased+'.header.vcf.gz')
            run(a.bcftools,'view','-r',chrom,'-Oz','-o',vcf,src)
            run(*beagle_command(a,vcf,phased,threads),log=prefix.with_suffix('.log'))
            run(a.bcftools,'reheader','-f',fai,'-o',fixed,phased+'.vcf.gz')
            run(a.bcftools,'view','-Ob','-o',part,fixed); run(a.bcftools,'index','-f',part)
        require(validate(a,part,names,contigs)==n,'Partition count mismatch')
        with records(a,src,chrom) as x, records(a,part) as y: stats=compare(x,y,names)
        if not marker.exists(): save(marker,dict(bcf=digest(part),index=digest(pi)))
        for suffix in ('.vcf.gz','.phased.vcf.gz','.phased.header.vcf.gz'):
            Path(str(prefix)+suffix).unlink(missing_ok=True)
        report.update(stats,status='PHASED',reason=''); return report,part
    def guarded(task):
        try: return phase(task)
        except Exception as e: return dict(chrom=task[1][0],status='FAILED',reason=str(e)),None
    with ThreadPoolExecutor(max_workers=workers) as pool: results=list(pool.map(guarded,enumerate(contigs)))
    reports=[x[0] for x in results]; parts=[x[1] for x in results if x[1] is not None]
    report_path=dest/'chromosomes.tsv'
    if done.exists():
        old=load(done); check(pp,old['provenance']); check(report_path,old['report'])
    fields='chrom input_variants output_variants input_missing output_missing input_phased output_phased inferred unexpected_changes status reason'.split()
    write(report_path,fields,reports)
    require(not any(x['status']=='FAILED' for x in reports),'Chromosome processing failed; see chromosomes.tsv')
    require(sum(x['input_variants'] for x in reports)==total,'Input partition count mismatch')
    row.update(phased_chromosomes=len(parts),skipped_chromosomes=len(contigs)-len(parts),output_variants=sum(x['output_variants'] for x in reports))
    if not parts:
        row.update(status='SKIPPED',error='No phaseable contigs'); return
    if done.exists():
        m=load(done); check(final,m['bcf']); check(fi,m['index']); status='EXISTING'
    else:
        listing=work/'parts.txt'; listing.write_text('\n'.join(map(str,parts))+'\n')
        tmp=work/'combined.bcf'; run(a.bcftools,'concat','-f',listing,'-Ob','-o',tmp); run(a.bcftools,'index','-f',tmp)
        require(validate(a,tmp,names,contigs)==row['output_variants'],'Final count mismatch')
        require(not final.exists() and not fi.exists(),'Untracked final outputs; manual review required')
        tmp.replace(final); Path(str(tmp)+'.csi').replace(fi); status='COMPLETE'
    require(validate(a,final,names,contigs)==row['output_variants'],'Final count mismatch')
    # Compare the concatenated stream to the ordered partition streams.
    def expected():
        for p in parts:
            with records(a,p) as rr: yield from rr
    with records(a,final) as rr:
        for x,y in zip_longest(expected(),rr): require(x==y,'Concatenation changed records or order')
    if not done.exists(): save(done,dict(bcf=digest(final),index=digest(fi),provenance=digest(pp),report=digest(report_path)))
    row.update(phased=str(final),index=str(fi),status=status,error='')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--qc-status',type=Path,default=Path('metadata/population_qc/population_qc_status.tsv'))
    p.add_argument('--out-dir',type=Path,default=Path('metadata/phasing'))
    p.add_argument('--seed',type=int,required=True,help='Original CONFIG random_seed (not included in archives)')
    p.add_argument('--cpus',type=int,default=14); p.add_argument('--workers',type=int,default=4); p.add_argument('--heap-gb',type=int,default=10)
    p.add_argument('--bcftools',default='bcftools'); p.add_argument('--beagle',default='beagle'); p.add_argument('--java',default='java'); p.add_argument('--jar',type=Path)
    a=p.parse_args(); require(min(a.cpus,a.workers,a.heap_gb)>0,'Invalid resources')
    rows=read(a.qc_status); require(len({r['species'] for r in rows})==len(rows),'Duplicate population')
    a.out_dir.mkdir(parents=True,exist_ok=True); results=[]
    for r in rows:
        row={k:r[k] for k in ('species','project','reference_accession','reference_sha256','sample_count')}
        try: process(a,r,row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        results.append(row); write(a.out_dir/'phasing_status.tsv',FIELDS,results); print(row['species'],row['status'],row.get('error',''),flush=True)
    if not rows: write(a.out_dir/'phasing_status.tsv',FIELDS,[])
    return int(any(r['status']=='FAILED' for r in results))


if __name__=='__main__':
    raise SystemExit(main())
