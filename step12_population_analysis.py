#!/usr/bin/env python3
"""CropVAR original local PCA and SNP statistics; NumPy, pandas, pysam, pyarrow."""
import argparse, csv, hashlib, json, os, tempfile, zipfile
from pathlib import Path
from collections import Counter
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

OK={'COMPLETE','EXISTING'}
WINDOW=100000
MIN_SNPS=30
MIN_SAMPLES=10
FIELDS='species project reference_accession reference_sha256 sample_count input windows covariance folded_sfs heterozygosity skipped_windows analyzed_windows skipped_window_count analyzed_variants status error'.split()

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


def inputs(r):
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
    return src,out,contigs,names,rh,acc


def dosage(gt):
    # Preserve original order: missing alleles are handled before ploidy.
    if gt is None or any(a is None for a in gt):
        return np.nan
    require(len(gt)==2, 'Non-diploid genotype')
    return sum(gt)


def calculate(rows):
    if len(rows)<MIN_SNPS:
        return None, 'TOO_FEW_SNPS'
    x=np.asarray(rows,dtype=np.float32).T
    means=np.nanmean(x,axis=0)
    x=np.where(np.isnan(x),means,x)
    x-=x.mean(axis=0)
    scale=x.std(axis=0)
    keep=scale>0
    if keep.sum()<MIN_SNPS:
        return None,'TOO_FEW_VARIABLE_SNPS'
    x=x[:,keep]/scale[keep]
    cov=x@x.T/x.shape[1]
    values,vectors=np.linalg.eigh(cov)
    order=np.argsort(values)[::-1][:3]
    matrix=(vectors[:,order]*np.maximum(values[order],0))@vectors[:,order].T
    return (int(keep.sum()),float(values[order[0]]),float(values[order[1]]),matrix),''


def accumulate(gts,names,called,heterozygous,sfs):
    ac=an=0
    for name,gt in zip(names,gts):
        if gt is None or any(a is None for a in gt):
            continue
        require(len(gt)==2,'Non-diploid genotype')
        called[name]+=1
        heterozygous[name]+=int(gt[0]!=gt[1])
        ac+=sum(gt); an+=len(gt)
    if 0<ac<an:
        sfs[an,min(ac,an-ac)]+=1


def analyze(src,contigs,names,stage):
    import pandas as pd
    import pysam
    pca=stage/'local_pca'; stats=stage/'population_statistics'
    pca.mkdir(); stats.mkdir()
    called=Counter(); het=Counter(); sfs=Counter(); count=0
    summaries=[]; skipped=[]
    # Stream one window at a time. Spool matrices to disk, then package as
    # the original NPZ arrays without retaining the whole genome in RAM.
    raw=stage/'matrices.raw'
    with raw.open('wb') as spool, pysam.VariantFile(str(src)) as f:
        require(list(f.header.samples)==names,'BCF sample order mismatch')
        require([(c,f.header.contigs[c].length) for c in f.header.contigs]==[tuple(c) for c in contigs],'BCF dictionary mismatch')
        for chrom,length in contigs:
            current=0; rows=[]
            def finish(start):
                result,reason=calculate(rows) if len(names)>=MIN_SAMPLES else (None,'TOO_FEW_SAMPLES')
                if result is None:
                    skipped.append(dict(chrom=chrom,start=start,end=start+WINDOW,snps=len(rows),reason=reason)); return
                n,v1,v2,m=result
                summaries.append(dict(chrom=chrom,start=start,end=start+WINDOW,snps=n,pc1_variance=v1,pc2_variance=v2))
                spool.write(np.asarray(m,dtype=np.float32).tobytes())
            for r in f.fetch(chrom):
                start=(r.pos-1)//WINDOW*WINDOW
                require(current<=start<length,'Unexpected position/order')
                while current<start:
                    finish(current); rows=[]; current+=WINDOW
                gts=[r.samples[n].get('GT') for n in names]
                accumulate(gts,names,called,het,sfs); count+=1
                rows.append([dosage(gt) for gt in gts])
            while current<length:
                finish(current); rows=[]; current+=WINDOW
    pd.DataFrame(summaries,columns=['chrom','start','end','snps','pc1_variance','pc2_variance']).to_parquet(pca/'windows.parquet',index=False)
    shape=(len(summaries),len(names),len(names)) if summaries else (0,)
    matrix=np.memmap(raw,dtype=np.float32,mode='r',shape=shape) if summaries else np.asarray([],dtype=np.float32)
    np.savez_compressed(pca/'covariance.npz',covariance=matrix,samples=np.asarray(names))
    del matrix; raw.unlink()
    write(pca/'skipped_windows.tsv',['chrom','start','end','snps','reason'],skipped)
    if len(names)<MIN_SAMPLES: (pca/'SKIPPED').write_text('Insufficient population sample size\n')
    write(stats/'folded_sfs.tsv',['called_chromosomes','minor_allele_count','sites'],[dict(called_chromosomes=an,minor_allele_count=mac,sites=n) for (an,mac),n in sorted(sfs.items())])
    write(stats/'heterozygosity.tsv',['sample','called_snps','heterozygous_snps','snp_heterozygosity'],[dict(sample=n,called_snps=called[n],heterozygous_snps=het[n],snp_heterozygosity=het[n]/max(1,called[n])) for n in names])
    return dict(analyzed_windows=len(summaries),skipped_window_count=len(skipped),analyzed_variants=count)


def process(r,row):
    import pandas, pysam, pyarrow
    src,out,contigs,names,rh,acc=inputs(r)
    provenance=dict(input_sha256=digest(src),index_sha256=digest(Path(str(src)+'.csi')),reference_sha256=rh,accession=acc,project=r['project'],species=r['species'],names=names,numpy=np.__version__,pandas=pandas.__version__,pysam=pysam.__version__,pyarrow=pyarrow.__version__)
    done=out/'metadata/ANALYSIS_COMPLETE'; pp=out/'metadata/analysis_provenance.json'
    if pp.exists(): require(load(pp)==provenance,'Analysis provenance changed')
    else:
        require(not done.exists(),'Untracked completion marker'); save(pp,provenance)
    if done.exists():
        marker=load(done)
        require(marker['provenance']==provenance,'Completion provenance mismatch')
        for name,sha in marker['sha256'].items(): check(out/name,sha)
        counts=marker['counts']; status='EXISTING'
    else:
        with tempfile.TemporaryDirectory(prefix='.analysis-',dir=out) as tmp:
            stage=Path(tmp); counts=analyze(src,contigs,names,stage)
            files={str(p.relative_to(stage)):digest(p) for p in stage.rglob('*') if p.is_file()}
            # Refuse conflicting existing files; identical partial publication can resume.
            for name,sha in files.items():
                dest=out/name
                if dest.exists(): check(dest,sha)
            for name in files:
                dest=out/name; dest.parent.mkdir(parents=True,exist_ok=True)
                if not dest.exists(): os.link(stage/name,dest)
            save(done,dict(provenance=provenance,sha256=files,counts=counts)); status='COMPLETE'
    row.update(input=str(src),windows=str(out/'local_pca/windows.parquet'),covariance=str(out/'local_pca/covariance.npz'),skipped_windows=str(out/'local_pca/skipped_windows.tsv'),folded_sfs=str(out/'population_statistics/folded_sfs.tsv'),heterozygosity=str(out/'population_statistics/heterozygosity.tsv'),status=status,**counts)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--qc-status',type=Path,default=Path('metadata/population_qc/population_qc_status.tsv'))
    p.add_argument('--out-dir',type=Path,default=Path('metadata/population_analysis'))
    p.add_argument('--cpus',type=int,default=1,help='Reserved resource limit; analysis streams serially with one BLAS thread')
    a=p.parse_args(); require(a.cpus>0,'Invalid CPU count')
    rows=read(a.qc_status); require(len({r['species'] for r in rows})==len(rows),'Duplicate population')
    a.out_dir.mkdir(parents=True,exist_ok=True); result=[]
    for r in rows:
        row={k:r[k] for k in ('species','project','reference_accession','reference_sha256','sample_count')}; row['error']=''
        try: process(r,row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        result.append(row); write(a.out_dir/'population_analysis_status.tsv',FIELDS,result)
        print(row['species'],row['status'],row['error'],flush=True)
    if not result: write(a.out_dir/'population_analysis_status.tsv',FIELDS,[])
    return int(any(r['status']=='FAILED' for r in result))

if __name__=='__main__': raise SystemExit(main())
