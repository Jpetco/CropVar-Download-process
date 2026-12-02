#!/usr/bin/env python3
"""Read-only CropVAR scientific product audit; publish manifests and draft receipts."""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

OK = {'COMPLETE', 'EXISTING'}
TABLES = {'archive':'cram_archive/cram_archive_status.tsv', 'joint':'joint_genotyping/joint_genotyping_status.tsv', 'qc':'population_qc/population_qc_status.tsv', 'phase':'phasing/phasing_status.tsv', 'sv':'delly/delly_status.tsv', 'analysis':'population_analysis/population_analysis_status.tsv'}

def require(condition, message):
    if not condition: raise ValueError(message)

def load(p): return json.loads(Path(p).read_text())

def rows(p):
    with Path(p).open() as f: return list(csv.DictReader(f, delimiter='\t'))

def keyed(records, *keys):
    result = {}
    for r in records:
        k = tuple(r[x] for x in keys)
        require(k not in result, f'Duplicate key: {k}')
        result[k] = r
    return result

@lru_cache(maxsize=None)
def digest_cached(path, dev, ino, size, mtime, ctime):
    with open(path, 'rb') as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()

def digest(p):
    p = Path(p).resolve(); s = p.stat()
    h = digest_cached(str(p), s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
    t = p.stat(); require((s.st_size,s.st_mtime_ns,s.st_ctime_ns)==(t.st_size,t.st_mtime_ns,t.st_ctime_ns), f'File changed: {p}')
    return h

def atomic(p, text):
    p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=p.parent, delete=False) as f:
        f.write(text); name=f.name
    os.replace(name,p)

def write(p, records, fields):
    import io
    buf=io.StringIO(); w=csv.DictWriter(buf,fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(records); atomic(p,buf.getvalue())

def capture(*args): return subprocess.check_output(list(map(str,args)),text=True)

def dictionary(header, sam=False):
    result=[]
    for line in header.splitlines():
        if sam and line.startswith('@SQ\t'):
            d=dict(x.split(':',1) for x in line.split('\t')[1:]); result.append((d['SN'],int(d['LN'])))
        elif not sam and line.startswith('##contig=<'):
            n=re.search(r'(?:<|,)ID=([^,>]+)',line); l=re.search(r',length=(\d+)',line)
            require(n and l,'Invalid contig header'); result.append((n[1],int(l[1])))
    return result

class Audit:
    def __init__(self,a,sp,acc): self.a=a; self.sp=sp; self.acc=acc; self.files={}
    def file(self,p,category,expected=None,sample=''):
        p=Path(p).absolute(); require(p.is_file(),f'Missing file: {p}')
        h=digest(p); require(expected is None or h==expected,f'Checksum mismatch: {p}')
        self.files[str(p)]=dict(species=self.sp,sample=sample,category=category,path=str(p),format=''.join(p.suffixes),bytes=p.stat().st_size,sha256=h,reference_accession=self.acc,validation='CHECKSUM_VERIFIED' if expected else 'INVENTORIED')
        return h
    def mapping(self,root,m,category):
        require(isinstance(m,dict) and m,'Empty checksum marker')
        for n,h in sorted(m.items()):
            require(not Path(n).is_absolute() and '..' not in Path(n).parts and re.fullmatch('[0-9a-f]{64}',h or ''),'Invalid checksum entry')
            self.file(root/n,category,h)
    def marker(self,p,category):
        self.file(p,category); return load(p)
    def variant(self,p,idx,names,contigs,subset=False):
        require(Path(idx).resolve() in [Path(str(p)+x).resolve() for x in ('.csi','.tbi')], 'Unexpected index path')
        require(capture(self.a.bcftools,'query','-l',p).splitlines()==names,'Variant sample mismatch')
        header=dictionary(capture(self.a.bcftools,'view','-h',p))
        require((len(header)==len(dict(header)) and all(dict(contigs).get(k)==v for k,v in header)) if subset else header==contigs,'Variant dictionary mismatch')
        capture(self.a.bcftools,'view','-Ou','-o',os.devnull,p)
        return int(capture(self.a.bcftools,'index','-n',p))
    def reference(self,ref,registry):
        d=ref.parent; m=self.marker(d/'REFERENCE_COMPLETE','reference'); require(registry['accession']==self.acc==m['accession']==(d/'accession.txt').read_text().strip(),'Reference accession mismatch')
        self.mapping(d,m['sha256'],'reference'); self.file(d/'accession.txt','reference')
        for n in ('reference.fa','reference.fa.fai','reference.dict',*('reference.fa.'+x for x in ('amb','ann','bwt','pac','sa'))): require(n in m['sha256'],'Missing reference checksum')
        contigs=[(x.split('\t')[0],int(x.split('\t')[1])) for x in Path(str(ref)+'.fai').read_text().splitlines()]
        require(sum(n for _,n in contigs)==m['genome_bp']==int(registry['genome_bp']),'Reference size mismatch')
        require(dictionary((d/'reference.dict').read_text(),True)==contigs,'Reference dictionary mismatch')
        for p in sorted(d.iterdir()):
            if p.is_file() and str(p.absolute()) not in self.files: self.file(p,'reference')
        return m['sha256']['reference.fa'],contigs
    def archive(self,r,s,ref,rh,contigs):
        require(r['status'] in OK,'Archive not successful'); require(r['reference_accession']==self.acc and r['reference_sha256']==rh and r['vcf_sample']==s,'Archive identity mismatch')
        require(digest(r['reference'])==rh,'Archived reference mismatch')
        d=Path(r['cram']).parent; cm=self.marker(d/'CRAM_COMPLETE','archive'); vm=self.marker(d/'GVCF_COMPLETE','archive'); cp=cm['provenance']; vp=vm['provenance']
        require((cp['species'],cp['sample'],cp['reference_accession'],cp['reference_sha256'])==(self.sp,s,self.acc,rh),'CRAM provenance mismatch')
        require(vp['reference']==self.acc and vp['reference_sha256']==rh,'GVCF provenance mismatch')
        require(all(cp[k]==vp[k] for k in ('bam_sha256','bam_index_sha256')),'BAM provenance mismatch')
        checks={}
        for field,key,h in [('cram','cram_sha256',cm['cram_sha256']),('crai','crai_sha256',cm['crai_sha256']),('gvcf','gvcf_sha256',vm['gvcf_sha256']),('gvcf_index','gvcf_index_sha256',vm['index_sha256'])]:
            require(r[key]==h and (field not in ('gvcf','gvcf_index') or cp[key]==h),'Archive checksum provenance mismatch'); self.file(r[field],field,h,s); checks[Path(r[field]).name]=h
        manifest=dict((n.lstrip('*'),h) for h,n in (line.split(maxsplit=1) for line in (d/'archive.sha256').read_text().splitlines()))
        require(all(manifest.get(n)==h for n,h in checks.items()),'Archive checksum manifest mismatch')
        require((d/'reference.sha256').read_text().split()[0]==rh,'Archive reference checksum mismatch')
        for n in ('archive.sha256','reference.sha256','alignment.sha256','cram.sha256','cram_conversion.tsv'): self.file(d/n,'archive',sample=s)
        require(Path(r['crai']).resolve()==Path(r['cram']+'.crai').resolve(),'CRAI path mismatch')
        capture(self.a.samtools,'quickcheck','-v',r['cram']); header=capture(self.a.samtools,'view','-H','-T',ref,r['cram'])
        require(dictionary(header,True)==contigs,'CRAM dictionary mismatch')
        rg=[dict(x.split(':',1) for x in l.split('\t')[1:]) for l in header.splitlines() if l.startswith('@RG\t')]; require(rg and {x.get('SM') for x in rg}=={s},'CRAM sample mismatch')
        capture(self.a.samtools,'view','-c','-T',ref,r['cram'],contigs[0][0]); require(self.variant(r['gvcf'],r['gvcf_index'],[s],contigs)>0,'Empty GVCF')
        return {**r,'status':'COMPLETE'}

def stage(tables,name,sp,pop,rh):
    r=tables[name].get((sp,),{}); require(r.get('status') in OK,f'{name}: {r.get("status","MISSING")} {r.get("error","")}')
    require((r['project'],r['reference_accession'],r['reference_sha256'])==(pop['project'],pop['reference'],rh),f'{name} identity mismatch'); return r

def process(a,pop,selected,registry,tables,manifest):
    sp,acc=pop['species'],pop['reference']; require(re.fullmatch(r'[A-Za-z0-9_.-]+',sp) and sp not in ('.','..'),'Unsafe species'); audit=Audit(a,sp,acc); expected=sorted(pop['samples'].split(';')); errors=[]; samples=[]
    p=dict(species=sp,project=pop['project'],reference_accession=acc,selected_samples=len(expected),processed_samples=0,status='PARTIAL',phase_status='MISSING')
    def attempt(label,fn):
        try: return fn()
        except Exception as e: errors.append((label,str(e),isinstance(e,(FileNotFoundError,)) or 'Missing' in str(e) or 'MISSING' in str(e))); return None
    def inventory():
        require(len(expected)==len(set(expected))==int(pop['selected_samples']) and all(expected),'Invalid selected sample list')
        require(set(s for (x,s) in selected if x==sp)==set(expected),'Selected sample set mismatch')
        for s in expected:
            r=selected[sp,s]; require(r['project']==pop['project'] and r['reference']==acc,'Selection identity mismatch')
            m=[x for x in manifest if x['species']==sp and x['sample']==s]; require(m and all(x['bioproject']==pop['project'] for x in m),'Missing or inconsistent input manifest')
            require({x['filename'].rsplit('_',1)[0] for x in m}==set(r['runs'].split(';')),'Run manifest mismatch')
    attempt('selection',inventory)
    ref=next((Path(tables['archive'][sp,s]['reference']).resolve() for s in expected if tables['archive'].get((sp,s),{}).get('status') in OK), (a.references/sp/'reference.fa').resolve())
    rr=attempt('reference',lambda: audit.reference(ref,registry[sp,])); rh,contigs=rr or ('',[]); p.update(reference=str(ref),reference_sha256=rh,genome_bp=sum(n for _,n in contigs))
    for s in expected:
        base=dict(species=sp,sample=s,project=pop['project'],reference_accession=acc,runs=selected.get((sp,s),{}).get('runs',''),status='PARTIAL')
        r=tables['archive'].get((sp,s),{})
        result=attempt('sample '+s,lambda: audit.archive(r,s,ref,rh,contigs)) if rr and r.get('status') in OK else None
        if result:
            base.update(result); base.update({k+'_bytes':Path(result[k]).stat().st_size for k in ('cram','crai','gvcf','gvcf_index')}); p['processed_samples']+=1
        else: errors.append(('sample '+s,'Missing or unsuccessful verified archive',True))
        samples.append(base)
    def population():
        j=stage(tables,'joint',sp,pop,rh); b=Path(j['bcf']); out=b.parent.parent; meta=out/'metadata'; names=expected
        require(int(j['expected_samples'])==int(j['processed_samples'])==len(names),'Joint sample count mismatch')
        jm=audit.marker(meta/'JOINT_COMPLETE','joint'); audit.mapping(b.parent,jm,'joint')
        for k in ('bcf','bcf_index','vcf','index'):
            require(Path(j[k]).name in jm and Path(j[k]).parent.resolve()==b.parent.resolve(),'Joint path mismatch'); p[k]=j[k]
        jp=audit.marker(meta/'joint_provenance.json','joint'); pm=audit.marker(meta/'population.json','joint')
        require((jp['species'],jp['project'],jp['reference'],jp['reference_sha256'])==(sp,pop['project'],acc,rh),'Joint provenance mismatch')
        require((pm['species'],pm['project'],pm['reference_accession'],pm['n_samples'])==(sp,pop['project'],acc,len(names)),'Population metadata mismatch')
        require(jp['samples']==[[s,tables['archive'][sp,s]['gvcf_sha256'],tables['archive'][sp,s]['gvcf_index_sha256']] for s in names],'Joint sample provenance mismatch')
        for n in ('samples.tsv','sample_map.tsv','validated_inputs.json','intervals.tsv','site_representation.tsv','missing_positions.bed'): audit.file(meta/n,'joint')
        sm=rows(meta/'samples.tsv'); require([x['sample'] for x in sm]==names and [x['vcf_sample'] for x in sm]==names,'Sample table mismatch')
        require((meta/'sample_map.tsv').read_text().splitlines()==[f'{x["sample"]}\t{x["gvcf"]}' for x in sm],'Sample map mismatch')
        audit.variant(b,j['bcf_index'],names,contigs); audit.variant(j['vcf'],j['index'],names,contigs)
        q=stage(tables,'qc',sp,pop,rh); qm=audit.marker(out/'qc/QC_COMPLETE','qc'); audit.mapping(out,qm,'qc'); qp=load(out/'qc/provenance.json')
        require((qp['reference'],qp['accession'],qp['project'],qp['names'],qp['bcf'],qp['index'])==(rh,acc,pop['project'],names,jm[b.name],jm[b.name+'.csi']),'QC provenance mismatch')
        require(qp['archives']==[[s,tables['archive'][sp,s]['cram_sha256'],tables['archive'][sp,s]['crai_sha256']] for s in names],'QC archive set mismatch')
        def covered(path,m,root): require(str(Path(path).resolve().relative_to(root.resolve())) in m,'Output not covered by marker: '+str(path))
        for k in ('masked','recounted','filtered'):
            for field in (k,k+'_index'): covered(q[field],qm,out); p[field]=q[field]
            audit.variant(q[k],q[k+'_index'],names,contigs)
        for k in ('sample_qc','raw_stats','filtering_stats'): covered(q[k],qm,out); p[k]=q[k]
        p['coverage']=q['coverage']; require({x['sample'] for x in rows(q['sample_qc'])}==set(names),'Coverage sample mismatch')
        for s in names:
            for suffix in ('.per-base.bed.gz','.regions.bed.gz','.thresholds.bed.gz','.mosdepth.summary.txt'): covered(Path(q['coverage'])/s/(s+suffix),qm,out)
        def phase():
            r=tables['phase'].get((sp,),{}); p['phase_status']=r.get('status','MISSING')
            if r.get('status')=='SKIPPED':
                require((r['project'],r['reference_accession'],r['reference_sha256'])==(pop['project'],acc,rh),'Phase skip identity mismatch')
                require((len(names)<10 and r['error']=='Fewer than 10 individuals') or (r['error']=='No phaseable contigs' and [x['chrom'] for x in rows(out/'phased/chromosomes.tsv')]==[c for c,_ in contigs] and all(x['status']=='SKIPPED' and int(x['input_variants'])<2 for x in rows(out/'phased/chromosomes.tsv'))),'Unverified phase skip'); return
            if not r or r.get('status')=='FAILED': return # optional; visible in status
            r=stage(tables,'phase',sp,pop,rh); d=Path(r['phased']).parent; m=audit.marker(d/'PHASE_COMPLETE','phase')
            for path,key in [(r['phased'],'bcf'),(r['index'],'index'),(d/'provenance.json','provenance'),(d/'chromosomes.tsv','report')]: audit.file(path,'phase',m[key])
            pr=load(d/'provenance.json'); require((pr['reference'],pr['accession'],pr['project'],pr['names'],pr['input'])==(rh,acc,pop['project'],names,digest(q['filtered'])),'Phase provenance mismatch'); audit.variant(r['phased'],r['index'],names,contigs); p['phased']=r['phased']; p['phased_index']=r['index']
        attempt('phase',phase)
        def sv():
            r=stage(tables,'sv',sp,pop,rh); d=Path(r['sv']).parent; m=audit.marker(d/'DELLY_COMPLETE','sv'); audit.mapping(d,m,'sv'); pr=load(d/'provenance.json')
            require((pr['species'],pr['project'],pr['accession'],pr['reference'])==(sp,pop['project'],acc,rh),'DELLY provenance mismatch')
            require([(x['sample'],x['name'],x['sha'],x['index']) for x in pr['samples']]==[(s,s,tables['archive'][sp,s]['cram_sha256'],tables['archive'][sp,s]['crai_sha256']) for s in names],'DELLY sample mismatch')
            for k in ('sv','index','statistics'): covered(r[k],m,d)
            require(audit.variant(r['sv'],r['index'],names,contigs,subset=True)==int(r['population_sv']),'SV count mismatch'); p.update(sv=r['sv'],sv_index=r['index'],sv_statistics=r['statistics'])
        attempt('sv',sv)
        def analysis():
            r=stage(tables,'analysis',sp,pop,rh); m=audit.marker(meta/'ANALYSIS_COMPLETE','analysis'); audit.mapping(out,m['sha256'],'analysis'); pr=audit.marker(meta/'analysis_provenance.json','analysis')
            require(pr['index_sha256']==digest(q['filtered_index']) and pr==m['provenance'] and (pr['species'],pr['project'],pr['accession'],pr['reference_sha256'],pr['names'],pr['input_sha256'])==(sp,pop['project'],acc,rh,names,digest(q['filtered'])),'Analysis provenance mismatch')
            for k in ('windows','covariance','folded_sfs','heterozygosity','skipped_windows'): covered(r[k],m['sha256'],out); p[k]=r[k]
            require([x['sample'] for x in rows(r['heterozygosity'])]==names,'Heterozygosity sample mismatch'); require(all(int(r[k])==m['counts'][k] for k in ('analyzed_windows','skipped_window_count','analyzed_variants')),'Analysis counts mismatch'); p['pca_status']='COMPLETE' if int(r['analyzed_windows']) else 'SKIPPED'
        attempt('analysis',analysis)
    if rr: attempt('population',population)
    p['error']='; '.join(f'{k}: {v}' for k,v,_ in errors); p['status']='FAILED' if any(not missing for _,_,missing in errors) else 'PARTIAL' if errors else 'COMPLETE'
    return p,samples,list(audit.files.values())

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--metadata',type=Path,default=Path('metadata')); ap.add_argument('--references',type=Path,default=Path('references')); ap.add_argument('--out-dir',type=Path,default=Path('metadata/finalization')); ap.add_argument('--workers',type=int,default=4); ap.add_argument('--samtools',default='samtools'); ap.add_argument('--bcftools',default='bcftools'); a=ap.parse_args(); require(a.workers>0,'Workers must be positive')
    sel=a.metadata/'selection'; pops=keyed(rows(sel/'selected_populations.tsv'),'species'); selected=keyed(rows(sel/'selected_samples.tsv'),'species','sample'); registry=keyed(rows(a.metadata/'references/reference_registry.tsv'),'species'); manifest=rows(sel/'manifest.tsv')
    tables={k:keyed(rows(a.metadata/v) if (a.metadata/v).exists() else [],*(['species','sample'] if k=='archive' else ['species'])) for k,v in TABLES.items()}
    with ThreadPoolExecutor(max_workers=a.workers) as pool: results=list(pool.map(lambda p:process(a,p,selected,registry,tables,manifest),[pops[k] for k in sorted(pops)]))
    populations=[x[0] for x in results]; samples=[s for x in results for s in x[1]]; files=[f for x in results for f in x[2]]
    # Unique physical storage (hardlinks and symlinks collapse); content duplicates reported separately.
    physical={}; content={}
    for f in files:
        st=Path(f['path']).stat(); physical[st.st_dev,st.st_ino]=f['bytes']; content[f['sha256'],f['bytes']]=f['bytes']
    out=a.out_dir; out.mkdir(parents=True,exist_ok=True)
    receipts=[]
    for p,ss,ff in results:
        d=out/'populations'/p['species']; receipt=d/'DRAFT_COMPLETE'; checksum=''.join(f"{f['sha256']}  {f['path']}\n" for f in sorted(ff,key=lambda x:x['path']))
        if p['status']=='COMPLETE':
            if receipt.exists() and (d/'checksums.sha256').exists() and (d/'checksums.sha256').read_text()==checksum: p['status']='EXISTING'
            receipts.append((d,checksum))
        receipt.unlink(missing_ok=True)
    def emit(name,data,base): write(out/name,data,list(dict.fromkeys(base+[k for r in data for k in r])))
    emit('population_manifest.tsv',populations,['species','project','reference_accession','status']); emit('finalization_status.tsv',populations,['species','project','status','error']); emit('sample_manifest.tsv',samples,['species','sample','project','runs','status']); emit('file_manifest.tsv',files,['species','sample','category','path','format','bytes','sha256','reference_accession','validation'])
    good=[s for s in samples if s['status']=='COMPLETE']; summary=dict(selected_species=len(populations),completed_species=sum(p['status'] in OK for p in populations),incomplete_species=sum(p['status'] not in OK for p in populations),selected_samples=len(samples),processed_samples=len(good),crams=len(good),gvcfs=len(good),population_genotypes=sum(bool(p.get('bcf')) for p in populations),phased_populations=sum(bool(p.get('phased')) for p in populations),sv_populations=sum(bool(p.get('sv')) for p in populations),analysis_populations=sum(bool(p.get('folded_sfs')) for p in populations),physical_bytes=sum(physical.values()),unique_content_bytes=sum(content.values()),duplicate_content_bytes=sum(physical.values())-sum(content.values()),bam_to_cram_saved_bytes=sum(int(s['bam_bytes'])-int(s['cram_bytes']) for s in good),statuses=dict(Counter(p['status'] for p in populations)),phase_statuses=dict(Counter(p['phase_status'] for p in populations)))
    atomic(out/'workflow_summary.json',json.dumps(summary,indent=2)+'\n'); write(out/'workflow_summary.tsv',[dict(metric=k,value=json.dumps(v)) for k,v in summary.items()],['metric','value'])
    for d,checksum in receipts:
        atomic(d/'checksums.sha256',checksum); atomic(d/'DRAFT_COMPLETE','Draft computational products validated; not public release approval.\n')
    print(json.dumps(summary,indent=2)); return int(any(p['status'] not in OK for p in populations))

if __name__=='__main__': raise SystemExit(main())
