#!/usr/bin/env python3
"""CropVAR 07: verified, non-destructive CRAM conversion and local archival."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

FIELDS = 'species sample reference_accession reference_sha256 reference bam bam_index cram crai gvcf gvcf_index bam_bytes cram_bytes savings_pct seconds records alignment_sha256 bam_sha256 bam_index_sha256 cram_sha256 crai_sha256 gvcf_sha256 gvcf_index_sha256 directory vcf_sample archive_destination status error'.split()


def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(p):
    with p.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    result = {(r['species'], r['sample']): r for r in rows}
    require(len(result) == len(rows), 'Duplicate sample rows')
    return result


def write(p, fields, rows):
    with tempfile.NamedTemporaryFile(mode='w', dir=p.parent, delete=False) as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)
    os.replace(f.name, p)


def run(*args):
    return subprocess.check_output([str(x) for x in args], text=True)


def marker(p):
    return json.loads(p.read_text())


def check(p, expected):
    require(p.is_file() and p.stat().st_size > 0 and digest(p) == expected, f'Checksum mismatch or missing: {p}')


def header(a, p, ref, sample, contigs):
    h = run(a.samtools, 'view', '-H', '-T', ref, p)
    def tags(line):
        return dict(x.split(':', 1) for x in line.split('\t')[1:])
    sq = [tags(x) for x in h.splitlines() if x.startswith('@SQ\t')]
    rg = [tags(x) for x in h.splitlines() if x.startswith('@RG\t')]
    require([(x['SN'], int(x['LN'])) for x in sq] == contigs, 'Sequence dictionary mismatch')
    require(any(tags(x).get('SO') == 'coordinate' for x in h.splitlines() if x.startswith('@HD\t')), 'Not coordinate sorted')
    require(rg and all(x.get('SM') == sample for x in rg) and len({x['ID'] for x in rg}) == len(rg), 'Read group/sample mismatch')
    return sorted(rg, key=lambda x: x['ID'])


def records(a, p, ref):
    h = hashlib.sha256(); count = 0
    cmd = [a.samtools, 'view', '-@', str(a.validation_threads), '-T', str(ref), str(p)]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            fields = line.rstrip(b'\n').split(b'\t')
            require(len(fields) >= 11, 'Malformed SAM record')
            h.update(b'\t'.join(fields[:11] + sorted(fields[11:])) + b'\n'); count += 1
        require(proc.wait() == 0, 'SAM decoding failed')
    return count, h.hexdigest()


def validate_alignment(a, p, ref, sample, contigs):
    run(a.samtools, 'quickcheck', '-v', p)
    rg = header(a, p, ref, sample, contigs)
    run(a.samtools, 'view', '-T', ref, '-c', p, contigs[0][0])
    n, h = records(a, p, ref)
    return dict(records=n, alignment_sha256=h, read_groups=rg)


def command(a, ref, bam, cram):
    return [a.samtools, 'view', '-@', str(a.threads), '-C', '-T', str(ref), '--output-fmt-option', 'store_md=1', '--output-fmt-option', 'store_nm=1', '-o', str(cram), str(bam)]


def publish(src, dst):
    """Never replace a conflicting file; recover identical partial publication."""
    expected = digest(src)
    if dst.exists():
        check(dst, expected); return
    with tempfile.TemporaryDirectory(dir=dst.parent) as tmp:
        p = Path(tmp)/dst.name
        shutil.copyfile(src, p); check(p, expected)
        try:
            os.link(p, dst)
        except FileExistsError:
            check(dst, expected)
    check(dst, expected)


def archive(a, files, refdir, sp, sample):
    dest = a.archive_dir.resolve()
    target = dest/'results'/sp/sample
    refs = dest/'references'/sp
    target.mkdir(parents=True, exist_ok=True); refs.mkdir(parents=True, exist_ok=True)
    for p in sorted(refdir.iterdir()):
        if p.is_file() and p.name != 'REFERENCE_COMPLETE':
            publish(p, refs/p.name)
    publish(refdir/'REFERENCE_COMPLETE', refs/'REFERENCE_COMPLETE')
    for p in files:
        if p.name == 'reference.sha256':
            with tempfile.TemporaryDirectory(dir=target) as tmp:
                q = Path(tmp)/p.name
                q.write_text(f'{digest(refs / "reference.fa")}  {refs / "reference.fa"}\n')
                publish(q, target/p.name)
        else:
            publish(p, target/p.name)
    return target


def process(a, al, vc, row):
    sp, sample = row['species'], row['sample']
    require(all(x not in ('', '.', '..') and Path(x).name == x for x in (sp, sample)), 'Unsafe identifier')
    require(al['status'] in ('COMPLETE','EXISTING') and vc['status'] in ('COMPLETE','EXISTING'), 'Upstream status not successful')
    acc = al['reference_accession']; require(acc == vc['reference_accession'], 'Reference accession mismatch')
    bam, bai, gvcf, gi = (Path(x).resolve() for x in (al['bam'], al['index'], vc['gvcf'], vc['index']))
    require(Path(vc['bam']).resolve() == bam and bai == Path(str(bam)+'.bai') and gi == Path(str(gvcf)+'.tbi'), 'Input path mismatch')
    out = gvcf.parent
    require((bam.parent == out or not bam.exists()) and bam.name == sample+'.bam' and gvcf.name == sample+'.g.vcf.gz', 'Unexpected upstream layout')
    ref = (a.references/sp/'reference.fa').resolve(); rd = ref.parent
    rm = marker(rd/'REFERENCE_COMPLETE'); rh = rm['sha256']['reference.fa']
    require(rm['accession'] == acc == (rd/'accession.txt').read_text().strip(), 'Reference accession mismatch')
    for name in ('reference.fa','reference.fa.fai','reference.dict'):
        check(rd/name, rm['sha256'][name])
    contigs = [(x.split('\t')[0], int(x.split('\t')[1])) for x in Path(str(ref)+'.fai').read_text().splitlines()]
    require(contigs and sum(n for _, n in contigs) == rm['genome_bp'], 'Reference length mismatch')
    vm = marker(out/'GVCF_COMPLETE'); vp = vm['provenance']
    require(vp['reference'] == acc and vp['reference_sha256'] == rh, 'GVCF reference mismatch')
    check(gvcf, vm['gvcf_sha256']); check(gi, vm['index_sha256'])
    require(run(a.bcftools,'query','-l',gvcf).splitlines() == [sample], 'GVCF sample mismatch')
    require(int(run(a.bcftools,'index','-n',gvcf)) > 0, 'Empty GVCF index')
    run(a.bcftools,'view','-r',contigs[0][0],'-Ou','-o','/dev/null',gvcf)
    cram = out/(sample+'.cram'); crai = Path(str(cram)+'.crai'); cm = out/'CRAM_COMPLETE'
    prov = dict(species=sp,sample=sample,reference_accession=acc,reference_sha256=rh,bam_sha256=vp['bam_sha256'],bam_index_sha256=vp['bam_index_sha256'],gvcf_sha256=vm['gvcf_sha256'],gvcf_index_sha256=vm['index_sha256'])
    row.update(prov, reference=str(ref), bam=str(bam),bam_index=str(bai),cram=str(cram),crai=str(crai),gvcf=str(gvcf),gvcf_index=str(gi),directory=str(out),vcf_sample=sample)
    if bam.exists() or bai.exists():
        bm = marker(bam.parent/'BAM_COMPLETE'); bp = bm['provenance']
        require(bp['reference']==acc and bp['reference_sha256']==rh and bm['bam_sha256']==prov['bam_sha256'] and bm['index_sha256']==prov['bam_index_sha256'], 'BAM provenance mismatch')
        check(bam,prov['bam_sha256']); check(bai,prov['bam_index_sha256'])
    if cm.exists():
        old = marker(cm)
        require(old['provenance']==prov, 'Existing CRAM provenance mismatch')
        check(cram,old['cram_sha256']); check(crai,old['crai_sha256'])
        require(validate_alignment(a,cram,ref,sample,contigs)==old['decoded'], 'Existing CRAM decoded mismatch')
        if bam.exists():
            require(validate_alignment(a,bam,ref,sample,contigs)==old['decoded'], 'BAM/CRAM mismatch')
        status='EXISTING'
    else:
        require(bam.exists() and bai.exists(), 'Missing BAM or index for new conversion')
        require(not cram.exists() and not crai.exists(), 'Unmarked CRAM output: manual recovery required')
        start=time.monotonic()
        decoded=validate_alignment(a,bam,ref,sample,contigs)
        with tempfile.TemporaryDirectory(prefix='.cram-',dir=out) as tmp:
            stage=Path(tmp)/cram.name; si=Path(str(stage)+'.crai')
            subprocess.run(command(a,ref,bam,stage),check=True)
            run(a.samtools,'index','-@',a.threads,stage)
            require(si.is_file() and si.stat().st_size>0,'Missing CRAI')
            require(validate_alignment(a,stage,ref,sample,contigs)==decoded,'Decoded BAM/CRAM mismatch')
            old=dict(provenance=prov,decoded=decoded,bam_bytes=bam.stat().st_size,cram_bytes=stage.stat().st_size,seconds=time.monotonic()-start,cram_sha256=digest(stage),crai_sha256=digest(si),samtools_version=run(a.samtools,'--version').splitlines()[0])
            publish(stage,cram); publish(si,crai)
            require(validate_alignment(a,cram,ref,sample,contigs)==decoded,'Published CRAM mismatch')
            m=Path(tmp)/cm.name; m.write_text(json.dumps(old,indent=2)+'\n'); publish(m,cm)
        status='COMPLETE'
    row.update({k:old[k] for k in ('bam_bytes','cram_bytes','seconds','cram_sha256','crai_sha256')},records=old['decoded']['records'],alignment_sha256=old['decoded']['alignment_sha256'])
    row['savings_pct']=100*(1-row['cram_bytes']/row['bam_bytes'])
    texts={'reference.sha256':f'{rh}  {ref}\n','alignment.sha256':row['alignment_sha256']+'\n','cram.sha256':''.join(f'{digest(p)}  {p.name}\n' for p in (cram,crai)), 'archive.sha256':''.join(f'{digest(p)}  {p.name}\n' for p in (cram,crai,gvcf,gi)), 'cram_conversion.tsv':'sample\tbam_bytes\tcram_bytes\tsaved_bytes\tseconds\tvalidation\n'+f"{sample}\t{row['bam_bytes']}\t{row['cram_bytes']}\t{row['bam_bytes']-row['cram_bytes']}\t{row['seconds']}\tPASS\n"}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        for name,text in texts.items():
            p=Path(tmp)/name; p.write_text(text)
            if name=='reference.sha256' and (out/name).exists():
                require((out/name).read_text().split()[0]==rh,'Existing reference checksum conflict')
            else: publish(p,out/name)
    if a.archive_dir:
        target=archive(a,[cram,crai,gvcf,gi,out/'GVCF_COMPLETE',*(out/n for n in texts),cm],rd,sp,sample)
        row['archive_destination']=str(target)
        row.update(directory=str(target),cram=str(target/cram.name),crai=str(target/crai.name),gvcf=str(target/gvcf.name),gvcf_index=str(target/gi.name),reference=str(a.archive_dir.resolve()/'references'/sp/'reference.fa'))
    row['status']=status


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name,default in [('alignment-status','metadata/alignment/alignment_status.tsv'),('variant-status','metadata/variant_calling/variant_calling_status.tsv'),('references','references'),('out-dir','metadata/cram_archive')]:
        p.add_argument('--'+name,type=Path,default=Path(default))
    p.add_argument('--archive-dir',type=Path); p.add_argument('--threads',type=int,default=7); p.add_argument('--validation-threads',type=int,default=4)
    p.add_argument('--samtools',default='samtools'); p.add_argument('--bcftools',default='bcftools')
    a=p.parse_args(); require(a.threads>=0 and a.validation_threads>=0,'Negative threads')
    a.out_dir.mkdir(parents=True,exist_ok=True)
    al,vc=read(a.alignment_status),read(a.variant_status); rows=[]
    for sp,sample in sorted(al.keys()|vc.keys()):
        row=dict(species=sp,sample=sample,status='FAILED',error=''); rows.append(row)
        try: process(a,al[sp,sample],vc[sp,sample],row)
        except Exception as e: row.update(status='FAILED',error=str(e))
        print(sp,sample,row['status'],row['error'],flush=True)
        write(a.out_dir/'cram_archive_status.tsv',FIELDS,rows)
        write(a.out_dir/'compression_statistics.tsv','species sample bam_bytes cram_bytes savings_pct seconds records status'.split(),[r for r in rows if 'cram_bytes' in r])
    if not rows:
        write(a.out_dir/'cram_archive_status.tsv',FIELDS,[]); write(a.out_dir/'compression_statistics.tsv','species sample bam_bytes cram_bytes savings_pct seconds records status'.split(),[])
    return int(not rows or any(r['status']=='FAILED' for r in rows))


if __name__=='__main__':
    raise SystemExit(main())
