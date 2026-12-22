"""Interval-level integration preserves caller evidence and avoids inferred diagnoses."""
from pathlib import Path
from .candidates import read_vcf,genotype,number


def read_genes(path):
    regions={}
    if not path:return regions
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith('#'):continue
        f=line.split('\t')
        if len(f)<4:raise ValueError('Gene BED requires chrom,start,end,gene')
        start,end=int(f[1]),int(f[2])
        if start<0 or end<=start:raise ValueError('Invalid gene BED interval')
        regions.setdefault(f[0],[]).append((start,end,f[3]))
    return regions


def integrate(case, snvs, sv_paths, roh_paths):
    regions=read_genes(case.get('gene_bed'))
    events=[];links=[]
    for path in sv_paths:
        for r in read_vcf(path):
            end=number(r['info'].get('END'));kind=r['info'].get('SVTYPE')
            if kind is None and len(r['alts'])==1 and r['alts'][0].startswith('<'):kind=r['alts'][0].strip('<>')
            start=r['pos']-1
            # Breakends and insertions do not have a dosage interval inferred from a guessed END.
            end=int(end) if end is not None and end>=r['pos'] else None
            genes=sorted({g for a,b,g in regions.get(r['chrom'],[]) if end is not None and min(b,end)>max(a,start)})
            for sample,call in r['calls'].items():
                gt=genotype(call);cn=number(call.get('CN',call.get('RDCN')))
                if not any(x is not None and x>0 for x in gt) and cn in (None,2):continue
                event={'event_id':f"{case['build']}:{sample}:{r['chrom']}:{r['pos']}:{end}:{kind}:{Path(path).parent.name}",
                       'source':str(path),'sample':sample,'chrom':r['chrom'],'start_0based':start,'end_exclusive':end,'type':kind,
                       'copy_number':cn,'GT':call.get('GT'),'filter':r['filter'],'genes':genes,'info':r['info'],'format':call,
                       'classification':None,'status':'requires_review','gene_annotation_status':'available' if regions else 'unavailable'}
                events.append(event)
                if kind=='DEL' or (kind=='CNV' and cn is not None and cn<2 and r['chrom'].removeprefix('chr') not in ('X','Y')):
                    for snv in snvs:
                        if snv['proband']==sample and set(genes)&set(snv['genes']):
                            links.append({'sample':sample,'genes':sorted(set(genes)&set(snv['genes'])),'snv':snv['variant_id'],'cnv':event['event_id'],'phase':'unknown','status':'SNV_plus_CNV_candidate_pair_not_diagnosis'})
    rohs=[]
    for path in roh_paths:
        for line in Path(path).read_text().splitlines():
            if not line or line.startswith('#'):continue
            f=line.split('\t');chrom,start,end,sample=f[:4];start,end=int(start),int(end)
            rohs.append({'sample':sample,'chrom':chrom,'start_0based':start,'end_exclusive':end,'markers':f[4],'quality':f[5],
                         'candidate_variants':[s['variant_id'] for s in snvs if s['proband']==sample and s['chrom']==chrom and start<=s['pos']-1<end],
                         'UPD_status':'not_determined'})
    return {'cnv_sv':events,'snv_cnv_pairs':links,'roh':rohs,'limitations':['SV/CNV caller outputs retain uncertain breakpoints and filters.','Overlapping SNV/CNV does not establish trans phase.','ROH does not establish parent of origin.']}
