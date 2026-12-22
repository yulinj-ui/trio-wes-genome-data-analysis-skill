"""One-to-one interval concordance; descriptive metrics, no automatic clinical acceptance."""
from pathlib import Path
from .common import write_json


def load_intervals(path):
    rows=[]
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith('#'):continue
        f=line.split('\t')
        if len(f)<5:raise ValueError('Benchmark BED needs chrom,start,end,sample,type')
        r={'chrom':f[0],'start':int(f[1]),'end':int(f[2]),'sample':f[3],'type':f[4]}
        if r['start']<0 or r['end']<=r['start']:raise ValueError('Invalid BED interval')
        rows.append(r)
    return rows


def compare_intervals(truth, calls, reciprocal=.5):
    if not 0<reciprocal<=1:raise ValueError('reciprocal must be in (0,1]')
    edges={}
    for i,t in enumerate(truth):
        edges[i]=[]
        for j,c in enumerate(calls):
            if any(t[k]!=c[k] for k in ('chrom','sample','type')):continue
            n=max(0,min(t['end'],c['end'])-max(t['start'],c['start']))
            if n/(t['end']-t['start'])>=reciprocal and n/(c['end']-c['start'])>=reciprocal:edges[i].append(j)
    matched={}
    def augment(i,seen):
        for j in edges[i]:
            if j in seen:continue
            seen.add(j)
            if j not in matched or augment(matched[j],seen):matched[j]=i;return True
        return False
    for i in edges:augment(i,set())
    tp=len(matched);fp=len(calls)-tp;fn=len(truth)-tp
    return {'TP':tp,'FP':fp,'FN':fn,'precision':tp/(tp+fp) if tp+fp else None,'recall':tp/(tp+fn) if tp+fn else None,
            'matched_pairs':[{'truth':i,'call':j} for j,i in matched.items()],'reciprocal_overlap':reciprocal,
            'limits':'Interval metric only; INS/BND, UPD parent-of-origin, breakpoint precision and clinical sensitivity require separate benchmarks.'}
