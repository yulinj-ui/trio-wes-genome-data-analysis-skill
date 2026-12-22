import json
import subprocess
from pathlib import Path
from .common import text_open, write_json
from .candidates import number


def interval_rows(fai, sex, capture=None):
    lengths={line.split('\t')[0]:int(line.split('\t')[1]) for line in Path(fai).read_text().splitlines()}
    ranges=[]
    if capture:
        for line in Path(capture).read_text().splitlines():
            if not line or line.startswith(('#','track','browser')):continue
            f=line.split();chrom,start,end=f[0],int(f[1]),int(f[2])
            if chrom not in lengths or start<0 or end>lengths[chrom] or end<=start:raise ValueError('Capture BED incompatible with reference')
            ranges.append((chrom,start,end))
    else:ranges=[(chrom,0,length) for chrom,length in lengths.items()]
    out={1:[],2:[]}
    for chrom,start,end in ranges:
        c=chrom.removeprefix('chr')
        segments=[]
        if c.isdigit() and 1<=int(c)<=22:segments=[(0,lengths[chrom],2)]
        elif c=='X':
            if sex=='XX':segments=[(0,lengths[chrom],2)]
            elif sex=='XY':segments=[(0,10000,1),(10000,2781479,2),(2781479,155701382,1),(155701382,156030895,2),(156030895,lengths[chrom],1)]
            else:raise ValueError('Unknown sex/ploidy')
        elif c=='Y' and sex=='XY':
            # GRCh38 Y PAR1/PAR2 omitted to avoid double representation with X PAR.
            segments=[(0,10000,1),(2781479,56887902,1),(57217415,lengths[chrom],1)]
        for a,b,p in segments:
            lo,hi=max(start,a),min(end,b)
            if lo<hi:out[p].append((chrom,lo,hi))
    # Merge overlapping capture intervals to avoid redundant traversal.
    order={c:i for i,c in enumerate(lengths)}
    for ploidy,values in out.items():
        merged=[]
        for chrom,a,b in sorted(values,key=lambda x:(order[x[0]],x[1])):
            if merged and merged[-1][0]==chrom and a<=merged[-1][2]:merged[-1]=(chrom,merged[-1][1],max(merged[-1][2],b))
            else:merged.append((chrom,a,b))
        out[ploidy]=merged
    return out


def filter_vcf(source, output, config):
    policy={'SNV':{'QD_min':2,'FS_max':60,'SOR_max':3,'MQ_min':40,'MQRankSum_min':-12.5,'ReadPosRankSum_min':-8},
            'INDEL':{'QD_min':2,'FS_max':200,'SOR_max':10,'ReadPosRankSum_min':-20}}
    for kind,values in config.get('site_filtering',{}).items():policy[kind].update(values)
    with text_open(source) as src,open(output,'w') as dst:
        for line in src:
            if line.startswith('#CHROM'):
                dst.write('##INFO=<ID=GF_FILTER,Number=A,Type=String,Description="Per-allele research hard-filter flags; not clinical classification">\n')
            if line.startswith('#'):dst.write(line);continue
            f=line.rstrip('\n').split('\t');info=dict(x.split('=',1) for x in f[7].split(';') if '=' in x)
            flags=[]
            for alt in f[4].split(','):
                kind='SNV' if len(f[3])==len(alt)==1 else 'INDEL';failed=[]
                for key,limit in policy[kind].items():
                    tag,op=key.rsplit('_',1);value=number(info.get(tag))
                    if value is None:
                        if tag in ('QD','FS'):failed.append(tag+'_missing')
                    elif (op=='min' and value<limit) or (op=='max' and value>limit):failed.append(tag+'_'+op)
                flags.append('&'.join(failed) or 'PASS')
            f[7]=('' if f[7]=='.' else f[7]+';')+'GF_FILTER='+','.join(flags)
            # Site FILTER is intentionally retained; GATK unfiltered '.' isn't assumed PASS.
            dst.write('\t'.join(f)+'\n')


def mask_genotypes(source, output, min_dp, min_gq):
    with text_open(source) as src,open(output,'w') as dst:
        for line in src:
            if line.startswith('#'):dst.write(line);continue
            f=line.rstrip().split('\t');keys=f[8].split(':');gi=keys.index('GT')
            for i in range(9,len(f)):
                vals=f[i].split(':');call=dict(zip(keys,vals))
                dp,gq=number(call.get('DP')),number(call.get('GQ'))
                if dp is None or gq is None or dp<min_dp or gq<min_gq or call.get('FT','.') not in ('.','PASS'):
                    vals[gi]='./.';f[i]=':'.join(vals)
            dst.write('\t'.join(f)+'\n')


def check_bam(bam, sample, reference, samtools, output):
    subprocess.run([samtools,'quickcheck','-v',bam],check=True)
    header=subprocess.check_output([samtools,'view','-H',bam],text=True)
    sms=set();sq={};sort=None
    for line in header.splitlines():
        vals=dict(p.split(':',1) for p in line.split('\t')[1:] if ':' in p)
        if line.startswith('@RG'):sms.add(vals.get('SM'))
        elif line.startswith('@SQ'):sq[vals['SN']]=int(vals['LN'])
        elif line.startswith('@HD'):sort=vals.get('SO')
    if sms!={sample}:raise ValueError(f'BAM SM mismatch: {sms} vs {sample}')
    if sort!='coordinate':raise ValueError('BAM must be coordinate sorted')
    lengths={l.split('\t')[0]:int(l.split('\t')[1]) for l in Path(reference+'.fai').read_text().splitlines()}
    if any(lengths.get(c)!=n for c,n in sq.items()) or not sq:raise ValueError('BAM/reference contigs incompatible')
    p=Path(bam)
    indexes=[Path(str(p)+'.bai'),p.with_suffix('.bai'),Path(str(p)+'.crai'),Path(str(p)+'.csi')]
    if not any(i.exists() for i in indexes):raise ValueError('Alignment index missing')
    write_json(output,{'sample_id':sample,'header_validated':True,'parentage_verified':False,'contamination_assessed':False})


def roh_bed(source, output):
    with open(source) as src,open(output,'w') as dst:
        dst.write('#chrom\tstart_0based\tend_exclusive\tsample\tmarkers\tquality\tinterpretation\n')
        for line in src:
            if line.startswith('RG\t'):
                f=line.rstrip().split('\t')
                if len(f)<8:raise ValueError('Unexpected bcftools ROH RG format')
                dst.write('\t'.join([f[2],str(int(f[3])-1),f[4],f[1],f[6],f[7],'ROH_candidate_not_UPD_diagnosis'])+'\n')
