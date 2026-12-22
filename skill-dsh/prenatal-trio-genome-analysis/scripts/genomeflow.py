#!/usr/bin/env python3
import argparse
import json
import subprocess
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from genomeflow.common import load_case, read_json, write_json
from genomeflow.candidates import extract
from genomeflow.resources import audit
from genomeflow.dbnsfp import annotate as annotate_dbnsfp
from genomeflow.workflow import plan, run
from genomeflow.transforms import interval_rows, filter_vcf, mask_genotypes, check_bam, roh_bed
from genomeflow.reporting import report
from genomeflow.benchmark import load_intervals, compare_intervals


def main():
    p=argparse.ArgumentParser(description='WES/WGS research workflow; explicit module/validation status')
    sub=p.add_subparsers(dest='command',required=True)
    for name in ('plan','run'):
        s=sub.add_parser(name);s.add_argument('--case',required=True);s.add_argument('--out')
    s=sub.add_parser('resources');s.add_argument('--manifest',required=True);s.add_argument('--out',required=True);s.add_argument('--full',action='store_true')
    s=sub.add_parser('candidates');s.add_argument('--case',required=True);s.add_argument('--vcf',required=True);s.add_argument('--out',required=True);s.add_argument('--gnotate-applied',action='store_true');s.add_argument('--dbnsfp-evidence')
    s=sub.add_parser('annotate-dbnsfp');s.add_argument('--input',required=True);s.add_argument('--database',required=True);s.add_argument('--out',required=True);s.add_argument('--tabix',default='tabix');s.add_argument('--build',default='GRCh38');s.add_argument('--version',default='5.4a');s.add_argument('--batch-size',type=int,default=500)
    s=sub.add_parser('intervals');s.add_argument('--fai',required=True);s.add_argument('--sex',choices=['XX','XY'],required=True);s.add_argument('--capture');s.add_argument('--diploid',required=True);s.add_argument('--haploid',required=True)
    s=sub.add_parser('filter-vcf');s.add_argument('--input',required=True);s.add_argument('--out',required=True);s.add_argument('--policy',required=True)
    s=sub.add_parser('mask-genotypes');s.add_argument('--input',required=True);s.add_argument('--out',required=True);s.add_argument('--min-dp',type=int,required=True);s.add_argument('--min-gq',type=int,required=True)
    s=sub.add_parser('check-bam');s.add_argument('--bam',required=True);s.add_argument('--reference',required=True);s.add_argument('--sample',required=True);s.add_argument('--samtools',default='samtools');s.add_argument('--out',required=True)
    s=sub.add_parser('hc');s.add_argument('--gatk',required=True);s.add_argument('--reference',required=True);s.add_argument('--bam',required=True);s.add_argument('--intervals',required=True);s.add_argument('--ploidy',required=True);s.add_argument('--out',required=True)
    s=sub.add_parser('roh-bed');s.add_argument('--input',required=True);s.add_argument('--out',required=True)
    s=sub.add_parser('report');s.add_argument('--run-dir',required=True)
    s=sub.add_parser('benchmark-intervals');s.add_argument('--truth',required=True);s.add_argument('--calls',required=True);s.add_argument('--out',required=True);s.add_argument('--reciprocal',type=float,default=.5)
    s=sub.add_parser('benchmark-giab');s.add_argument('--truth',required=True);s.add_argument('--calls',required=True);s.add_argument('--bed',required=True);s.add_argument('--sdf',required=True);s.add_argument('--sample',required=True);s.add_argument('--rtg',default='rtg');s.add_argument('--out',required=True)
    s=sub.add_parser('rate');s.add_argument('--input',required=True);s.add_argument('--skill',required=True);s.add_argument('--out',required=True)
    a=p.parse_args()
    if a.command in ('plan','run'):
        result=plan(load_case(a.case))
        if a.command=='plan':write_json(a.out or 'plan.json',result)
        else:
            state=run(result);report(result['root'])
            if any(v['status'] in ('failed','unavailable') for v in state['modules'].values()):return 2
    elif a.command=='resources':
        result=audit(a.manifest,a.full);write_json(a.out,result)
        if any(r['status']=='unavailable' and r.get('enabled',True) for r in result):return 2
    elif a.command=='candidates':
        case=load_case(a.case)
        if a.gnotate_applied and not case.get('frequency') and not a.dbnsfp_evidence: case['frequency']={'field':'gnomad_popmax_af','number':'1','status':'observed','database':'gnomAD genomes gnotate','version':'r3.0'}
        extract(case,a.vcf,a.out,a.dbnsfp_evidence)
    elif a.command=='annotate-dbnsfp':annotate_dbnsfp(a.input,a.database,a.out,a.tabix,a.build,a.version,a.batch_size)
    elif a.command=='intervals':
        rows=interval_rows(a.fai,a.sex,a.capture)
        for ploidy,file in ((1,a.haploid),(2,a.diploid)):
            Path(file).write_text(''.join('\t'.join(map(str,r))+'\n' for r in rows[ploidy]))
    elif a.command=='filter-vcf':filter_vcf(a.input,a.out,read_json(a.policy))
    elif a.command=='mask-genotypes':mask_genotypes(a.input,a.out,a.min_dp,a.min_gq)
    elif a.command=='check-bam':check_bam(a.bam,a.sample,a.reference,a.samtools,a.out)
    elif a.command=='hc':
        if not Path(a.intervals).read_text().strip():raise ValueError('Empty calling intervals')
        subprocess.run([a.gatk,'--java-options','-Xmx8g','HaplotypeCaller','-R',a.reference,'-I',a.bam,'-L',a.intervals,'--sample-ploidy',a.ploidy,'-ERC','GVCF','-O',a.out],check=True)
    elif a.command=='roh-bed':roh_bed(a.input,a.out)
    elif a.command=='report':report(a.run_dir)
    elif a.command=='benchmark-intervals':write_json(a.out,compare_intervals(load_intervals(a.truth),load_intervals(a.calls),a.reciprocal))
    elif a.command=='rate':
        entry=Path(a.skill)/'scripts/assisted_case.py'
        if not entry.is_file():raise ValueError('Rating skill entry missing')
        result=subprocess.run([sys.executable,str(entry),a.input],capture_output=True,text=True,check=True)
        assessed=json.loads(result.stdout);write_json(a.out,assessed)
        if assessed.get('status')!='independent_assisted_assessment':return 2
    elif a.command=='benchmark-giab':
        for path in (a.truth,a.calls,a.bed,a.sdf):
            if not Path(path).exists():raise ValueError('Missing benchmark input: '+path)
        subprocess.run([a.rtg,'vcfeval','-b',a.truth,'-c',a.calls,'-t',a.sdf,'--evaluation-regions',a.bed,'--sample',a.sample,'-o',a.out],check=True)
        write_json(Path(a.out)/'validation_scope.json',{'status':'metrics_generated','clinical_acceptance':'not_assessed','truth':a.truth,'calls':a.calls,'regions':a.bed})
    return 0

if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,OSError,subprocess.CalledProcessError) as exc:
        print('ERROR:',exc,file=sys.stderr);sys.exit(2)
