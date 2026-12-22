"""Sequential dependency graph with fail-closed prerequisites and atomic step directories."""
import json
import re
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from .common import digest, read_json, write_json
from .resources import audit
from .transforms import interval_rows

CLI = str(Path(__file__).resolve().parents[1] / 'scripts/genomeflow.py')


def plan(case):
    root = Path(case['output']).resolve() / case['case_id']
    for source in [case.get('vcf'),case.get('reference'),case.get('capture_bed')]+[s.get(k) for s in case['samples'] for k in ('bam','r1','r2')]:
        if source and Path(source).resolve().is_relative_to(root):raise ValueError('Input data must be outside this run directory')
    nodes=[]; modules={}; ref=case.get('reference'); t=str(case.get('threads',4))
    tools=case.get('tools',{})
    tool_path=case.get('environment',{}).get('PATH',os.environ.get('PATH',''))
    def tool(n): return tools.get(n,n)
    def add(sid, commands, outputs, deps=(), inputs=(), module='small_variant_calling', checks=()):
        directory=root/'steps'/sid
        paths={name:str(directory/name) for name in outputs}
        cooked=commands(paths)
        nodes.append({'id':sid,'module':module,'commands':cooked,'outputs':list(paths.values()),'dependencies':list(deps),'inputs':list(inputs),'checks':list(checks)})
        return paths
    def status(name, reasons):
        modules[name]={'status':'unavailable' if reasons else 'planned','reasons':reasons}
        return not reasons
    resource_rows=audit(case['resources']) if case.get('resources') else []
    resources={r['id']:r for r in resource_rows}
    def resource(rid):
        r=resources.get(rid)
        return r['path'] if r and r['status'] not in ('unavailable',) else None
    def missing_tools(names): return ['tool missing: '+n for n in names if not shutil.which(tool(n),path=tool_path)]
    def missing_files(paths): return ['missing: '+str(p) for p in paths if not p or not Path(p).exists()]
    alignments={}; alignment_deps={}
    raw_vcf=case.get('vcf');raw_deps=[]
    if not raw_vcf:
        reasons=missing_tools(['samtools','gatk','bcftools'])+missing_files([ref, str(ref)+'.fai',str(Path(ref).with_suffix('.dict')) if ref else None])
        if case['assay']=='WES': reasons+=missing_files([case.get('capture_bed')])
        if any(s['sex']=='unknown' for s in case['samples']): reasons+=['calling requires resolved sex/ploidy; aneuploid cases need a reviewed interval policy']
        if status('small_variant_calling',reasons):
            gv=[];gdeps=[]
            for s in case['samples']:
                sid=s['id']; bam=s.get('bam'); dep=[]
                if not bam:
                    rr=missing_tools(['fastp','bwa-mem2'])+missing_files([s.get('r1'),s.get('r2')]+case.get('known_sites',[]))
                    if not case.get('known_sites'): rr.append('BQSR known_sites required')
                    if rr:
                        modules['small_variant_calling']={'status':'unavailable','reasons':rr};break
                    clean=add(sid+'.fastp',lambda p:[{'argv':[tool('fastp'),'-i',s['r1'],'-I',s['r2'],'-o',p['R1.fq.gz'],'-O',p['R2.fq.gz'],'--thread',t,'--detect_adapter_for_pe','--json',p['qc.json'],'--html',p['qc.html']]}],['R1.fq.gz','R2.fq.gz','qc.json','qc.html'],inputs=[s['r1'],s['r2']])
                    rg=f"@RG\\tID:{sid}\\tSM:{sid}\\tPL:{s.get('platform','ILLUMINA')}\\tLB:{sid}"
                    aligned=add(sid+'.align',lambda p:[{'pipe':[[tool('bwa-mem2'),'mem','-t',t,'-R',rg,ref,clean['R1.fq.gz'],clean['R2.fq.gz']],[tool('samtools'),'sort','-@',t,'-m','1G','-o',p['sorted.bam'],'-']]},{'argv':[tool('samtools'),'index',p['sorted.bam']]}],['sorted.bam','sorted.bam.bai'],[sid+'.fastp'],[ref])
                    md=add(sid+'.dedup',lambda p:[{'argv':[tool('gatk'),'--java-options','-Xmx8g','MarkDuplicates','-I',aligned['sorted.bam'],'-O',p['marked.bam'],'-M',p['metrics.txt'],'--CREATE_INDEX','true']}],['marked.bam','metrics.txt'],[sid+'.align'])
                    known=[v for k in case['known_sites'] for v in ['--known-sites',k]]
                    rec=add(sid+'.bqsr',lambda p:[{'argv':[tool('gatk'),'--java-options','-Xmx8g','BaseRecalibrator','-R',ref,'-I',md['marked.bam'],*known,'-O',p['recal.table']]},{'argv':[tool('gatk'),'--java-options','-Xmx8g','ApplyBQSR','-R',ref,'-I',md['marked.bam'],'--bqsr-recal-file',p['recal.table'],'-O',p['final.bam']]},{'argv':[tool('samtools'),'index',p['final.bam']]}],['recal.table','final.bam','final.bam.bai'],[sid+'.dedup'],case['known_sites'])
                    bam=rec['final.bam'];dep=[sid+'.bqsr']
                elif not Path(bam).is_file():
                    modules['small_variant_calling']={'status':'unavailable','reasons':['missing alignment: '+bam]};break
                alignments[sid]=bam;alignment_deps[sid]=dep
                check=add(sid+'.alignment_qc',lambda p:[{'argv':[sys.executable,CLI,'check-bam','--bam',bam,'--sample',sid,'--reference',ref,'--samtools',tool('samtools'),'--out',p['identity.json']]},{'argv':[tool('samtools'),'flagstat','-O','json',bam],'stdout':p['flagstat.json']}],['identity.json','flagstat.json'],dep,[bam] if not dep else [])
                b=add(sid+'.intervals',lambda p:[{'argv':[sys.executable,CLI,'intervals','--fai',ref+'.fai','--sex',s['sex'],'--diploid',p['diploid.bed'],'--haploid',p['haploid.bed']]+(['--capture',case['capture_bed']] if case['assay']=='WES' else [])}],['diploid.bed','haploid.bed'],inputs=[ref+'.fai']+([case['capture_bed']] if case['assay']=='WES' else []))
                if shutil.which(tool('mosdepth'),path=tool_path):
                    cov=add(sid+'.coverage',lambda p:[{'argv':[tool('mosdepth'),'-t',t,'-f',ref,'--by',case.get('capture_bed') or '100000','--thresholds','1,10,20,30',str(Path(p['coverage.mosdepth.summary.txt']).parent/'coverage'),bam]}],['coverage.mosdepth.summary.txt','coverage.thresholds.bed.gz'],[sid+'.alignment_qc'])
                hcs=[];hcdeps=[]
                for ploidy,bedname in [(2,'diploid.bed'),(1,'haploid.bed')]:
                    if not interval_rows(ref+'.fai',s['sex'],case.get('capture_bed') if case['assay']=='WES' else None)[ploidy]: continue
                    label=f'{sid}.hc{ploidy}'
                    hc=add(label,lambda p,ploidy=ploidy,bedname=bedname:[{'argv':[sys.executable,CLI,'hc','--gatk',tool('gatk'),'--reference',ref,'--bam',bam,'--intervals',b[bedname],'--ploidy',str(ploidy),'--out',p['calls.g.vcf.gz']]}],['calls.g.vcf.gz','calls.g.vcf.gz.tbi'],[sid+'.intervals',sid+'.alignment_qc'])
                    hcs.append(hc['calls.g.vcf.gz']);hcdeps.append(label)
                combined=add(sid+'.gvcf',lambda p:[{'argv':[tool('gatk'),'MergeVcfs',*[v for f in hcs for v in ['-I',f]],'-O',p['sample.g.vcf.gz']]}],['sample.g.vcf.gz','sample.g.vcf.gz.tbi'],hcdeps)
                gv.append(combined['sample.g.vcf.gz']);gdeps.append(sid+'.gvcf')
            if modules['small_variant_calling']['status']=='planned':
                co=add('joint.combine',lambda p:[{'argv':[tool('gatk'),'--java-options','-Xmx8g','CombineGVCFs','-R',ref,*[v for f in gv for v in ['-V',f]],'-O',p['family.g.vcf.gz']]}],['family.g.vcf.gz','family.g.vcf.gz.tbi'],gdeps)
                called=add('joint.genotype',lambda p:[{'argv':[tool('gatk'),'--java-options','-Xmx8g','GenotypeGVCFs','-R',ref,'-V',co['family.g.vcf.gz'],'-O',p['raw.vcf.gz']]}],['raw.vcf.gz','raw.vcf.gz.tbi'],['joint.combine']);raw_vcf=called['raw.vcf.gz'];raw_deps=['joint.genotype']
            else: raw_deps=[]
    else:
        raw_deps=[]
        modules['small_variant_calling']={'status':'not_run','reasons':['starting from supplied VCF']}
        for s in case['samples']:
            if s.get('bam'):alignments[s['id']]=s['bam'];alignment_deps[s['id']]=[]
    if raw_deps==[]:
        for sid,bam in alignments.items():
            name=sid+'.external_alignment_qc'
            add(name,lambda p,bam=bam,sid=sid:[{'argv':[sys.executable,CLI,'check-bam','--bam',bam,'--sample',sid,'--reference',ref or '', '--samtools',tool('samtools'),'--out',p['identity.json']]}],['identity.json'],inputs=[bam],module='alignment_qc')
            alignment_deps[sid]=[name]
        if alignments: modules['alignment_qc']={'status':'planned','reasons':[]}
    # Normalization keeps multi-allelic genotypes and all alleles together for phase-aware extraction.
    reasons=missing_tools(['bcftools'])+missing_files([ref])
    if not raw_vcf: reasons.append('no VCF or completed calling plan')
    if raw_vcf and not raw_deps: reasons+=missing_files([raw_vcf])
    norm=None
    snv_start=len(nodes)
    if status('snv',reasons):
        norm=add('snv.normalize',lambda p:[{'argv':[tool('bcftools'),'norm','--check-ref','e','-f',ref,'-Oz','-o',p['normalized.vcf.gz'],raw_vcf]},{'argv':[tool('bcftools'),'index','-t',p['normalized.vcf.gz']]}],['normalized.vcf.gz','normalized.vcf.gz.tbi'],raw_deps,[ref]+([raw_vcf] if not raw_deps else []))
        filt=add('snv.filter',lambda p:[{'argv':[sys.executable,CLI,'filter-vcf','--input',norm['normalized.vcf.gz'],'--out',p['filtered.vcf'],'--policy',case['_config_path']]}],['filtered.vcf'],['snv.normalize'])
        annotated=filt['filtered.vcf'];last='snv.filter'
        if case.get('annotation',{}).get('snpeff'):
            heap=case.get('annotation',{}).get('snpeff_heap','8g')
            if not isinstance(heap,str) or not re.fullmatch(r'[1-9][0-9]*[mMgG]',heap):raise ValueError('snpeff_heap must be a positive size such as 8g')
            db=resource('snpeff_predictor')
            if not db or missing_tools(['snpEff']):
                modules['annotation']={'status':'unavailable','reasons':['snpEff/database unavailable']}
            else:
                a=add('snv.snpeff',lambda p:[{'argv':[tool('snpEff'),'-Xmx'+heap,'-dataDir',str(Path(db).parents[1]),'-hgvs','-noStats','-noDownload','GRCh38.p14',annotated],'stdout':p['annotated.vcf']}],['annotated.vcf'],[last],[db])
                annotated=a['annotated.vcf'];last='snv.snpeff';modules['annotation']={'status':'planned','reasons':[]}
        # Optional exact database annotation; status is carried into frequency config.
        gn=resource('gnomad_r3_gnotate')
        if case.get('annotation',{}).get('gnomad_r3') and gn and not missing_tools(['slivar']):
            a=add('snv.frequency',lambda p:[{'argv':[tool('slivar'),'expr','--vcf',annotated,'--gnotate',gn,'--info','true','--out-vcf',p['annotated.vcf']]}],['annotated.vcf'],[last],[gn]);annotated=a['annotated.vcf'];last='snv.frequency'
        for tag,rid,fields in [('clinvar','clinvar','CLNSIG,CLNREVSTAT,CLNDN'),('spliceai','spliceai_snv','SpliceAI')]:
            database=resource(rid)
            if case.get('annotation',{}).get(tag) and database and not missing_tools(['SnpSift']):
                a=add('snv.'+tag,lambda p,database=database,fields=fields:[{'argv':[tool('SnpSift'),'annotate','-info',fields,database,annotated],'stdout':p['annotated.vcf']}],['annotated.vcf'],[last],[database]);annotated=a['annotated.vcf'];last='snv.'+tag
            elif case.get('annotation',{}).get(tag):modules[tag]={'status':'unavailable','reasons':['annotation resource/tool unavailable']}
        db_requested=case.get('annotation',{}).get('dbnsfp', 'dbnsfp54' in resources or case.get('frequency',{}).get('source')=='dbnsfp')
        db_evidence=None;db_ready=True
        if not db_requested and case.get('frequency',{}).get('source')=='dbnsfp':
            raise ValueError('dbNSFP frequency requested while annotation.dbnsfp is false')
        if db_requested:
            db=resource('dbnsfp54');row=resources.get('dbnsfp54',{})
            rr=missing_tools(['tabix'])+missing_files([db, str(db)+'.tbi' if db else None])
            if row.get('build')!='GRCh38' or row.get('version')!='5.4a':rr.append('GRCh38 dbNSFP 5.4a resource required')
            if not row.get('sha256') or not row.get('index_sha256'):rr.append('Pinned data and index SHA256 required')
            if row.get('index')!=str(db)+'.tbi':rr.append('Resource index must match the data path')
            db_ready=status('dbnsfp',rr)
            if db_ready:
                a=add('snv.dbnsfp',lambda p:[{'argv':[sys.executable,CLI,'annotate-dbnsfp','--input',annotated,'--database',db,'--tabix',tool('tabix'),'--build',case['build'],'--out',str(Path(p['annotated.vcf']).parent)]}],['annotated.vcf','dbnsfp.sqlite','summary.json'],[last],[db,db+'.tbi'],module='dbnsfp')
                annotated=a['annotated.vcf'];db_evidence=a['dbnsfp.sqlite'];last='snv.dbnsfp'
            else:
                modules['snv']={'status':'unavailable','reasons':['requested dbNSFP annotation unavailable; candidate extraction blocked']}
        else:modules['dbnsfp']={'status':'not_run','reasons':['not enabled or not configured']}
        if db_ready:
            add('snv.candidates',lambda p:[{'argv':[sys.executable,CLI,'candidates','--case',case['_config_path'],'--vcf',annotated,'--out',str(Path(p['candidates.json']).parent)]+(['--gnotate-applied'] if any(n['id']=='snv.frequency' for n in nodes) else [])+(['--dbnsfp-evidence',db_evidence] if db_evidence else [])}],['candidates.json','candidates.tsv'],[last],[case['_config_path']]+([db_evidence] if db_evidence else []))
    for node in nodes[snv_start:]:
        if node['id']=='snv.snpeff':node['module']='annotation'
        elif node['id']!='snv.dbnsfp':node['module']='snv'
    # ROH uses common biallelic autosomal SNPs from normalized input BEFORE rare-variant filtering.
    rc=case.get('roh',{})
    if rc.get('enabled'):
        rr=missing_files([rc.get('af_file'),rc.get('genetic_map')])+missing_tools(['bcftools'])
        if norm is None: rr.append('normalized VCF required')
        if case['assay']=='WES' and rc.get('wes_policy_validated') is not True:rr.append('WES ROH parameters require separate validation')
        if status('roh',rr):
            regs=','.join(['chr'+str(i) for i in range(1,23)]) if case.get('contig_style','chr')=='chr' else ','.join(map(str,range(1,23)))
            q=add('roh.markers',lambda p:[{'argv':[tool('bcftools'),'view','-m2','-M2','-v','snps','-t',regs,'-f','PASS','-Oz','-o',p['markers.vcf.gz'],norm['normalized.vcf.gz']]},{'argv':[tool('bcftools'),'index','-t',p['markers.vcf.gz']]},{'argv':[sys.executable,CLI,'mask-genotypes','--input',p['markers.vcf.gz'],'--out',p['masked.vcf'],'--min-dp',str(case.get('filtering',{}).get('min_dp',10)),'--min-gq',str(case.get('filtering',{}).get('min_gq',20))]}],['markers.vcf.gz','markers.vcf.gz.tbi','masked.vcf'],['snv.normalize'],module='roh')
            add('roh.call',lambda p:[{'argv':[tool('bcftools'),'roh','--AF-file',rc['af_file'],'--genetic-map',rc['genetic_map'],'--GTs-only',str(rc.get('gt_phred',30)),'-s',','.join(case['probands']),'-o',p['roh.txt'],q['masked.vcf']]},{'argv':[sys.executable,CLI,'roh-bed','--input',p['roh.txt'],'--out',p['roh.bed']]}],['roh.txt','roh.bed'],['roh.markers'],[rc['af_file'],rc['genetic_map']],module='roh')
    else:modules['roh']={'status':'not_run','reasons':['not enabled']}
    # WES gCNV CASE mode against an explicitly matched existing model.
    wc=case.get('wes_cnv',{})
    if wc.get('enabled'):
        rr=missing_tools(['gatk'])+missing_files([ref])+missing_files([wc.get(k) for k in ('intervals','ploidy_model','cnv_model','model_manifest')])
        if case['assay']!='WES':rr.append('WES-CNV requires WES')
        if len(alignments)!=len(case['samples']):rr.append('all sample alignments required')
        py=tools.get('gcnv_python',sys.executable)
        try:
            result=subprocess.run([py,'-c','import gcnvkernel'],capture_output=True,timeout=15)
            if result.returncode:rr.append('gcnvkernel cannot be imported')
        except (OSError,subprocess.TimeoutExpired):rr.append('gcnv Python unavailable')
        if wc.get('model_manifest') and Path(wc['model_manifest']).is_file():
            m=read_json(wc['model_manifest'])
            for key in ('build','capture_kit','library_protocol','sequencing_platform'):
                if not case.get(key) or m.get(key)!=case[key]:rr.append('CNV model mismatch: '+key)
            for key in ('intervals','ploidy_model','cnv_model'):
                if m.get(key)!=wc.get(key):rr.append('CNV model manifest path mismatch: '+key)
        if status('wes_cnv',rr):
            for s in case['samples']:
                sid=s['id'];bam=alignments[sid]
                c=add(sid+'.cnv.counts',lambda p:[{'argv':[tool('gatk'),'CollectReadCounts','-I',bam,'-R',ref,'-L',wc['intervals'],'--interval-merging-rule','OVERLAPPING_ONLY','-O',p['counts.hdf5']]}],['counts.hdf5'],alignment_deps[sid],[wc['intervals']],module='wes_cnv')
                pl=add(sid+'.cnv.ploidy',lambda p:[{'argv':[tool('gatk'),'DetermineGermlineContigPloidy','--input',c['counts.hdf5'],'--model',wc['ploidy_model'],'--output',str(Path(p['case-calls']).parent),'--output-prefix','case']}],['case-calls'],[sid+'.cnv.counts'],[wc['model_manifest']],module='wes_cnv')
                cn=add(sid+'.cnv.case',lambda p:[{'argv':[tool('gatk'),'GermlineCNVCaller','--run-mode','CASE','--input',c['counts.hdf5'],'--contig-ploidy-calls',pl['case-calls'],'--model',wc['cnv_model'],'--output',str(Path(p['case-calls']).parent),'--output-prefix','case']}],['case-calls'],[sid+'.cnv.ploidy'],module='wes_cnv')
                add(sid+'.cnv.postprocess',lambda p:[{'argv':[tool('gatk'),'PostprocessGermlineCNVCalls','--model-shard-path',wc['cnv_model'],'--calls-shard-path',cn['case-calls'],'--contig-ploidy-calls',pl['case-calls'],'--sample-index','0','--output-genotyped-intervals',p['intervals.vcf.gz'],'--output-genotyped-segments',p['segments.vcf.gz'],'--output-denoised-copy-ratios',p['denoised.tsv']]}],['intervals.vcf.gz','segments.vcf.gz','denoised.tsv'],[sid+'.cnv.case'],module='wes_cnv')
    else:modules['wes_cnv']={'status':'not_run','reasons':['not enabled']}
    # DELLY command interface is explicit because old releases use call, newer ones sr.
    sc=case.get('wgs_sv',{})
    if sc.get('enabled'):
        rr=missing_tools(['delly','bcftools'])+missing_files([sc.get('exclude'),ref])
        if case['assay']!='WGS':rr.append('DELLY CNV supports WGS, not WES')
        if len(alignments)!=len(case['samples']):rr.append('all sample alignments required')
        if sc.get('discovery_subcommand') not in ('sr','call'):rr.append('pin DELLY discovery_subcommand to installed release')
        if status('wgs_sv',rr):
            for branch,sub in [('sv',sc['discovery_subcommand']),('cnv','cnv')]:
                discovery=[];deps=[]
                for sid,bam in alignments.items():
                    name=sid+'.delly.'+branch
                    sample_sex=next(s['sex'] for s in case['samples'] if s['id']==sid)
                    haploid=['--haploid-chr','chrX,chrY' if case.get('contig_style','chr')=='chr' else 'X,Y'] if sub=='cnv' and sample_sex=='XY' else []
                    d=add(name,lambda p,sub=sub,bam=bam:[{'argv':[tool('delly'),sub,'-g',ref,'-x',sc['exclude'],*haploid,'-o',p['calls.bcf'],bam]},{'argv':[tool('bcftools'),'index','-f',p['calls.bcf']]}],['calls.bcf','calls.bcf.csi'],alignment_deps[sid],[sc['exclude']],module='wgs_sv')
                    discovery.append(d['calls.bcf']);deps.append(name)
                site=add('delly.'+branch+'.sites',lambda p:[{'argv':[tool('delly'),'merge',*(['-e'] if branch=='cnv' else []),'-o',p['sites.bcf'],*discovery]}],['sites.bcf'],deps,module='wgs_sv')
                genotypes=[];deps=[]
                for sid,bam in alignments.items():
                    name=sid+'.delly.'+branch+'.genotype'
                    sample_sex=next(s['sex'] for s in case['samples'] if s['id']==sid)
                    haploid=['--haploid-chr','chrX,chrY' if case.get('contig_style','chr')=='chr' else 'X,Y'] if sub=='cnv' and sample_sex=='XY' else []
                    g=add(name,lambda p,sub=sub,bam=bam:[{'argv':[tool('delly'),sub,'-g',ref,'-x',sc['exclude'],'-v',site['sites.bcf'],*haploid,'-o',p['genotypes.bcf'],bam]},{'argv':[tool('bcftools'),'index','-f',p['genotypes.bcf']]}],['genotypes.bcf','genotypes.bcf.csi'],['delly.'+branch+'.sites'],module='wgs_sv');genotypes.append(g['genotypes.bcf']);deps.append(name)
                add('delly.'+branch+'.family',lambda p:[{'argv':[tool('bcftools'),'merge','--force-single','-m','id','-Oz','-o',p['family.vcf.gz'],*genotypes]},{'argv':[tool('bcftools'),'index','-t',p['family.vcf.gz']]}],['family.vcf.gz','family.vcf.gz.tbi'],deps,module='wgs_sv')
    else:modules['wgs_sv']={'status':'not_run','reasons':['not enabled']}
    # No partially prepared calling graph may execute when its global prerequisite failed.
    if modules['small_variant_calling']['status']=='unavailable':
        nodes=[n for n in nodes if n['module'] not in ('snv','small_variant_calling')]
    return {'tool_sha256':{n:digest(shutil.which(v,path=tool_path)) for n,v in tools.items() if shutil.which(v,path=tool_path) and Path(shutil.which(v,path=tool_path)).is_file()},'code_sha256':{str(p):digest(p) for p in Path(CLI).resolve().parents[1].joinpath('genomeflow').glob('*.py')},'cli_sha256':digest(CLI),'schema_version':1,'case_id':case['case_id'],'root':str(root),'case':case,'modules':modules,'resources':resource_rows,'nodes':nodes,
            'validation':'development: synthetic tests do not establish clinical sensitivity'}


def tree_hash(path):
    path=Path(path)
    if path.is_file():return digest(path)
    return {str(p.relative_to(path)):digest(p) for p in sorted(path.rglob('*')) if p.is_file() and p.name!='done.json'}


def run(plan_data):
    root=Path(plan_data['root']);root.mkdir(parents=True,exist_ok=True)
    lock=root/'.running'
    fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
    os.write(fd,str(os.getpid()).encode());os.close(fd)
    state={'modules':json.loads(json.dumps(plan_data['modules'])),'steps':{},'classification_status':'not_assessed'}
    try:
        previous=root/'plan.json'
        if previous.exists() and read_json(previous)!=plan_data:
            raise ValueError('Run configuration/resources changed; choose a new case_id/output')
        write_json(previous,plan_data)
        for node in plan_data['nodes']:
            if any(state['steps'].get(d,{}).get('status') not in ('completed','reused') for d in node['dependencies']):
                state['steps'][node['id']]={'status':'blocked','reason':'dependency failed'};continue
            final=root/'steps'/node['id'];done=final/'done.json'
            input_state={p:tree_hash(p) for p in node['inputs'] if Path(p).exists()}
            if len(input_state)!=len(set(node['inputs'])):
                state['steps'][node['id']]={'status':'failed','reason':'input missing'};continue
            if node['id']=='snv.dbnsfp':
                resource=next(r for r in plan_data['resources'] if r['id']=='dbnsfp54')
                if input_state.get(resource['path'])!=resource['sha256'] or input_state.get(resource['index'])!=resource['index_sha256']:
                    state['steps'][node['id']]={'status':'failed','reason':'dbNSFP data/index SHA256 differs from resource lock'}
                    continue
            if done.exists():
                saved=read_json(done)
                if saved.get('inputs')!=input_state or any(not Path(p).exists() or tree_hash(p)!=h for p,h in saved['outputs'].items()):
                    raise ValueError('Changed input/output for '+node['id']+'; use a fresh run')
                state['steps'][node['id']]={'status':'reused'};continue
            final.parent.mkdir(parents=True,exist_ok=True)
            stage=Path(tempfile.mkdtemp(prefix=node['id']+'.partial.',dir=final.parent))
            def remap(value):return str(value).replace(str(final),str(stage))
            try:
                with open(stage/'commands.log','w') as log:
                    for command in node['commands']:
                        log.write(json.dumps(command)+'\n');log.flush()
                        env=os.environ.copy()
                        env.update(plan_data['case'].get('environment',{}))
                        if node['module']=='wes_cnv':
                            python_bin=plan_data['case'].get('tools',{}).get('gcnv_python')
                            if python_bin:env['PATH']=str(Path(python_bin).parent)+os.pathsep+env['PATH']
                        if 'pipe' in command:
                            processes=[];stream=None
                            try:
                                for argv in command['pipe']:
                                    proc=subprocess.Popen([remap(a) for a in argv],stdin=stream,stdout=subprocess.PIPE,stderr=log,env=env,cwd=stage)
                                    if stream is not None:stream.close()
                                    stream=proc.stdout;processes.append(proc)
                                processes[-1].communicate()
                                exits=[proc.wait() for proc in processes]
                                if any(exits):raise RuntimeError('pipeline exit codes: '+str(exits))
                            finally:
                                for proc in processes:
                                    if proc.poll() is None:proc.terminate();proc.wait()
                        else:
                            stdout=open(remap(command['stdout']),'w') if command.get('stdout') else log
                            try:subprocess.run([remap(a) for a in command['argv']],stdout=stdout,stderr=log,env=env,cwd=stage,check=True)
                            finally:
                                if stdout is not log:stdout.close()
                for output in node['outputs']:
                    if not Path(remap(output)).exists():raise RuntimeError('missing expected output '+output)
                # Empty interval/BED files can be valid; empty VCF/BCF/model directories cannot.
                for output in node['outputs']:
                    p=Path(remap(output))
                    if p.is_dir() and not any(p.iterdir()):raise RuntimeError('empty model/calls directory')
                    if str(p).endswith(('.vcf','.vcf.gz','.bcf')) and p.stat().st_size==0:raise RuntimeError('empty variant file')
                outputs={output:tree_hash(remap(output)) for output in node['outputs']}
                write_json(stage/'done.json',{'inputs':input_state,'outputs':outputs})
                if final.exists():raise RuntimeError('unmanaged output directory already exists')
                os.replace(stage,final)
                state['steps'][node['id']]={'status':'completed'}
            except Exception as exc:
                state['steps'][node['id']]={'status':'failed','reason':str(exc),'log':str(stage/'commands.log')}
            write_json(root/'run_status.json',state)
        for name, module in state['modules'].items():
            if module['status']=='planned':
                matching=[state['steps'][n['id']]['status'] for n in plan_data['nodes'] if n['module']==name]
                module['status']='completed' if matching and all(x in ('completed','reused') for x in matching) else ('failed' if matching else 'not_run')
        write_json(root/'run_status.json',state)
        return state
    finally:lock.unlink(missing_ok=True)
