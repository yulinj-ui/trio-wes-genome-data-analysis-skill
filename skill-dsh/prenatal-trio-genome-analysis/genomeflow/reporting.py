import html
from pathlib import Path
from .common import read_json, write_json
from .structural import integrate


def report(run_dir):
    root=Path(run_dir);plan=read_json(root/'plan.json');state=read_json(root/'run_status.json')
    path=root/'steps/snv.candidates/candidates.json'
    data=read_json(path) if path.exists() else {'variants':[],'compound_pairs':[]}
    sv_paths=[];roh_paths=[]
    for node in plan.get('nodes',[]):
        if state['steps'].get(node['id'],{}).get('status') not in ('completed','reused'):continue
        for output in node['outputs']:
            if node['module']=='wgs_sv' and node['id'].endswith('.family') and output.endswith('.vcf.gz'):sv_paths.append(output)
            if node['module']=='wes_cnv' and output.endswith('segments.vcf.gz'):sv_paths.append(output)
            if node['module']=='roh' and output.endswith('roh.bed'):roh_paths.append(output)
    integrated=integrate(plan['case'],data['variants'],sv_paths,roh_paths)
    write_json(root/'integrated_candidates.json',integrated)
    if data.get('counts',{}).get('unannotated_alleles',0) and state['modules'].get('snv',{}).get('status')=='completed':
        state['modules']['snv']={'status':'completed_with_limitations','reasons':['unannotated alleles require follow-up; no complete negative conclusion']}
    summary={'case_id':plan['case_id'],'report_type':'technical_review_draft','classification_status':'not_assessed',
             'clinical_signoff':None,'modules':state['modules'],'steps':state['steps'],'candidate_count':len(data['variants']),'candidate_filter_counts':data.get('counts',{}),'cnv_sv_count':len(integrated['cnv_sv']),'roh_count':len(integrated['roh']),
             'limitations':['此为技术候选报告，不是完成致病性评级的临床报告。','未运行/失败的分支不能解释为未检出。','ROH 不等于 UPD；CNV/SV 需证据核验。','真实基准验收未完成。']}
    db_summary=root/'steps/snv.dbnsfp/summary.json'
    db_completed=state['steps'].get('snv.dbnsfp',{}).get('status') in ('completed','reused')
    db_annotation=None
    if db_completed and db_summary.exists():
        raw=read_json(db_summary)
        db_annotation={k:raw[k] for k in ('version','build','database','counts','status','scope')}
        db_annotation['evidence']='steps/snv.dbnsfp/dbnsfp.sqlite'
        db_annotation['resource_lock']=next((r for r in plan.get('resources',[]) if r['id']=='dbnsfp54'),None)
    summary['dbnsfp_annotation']=db_annotation
    write_json(root/'report.json',summary)
    esc=lambda v:html.escape(str(v))
    rows=''.join(f'<tr><td>{esc(k)}</td><td>{esc(v["status"])}</td><td>{esc("；".join(v.get("reasons",[])))}</td></tr>' for k,v in state['modules'].items())
    variants=''.join(f'<tr><td>{esc(v["variant_id"])}</td><td>{esc(v["proband"])}</td><td>{esc(", ".join(v["genes"]))}</td><td>{esc(v["disposition"])}</td><td>{esc(v["frequency"]["status"])}</td><td>未评级</td></tr>' for v in data['variants'])
    doc='<!doctype html><html lang="zh"><meta charset="utf-8"><title>基因组分析技术报告</title><style>body{font:16px/1.65 system-ui;margin:40px;max-width:1400px}table{border-collapse:collapse;width:100%}td,th{border:1px solid #ddd;padding:8px;text-align:left;overflow-wrap:anywhere}.notice{background:#fff1ce;padding:16px}</style>'
    doc+=f'<h1>{esc(plan["case_id"])}：技术候选报告</h1><p class="notice">本报告包含 AI 生成的内容，所有结论须经有资质临床遗传学家/遗传咨询师复核后方可用于临床决策。当前尚未完成逐变异证据评级。</p>'
    doc+='<h2>检测分支状态</h2><table><tr><th>模块</th><th>状态</th><th>原因</th></tr>'+rows+'</table>'
    if db_annotation:
        counts=db_annotation['counts']
        doc+='<h2>dbNSFP 批量注释</h2><p>版本 '+esc(db_annotation['version'])+'；匹配等位基因 '+esc(counts.get('matched',0))+'；有可读取 AC/AN/AF 的等位基因 '+esc(counts.get('frequency_observed',0))+'；dbNSFP 未收录 '+esc(counts.get('absent_from_dbnsfp',0))+'；范围外 '+esc(counts.get('not_supported',0))+'。缺失不代表 AF=0，预测值未自动赋予 ACMG 条款。</p>'
    doc+='<h2>候选与频率取证状态</h2><table><tr><th>位点</th><th>样本</th><th>基因</th><th>筛选状态</th><th>频率状态</th><th>独立分级</th></tr>'+variants+'</table>'
    doc+='<h2>CNV/SV 与 ROH</h2><p>CNV/SV 候选 '+str(len(integrated['cnv_sv']))+'；ROH 区域 '+str(len(integrated['roh']))+'。仅统计已完成分支；完整证据见 integrated_candidates.json。</p>'
    doc+='<h2>局限</h2><ul>'+''.join('<li>'+esc(x)+'</li>' for x in summary['limitations'])+'</ul></html>'
    (root/'report.html').write_text(doc)
    # Handoff contains observed facts only. No fabricated review approvals or ACMG codes.
    write_json(root/'rating_handoff.json',{'schema_version':1,'rating_skill':'gene-variant-pathogenicity','status':'requires_evidence_review','case_id':plan['case_id'],
        'dbnsfp_annotation':db_annotation,'candidates':data['variants'],'compound_pairs':data['compound_pairs'],'structural':integrated,'qc':plan['case'].get('qc',{}),
        'instructions':'Use assisted_case/case_pipeline with independently acquired evidence; this file is not a ready-to-score case.'})
    return summary
