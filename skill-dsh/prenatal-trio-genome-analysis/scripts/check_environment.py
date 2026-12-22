#!/usr/bin/env python3
"""Read-only asset discovery; never sources config, runs pipelines or reads case data."""
import argparse,json,os,platform,subprocess
from pathlib import Path

REQUIRED=('config.sh','00a_preflight.sh','00b_detect_datatype.sh','02_align.sh','02b_qc_somalier.sh','03_call_trio.sh','03b_denovo_refine.sh','04_annotate.sh','05_inheritance_filter.sh','98_sanity_check.sh','report2pdf.py')
QUAD=('02bq_qc_quad.sh','02c_king_kinship.sh','03q_call_quad.sh','05q_quad_shared.sh','quad_shared_models.py','pheno_reverse_search.py','carrier_scan_3C.py','king_kinship.py')

def inspect_assets(pipeline_dir,conda_root,refdir,rating_skill):
    pipeline=Path(pipeline_dir)
    scripts={name:(pipeline/'scripts'/name).is_file() for name in REQUIRED+QUAD}
    result={'pipeline_dir':str(pipeline),'scripts':scripts,'conda_env_present':(Path(conda_root)/'envs/trio').is_dir(),'reference_dir_present':Path(refdir).is_dir(),'rating_skill_present':(Path(rating_skill)/'SKILL.md').is_file()}
    result['missing_required']=[k for k in REQUIRED if not scripts[k]]
    result['static_assets_ready']=not result['missing_required'] and all(result[k] for k in ('conda_env_present','reference_dir_present','rating_skill_present'))
    return result

def main():
    root=Path(__file__).resolve().parents[1]
    defaults=json.loads((root/'references/local-assets.json').read_text())
    ap=argparse.ArgumentParser(description=__doc__)
    for key,env in [('pipeline_dir','TRIO_PIPELINE_DIR'),('conda_root','CONDA_ROOT'),('refdir','REFDIR'),('rating_skill',None)]:
        value=os.environ.get(env,defaults[key]) if env else str(Path(os.environ.get('CODEX_HOME',str(Path.home()/'.codex')))/'skills/gene-variant-pathogenicity')
        ap.add_argument('--'+key.replace('_','-'),default=value)
    args=ap.parse_args()
    result=inspect_assets(**vars(args))
    mem=None
    if platform.system()=='Darwin':
        try: mem=int(subprocess.check_output(['/usr/sbin/sysctl','-n','hw.memsize'],text=True,timeout=5).strip())
        except (OSError,ValueError,subprocess.SubprocessError): pass
    result.update(memory_gib=None if mem is None else round(mem/2**30,1),existing_pipeline_memory_gate=None if mem is None else mem>=32*2**30,case_config_loaded=False,clinical_validation_performed=False)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    return 0 if result['static_assets_ready'] else 2

if __name__=='__main__': raise SystemExit(main())
