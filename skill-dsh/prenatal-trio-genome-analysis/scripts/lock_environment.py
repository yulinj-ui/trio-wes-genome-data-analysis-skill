#!/usr/bin/env python3
"""Record installed package builds and executable content hashes, no package mutations."""
import argparse,json,hashlib,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from genomeflow.common import digest,write_json,read_json
p=argparse.ArgumentParser();p.add_argument('--prefix',action='append',required=True);p.add_argument('--out',required=True);p.add_argument('--resources');a=p.parse_args()
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
for prefix in a.prefix:
 root=Path(prefix);packages=[]
 for f in sorted((root/'conda-meta').glob('*.json')):
  d=read_json(f);packages.append({k:d.get(k) for k in ('name','version','build','subdir','url','md5','sha256')})
 write_json(out/(root.name+'.packages.json'),packages)
 urls=['@EXPLICIT']+[d['url']+('#'+d['md5'] if d.get('md5') else '') for d in packages if d.get('url')]
 (out/(root.name+'.explicit.txt')).write_text('\n'.join(urls)+'\n')
 tools={}
 for n in ('python','java','samtools','bcftools','gatk','snpEff','SnpSift','slivar','bwa-mem2','fastp','mosdepth','delly','rtg','somalier','verifybamid2'):
  f=root/'bin'/n
  if f.is_file():tools[n]={'path':str(f),'realpath':str(f.resolve()),'sha256':digest(f)}
 write_json(out/(root.name+'.executables.json'),tools)
if a.resources:
 m=read_json(a.resources)
 for r in m['resources']:
  f=Path(r['path'])
  if not r.get('enabled',True):continue
  print('hashing',r['id'],flush=True)
  r['sha256']=digest(f)
  if r.get('index'):r['index_sha256']=digest(r['index'])
  r['hash_meaning']='local content fingerprint; not vendor checksum validation'
  write_json(out/'resources.lock.json',m)
