import gzip,json,struct,tempfile,unittest,sys
from pathlib import Path
from genomeflow.candidates import extract,frequency
from genomeflow.common import load_case,write_json
from genomeflow.resources import tbi_check,audit
from genomeflow.transforms import filter_vcf,interval_rows,mask_genotypes,roh_bed
from genomeflow.benchmark import compare_intervals
from genomeflow.workflow import run
from genomeflow.reporting import report
ANN='G|missense_variant|MODERATE|GENE1|g1|transcript|NM_1.1|protein_coding|1/3|c.1A>G|p.X1Y'
class Core(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.d=Path(self.tmp.name)
  self.c={'vcf':'supplied-annotation.vcf','schema_version':1,'case_id':'test','build':'GRCh38','assay':'WES','family_mode':'trio','samples':[{'id':'child','sex':'XX','father':'dad','mother':'mom'},{'id':'dad','sex':'XY'},{'id':'mom','sex':'XX'}],'probands':['child'],'qc':{'parentage_verified':True},'frequency':{'field':'AF','number':'A','status':'observed'}}
 def tearDown(self):self.tmp.cleanup()
 def vcf(self,order=('child','dad','mom'),calls=None,ann=ANN,alt='G',af='.0001',pos=100,chrom='chr1',more=''):
  calls=calls or {'child':'0/1:30:60:15,15','dad':'0/0:30:60:30,0','mom':'0/0:30:60:30,0'}
  s='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(order)+'\n'
  s+=f'{chrom}\t{pos}\t.\tA\t{alt}\t100\tPASS\tAF={af};ANN={ann}{more}\tGT:DP:GQ:AD\t'+'\t'.join(calls[x] for x in order)+'\n'
  p=self.d/'in.vcf';p.write_text(s);return p
 def result(self,p):return extract(self.c,p,self.d/'out')
 def test_frequency_states(self):
  for v in ('.',None,'NaN','inf','-2','1.2'):self.assertIsNone(frequency(v)['af'])
  self.assertEqual(frequency('-1')['status'],'absent_from_dataset');self.assertEqual(frequency('0')['af'],0);self.assertEqual(frequency('.1','query_failed')['status'],'query_failed')
 def test_cohort_af_not_population(self):
  self.c.pop('vcf');v=self.result(self.vcf(af='.5'))['variants'][0];self.assertEqual(v['frequency']['status'],'unavailable')
 def test_order_invariant(self):
  a=self.result(self.vcf());b=self.result(self.vcf(order=('mom','child','dad')));self.assertEqual(a,b);self.assertIn('putative_de_novo',a['variants'][0]['models'])
 def test_parent_low_quality(self):
  v=self.result(self.vcf(calls={'child':'0/1:30:60:15,15','dad':'0/0:2:2:2,0','mom':'0/0:30:60:30,0'}))['variants'][0];self.assertNotIn('putative_de_novo',v['models'])
 def test_transcripts(self):
  v=self.result(self.vcf(ann=ANN+','+ANN.replace('GENE1','GENE2').replace('NM_1.1','NM_2.2')))['variants'][0];self.assertEqual(v['genes'],['GENE1','GENE2'])
 def test_multiallelic_identity_phase(self):
  r=self.result(self.vcf(alt='G,T',af='.001,.002',ann=ANN+','+ANN.replace('G|','T|',1),calls={'child':'1/2:30:60:0,15,15','dad':'0/1:30:60:15,15,0','mom':'0/2:30:60:15,0,15'}));self.assertEqual(len(r['variants']),2);self.assertNotEqual(r['variants'][0]['variant_id'],r['variants'][1]['variant_id']);self.assertEqual(r['compound_pairs'][0]['phase'],'trans_multiallelic_genotype')
 def test_scalar_multiallelic_af(self):
  self.c['frequency']['number']='1';r=self.result(self.vcf(alt='G,T',af='.001',ann=ANN+','+ANN.replace('G|','T|',1),calls={'child':'1/2:30:60:0,15,15','dad':'0/1:30:60:15,15,0','mom':'0/2:30:60:15,0,15'}));self.assertTrue(all(v['frequency']['af'] is None for v in r['variants']))
 def test_male_x_het(self):
  self.c['samples'][0]['sex']='XY';v=self.result(self.vcf(chrom='chrX',pos=5000000))['variants'][0];self.assertNotIn('XL_hemizygous_candidate',v['models']);self.assertIn('sex_ploidy_review',v['quality_flags'])
 def test_missing_af_not_classified(self):
  v=self.result(self.vcf(af='.'))['variants'][0];self.assertIsNone(v['classification']);self.assertEqual(v['frequency']['status'],'unavailable')
 def test_wrong_sample(self):
  with self.assertRaises(ValueError):self.result(self.vcf(order=('child','dad')))
 def test_duplicate(self):
  p=self.vcf();s=p.read_text();p.write_text(s+s.splitlines()[-1]+'\n')
  with self.assertRaises(ValueError):self.result(p)
 def test_parentage(self):
  self.c['qc']['parentage_verified']=False;self.assertNotIn('putative_de_novo',self.result(self.vcf())['variants'][0]['models'])
 def test_snp_indel_filters(self):
  f=self.vcf(alt='G,AT',af='.1,.1',more=';QD=10;FS=100;SOR=1;MQ=60;MQRankSum=0;ReadPosRankSum=0');out=self.d/'filtered';filter_vcf(f,out,{});self.assertIn('GF_FILTER=FS_max,PASS',out.read_text())
 def test_mask(self):
  f=self.vcf(calls={'child':'0/1:2:2:1,1','dad':'0/0:30:60:30,0','mom':'0/0:30:60:30,0'});out=self.d/'mask';mask_genotypes(f,out,10,20);self.assertIn('./.:2:2:1,1',out.read_text())
 def test_intervals(self):
  f=self.d/'fai';f.write_text('chr1\t100000\nchrX\t156040895\nchrY\t57227415\n');r=interval_rows(f,'XY');self.assertIn(('chrX',10000,2781479),r[2]);self.assertIn(('chrX',2781479,155701382),r[1]);self.assertEqual(interval_rows(f,'XX')[1],[])
 def test_bad_capture(self):
  f=self.d/'fai';f.write_text('chr1\t100\n');b=self.d/'bed';b.write_text('chr1\t0\t101\n')
  with self.assertRaises(ValueError):interval_rows(f,'XX',b)
 def test_roh_bed(self):
  f=self.d/'roh';f.write_text('RG\ts\tchr1\t101\t200\t100\t10\t80\n');out=self.d/'bed';roh_bed(f,out);self.assertIn('chr1\t100\t200',out.read_text());self.assertIn('not_UPD',out.read_text())
 def test_bad_tbi(self):
  f=self.d/'data';f.write_bytes(b'x'*10);raw=b'TBI\x01'+struct.pack('<8i',1,2,1,2,0,35,0,5)+b'chr1\0'+struct.pack('<iIiQQi',1,0,1,20<<16,30<<16,0);idx=self.d/'idx';idx.write_bytes(gzip.compress(raw));self.assertFalse(tbi_check(f,idx)['valid'])
 def test_disabled(self):
  f=self.d/'data';f.write_text('abc');m=self.d/'manifest';write_json(m,{'resources':[{'id':'bad','path':str(f),'enabled':False,'reason':'truncated'}]});self.assertEqual(audit(m)[0]['status'],'unavailable')
 def test_cycle(self):
  self.c['samples'][1]['father']='child';p=self.d/'case';write_json(p,self.c)
  with self.assertRaises(ValueError):load_case(p)
 def test_benchmark(self):
  r={'chrom':'chr1','start':0,'end':100,'sample':'s','type':'DEL'};m=compare_intervals([r],[r,r]);self.assertEqual((m['TP'],m['FP'],m['FN']),(1,1,0));self.assertEqual(compare_intervals([r],[dict(r,type='DUP')])['TP'],0);self.assertIsNone(compare_intervals([],[])['recall'])
 def runplan(self,fail=False):
  root=self.d/'run';out=str(root/'steps/a/x');cmd=[sys.executable,'-c','raise SystemExit(3)'] if fail else [sys.executable,'-c','import sys;open(sys.argv[1],"w").write("ok")',out]
  return {'root':str(root),'case':{},'modules':{'snv':{'status':'planned','reasons':[]}},'nodes':[{'id':'a','module':'snv','commands':[{'argv':cmd}],'outputs':[out],'inputs':[],'dependencies':[]},{'id':'b','module':'snv','commands':[],'outputs':[],'inputs':[],'dependencies':['a']}]},out
 def test_runner_failure(self):
  p,o=self.runplan(True);r=run(p);self.assertEqual(r['steps']['a']['status'],'failed');self.assertEqual(r['steps']['b']['status'],'blocked')
 def test_resume_tamper(self):
  p,o=self.runplan();self.assertEqual(run(p)['steps']['a']['status'],'completed');self.assertEqual(run(p)['steps']['a']['status'],'reused');Path(o).write_text('bad')
  with self.assertRaises(ValueError):run(p)
 def test_report_unavailable(self):
  p=self.d/'run';p.mkdir();write_json(p/'plan.json',{'case_id':'x','case':{}});write_json(p/'run_status.json',{'modules':{'cnv':{'status':'unavailable','reasons':['missing model']}},'steps':{}});r=report(p);self.assertEqual(r['classification_status'],'not_assessed');self.assertEqual(r['modules']['cnv']['status'],'unavailable')
if __name__=='__main__':unittest.main()
