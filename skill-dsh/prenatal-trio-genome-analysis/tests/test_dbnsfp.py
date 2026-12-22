import gzip
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from unittest.mock import patch
from genomeflow.common import digest, load_case, write_json
from genomeflow.dbnsfp import annotate, Evidence, REQUIRED, joint_frequency
from genomeflow.candidates import extract, read_vcf
from genomeflow.workflow import plan, run
from genomeflow.reporting import report

BIN=Path('/Users/peter/miniforge3/envs/trio/bin')
def tool(n):
    return shutil.which(n) or (str(BIN/n) if (BIN/n).is_file() else None)

@unittest.skipUnless(tool('tabix') and tool('bgzip') and tool('bcftools') and tool('samtools'), 'htslib test tools required')
class DbnsfpTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        self.columns=REQUIRED+['REVEL_score','MANE']
        self.columns += [f'extra_{i}' for i in range(508-len(self.columns))]
        self.db=self.root/'db.gz'
        self.ref=self.root/'ref.fa';self.ref.write_text('>chr1\n'+'A'*100+'\n')
        subprocess.run([tool('samtools'),'faidx',str(self.ref)],check=True)
        self.make_db()
        self.vcf=self.root/'input.vcf';self.make_vcf()
        self.out=self.root/'out'

    def row(self,pos=10,alt='C',ac='1',an='1000',af='0.001',**values):
        r={k:'.' for k in self.columns}
        r.update({'#chr':'1','pos(1-based)':str(pos),'ref':'A','alt':alt,'aaref':'R','aaalt':'W','genename':'GENE','Ensembl_transcriptid':'ENST1;ENST2','REVEL_score':'0.9;0.1','MANE':'.;Select','gnomAD4.1_joint_AC':ac,'gnomAD4.1_joint_AN':an,'gnomAD4.1_joint_AF':af,'gnomAD4.1_joint_flag':'.'})
        r.update(values);return r

    def make_db(self,rows=None):
        if rows is None:rows=[self.row(),self.row(aaalt='Q'),self.row(alt='G',ac='20',af='0.02'),self.row(pos=20,ac='0',af='0')]
        plain=self.root/'db.tsv';plain.write_text('\t'.join(self.columns)+'\n'+''.join('\t'.join(r[k] for k in self.columns)+'\n' for r in rows))
        with self.db.open('wb') as f:subprocess.run([tool('bgzip'),'-c',str(plain)],stdout=f,check=True)
        subprocess.run([tool('tabix'),'-f','-s','1','-b','2','-e','2',str(self.db)],check=True)

    def make_vcf(self,samples=('child',),records=None):
        if records is None:records=[(10,'A','G,C','1|2'),(20,'A','C','0/1'),(30,'A','C','0/1'),(40,'A','AC','0/1')]
        head='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n'
        for pos,ref,alts,gt in records:
            n=len(alts.split(','));ad='10,10,10' if n==2 else '15,15';calls=[f'{gt}:30:60:{ad}']+[f'0/0:30:60:'+','.join(['30']+['0']*n) for _ in samples[1:]]
            head+='\t'.join(['chr1',str(pos),'.',ref,alts,'100','PASS','.','GT:DP:GQ:AD',*calls])+'\n'
        self.vcf.write_text(head)

    def annotate(self):
        return annotate(self.vcf,self.db,self.out,tool('tabix'),batch_size=2)

    def case(self,samples=('child',),**extra):
        sample_rows=[{'id':s,'sex':'XX'} for s in samples]
        if len(samples)==3:sample_rows[0].update(father=samples[1],mother=samples[2])
        c={'schema_version':1,'build':'GRCh38','assay':'WGS','case_id':'case','reference':str(self.ref),'vcf':str(self.vcf),'samples':sample_rows,'probands':['child'],'family_mode':'trio' if len(samples)==3 else 'singleton','output':str(self.root/'runs'),'tools':{'bcftools':tool('bcftools'),'tabix':tool('tabix')},'frequency':{'source':'dbnsfp'}}
        c.update(extra);write_json(self.root/'case.json',c);return load_case(self.root/'case.json')

    def manifest(self,**updates):
        r={'id':'dbnsfp54','build':'GRCh38','version':'5.4a','enabled':True,'path':str(self.db),'index':str(self.db)+'.tbi','expected_bytes':self.db.stat().st_size,'sha256':digest(self.db),'index_sha256':digest(str(self.db)+'.tbi')};r.update(updates)
        p=self.root/'resources.json';write_json(p,{'resources':[r]});return str(p)

    def test_exact_multiallelic_and_lossless_rows(self):
        self.annotate();records=list(read_vcf(self.out/'annotated.vcf'))
        self.assertEqual(records[0]['info']['GF_DBNSFP_AF'],'0.02,0.001')
        self.assertEqual(records[0]['calls']['child']['GT'],'1|2')
        self.assertEqual(records[0]['info']['GF_DBNSFP_ROWS'],'1,2')
        e=Evidence(self.out/'dbnsfp.sqlite');self.addCleanup(e.close)
        r=e.get('chr1',10,'A','C',full=True)
        self.assertEqual(len(r['rows']),2);self.assertEqual(len(r['rows'][0]),508)
        self.assertEqual(r['rows'][0]['REVEL_score'],'0.9;0.1');self.assertEqual(r['rows'][1]['aaalt'],'Q')
        subprocess.run([tool('bcftools'),'view','-Ov',str(self.out/'annotated.vcf')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)

    def test_missing_zero_and_indel_differ(self):
        self.annotate();r=list(read_vcf(self.out/'annotated.vcf'))
        self.assertEqual(r[1]['info']['GF_DBNSFP_AF'],'0.0')
        self.assertEqual(r[2]['info']['GF_DBNSFP_STATUS'],'absent_from_dbnsfp')
        self.assertEqual(r[3]['info']['GF_DBNSFP_STATUS'],'not_supported')
        self.assertEqual(r[2]['info']['GF_DBNSFP_AF'],'.')

    def test_indel_at_same_position_is_not_absent_snv(self):
        self.make_vcf(records=[(10,'A','C','0/1'),(10,'AA','A','0/1')]);self.annotate()
        self.assertEqual(list(read_vcf(self.out/'annotated.vcf'))[1]['info']['GF_DBNSFP_STATUS'],'not_supported')

    def test_wrong_ref_never_matches(self):
        self.make_vcf(records=[(10,'T','C','0/1')]);self.annotate()
        self.assertEqual(list(read_vcf(self.out/'annotated.vcf'))[0]['info']['GF_DBNSFP_STATUS'],'absent_from_dbnsfp')

    def test_conflicting_and_flagged_frequencies_retained_unknown(self):
        self.make_db([self.row(),self.row(ac='2',af='0.002'),self.row(pos=20,**{'gnomAD4.1_joint_flag':'segdup'})]);self.annotate()
        e=Evidence(self.out/'dbnsfp.sqlite');self.addCleanup(e.close)
        self.assertEqual(e.get('1',10,'A','C')['frequency']['reason'],'conflicting_frequency_rows')
        self.assertIsNone(e.get('1',20,'A','C')['frequency']['af'])

    def test_query_warning_removes_partial_outputs(self):
        from genomeflow.dbnsfp import checked_query
        def query(argv,stdout=None):
            if '-R' in argv:raise ValueError('EOF warning')
            return checked_query(argv,stdout)
        with patch('genomeflow.dbnsfp.checked_query',side_effect=query):
            with self.assertRaisesRegex(ValueError,'EOF warning'):self.annotate()
        self.assertFalse((self.out/'annotated.vcf').exists());self.assertFalse((self.out/'summary.json').exists())

    def test_truncated_database_rejected(self):
        with self.db.open('r+b') as f:f.truncate(30)
        with self.assertRaisesRegex(ValueError,'EOF'):self.annotate()

    def test_candidate_filter_uses_correct_alt_and_retains_predictions(self):
        self.annotate();c=self.case();result=extract(c,self.out/'annotated.vcf',self.root/'candidates',self.out/'dbnsfp.sqlite')
        hit=next(v for v in result['variants'] if v['pos']==10)
        self.assertEqual(hit['alt'],'C');self.assertEqual(hit['frequency']['af'],0.001)
        self.assertEqual(hit['dbnsfp']['row_count'],2);self.assertEqual(hit['genes'],['GENE'])
        self.assertEqual(result['counts']['frequency_filtered_alleles'],1)
        self.assertIsNone(hit['classification'])

    def test_explicit_external_frequency_preserved(self):
        self.annotate();c=self.case(frequency={'field':'OTHER_AF','status':'unavailable','database':'external'})
        result=extract(c,self.out/'annotated.vcf',self.root/'candidates',self.out/'dbnsfp.sqlite')
        self.assertEqual(result['variants'][0]['frequency']['database'],'external')
        self.assertEqual(result['variants'][0]['dbnsfp']['frequency']['af'],0.02)

    def test_trio_complete_dag_and_handoff(self):
        self.make_vcf(samples=('child','dad','mom'))
        c=self.case(samples=('child','dad','mom'),resources=self.manifest());p=plan(c)
        self.assertIn('snv.dbnsfp',[n['id'] for n in p['nodes']]);state=run(p)
        self.assertEqual(state['modules']['dbnsfp']['status'],'completed');report(p['root'])
        hand=json.loads((Path(p['root'])/'rating_handoff.json').read_text())
        hit=next(v for v in hand['candidates'] if v['pos']==10)
        self.assertEqual(hit['allele_index'],2);self.assertEqual(hit['parent_calls']['father']['sample_id'],'dad')
        self.assertEqual(hit['dbnsfp']['row_count'],2)

    def test_missing_requested_resource_blocks_candidates(self):
        p=plan(self.case(annotation={'dbnsfp':True}));self.assertEqual(p['modules']['dbnsfp']['status'],'unavailable')
        self.assertNotIn('snv.candidates',[n['id'] for n in p['nodes']])

    def test_disabled_resource_not_silently_skipped(self):
        p=plan(self.case(resources=self.manifest(enabled=False)))
        self.assertEqual(p['modules']['snv']['status'],'unavailable')
        self.assertNotIn('snv.candidates',[n['id'] for n in p['nodes']])

    def test_sha_mismatch_blocks_candidates(self):
        p=plan(self.case(resources=self.manifest(sha256='0'*64)));state=run(p)
        self.assertEqual(state['steps']['snv.dbnsfp']['status'],'failed')
        self.assertEqual(state['steps']['snv.candidates']['status'],'blocked')
        self.assertFalse((Path(p['root'])/'steps/snv.candidates').exists())

    def test_explicit_opt_out(self):
        p=plan(self.case(resources=self.manifest(),annotation={'dbnsfp':False},frequency={}))
        self.assertNotIn('snv.dbnsfp',[n['id'] for n in p['nodes']]);self.assertIn('snv.candidates',[n['id'] for n in p['nodes']])

    def test_empty_vcf(self):
        self.make_vcf(records=[]);counts=self.annotate();self.assertFalse(counts)
        self.assertTrue((self.out/'summary.json').exists())

    def test_zero_exit_warning_is_failure(self):
        from genomeflow.dbnsfp import checked_query
        with patch('genomeflow.dbnsfp.subprocess.run',return_value=subprocess.CompletedProcess([],0,'','EOF marker missing')):
            with self.assertRaises(ValueError):checked_query(['tabix'])

    def test_missing_and_inconsistent_frequency(self):
        self.assertIsNone(joint_frequency([self.row(an='.')])['af'])
        self.assertEqual(joint_frequency([self.row(af='0.2')])['reason'],'inconsistent_AC_AN_AF')
        self.assertIsNone(joint_frequency([self.row(af='-1')])['af'])

if __name__=='__main__':unittest.main()
