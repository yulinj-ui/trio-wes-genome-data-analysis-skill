import json,tempfile,unittest,sys
from pathlib import Path
from unittest.mock import patch
from genomeflow.common import load_case,write_json
from genomeflow.workflow import plan
from genomeflow.structural import integrate
class WorkflowTests(unittest.TestCase):
 def setUp(self):self.tmp=tempfile.TemporaryDirectory();self.d=Path(self.tmp.name)
 def tearDown(self):self.tmp.cleanup()
 def case(self,**updates):
  c={'schema_version':1,'case_id':'test','build':'GRCh38','assay':'WES','family_mode':'singleton','samples':[{'id':'s','sex':'XX'}],'probands':['s'],'output':str(self.d/'runs'),'reference':str(self.d/'missing.fa'),'wes_cnv':{'enabled':True},'wgs_sv':{'enabled':True},'roh':{'enabled':True}}
  c.update(updates);p=self.d/'case.json';write_json(p,c);return load_case(p)
 def test_missing_dependencies_generates_plan(self):
  p=plan(self.case());self.assertEqual(p['modules']['wes_cnv']['status'],'unavailable');self.assertEqual(p['modules']['small_variant_calling']['status'],'unavailable');self.assertEqual(p['nodes'],[])
 def test_input_output_overlap_rejected(self):
  c=self.case(vcf=str(self.d/'runs/test/input.vcf'))
  with self.assertRaises(ValueError):plan(c)
 def test_wes_roh_not_assumed_validated(self):
  p=plan(self.case());self.assertTrue(any('WES ROH' in x for x in p['modules']['roh']['reasons']))
 def test_no_cnv_false_negative(self):
  c=self.case();out=integrate(c,[],[],[]);self.assertEqual(out['cnv_sv'],[]);self.assertNotIn('negative',str(out))
 def test_snv_cnv_unknown_phase(self):
  bed=self.d/'gene.bed';bed.write_text('chr1\t0\t200\tG\n');c=self.case(gene_bed=str(bed))
  vcf=self.d/'cnv.vcf';vcf.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nchr1\t100\t.\tN\t<DEL>\t100\tPASS\tEND=180;SVTYPE=DEL\tGT:CN\t0/1:1\n')
  out=integrate(c,[{'variant_id':'v','proband':'s','genes':['G']}],[vcf],[]);self.assertEqual(out['snv_cnv_pairs'][0]['phase'],'unknown');self.assertIsNone(out['cnv_sv'][0]['classification'])
if __name__=='__main__':unittest.main()
