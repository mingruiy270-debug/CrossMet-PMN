"""Check input and output constraints on temporary copies of the examples."""
import unittest,tempfile,shutil,json,os,csv,gzip
from pathlib import Path
from unittest.mock import patch
from crossmet_pmn.validation import load_recipe
from crossmet_pmn.scoring import score
from crossmet_pmn.evaluation import evaluate
from crossmet_pmn.evidence import export
from crossmet_pmn.io import table,jsonlines,write_table,write_json,write_jsonlines
from crossmet_pmn.cli import run,audit_inherited,main
from crossmet_pmn.external import rank,weight

class Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.examples=Path(os.environ['CROSSMET_TEST_EXAMPLES'])
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='crossmet_fixture_');self.root=Path(self.tmp.name);self.bundle=self.root/'bundle'
        shutil.copytree(self.examples/'frozen_op1_gse6988',self.bundle);self.path=self.bundle/'recipe.json';self.recipe=json.loads(self.path.read_text(encoding='utf8'))
    def tearDown(self):self.tmp.cleanup()
    def components(self):return list(table(self.bundle/self.recipe['components']))
    def change(self,fn):
        rr=self.components();fn(rr);write_table(self.bundle/self.recipe['components'],rr)
    def invalid(self,fn):
        fn()
        with self.assertRaises((ValueError,KeyError,OSError,EOFError)):load_recipe(self.path)
    def test_duplicate_identity(self):self.invalid(lambda:self.change(lambda q:q[0].update(candidate_id=q[1]['candidate_id'])))
    def test_wrong_scene(self):self.invalid(lambda:self.change(lambda q:q[0].update(scenario='wrong')))
    def test_wrong_organ(self):self.invalid(lambda:self.change(lambda q:q[0].update(target='Lung')))
    def test_wrong_reference(self):self.invalid(lambda:self.change(lambda q:[r.update(reference_id='wrong') for r in q]))
    def test_wrong_universe(self):self.invalid(lambda:self.change(lambda q:q.pop()))
    def test_wrong_borda(self):self.invalid(lambda:self.change(lambda q:[r.update(borda_definition='Borda_PSK') for r in q]))
    def test_answer_injection(self):self.invalid(lambda:self.change(lambda q:[r.update(expected_score='0') for r in q]))
    def test_nonfinite(self):self.invalid(lambda:self.change(lambda q:q[0].update(Primary='nan')))
    def test_double_hpa_bound(self):self.invalid(lambda:self.change(lambda q:q[0].update(K_upper=str(float(q[0]['K_upper'])+.5))))
    def test_crc_file_references(self):
        folder=self.root/'crc'
        shutil.copytree(self.examples/'frozen_crc41258',folder)
        recipe=folder/'recipe.json'
        p=folder/json.loads(recipe.read_text(encoding='utf8'))['crc_config']
        cfg=json.loads(p.read_text(encoding='utf8'))
        if cfg.get('version')!='6A.1':
            self.skipTest('Earlier input version')
        for field in ('input','curated','context'):
            self.assertTrue((folder/cfg[field]).is_file())
        cfg['curated']='inputs/missing.jsonl.gz'
        write_json(p,cfg)
        with self.assertRaisesRegex(ValueError,'differs from recipe'):
            load_recipe(recipe)
    def test_missing_file(self):self.invalid(lambda:(self.bundle/self.recipe['sources']).unlink())
    def test_bad_gzip(self):self.invalid(lambda:(self.bundle/self.recipe['components']).write_bytes(b'not gzip'))
    def test_malformed_tsv(self):self.invalid(lambda:write_table(self.bundle/self.recipe['components'],[{'x':'1','x2':'2'}]))
    def test_bad_source_root(self):
        def f():
            rr=list(jsonlines(self.bundle/self.recipe['facts']));next(r for r in rr if r['source_kind']=='file')['source_root_id']='archive';write_jsonlines(self.bundle/self.recipe['facts'],rr)
        self.invalid(f)
    def test_bad_source_key(self):
        def f():
            rr=list(jsonlines(self.bundle/self.recipe['facts']));next(r for r in rr if r['source_kind']=='file')['source_selector_json']=json.dumps({'type':'source_id','value':'absent'});write_jsonlines(self.bundle/self.recipe['facts'],rr)
        self.invalid(f)
    def test_bad_source_type(self):
        def f():
            rr=list(jsonlines(self.bundle/self.recipe['facts']));rr[0]['source_kind']='pretend_checked';write_jsonlines(self.bundle/self.recipe['facts'],rr)
        self.invalid(f)
    def test_false_projection(self):
        def f():
            rr=list(jsonlines(self.bundle/self.recipe['facts']));next(r for r in rr if r['source_kind']=='file')['value_json']='{"fiction":1}';write_jsonlines(self.bundle/self.recipe['facts'],rr)
        self.invalid(f)
    def test_path_escape(self):
        self.recipe['components']='../outside.tsv';write_json(self.path,self.recipe)
        with self.assertRaises(ValueError):load_recipe(self.path)
    def test_paired_PDAC_legal_and_no_D1(self):
        q=load_recipe(self.examples/'frozen_pa1_main/recipe.json');rr=score(q[2],q[1]);self.assertTrue(all(r['Lesion']=='NA' and r['method']!='D1' for r in rr))
        q[1]['methods'].append('D1');write_json(self.path,q[1])
        with self.assertRaises(ValueError):load_recipe(self.path)
    def test_no_receiver_state(self):
        q=load_recipe(self.path);rr=[r for r in q[2] if r['n_receivers']=='0'];self.assertTrue(rr);self.assertTrue(all(float(r['b_lower'])==0 and float(r['b_upper'])==1 for r in rr))
    def test_partial_source_fixed_denominator(self):
        def change(rr):
            r=rr[0];m=float(r['S_malignant']);r.update(S_fibroblast='NA',S_lower=str(m/2),S_upper=str((1+m)/2))
        self.change(change);q=load_recipe(self.path);rr=score(q[2],q[1]);r=next(r for r in rr if r['gene']==q[2][0]['gene'] and r['method']=='S_only');self.assertAlmostEqual(r['score_upper']-r['score_lower'],.5)
    def test_annotation_only(self):
        q=load_recipe(self.path);rr=score(q[2],q[1]);facts=q[4];f=next(f for f in facts if f['origin_type']=='curated');f['assertion_text']='CONTROLLED display only';f['independence_reason']='CONTROLLED sharing note'
        write_jsonlines(self.bundle/self.recipe['facts'],facts);q2=load_recipe(self.path);rr2=score(q2[2],q2[1]);self.assertEqual(rr,rr2)
        evidence,_,_=export(q2[2],rr2,q2[3],q2[4],q2[1]);self.assertTrue(any(e['assertion_text']=='CONTROLLED display only' for e in evidence))
    def test_component_change_updates_evaluation(self):
        q=load_recipe(self.path);rr=score(q[2],q[1]);before=evaluate(rr,q[6],'BC1')
        def change(rows):
            r=next(r for r in rows if r['gene']=='VEGFA');r['Primary']='0';r['D_lower']=str(float(r['Lesion'])/2)
        self.change(change);q2=load_recipe(self.path);rr2=score(q2[2],q2[1]);after=evaluate(rr2,q2[6],'BC1')
        def h(es):return next(e['hits'] for e in es if e['method']=='source_D' and e['track']=='E1_E2' and e['budget']==20)
        self.assertNotEqual(h(before),h(after));self.assertEqual([r['score_lower'] for r in rr if r['method']=='S_K'],[r['score_lower'] for r in rr2 if r['method']=='S_K'])
    def test_labels_do_not_change_rank(self):
        q=load_recipe(self.path);r=score(q[2],q[1]);write_table(self.bundle/self.recipe['labels'],[],list(q[6][0]));q2=load_recipe(self.path);self.assertEqual(r,score(q2[2],q2[1]));self.assertTrue(all(e['recall_all']=='NA' for e in evaluate(r,q2[6],'BC1')))
    def test_all_unmeasured(self):
        q=load_recipe(self.path);r=score(q[2],q[1]);labels=[dict(q[6][0],stable_factor_id='NCBIGene:unmeasured_fixture')];es=evaluate(r,labels,'BC1');self.assertTrue(all(e['measured_positives']==0 and e['hits']==0 and e['recall_measured']=='NA' for e in es))
    def test_no_qualification(self):
        self.change(lambda rows:[r.update(eligibility_frozen='E0') for r in rows]);q=load_recipe(self.path);r=score(q[2],q[1]);es=evaluate(r,q[6],'BC1');self.assertTrue(all(e['actual_budget']==0 and e['recall_eligible']=='NA' for e in es if e['track']=='E1_E2'))
    def test_ties_and_capacity(self):
        r=rank({str(i):1 for i in range(25)});self.assertAlmostEqual(sum(weight(x,20) for x in r.values()),20);self.assertEqual(sum(weight(x,20) for x in rank({'a':1,'b':1}).values()),2)
    def test_reordered(self):
        q=load_recipe(self.path);before=score(q[2],q[1]);self.change(lambda rr:rr.reverse());q=load_recipe(self.path);self.assertEqual(before,score(q[2],q[1]))
    def test_output_existing_or_input(self):
        sentinel=self.root/'output';sentinel.mkdir();(sentinel/'keep').write_text('keep')
        with self.assertRaises(ValueError):run(self.path,sentinel)
        with self.assertRaises(ValueError):run(self.path,self.bundle)
        self.assertEqual((sentinel/'keep').read_text(),'keep')
    def test_write_failure_not_success(self):
        out=self.root/'writefail'
        with patch('crossmet_pmn.cli.write_table',side_effect=OSError('controlled output failure')):
            with self.assertRaises(OSError):run(self.path,out)
        self.assertEqual(json.loads((out/'run.json').read_text())['status'],'failed')
    def test_inherited_format_only(self):
        inp=self.root/'old.tsv';out=self.root/'imported.tsv';write_table(inp,[dict(row_id='1',source_path='missing.tsv',source_row_key='not_found',hits='0',result_state='claimed_checked')]);audit_inherited(inp,out);r=list(table(out))[0]
        self.assertEqual(r['result_state'],'imported_format_validated');self.assertEqual(r['source_verification_status'],'not_performed_by_this_command')
        with self.assertRaises(ValueError):audit_inherited(inp,inp)
    def test_unsupported_flags(self):
        for args in [['run','--recipe',str(self.path),'--out','x','--html'],['gui'],['run','--geo','GSE41258']]:
            with self.assertRaises(SystemExit) as e:main(args)
            self.assertNotEqual(e.exception.code,0)

if __name__=='__main__':
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Contract);result=unittest.TextTestRunner(verbosity=1).run(suite)
    Path(os.environ['CROSSMET_TEST_REPORT']).write_text(json.dumps(dict(tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),successful=result.wasSuccessful())),encoding='utf8')
    raise SystemExit(0 if result.wasSuccessful() else 1)
