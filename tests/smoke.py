"""Check an installed package using a supplied example."""
from pathlib import Path
import argparse,subprocess,sys,json,gzip,csv
def main():
 p=argparse.ArgumentParser();p.add_argument('--examples',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--report',action='store_true');a=p.parse_args()
 examples=a.examples.resolve();out=a.out.resolve()
 if out.exists() and any(out.iterdir()):raise ValueError('test output must be new/empty')
 out.mkdir(parents=True,exist_ok=True)
 import crossmet_pmn
 from importlib.metadata import version
 assert crossmet_pmn.__version__==version('crossmet-pmn')
 from crossmet_pmn.external import weight
 assert abs(weight((1,3),2)-2/3)<1e-15 and weight(None,20)==0
 def cli(*args,code=0):
  r=subprocess.run([sys.executable,'-m','crossmet_pmn',*map(str,args)],cwd=out,capture_output=True,text=True,encoding='utf8')
  if r.returncode!=code:raise AssertionError(r.stdout+r.stderr)
  return r
 cli('--version');recipe=examples/'frozen_crc41258/recipe.json'
 cli('validate','--recipe',recipe);cli('run','--recipe',recipe,'--out',out/'crc')
 run=json.loads((out/'crc/run.json').read_text(encoding='utf8'));assert run['ranking_rows']==75012 and run['dossiers']==69
 cli('run','--recipe',recipe,'--out',out/'crc',code=2)
 r=cli('doctor','--rscript',out/'does-not-exist',code=2);assert not (out/'does-not-exist').exists()
 if a.report:
  cli('report','--results',out/'crc','--out',out/'report')
  report=out/'report'
  for asset in ('logo.svg','contours.svg','identity.css','collection.js'):
   assert (report/'assets'/asset).is_file(),asset
  for page in (report/'index.html', *report.glob('scene-*.html')):
   html=page.read_text(encoding='utf8')
   assert 'href="assets/logo.svg"' in html and 'href="assets/identity.css"' in html,page
 (out/'smoke.json').write_text(json.dumps({'status':'passed','version':crossmet_pmn.__version__,'report_tested':a.report,'scope':'installation and example run'},indent=2),encoding='utf8')
 print('Smoke passed')
if __name__=='__main__':main()
