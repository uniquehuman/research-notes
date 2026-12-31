"""Run in the unzipped tree. All inputs are local. Requires Python 3.11+, NumPy 2 and Pillow."""
from pathlib import Path
import subprocess as sp,sys,os,argparse
base=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--raw',action='store_true',help='Re-extract from DESI, SDSS and WMAP in DATA, including NOIRLab field CSV')
parser.add_argument('--quick',action='store_true',help='Skip slow Monte Carlo, use cached mock arrays')
args=parser.parse_args()
data=Path(os.environ.get('DATA',Path.home()/'Downloads')).resolve()
os.environ['DATA']=str(data)
def run(folder,program,*args,log=None):
 print(folder,program,flush=True)
 path=base/folder
 r=sp.run([sys.executable,'-B',program,*args],cwd=path,capture_output=True,text=True)
 if r.returncode:
  print(r.stdout);print(r.stderr);r.check_returncode()
 if log:(path/log).write_text(r.stdout)
if args.raw:
 run('giantbr','measure.py')
 run('giantbr','inner_sky.py')
 run('giantbr','crossmatch.py',str(data/'SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits'))
 run('giantgr','register.py')
 run('giantgr','gr_fit.py',log='gr_fit.txt')
 run('giantgr','gr_sdss.py',log='gr_sdss.txt')
 run('rings','prepare.py',log='prepare.log')
 run('giantcmb','cmb_wmap.py',str(data/'wmap_ilc_9yr_v5.fits'),log='wmap.log')
 run('giantcmb','cmb_registration.py',str(data/'wmap_ilc_9yr_v5.fits'),log='report_wmap/registration.log')
run('giantbr','inner_geometry.py')
if not args.quick:
 run('giantbr','inner_depth.py')
 run('giantgr','outer_depth.py',log='outer_depth.txt')
run('rings','stats.py',log='counts.log')
run('rings','pair.py',log='pair.log')
run('rings','centers.py',log='centers.log')
if not args.quick:
 run('rings','mocks.py',log='mock.log')
run('rings','coverage.py',log='coverage.log')
run('rings','audit.py',log='audit.log')
run('giantcmb','cmb_gaussian.py',log='report_wmap/gaussian.log')
run('rings','figures.py')
print('Finished. See rings/counts.log, coverage.log, centers.log, giantgr/outer_depth.txt, giantbr/inner_depth.json and giantcmb/report_wmap.')
