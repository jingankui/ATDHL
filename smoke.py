"""End-to-end deterministic fixture. No external datasets required."""
from pathlib import Path
import csv,sys,tempfile,subprocess
B=Path(sys.argv[1] if len(sys.argv)>1 else 'build').resolve()
with tempfile.TemporaryDirectory() as s:
 w=Path(s)
 def run(exe,*args):
  subprocess.run([str(B/exe),*map(str,args)],cwd=w,check=True)
 fixture=Path(__file__).resolve().parent/'ATDHL-FullIndex/tests'
 for mode in ('inertial-flow','kahip'):
  run('ATDHL_Partition_Adapter','--mode',mode,'--nodes',fixture/'partitioners_grid_100.cnode','--edges',fixture/'partitioners_grid_100.cedge','--partition',fixture/'partitioners_grid_100.kahip.parts','--U',22,'--out',mode+'.txt','--metrics',mode+'.csv')
 n=4096
 with (w/'tiny.gr').open('w') as f:
  print('p sp',n,4*n+2,file=f)
  # A two-edge route through vertex n beats travel inside the first block.
  print("a",n,256,1,file=f)
  print("a",256,n,1,file=f)
  for i in range(n):
   for d in [-2,-1,1,2]:print('a',1+i,1+(i+d)%n,abs(d),file=f)
 run('ATDHL_BaseIndex','--input-d','tiny.gr','--out','base','--density',1,'--categories',8,'--seed',20261201,'--ch','--ch-order','dynamic-ed','--ch-threads',2)
 base=w/'base/ATDHL_BaseIndex.bin'
 ch=next((w/'base').rglob('*CH*distance*.bin'))
 jobs=list(range(20))
 (w/'jobs.txt').write_text(' '.join(map(str,jobs+jobs+jobs[::-1])))
 ref=None
 for p in (64,128,256):
  with (w/'part.txt').open('w') as f:
   for i in range(n):
    if i%p==0:print('partition %d:'%(i//p),file=f)
    print(i+1,file=f)
  for order in ('md','md-fill'):
   sub=w/(order+str(p))
   run('ATDHL_FullIndex','--base',base,'--partition','part.txt','--backend','ech','--ch',ch,'--out',sub,'--threads',2,'--td-order',order,'--verify',10,'--verify-boundary',10,'--verify-constraints',10)
   run('e2_q3',base,sub/'ATDHL_FullIndex.bin',20,2,1)
   ans=(w/'answers.csv').read_bytes()
   if not ref:ref=ans
   if ref!=ans or len(ans.splitlines())!=301:raise RuntimeError('inconsistent or short answer')
 for name in ('distance','fixed','streams','fls','ablation'):
  subprocess.run([sys.executable,str(Path(__file__).with_name("run.py")),name,"--build",str(B),"--base",str(base),"--full",str(sub/"ATDHL_FullIndex.bin"),"--smoke","--out",str(w/name)],check=True)
 print('PASS synthetic graph, 3 layouts x 2 orders, Q3 vs INE')
