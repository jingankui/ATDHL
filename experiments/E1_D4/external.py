"""WSL fixed-set runs for the four predicates. No edits to baseline sources."""
from run import *
import time,re
base=Path.home()/'RoadKNN-Baselines'
scripts=base/'scripts';kn=base/'KNN-Index'
def call(cmd,w,log,inp=None):
    print(w.name,log,flush=True)
    with (w/log).open('wb') as f:
        t=time.perf_counter()
        x=subprocess.run(list(map(str,cmd)),cwd=w,stdout=f,stderr=subprocess.STDOUT)
        sec=time.perf_counter()-t
    if x.returncode:
        print((w/log).read_text(errors='replace')[-1000:]);sys.exit('Failed: '+str(w/log))
    return sec
def profile(c,d,w,lab,token,limit):
    q=c['profile'];k=int(c['k']);n=int(c['queries']);w.mkdir()
    first=lab/'Q1'
    for ext in ['qu','object']:(w/('input.'+ext)).symlink_to(d/(q+'.'+ext))
    (w/'input.data').symlink_to(d/'network.data')
    if q=='Q1':
        call(['python3',scripts/'prepare_fixed_profile.py','--prefix',w/'input','--out',w],w,'prepare.log')
        bng=call([kn/'bng','knn.data',lab/'knn.idx'],w,'bng.log')
        (lab/'bng_time.txt').write_text(str(bng))
    else:
        for x in ['cal.cedge','cal.cnode','knn.data']:(w/x).symlink_to(first/x)
        for x in ['object','qu']:shutil.copyfile(w/('input.'+x),w/('knn.'+x))
        with (w/'knn.object').open() as f,(w/'cal.object').open('w') as out:
            next(f)
            for i,v in enumerate(f):print(int(v)-1,i,file=out)
        with (w/'knn.qu').open() as f,(w/'gtree.queries').open('w') as out:
            next(f)
            for row in f:
                v,h=map(int,row.split());print(v-1,h,file=out)
        bng=float((lab/'bng_time.txt').read_text())
    for ext in ['object','qu']:
        if digest(w/('knn.'+ext))!=digest(d/(q+'.'+ext)):raise ValueError('Adapter changed inputs')
    (w/'knn.idx').symlink_to(lab/'knn.idx')
    call(['bash',scripts/'run_gtree_profile.sh',w],w,'gtree_run.log')
    call(['python3',scripts/'verify_gtree_vs_dijkstra_tiesafe.py',w,'--limit',limit],w,'gt_verify.log')
    args=['knn.idx','knn.object','-q','knn.qu','opt',k+1]
    call([kn/'qu',*args],w,'knn.log')
    call([kn/'qu_verify',*args],w,'knn_verify.log')
    if sum(x.startswith('KNN_RESULT ') for x in (w/'knn_verify.log').read_text().splitlines())!=n:raise ValueError('KNN answer count')
    call(['python3',scripts/'verify_knnindex.py','--work',w,'--k',k,'--limit',limit,'--results',w/'knn_verify.log'],w,'verify.log')
    gv=load(w/'gtree_tiesafe_verification.csv');kv=json.loads((w/'knn_verification_summary.json').read_text())
    if len(gv)!=limit or not all(x['tie_safe_equal'].lower()=='true' for x in gv) or int(kv['passed'])!=limit or int(kv['failed']):raise ValueError('Verification incomplete')
    text=(w/'gtree_query.log').read_text(errors='replace')
    vals=[int(v)*.01 for v in re.findall(r'KNN_SEARCH.*?RESULT:\s*(\d+)\s*\(0\.01MS\)',text)]
    if len(vals)!=n:raise ValueError('G-tree timing records '+str(len(vals)))
    def get(file,pat):
        m=re.search(pat,(w/file).read_text(errors='replace'))
        if not m:raise ValueError('Cannot identify timing in '+str(w/file))
        return float(m[1])
    ki=get('knn.log',r'Average query time:\s*([\d.eE+-]+)\s*us')/1000
    kb=get('knn.log',r'KNN-Index Construction time:\s*([\d.eE+-]+)\s*s')
    gb=get('gtree_build_resources.txt',r'wall_s=([\d.]+)')
    if not (0<ki<math.inf and 0<mean(vals)<math.inf):raise ValueError('Invalid timer')
    for f in ['gtree_tiesafe_verification.csv','knn_verification_summary.json','gtree_build_resources.txt','gtree_query_resources.txt','knn.log']:
        shutil.copyfile(w/f,d/(q+'_'+f))
    return dict(profile=q,k=k,objects=c['objects'],gtree_prepared_ms=mean(vals),knnindex_prepared_ms=ki,gtree_build_wall_s=gb,knn_object_build_s=kb,bn_graph_once_per_region_s=bng,gtree_verified=len(gv),knn_verified=kv['passed'],input_id=token,wsl_dir=str(w))
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    p.add_argument('--regions',nargs='+',choices=ALL,default=ALL);p.add_argument('--smoke',action='store_true')
    a=p.parse_args()
    for f in [scripts/x for x in ['prepare_fixed_profile.py','run_gtree_profile.sh','verify_gtree_vs_dijkstra_tiesafe.py','verify_knnindex.py']]+[kn/x for x in ['bng','qu','qu_verify']]+[base/'GTree/src/gtree'/x for x in ['gtree_build','gtree_query']]:
        if not f.is_file():sys.exit('Missing '+str(f))
    for g in dict.fromkeys(a.regions):
        d=latest(a.root.resolve(),g,a.smoke);token=digest(d/'inputs.json')
        for name,h in json.loads((d/'inputs.json').read_text()).items():
            if digest(d/name)!=h:sys.exit('Input mismatch '+name)
        lab=base/'D4'/d.parent.name/g;lab.mkdir(parents=True,exist_ok=True)
        out=[];limit=20 if a.smoke else 100
        print(g,lab,flush=True)
        for c in load(d/'profiles.csv'):
            w=lab/c['profile'];done=w/'done.json'
            if done.exists():
                row=json.loads(done.read_text())
                if row['input_id']!=token:sys.exit('Stale work folder')
            else:
                if w.exists():w.rename(lab/(w.name+'_failed_'+stamp()))
                row=profile(c,d,w,lab,token,limit)
                done.write_text(json.dumps(row,indent=2))
            out.append(row)
        save(d/'external.tmp',out);(d/'external.tmp').replace(d/'external.csv')
        print('[PASS]',g,d/'external.csv')
if __name__=='__main__':main()
