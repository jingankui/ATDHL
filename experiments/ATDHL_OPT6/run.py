"""OPT6-L batch runner, Python 3.9+, standard library only."""
from pathlib import Path
from statistics import mean,median
from collections import defaultdict
from datetime import datetime
import os,sys,hashlib,math,shutil,subprocess,zipfile,csv,json,argparse
HERE=Path(__file__).resolve().parent
REG={'A':['NY','BAY','COL'],'B':['FLA','LKS','EUS'],'CTR':['CTR']}
ALL=sum(REG.values(),[])
CASES=[(m,k) for m in [0,1,3] for k in [5,20]]
def stamp():return datetime.now().strftime('%Y%m%d_%H%M%S_%f')
def load(f):
    with open(f,encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def save(f,rows):
    with open(f,'w',encoding='utf-8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as t:
        for b in iter(lambda:t.read(2**21),b''):h.update(b)
    return h.hexdigest()
def run(cmd,wd,log):
    with (wd/log).open('a',encoding='utf8') as f:
        p=subprocess.Popen(list(map(str,cmd)),cwd=wd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        for b in p.stdout:
            msg=b.decode('utf8','replace').rstrip()
            print(msg,flush=True);print(msg,file=f,flush=True)
        if p.wait():raise RuntimeError('Stopped. Inspect '+str(wd/log))
def build(root,wd):
    d=HERE/'src';B=root/'ATDHL-BaseIndex';S=root/'ATDHL-FullIndex/src'
    Q=HERE.parents[1]/'query';engine=Q/'l8'
    common=[S/'full_index.cpp',B/'src/base.cpp',B/'src/parallel_ch.cpp',engine/'knn_query.cpp',Q/'no_legacy.cpp']
    files=common+[d/'knn_main.cpp',d/'benchmark.cpp',engine/'knn_query.hpp',Q/'landmarks.hpp',S/'full_index.hpp']+sorted((B/'include/atdhl').glob('*.hpp'))
    data={x.name:digest(x) for x in files}
    (wd/'sources.json').write_text(json.dumps(data,indent=2))
    if os.name=='nt':
        if not shutil.which('cl') or os.getenv('VSCMD_ARG_TGT_ARCH','').lower() not in ('x64','amd64'):
            sys.exit('Use Visual Studio x64 Developer PowerShell (VSCMD_ARG_TGT_ARCH=x64).')
        flags=['cl','/nologo','/O2','/std:c++17','/EHsc','/utf-8','/openmp','/DNOMINMAX','/D_CRT_SECURE_NO_WARNINGS','/DNDEBUG','/I'+str(Q),'/I'+str(engine),'/I'+str(S),'/I'+str(B/'include')]
        run(flags+['/c']+files[:7],wd,'build.log')
        for x,y in [('knn_main','ATDHL_KNN.exe'),('benchmark','bench.exe')]:
            run(['link','/NOLOGO','/MACHINE:X64','/OUT:'+y]+[a.stem+'.obj' for a in common]+[x+'.obj'],wd,'build.log')
    else:
        run(['g++','-std=c++17','-O2','-DNDEBUG','-fopenmp','-I'+str(Q),'-I'+str(engine),'-I'+str(S),'-I'+str(B/'include'),'-c']+files[:7],wd,'build.log')
        for x,y in [('knn_main','ATDHL_KNN.exe'),('benchmark','bench.exe')]:
            run(['g++','-fopenmp','-o',y]+[a.stem+'.o' for a in common]+[x+'.o'],wd,'build.log')
    print('CLI:',wd/'ATDHL_KNN.exe')
def summarize(d,g,L,n,r,smoke):
    by=defaultdict(list); case=[(3,20)] if smoke else CASES
    for a in load(d/'queries.csv'):by[int(a['mask']),int(a['k']),a['method'],int(a['round'])].append(a)
    profiles=defaultdict(list)
    for a in load(d/'profile.csv'):profiles[int(a['mask']),int(a['k']),a['method']].append(a)
    rows=[];detail=[];sources=None
    def avg(a,key):return mean(float(x[key]) for x in a)
    for m,k in case:
        stat=dict(region=g,L=L,mask=m,k=k,queries=n,rounds=r)
        ratios=[]
        for alias,method in [('H','OPT5-H'),('L','OPT6-L'),('INE','INE')]:
            records=[];times=[]
            for j in range(1,r+1):
                block=by[m,k,method,j]
                src=[int(x['source']) for x in block]
                if sources is None:sources=src
                if len(block)!=n or src!=sources:raise ValueError('Missing or mismatched query batch')
                records+=block;times.append(avg(block,'ms'))
                detail.append(dict(region=g,L=L,mask=m,k=k,method=method,round=j,ms=times[-1]))
            stat[alias+'_ms']=mean(times)
            stat[alias+'_p95_ms']=sorted(float(a['ms']) for a in records)[math.ceil(len(records)*.95)-1]
            if alias=='H':base_times=times
            if alias=='L':ratios=[h/l for h,l in zip(base_times,times)]
            if alias!='INE':
                for field in ['refined','expanded','hub_terms','boundary_probes','exact_calls','screened','pruned','early']:
                    stat[alias+'_'+field]=avg(records,field)
                prof=profiles[m,k,method]
                if len(prof)!=n:raise ValueError('Incomplete profile')
                stat[alias+'_profile_hub_ms']=avg(prof,'hub_ms')
        stat.update(speedup=stat['H_ms']/stat['L_ms'],round_ratio_median=median(ratios),wins=sum(x>1 for x in ratios))
        print('%s mask=%d k=%d H=%.5f L=%.5f INE=%.5f H/L=%.3f'%(g,m,k,stat['H_ms'],stat['L_ms'],stat['INE_ms'],stat['speedup']))
        rows.append(stat)
    save(d/'rounds.csv',detail);save(d/'summary.csv',rows)
def evidence(d):
    fp={};sizes={}
    for x in ['match.data','mask0.object','mask1.object','mask3.object','k5.qu','k20.qu']:
        f=d/x;fp[x]=digest(f)
        with f.open('rb') as fd:sizes[x]=int(fd.readline().split()[0])
    (d/'workload.json').write_text(json.dumps(dict(sha256=fp,counts=sizes),indent=2))
def materialize(d,g):
    dest=d/'external/results/KNN_External'
    dest.mkdir(parents=True,exist_ok=True)
    counts=json.loads((d/'workload.json').read_text())['counts']
    with (d/'match.data').open() as f:n,e=f.readline().split()
    for m,k in CASES:
        tag=f'{g}_mask{m}_tau0_k{k}'
        for x,y in [('data','match.data'),('object',f'mask{m}.object'),('qu',f'k{k}.qu')]:
            target=dest/(tag+'.'+x)
            try:os.link(d/y,target)
            except OSError:shutil.copyfile(d/y,target)
        num=counts[f'mask{m}.object']
        (dest/(tag+'.manifest.txt')).write_text(f'fixed_profile_mask={m}\nLCC=0/1\nquality=0,0,0,0,0,0,0,0,\ngraph_vertices={n}\ngraph_edges={e}\nobjects={num}\nall_ids=normalized_id_plus_one\nqueries_request_k_plus_one_to_exclude_center_afterwards\n')
def combine(d,g,root):
    ev=json.loads((d/'workload.json').read_text());rows=load(d/'summary.csv')
    ext=root/'results/KNN_External';summary=ext/(g+'_External_E1_summary.csv')
    new=d/'external/results/KNN_External'/summary.name
    if new.is_file():
        ext=new.parent;summary=new
        shutil.copyfile(new,d/new.name)
    prior=load(summary) if summary.is_file() else []
    if not prior:
        alt=root/'results/ATDHL_FullPipeline/KNN_Experiments'/g/'E1_OPT5H/E1_four_methods_comparison.csv'
        if alt.is_file():prior=load(alt);summary=alt
    for row in rows:
        m,k=row['mask'],row['k'];tag=g+'_mask'+m+'_tau0_k'+k
        row.update(external_status='missing or incomplete',gtree_ms='',knnindex_ms='',G_over_L='',gtree_verified='',knnindex_verified='')
        p=[x for x in prior if x['region']==g and x['mask']==m and x['k']==k]
        if len(p)!=1:continue
        t=p[0]
        try:
            if int(t.get('queries',1000))!=1000 or int(t.get('objects',t.get('fixed_objects',-1)))!=ev['counts']['mask'+m+'.object']:continue
            if not all(int(t[z+'_independent_verified'])>0 for z in ('gtree','knnindex')):continue
            gt,ki=float(t['gtree_mean_ms']),float(t['knnindex_mean_ms'])
            if not (0<gt<math.inf and 0<ki<math.inf):continue
        except (ValueError,KeyError,TypeError):continue
        row['external_status']='export absent or different'
        pairs={'qu':'k'+k+'.qu','object':'mask'+m+'.object','data':'match.data'}
        if not all((ext/(tag+'.'+x)).is_file() and digest(ext/(tag+'.'+x))==ev['sha256'][y] for x,y in pairs.items()):continue
        row.update(external_status=('matched export / new WSL' if summary==new else 'matched export / historical WSL'),gtree_ms=gt,knnindex_ms=ki,G_over_L=gt/float(row['L_ms']),gtree_verified=t['gtree_independent_verified'],knnindex_verified=t['knnindex_independent_verified'])
    save(d/'comparison.csv',rows)
    print(g,'matched external rows:',sum(bool(a['gtree_ms']) for a in rows),'/ 6')
    return rows
def archive(wd,dirs,main):
    z=wd/'report.zip'
    with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as f:
        for x in [*wd.glob('*.json'),*wd.glob('*.log'),*wd.glob('*.csv')]:f.write(x,x.name)
        for g,d in dirs.items():
            for x in d.iterdir():
                if x.suffix in ('.csv','.json','.log','.txt'):f.write(x,g+'/'+x.name)
            if main:
                for name in ['sources.json','build.log']:
                    if (d.parent/name).exists():f.write(d.parent/name,g+'/'+name)
    print('Upload:',z)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    modes=p.add_mutually_exclusive_group(required=True)
    modes.add_argument('--batch',choices=list(REG));modes.add_argument('--region',choices=ALL);modes.add_argument('--collect',action='store_true');modes.add_argument('--build',action='store_true')
    p.add_argument('--landmarks',type=int,default=8,choices=range(1,65),metavar='1..64')
    p.add_argument('--smoke',action='store_true');p.add_argument('--allow-large',action='store_true')
    p.add_argument('--fresh',action='store_true',help='New complete run instead of resuming completed regions')
    a=p.parse_args();L=a.landmarks;root=a.root.resolve()
    pipe=root/'results/ATDHL_FullPipeline'
    if not pipe.is_dir():sys.exit('Missing '+str(pipe))
    dest=root/'results/OPT6_E1'/('L'+str(L));dest.mkdir(parents=True,exist_ok=True)
    wd=dest/(stamp()+'_'+('collect' if a.collect else 'smoke' if a.smoke else 'run'));wd.mkdir()
    print('Output:',wd,flush=True)
    def latest(g,mode):
        paths=sorted(dest.glob('*_'+mode+'/'+g+'/PASS.txt'))
        return paths[-1].parent if paths else None
    dirs={};combined=[]
    if a.collect:
        for g in ALL:
            d=latest(g,'run')
            if not d:print('No completed run:',g);continue
            print('Using',d);dirs[g]=d;combined+=combine(d,g,root)
        if not combined:sys.exit('No results for this L')
        save(wd/'all.csv',combined);archive(wd,dirs,True);return
    regions=REG[a.batch] if a.batch else [a.region] if a.region else []
    if 'CTR' in regions and (not a.allow_large or (not a.smoke and not latest('CTR','smoke'))):
        sys.exit('CTR requires --allow-large and a successful --smoke at the same L first.')
    build(root,wd)
    for g in regions:
        old=latest(g,'run')
        if old and not a.fresh and not a.smoke:
            print('Resuming: already done',g,old);dirs[g]=old;continue
        b=pipe/g/'base/ATDHL_BaseIndex.bin';ix=pipe/g/'ech-dynamic/td-md-fill/index/ATDHL_FullIndex.bin'
        for f in (b,ix):
            if not f.is_file():sys.exit('Missing '+str(f))
        d=wd/g;d.mkdir();cache=dest/'cache'/g;cache.mkdir(parents=True,exist_ok=True)
        n,r,v=(20,1,20) if a.smoke else (1000,6,50 if g=='CTR' else 200)
        cmd=[wd/'bench.exe',b,ix,cache/'g64p2.bin',cache/'hubs.bin',n,r,v,L,20261201,cache/'landmarks.bin',int(a.smoke)]
        (d/'config.json').write_text(json.dumps(dict(region=g,L=L,queries=n,rounds=r,check_prefix=v,seed=20261201,base_bytes=b.stat().st_size,index_bytes=ix.stat().st_size,run=wd.name,executable_sha256=digest(wd/'bench.exe')),indent=2))
        print('Running',g,flush=True)
        run(cmd,d,'run.log')
        if all(x['status']=='build' for x in load(d/'setup.csv')):
            shutil.copyfile(d/'setup.csv',cache/'cold_setup.csv')
        if (cache/'cold_setup.csv').exists():shutil.copyfile(cache/'cold_setup.csv',d/'cold_setup.csv')
        summarize(d,g,L,n,r,a.smoke)
        if not a.smoke:
            evidence(d)
            matches=combine(d,g,root)
            if g=='CTR' or not all(x['gtree_ms'] for x in matches):
                materialize(d,g)
                print('External inputs:',d/'external')
            else:
                for f in list(d.glob('*.qu'))+list(d.glob('*.object'))+[d/'match.data']:f.unlink()
        (d/'PASS.txt').write_text('Passed '+wd.name+'\n')
        dirs[g]=d
    if dirs:archive(wd,dirs,True)
if __name__=='__main__':main()
