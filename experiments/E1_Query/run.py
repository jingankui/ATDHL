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
    files=common+[d/'dynamic.cpp',engine/'knn_query.hpp',Q/'landmarks.hpp',S/'full_index.hpp']+sorted((B/'include/atdhl').glob('*.hpp'))
    data={x.name:digest(x) for x in files}
    (wd/'sources.json').write_text(json.dumps(data,indent=2))
    if os.name=='nt':
        if not shutil.which('cl') or os.getenv('VSCMD_ARG_TGT_ARCH','').lower() not in ('x64','amd64'):
            sys.exit('Use Visual Studio x64 Developer PowerShell (VSCMD_ARG_TGT_ARCH=x64).')
        flags=['cl','/nologo','/O2','/std:c++17','/EHsc','/utf-8','/openmp','/DNOMINMAX','/D_CRT_SECURE_NO_WARNINGS','/DNDEBUG','/I'+str(Q),'/I'+str(engine),'/I'+str(S),'/I'+str(B/'include')]
        run(flags+['/c']+files[:6],wd,'build.log')
        for x,y in [('dynamic','dynamic.exe')]:
            run(['link','/NOLOGO','/MACHINE:X64','/OUT:'+y]+[a.stem+'.obj' for a in common]+[x+'.obj'],wd,'build.log')
    else:
        run(['g++','-std=c++17','-O2','-DNDEBUG','-fopenmp','-I'+str(Q),'-I'+str(engine),'-I'+str(S),'-I'+str(B/'include'),'-c']+files[:6],wd,'build.log')
        for x,y in [('dynamic','dynamic.exe')]:
            run(['g++','-fopenmp','-o',y]+[a.stem+'.o' for a in common]+[x+'.o'],wd,'build.log')
    print('CLI:',wd/'dynamic.exe')
def analyze(d,g,smoke):
    by=defaultdict(list);pairs={};out=[];details=[]
    for row in load(d/'dynamic.csv'):
        s,k,r=row['stream'],int(row['k']),int(row['round'])
        assert row['matched']=='1'
        by[s,k,r].append(row)
        if s in ('Joint','Grouped'):
            key=k,row['id']
            vals=[row[h] for h in ['source','mask','rho','tau_num','tau_den','returned']]
            if pairs.setdefault(key,vals)!=vals:raise ValueError('Unpaired workload')
    n=24 if smoke else 1008
    R=1 if smoke else 6
    def metrics(data):
        def avg(h):return mean(float(x[h]) for x in data)
        def p95(h):return sorted(float(x[h]) for x in data)[math.ceil(.95*len(data))-1]
        a=avg('atdhl_ms');b=avg('ine_ms')
        return dict(atdhl_ms=a,ine_ms=b,ine_over_atdhl=b/a,atdhl_p95_ms=p95('atdhl_ms'),ine_p95_ms=p95('ine_ms'),refined=avg('refined'),expanded=avg('expanded'),hub_terms=avg('hub_terms'),exact_calls=avg('exact_calls'),popped=avg('popped'),short_rate=mean(int(x['returned'])<int(x['k']) for x in data))
    for k in (5,20):
        for s,expected in zip(['Fixed','Attr','Quality','LCC','Joint','Grouped'],[1,28,3,3,252,252]):
            data=[]
            for r in range(1,R+1):
                rows=by[s,k,r]
                ids=set(x['id'] for x in rows)
                if len(ids)!=n or len(rows)!=n:raise ValueError('Incomplete block')
                keys=[(x['mask'],x['rho'],x['tau_num'],x['tau_den']) for x in rows]
                if not smoke and len(set(keys))!=expected:raise ValueError('Missing predicates')
                details.append(dict(graph=g,stream=s,k=k,round=r,switches=sum(x!=y for x,y in zip(keys,keys[1:])),**metrics(rows)))
                data+=rows
            out.append(dict(graph=g,stream=s,k=k,queries=n,rounds=R,**metrics(data)))
    save(d/'rounds.csv',details);save(d/'summary.csv',out)
    return out
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    p.add_argument('--regions',nargs='+',choices=ALL,default=['NY','BAY','EUS'])
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--collect',action='store_true')
    args=p.parse_args();root=args.root.resolve()
    if args.collect and args.smoke:p.error('Collect formal trials only')
    dest=root/'results/E1_Dynamic_L8'
    wd=dest/(stamp()+('_collect' if args.collect else '_smoke' if args.smoke else '_formal'))
    wd.mkdir(parents=True)
    print('Output:',wd)
    if not args.collect:build(root,wd)
    dirs={};table=[]
    for g in dict.fromkeys(args.regions):
        if args.collect:
            matches=sorted(dest.glob('*_formal/'+g+'/PASS.txt'))
            if not matches:sys.exit('No completed formal trial for '+g)
            d=matches[-1].parent
        else:
            d=wd/g;d.mkdir()
            ix=root/'results/ATDHL_FullPipeline'/g
            base=ix/'base/ATDHL_BaseIndex.bin';full=ix/'ech-dynamic/td-md-fill/index/ATDHL_FullIndex.bin'
            for f in (base,full):
                if not f.is_file():sys.exit('Missing '+str(f))
            cache=root/'results/OPT6_E1/L8/cache'/g
            files=[cache/name for name in ('g64p2.bin','hubs.bin','landmarks.bin')]
            if not all(f.is_file() for f in files):files=[d/f.name for f in files]
            (d/'config.json').write_text(json.dumps(dict(graph=g,base=str(base),full=str(full),cache=list(map(str,files)),seed=20261222,L=8,smoke=args.smoke,run=wd.name),indent=2))
            run([wd/'dynamic.exe',base,full,*files,int(args.smoke)],d,'run.log')
        table+=analyze(d,g,args.smoke) if not args.collect else load(d/'summary.csv')
        if not args.collect:(d/'PASS.txt').write_text('PASS '+wd.name)
        dirs[g]=d
    save(wd/'dynamic_summary.csv',table)
    with zipfile.ZipFile(wd/'dynamic_report.zip','w',zipfile.ZIP_DEFLATED) as z:
        z.write(wd/'dynamic_summary.csv','dynamic_summary.csv')
        for g,d in dirs.items():
            for f in [*d.iterdir(),d.parent/'sources.json',d.parent/'build.log']:
                if f.suffix in ('.csv','.log','.txt','.json'):z.write(f,g+'/'+f.name)
    print('Upload:',wd/'dynamic_report.zip')
if __name__=='__main__':main()
