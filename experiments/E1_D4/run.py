"""OPT6-L batch runner, Python 3.9+, standard library only."""
from pathlib import Path
from statistics import mean,median
from collections import defaultdict
from datetime import datetime
import os,sys,hashlib,math,shutil,subprocess,zipfile,csv,json,argparse
HERE=Path(__file__).resolve().parent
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
ALL=['NY','BAY','FLA','EUS']
def latest(root,g,smoke=False):
    mode='smoke' if smoke else 'formal'
    paths=sorted((root/'results/E1_D4').glob('*_'+mode+'/'+g+'/PASS.txt'))
    if not paths:sys.exit(f'No {mode} Windows data for {g}')
    return paths[-1].parent
def analyze(d,g):
    cases=load(d/'profiles.csv');raw=load(d/'paired.csv')
    if len(cases)!=4:raise ValueError('profiles')
    res=[];detail=[]
    for c in cases:
        q=c['profile'];n=int(c['queries']);R=int(c['rounds'])
        y=dict(region=g,**c)
        with (d/(q+'.qu')).open() as f:src=[int(z.split()[0])-1 for z in f.readlines()[1:]]
        for mode in ['mixed','grouped']:
            sets=[]
            for r in range(1,R+1):
                block=[b for b in raw if b['stream']==mode and int(b['round'])==r]
                xs=[b for b in block if b['profile']==q]
                if len(xs)!=n or sorted(int(b['id']) for b in xs)!=list(range(n)) or any(b['matched']!='1' or b['returned']!=c['k'] or int(b['source'])!=src[int(b['id'])] for b in xs):raise ValueError('Invalid paired data')
                detail.append(dict(region=g,profile=q,stream=mode,round=r,stream_switches=sum(a['profile']!=b['profile'] for a,b in zip(block,block[1:])),atdhl_ms=mean(float(x['atdhl_ms']) for x in xs),ine_ms=mean(float(x['ine_ms']) for x in xs)))
                sets+=xs
            for key in ['atdhl_ms','ine_ms','refined','expanded','exact_calls']:
                v=sorted(float(x[key]) for x in sets);y[mode+'_'+key]=mean(v)
                if key.endswith('_ms'):y[mode+'_p95_'+key]=v[math.ceil(.95*len(v))-1]
        y['mixed_over_grouped']=y['mixed_atdhl_ms']/y['grouped_atdhl_ms']
        res.append(y)
    save(d/'rounds.csv',detail);save(d/'windows.csv',res)
    (d/'inputs.json').write_text(json.dumps({f.name:digest(f) for f in d.iterdir() if f.suffix in ['.object','.qu','.data'] or f.name=='profiles.csv'},indent=2))
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    p.add_argument('--regions',nargs='+',choices=ALL,default=ALL)
    p.add_argument('--smoke',action='store_true');p.add_argument('--collect',action='store_true')
    a=p.parse_args();root=a.root.resolve()
    wd=root/'results/E1_D4'/(stamp()+('_collect' if a.collect else '_smoke' if a.smoke else '_formal'))
    wd.mkdir(parents=True);print('Output:',wd)
    if a.collect:
        table=[]
        with zipfile.ZipFile(wd/'D4_report.zip','w',zipfile.ZIP_DEFLATED) as z:
            for g in dict.fromkeys(a.regions):
                d=latest(root,g,a.smoke)
                ex=d/'external.csv'
                if not ex.exists():sys.exit('Run python3 external.py --regions '+g+' in WSL first')
                e=load(ex)
                if len(e)!=4:sys.exit('Incomplete external data '+g)
                for y in load(d/'windows.csv'):
                    x,=[v for v in e if v['profile']==y['profile']]
                    if x['input_id']!=digest(d/'inputs.json') or x['k']!=y['k'] or x['objects']!=y['objects']:sys.exit('External input mismatch')
                    table.append(dict(**y,**{k:v for k,v in x.items() if k not in y}))
                for f in [*d.iterdir(),d.parent/'sources.json',d.parent/'build.log']:
                    if f.suffix in ['.csv','.log','.json','.txt']:z.write(f,g+'/'+f.name)
            save(wd/'D4.csv',table);z.write(wd/'D4.csv','D4.csv')
        print('Complete rows:',len(table),'Upload:',wd/'D4_report.zip');return
    build(root,wd)
    for g in dict.fromkeys(a.regions):
        d=wd/g;d.mkdir();ix=root/'results/ATDHL_FullPipeline'/g
        b=ix/'base/ATDHL_BaseIndex.bin';f=ix/'ech-dynamic/td-md-fill/index/ATDHL_FullIndex.bin'
        for h in [b,f]:
            if not h.is_file():sys.exit('Missing '+str(h))
        cache=root/'results/OPT6_E1/L8/cache'/g
        fs=[cache/x for x in ['g64p2.bin','hubs.bin','landmarks.bin']]
        if not all(x.exists() for x in fs):fs=[d/x.name for x in fs]
        print('Running',g,flush=True)
        run([wd/'dynamic.exe',b,f,*fs,int(a.smoke)],d,'run.log')
        analyze(d,g);(d/'PASS.txt').write_text('Passed '+wd.name)
        print('Windows complete',d)
if __name__=='__main__':main()
