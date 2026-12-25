"""FLS only runner, Python 3.9+, standard library only."""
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
    Q=HERE.parents[1]/'query';engine=Q/'fls'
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

import random,struct
N=dict(NY=264346,BAY=321270,COL=435666,FLA=1070376,LKS=2758119,EUS=3598623,CTR=14081816)
PART={'PUNCH':'','KaHIP':'__kahip','IF':'__inertial-flow'}
ORD=['md','md-fill']
def check(root,g):
    home=root/'results/ATDHL_FullPipeline'
    b=home/g/'base/ATDHL_BaseIndex.bin'
    with b.open('rb') as f:
        if struct.unpack('<8sII',f.read(16))!=(b'ATDHBS01',1,N[g]):raise ValueError('Bad base '+str(b))
    rows=[];errors=[]
    for p,s in PART.items():
        key=None
        for t in ORD:
            path=home/(g+s)/'ech-dynamic'/('td-'+t)/'index/ATDHL_FullIndex.bin'
            try:
                with path.open('rb') as f:
                    if struct.unpack('<12sQQQ',f.read(36))!=(b'ATDHLFULL02\0',N[g],8,N[g]):raise ValueError('header')
                    block=f.read(N[g]*4)
                    if len(block)!=N[g]*4:raise ValueError('truncated')
                    h=hashlib.sha256(block).hexdigest()
                    if key and h!=key:raise ValueError('MD and MD-Fill partition mismatch')
                    key=h
                meta=path.with_name('build_summary.csv')
                if meta.exists():
                    r=load(meta)[0]
                    if r.get('td_order',t).lower()!=t:raise ValueError('td_order mismatch')
                else:print('NOTE order inferred from path:',g,p,t)
                st=path.stat()
                rows.append(dict(graph=g,partition=p,order=t,path=str(path),bytes=st.st_size,mtime=st.st_mtime_ns,part_sha=h))
            except Exception as e:errors.append(f'{path} | {e}')
    if errors:raise ValueError('\n'.join(errors))
    print('[CHECK]',g,'6/6')
    return b,rows

def jobs(g,n,R):
    f=HERE/'centers'/(g+'.txt')
    rng=random.Random(20261222)
    c=list(map(int,f.read_text().split()))[:n] if f.exists() else [rng.randrange(N[g]) for _ in range(n)]
    if len(c)!=n or not all(0<=i<N[g] for i in c):raise ValueError('centers')
    for r in range(R):
        a=list(range(n));random.Random(20261223+r).shuffle(a);c.extend(a)
    return ''.join(str(i)+'\n' for i in c)

def stats(w,x,n,R):
    q=load(w/'queries.csv')
    if len(q)!=n*R:raise ValueError('incomplete timing')
    ms=[float(z['ms']) for z in q]
    v=dict(graph=x['graph'],partition=x['partition'],order=x['order'],mean_ms=mean(ms),p95_ms=sorted(ms)[math.ceil(.95*len(ms))-1])
    for col in list(q[0])[4:]:v[col]=mean(float(z[col]) for z in q)
    v.update(load(w/'structure.csv')[0])
    for r in range(R):v['round%d_ms'%(r+1)]=mean(ms[r*n:(r+1)*n])
    return v

def collect(out):
    rows=[];dirs=[]
    for g in N:
        d=out/g
        if (d/'summary.csv').exists():
            batch=load(d/'summary.csv')
            if len(batch)!=6:raise ValueError('Incomplete '+g)
            rows.extend(batch);dirs.append(d)
    if not rows:return
    save(out/'all.csv',rows)
    ratios=[]
    m={(x['graph'],x['partition'],x['order']):float(x['mean_ms']) for x in rows}
    for d in dirs:
        g=d.name
        for p in PART:
            a,b=[m[g,p,t] for t in ORD]
            ratios.append(dict(graph=g,partition=p,MD_over_Fill=a/b,PUNCH_over_partition_MD=m[g,'PUNCH','md']/a,PUNCH_over_partition_Fill=m[g,'PUNCH','md-fill']/b))
    save(out/'ratios.csv',ratios)
    z=out/'E2_Q3.zip'
    with zipfile.ZipFile(z.with_suffix('.tmp'),'w',zipfile.ZIP_DEFLATED) as h:
        for f in [out/'all.csv',out/'ratios.csv',out/'protocol.json']+[f for d in dirs for f in d.rglob('*') if f.is_file()]:
            h.write(f,f.relative_to(out))
    z.with_suffix('.tmp').replace(z)
    print('[REPORT]',len(rows),'configurations:',z)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',required=True,type=Path)
    ap.add_argument('--regions',choices=list(N),nargs='+',default=list(N))
    ap.add_argument('--tag',default='v1')
    ap.add_argument('--check',action='store_true');ap.add_argument('--smoke',action='store_true')
    a=ap.parse_args();root=a.root.resolve()
    if not a.tag.isalnum():sys.exit('Use letters and digits in tag')
    inputs={};bad=False
    for g in a.regions:
        try:inputs[g]=check(root,g)
        except Exception as e:print('[FAIL]',g,e);bad=True
    if bad:sys.exit('Fix missing or inconsistent inputs, or select ready regions.')
    if a.check:return
    n,R=(20,2) if a.smoke else (1000,4)
    out=root/'results/E2_FLS_Q3'/(('smoke_' if a.smoke else 'formal_')+a.tag)
    wd=out/'build';wd.mkdir(parents=True,exist_ok=True)
    build(root,wd)
    cfg=dict(n=n,rounds=R,k=15,mask=3,rho=.25,lcc=.25,L=8,eta=4,group=64,pivots=2,runner=digest(HERE/'run.py'),sources=json.loads((wd/'sources.json').read_text()))
    def guard(f,data):
        if f.exists() and json.loads(f.read_text())!=data:sys.exit('Inputs changed. Use a new --tag. '+str(f))
        f.write_text(json.dumps(data,indent=2))
    guard(out/'protocol.json',cfg)
    for g,(b,rows) in inputs.items():
        d=out/g;d.mkdir(exist_ok=True)
        j=jobs(g,n,R)
        shift=list(N).index(g)%6
        rows=rows[shift:]+rows[:shift]
        guard(d/'inputs.json',dict(base=str(b),base_sha=digest(b),indexes=rows,jobs_sha=hashlib.sha256(j.encode()).hexdigest()))
        report=[];ref=None
        for x in rows:
            w=d/(x['partition']+'_'+x['order']);w.mkdir(exist_ok=True)
            print('[RUN]',w,flush=True)
            mark=w/'pass.json'
            files=['jobs.txt','queries.csv','answers.csv','structure.csv']
            if not mark.exists():
                (w/'jobs.txt').write_text(j)
                run([wd/'dynamic.exe',b,x['path'],n,R,int(ref is None)],w,'run.log')
            hashes={f:digest(w/f) for f in files}
            if ref is None:ref=hashes['answers.csv']
            if ref!=hashes['answers.csv']:raise ValueError('Answer mismatch '+str(w))
            report.append(stats(w,x,n,R))
            guard(mark,hashes)
            print('[PASS]',g,x['partition'],x['order'],report[-1]['mean_ms'],'ms')
        save(d/'summary.csv',report);collect(out)
if __name__=='__main__':main()
