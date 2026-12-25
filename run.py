"""Run one study on a matching ATDHL base/full index pair. Every output directory is fresh."""
import argparse,csv,os,subprocess,statistics,random
from pathlib import Path
from collections import defaultdict

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('study',choices=['distance','fixed','streams','profiles','fls','ablation','q3'])
    p.add_argument('--build',type=Path,default=Path('build'))
    p.add_argument('--base',type=Path,required=True)
    p.add_argument('--full',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--order',choices=['md','md-fill'],default='md-fill')
    p.add_argument('--landmarks',type=int,choices=range(1,65),default=8)
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--vertices',type=int)
    args=p.parse_args()
    base,full=args.base.resolve(strict=True),args.full.resolve(strict=True)
    if args.landmarks!=8 and args.study!='fixed':p.error('--landmarks only applies to fixed')
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    small=args.smoke
    n=20 if small else 1000
    def run(name,*params,folder=None,env=None):
        wd=out
        if folder:
            wd=out/folder
            wd.mkdir()
        exe=args.build.resolve()/(name+('.exe' if os.name=='nt' else ''))
        subprocess.run([str(exe),str(base),str(full),*map(str,params)],cwd=wd,env=env,check=True)
    aux=['groups.bin','hubs.bin','landmarks.bin']
    if args.study=='distance':
        run('distance_b',args.order,20 if small else 10000,6 if small else 12,20261201,10 if small else 1000,'distance',env=dict(os.environ,ATDHL_VERIFY='20' if small else '500'))
    elif args.study=='fixed':
        run('fixed_l8',*aux[:2],n,1 if small else 6,20 if small else 200,args.landmarks,20261201,aux[2],int(small))
    elif args.study=='streams':
        run('streams',*aux,int(small))
    elif args.study=='q3':
        # Portable diagnostic. The paper matrix uses experiments/E2_FLS_Q3/run.py.
        rng=random.Random(20261222)
        if not args.vertices or args.vertices<1:p.error('q3 needs --vertices N for this graph')
        jobs=[rng.randrange(args.vertices) for _ in range(n)]
        rounds=1 if small else 4
        for _ in range(rounds):jobs.extend(rng.sample(range(n),n))
        (out/'jobs.txt').write_text(' '.join(map(str,jobs)))
        run('e2_q3',n,rounds,1)
    else:
        # L8 writes the current request order, centers, profiles, and reference counters.
        run('profiles',*aux,int(small),folder='profiles')
        if args.study=='profiles':return
        rows=list(read(out/'profiles/paired.csv'))
        expected=8*n*(1 if small else 4)
        def key(r):return tuple(r[k] for k in ('stream','round','profile','id','source'))
        if len(rows)!=expected or len({key(r)[:4] for r in rows})!=expected or any(r['matched']!='1' for r in rows):
            raise ValueError('Incomplete or invalid paired baseline')
        with (out/'jobs.txt').open('w') as f:
            for r in rows:
                print(int(r['stream']=='mixed'),r['round'],r['profile'][1:],r['id'],r['source'],r['refined'],r['expanded'],r['exact_calls'],file=f)
        run(args.study,*aux,n,4,1)
        fls=args.study=='fls'
        times=defaultdict(list)
        seen=set()
        want={key(r) for r in rows}
        for r in read(out/('queries.csv' if fls else 'paired.csv')):
            m='FLS' if fls else r['method']
            if key(r) not in want or (key(r),m) in seen or r.get('matched','1')!='1' or int(r['returned'])!=5*int(r['profile'][1:]):
                raise ValueError('Replay mismatch')
            seen.add((key(r),m))
            times[r['stream'],r['profile'],m].append(float(r['ms']))
        methods=['FLS'] if fls else ['L8','F','FL','FS','FLS']
        if seen!={(k,m) for k in want for m in methods}:raise ValueError('Incomplete method coverage')
        with (out/'summary.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['stream','profile','method','n','mean_ms'])
            for k,v in sorted(times.items()):w.writerow([*k,len(v),statistics.mean(v)])
if __name__=='__main__':main()
