"""Read-only D4 analysis. Run with Python 3.9+. Counts refer to all eligible objects before excluding the query center, except where indicated."""
import argparse,array,csv,hashlib,json,struct,sys,zipfile
from collections import Counter
from datetime import datetime
from pathlib import Path

def check(ok,msg):
    if not ok: raise ValueError(msg)

def mapping(path,n):
    with path.open('rb') as f:
        magic,size,cats,length=struct.unpack('<12sQQQ',f.read(36))
        check((magic,size,cats,length)==(b'ATDHLFULL02\x00',n,8,n),'Unexpected index format or size: '+str(path))
        ids=array.array('I')
        check(ids.itemsize==4,'Expected uint32 IDs')
        ids.fromfile(f,n)
        if sys.byteorder!='little':ids.byteswap()
    return ids

def verified(d,h,name):
    f=d/name
    check(hashlib.sha256(f.read_bytes()).hexdigest()==h[name],'D4 input changed: '+str(f))
    return f

def write(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)

def analyze(root,g,d):
    h=json.loads((d/'inputs.json').read_text())
    with verified(d,h,'profiles.csv').open(encoding='utf-8-sig',newline='') as f: profiles=list(csv.DictReader(f))
    check(sorted(x['profile'] for x in profiles)==['Q1','Q2','Q3','Q4'],'Missing query profiles')
    n=int(profiles[0]['vertices'])
    part=mapping(root/'results/ATDHL_FullPipeline'/g/'ech-dynamic/td-md-fill/index/ATDHL_FullIndex.bin',n)
    sizes=Counter(part);P=len(sizes)
    check(min(sizes)==0 and max(sizes)==P-1,'Unexpected partition IDs')
    fp=hashlib.sha256(part.tobytes()).hexdigest()
    summary=[];detail=[]
    for p in profiles:
        q=p['profile'];k=int(p['k'])
        with verified(d,h,q+'.object').open() as f:
            count=int(next(f));obj={int(v)-1 for v in f}
        check(count==len(obj)==int(p['objects']) and int(p['vertices'])==n and all(0<=v<n for v in obj),'Bad objects')
        hist=Counter(part[v] for v in obj);nz=len(hist)
        with verified(d,h,q+'.qu').open() as f:
            m=int(next(f));pairs=[tuple(map(int,line.split())) for line in f]
        check(m==len(pairs)==int(p['queries']) and m>0 and all(1<=s<=n and t==k+1 for s,t in pairs),'Bad queries')
        rem=[hist[part[s-1]]-int(s-1 in obj) for s,_ in pairs]
        losses=sum(s-1 in obj and hist[part[s-1]]==1 for s,_ in pairs)
        need=total=0
        for value in sorted(hist.values(),reverse=True):
            if total>=k:break
            total+=value;need+=1
        check(total>=k,'Too few objects')
        row=dict(region=g,profile=q,k=k,objects=count,partitions=P,nonempty=nz,coverage_pct=round(100*nz/P,4),
            empty=P-nz,singleton=sum(x==1 for x in hist.values()),max_per_partition=max(hist.values()),
            avg_per_nonempty=round(count/nz,4),min_parts_for_k_ignoring_distance=need,
            mean_nonempty_excluding_center=round(nz-losses/m,4),
            center_partition_empty_pct=round(100*rem.count(0)/m,4),center_partition_has_k_pct=round(100*sum(x>=k for x in rem)/m,4),
            run=d.parent.name,partition_map_sha256=fp)
        summary.append(row)
        detail.extend(dict(region=g,profile=q,partition=i,vertices=sizes[i],eligible=hist[i]) for i in range(P))
        print(f"{g:4} {q}: {nz}/{P} nonempty ({100*nz/P:.2f}%), {P-nz} empty, max={max(hist.values())}, at least {need} partitions for k")
    return summary,detail

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--regions',nargs='+',default=['NY','BAY','FLA','EUS'])
    a=parser.parse_args();dest=a.root/'results/E1_D4';rows=[];details=[]
    for g in a.regions:
        files=sorted(dest.glob('*_formal/'+g+'/PASS.txt'))
        check(files,'No completed D4 run for '+g)
        d=files[-1].parent;print('Reading',d)
        s,t=analyze(a.root,g,d);rows.extend(s);details.extend(t)
    folder=dest/('coverage_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'));folder.mkdir()
    write(folder/'coverage.csv',rows);write(folder/'partitions.csv',details)
    with zipfile.ZipFile(folder/'D4_coverage.zip','w',zipfile.ZIP_DEFLATED) as z:
        for name in ['coverage.csv','partitions.csv']:z.write(folder/name,name)
    print('Report:',folder/'D4_coverage.zip')
if __name__=='__main__':main()
