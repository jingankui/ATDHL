"""python3 plot_b.py path/to/ExperimentB_results.zip"""
import csv, io, json, sys, zipfile
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Patch
p=Path(sys.argv[1])
with zipfile.ZipFile(p) as z:
    def get(n):
        return z.read(next(x for x in z.namelist() if x.endswith(n))).decode("utf-8-sig")
    m=json.loads(get('manifest.json'))
    if m['exit_code'] or m['self_test']:
        raise ValueError('Use a successful road-network run, not a self-test.')
    rows=list(csv.DictReader(io.StringIO(get('summary.csv'))))
    space=list(csv.DictReader(io.StringIO(get('space.csv'))))
assert all(r['matches']==r['n'] for r in rows)
R={(r['group'],r['method']):r for r in rows}
groups=['within','cross']+(['detour'] if ('detour','AUG') in R else [])
labels={'within':'Within','cross':'Cross','detour':'Detour*'}
colors=['#8798aa','#087f75']
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,3,figsize=(9.4,3.45))
for ax,col,title in zip(axs,['mean_us','p95_us','mean_boundary_calls'],['Mean latency (µs)','P95 latency (µs)','Boundary calls / query']):
    for j,method in enumerate(['PLAIN','AUG']):
        values=[float(R[g,method][col]) for g in groups]
        if col!='mean_boundary_calls' and min(values)<=0:
            raise ValueError('Clock resolution too low: inspect rounds.csv.')
        ax.bar([i+(j-.5)*.36 for i in range(len(groups))],values,width=.35,color=colors[j])
        for i,x in enumerate(values):
            if x==0:ax.text(i+(j-.5)*.36,0,'0',ha='center',va='bottom')
    if col!='mean_boundary_calls':ax.set_yscale('log')
    ax.set_xticks(list(range(len(groups))),[labels[g] for g in groups])
    ax.set_title(title,fontsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis='y',alpha=.22)
fig.suptitle(f"{m['dataset']}  /  {m['backend']}  /  {m['order']}",fontsize=11,y=.99)
fig.legend([Patch(color=c) for c in colors],['PLAIN + exact overlay fallback','AUG (ATDHL)'],ncol=2,loc='upper center',bbox_to_anchor=(.5,.93),frameon=False)
fig.subplots_adjust(top=.72,left=.07,right=.99,bottom=.21,wspace=.35)
msg='Latency uses a log scale.  '+(' * Detour is a separate stress sample.  ' if len(groups)>2 else '')
fig.text(.03,.04,msg+f"Local label storage change (AUG − PLAIN): {float(space[0]['aug_minus_plain_bytes'])/2**20:+.3f} MiB.",fontsize=8)
for ext in ['pdf','png']:fig.savefig(p.with_name(p.stem+'_plot.'+ext),dpi=300,bbox_inches='tight')
