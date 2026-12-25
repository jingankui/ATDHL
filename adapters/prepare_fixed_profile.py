#!/usr/bin/env python3
"""Convert ATDHL_KNN fixed profile to KNN-Index & original GTree inputs.

Source: PREFIX.data, PREFIX.object, PREFIX.qu (1-based). For undirected
symmetric road networks only. Use GTree source WEIGHT_INFLATE_FACTOR=1.
"""
import argparse
from pathlib import Path
import collections
import json
import shutil
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--prefix', required=True, help='ATDHL export prefix (without extension)')
parser.add_argument('--out', required=True, help='output working directory')
parser.add_argument('--co', help='optional DIMACS coordinate file, only when original ids == normalized id+1')
args = parser.parse_args()
prefix, out = Path(args.prefix), Path(args.out)
out.mkdir(parents=True, exist_ok=True)

def read_lines(path):
    with path.open('r', encoding='utf-8') as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith('#'):
                yield s

src_graph = Path(str(prefix) + '.data')
with src_graph.open('r', encoding='utf-8') as f:
    heading = f.readline().split()
    if len(heading) != 2:
        raise SystemExit('Bad .data header; expected n m')
    n, declared = map(int, heading)
    if n < 2:
        raise SystemExit('Graph must have at least two vertices')
    edges = {}
    orientations = {}
    rows = 0
    duplicates = 0
    for line in f:
        s = line.strip()
        if not s: continue
        a = s.split()
        if len(a) != 3: raise SystemExit('Bad graph row: ' + s)
        u,v,w = map(int,a)
        if not (1 <= u <= n and 1 <= v <= n): raise SystemExit('Out-of-range node: ' + s)
        if w < 0 or w > 2147483647: raise SystemExit('GTree int weight range exceeded: '+s)
        if u == v: raise SystemExit('Self loops require normalization first: '+s)
        key = (min(u,v),max(u,v))
        if key in edges:
            if edges[key] != w: raise SystemExit('Reverse/parallel weight conflict: '+s)
            duplicates += 1
        else:
            edges[key] = w
        orientations[key] = orientations.get(key,0) | (1 if u<v else 2)
        rows += 1
    if rows != declared: raise SystemExit(f'Header declares {declared} arcs but found {rows}')
    if not edges: raise SystemExit('No edges')

src_obj = Path(str(prefix) + '.object')
items = list(read_lines(src_obj))
if not items: raise SystemExit('Empty .object')
count = int(items[0]); obj = list(map(int,items[1:]))
if len(obj) != count or len(set(obj)) != count: raise SystemExit('Invalid object count/duplicates')
if any(v<1 or v>n for v in obj): raise SystemExit('Object id out of range')

src_queries = Path(str(prefix) + '.qu')
items = list(read_lines(src_queries))
if not items: raise SystemExit('Empty .qu')
qnum = int(items[0]); pairs = [tuple(map(int,s.split())) for s in items[1:]]
if len(pairs) != qnum or any(len(p)!=2 or p[0]<1 or p[0]>n or p[1]<1 for p in pairs):
    raise SystemExit('Invalid queries')

# KNN-Index's index_bng.cpp adds both directions for each graph row.
with (out/'knn.data').open('w',encoding='utf-8') as f:
    f.write(f'{n} {len(edges)}\n')
    for (u,v),w in sorted(edges.items()): f.write(f'{u} {v} {w}\n')
shutil.copyfile(src_obj,out/'knn.object')
shutil.copyfile(src_queries,out/'knn.qu')

# Original GTree sources read exactly these hard-coded relative filenames.
with (out/'cal.cedge').open('w',encoding='utf-8') as f:
    for eid,((u,v),w) in enumerate(sorted(edges.items())):
        f.write(f'{eid} {u-1} {v-1} {w}\n')
with (out/'cal.object').open('w',encoding='utf-8') as f:
    for i,v in enumerate(obj): f.write(f'{v-1} {i}\n')
with (out/'gtree.queries').open('w',encoding='utf-8') as f:
    for src,kp1 in pairs: f.write(f'{src-1} {kp1}\n')

coords = None
if args.co:
    coords = {}
    with open(args.co, 'r',encoding='utf-8') as f:
        for line in f:
            if line.startswith('v '):
                a=line.split()
                if len(a)!=4: raise SystemExit('Invalid DIMACS coordinate row: '+line)
                vid=int(a[1]); coords[vid]=(int(a[2])/1e6,int(a[3])/1e6)
    if len(coords)!=n or any(v not in coords for v in range(1,n+1)):
        raise SystemExit('Coordinate count/ids differ from normalized graph; use explicit mapping or omit --co')
with (out/'cal.cnode').open('w',encoding='utf-8') as f:
    for v in range(1,n+1):
        xy=coords[v] if coords is not None else (0.0,0.0)
        f.write(f'{v-1} {xy[0]:.6f} {xy[1]:.6f}\n')

missing = sum(mask != 3 for mask in orientations.values())
manifest = {
    'graph_vertices':n,'original_arcs':rows,'unique_undirected_edges':len(edges),
    'duplicate_reverse_or_identical_arcs':duplicates,
    'edges_with_single_orientation':missing,'fixed_objects':len(obj),
    'queries':len(pairs),'coordinate_mode':'DIMACS .co ids verified' if coords else 'placeholder 0 0; original GTree kNN does not use geometry',
    'distance_weights':'exact original integer weights; GTree WEIGHT_INFLATE_FACTOR must equal 1',
    'id_rules':'ATDHL 0-based = KNN-Index 1-based minus 1 = GTree 0-based',
    'gTree_original_hardcoded_files':['cal.cnode','cal.cedge','cal.object','cal.paths','cal.gtree','cal.minds'],
    'input_manifest':'You must freeze the same object/query set and verify with independent Dijkstra',
}
(out/'profile_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
