#!/usr/bin/env python3
"""Verify original KNN-Index results against independent Dijkstra on the SAME full graph.
Inputs: official 1-based .data, .object, .qu; KNN_RESULT lines from patched qu_verify.
Emits a per-query CSV and JSON summary. Time/memory are NOT benchmarked here.
"""
import argparse
import csv
import heapq
import json
import math
import pathlib
import re


def load_graph(path):
    with open(path, encoding='utf-8') as f:
        n, m = map(int, next(f).split()[:2])
        if n <= 0 or m < 0:
            raise ValueError('Invalid graph size')
        adj = [[] for _ in range(n + 1)]
        for j in range(m):
            row = next(f).split()
            u, v, w = map(int, row[:3])
            if not (1 <= u <= n and 1 <= v <= n) or w < 0:
                raise ValueError(f'Invalid edge #{j+1}: {u} {v} {w}')
            adj[u].append((v, w))
            if u != v:
                adj[v].append((u, w))
    return n, m, adj


def load_objects(path, n):
    with open(path, encoding='utf-8') as f:
        count = int(next(f).strip())
        objects = [int(next(f).strip()) for _ in range(count)]
    if any(not 1 <= v <= n for v in objects) or len(set(objects)) != len(objects):
        raise ValueError('Invalid/duplicate object IDs')
    return set(objects)


def load_queries(path, n):
    with open(path, encoding='utf-8') as f:
        count = int(next(f).strip())
        queries = [tuple(map(int, next(f).split()[:2])) for _ in range(count)]
    if any(not 1 <= s <= n or k <= 0 for s, k in queries):
        raise ValueError('Invalid query source/k')
    return queries


def load_answers(path):
    rows = {}
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        if not line.startswith('KNN_RESULT '):
            continue
        fields = line.split()
        if len(fields) < 3:
            raise ValueError('Malformed KNN_RESULT')
        qi, source = int(fields[1]), int(fields[2])
        if qi in rows:
            raise ValueError(f'Duplicate query ID {qi}')
        out = []
        for field in fields[3:]:
            v, d = map(int, field.split(':', 1))
            out.append((d, v))
        rows[qi] = (source, out)
    return rows


def dijkstra_topk(adj, source, obj, k):
    """Return all objects with distance <= kth distance; tie-safe, early stop."""
    pq = [(0, source)]
    dist = {source: 0}
    objects = []
    kth_dist = None
    while pq:
        d, u = heapq.heappop(pq)
        if d != dist[u]:
            continue
        if kth_dist is not None and d > kth_dist:
            break
        if u != source and u in obj:
            objects.append((d, u))
            if len(objects) == k:
                kth_dist = d
        for v, w in adj[u]:
            nd = d + w
            if nd < dist.get(v, math.inf) and (kth_dist is None or nd <= kth_dist):
                dist[v] = nd
                heapq.heappush(pq, (nd, v))
    return sorted(objects), dist


def main():
    p = argparse.ArgumentParser(description='KNN-Index correctness vs independent Dijkstra')
    p.add_argument('--work', type=pathlib.Path, required=True)
    p.add_argument('--k', type=int, default=10, help='Desired k excluding source; .qu requests k+1')
    p.add_argument('--limit', type=int, default=0, help='Max queries to validate, 0 = all')
    p.add_argument('--results', type=pathlib.Path, default=None)
    a = p.parse_args()
    if a.k < 1:
        p.error('--k must be positive')
    w = a.work
    n, m, adj = load_graph(w / 'knn.data')
    obj = load_objects(w / 'knn.object', n)
    qs = load_queries(w / 'knn.qu', n)
    ans = load_answers(a.results or w / 'knn_verify.log')
    qcount = min(len(qs), a.limit) if a.limit else len(qs)
    if len(ans) < qcount:
        raise SystemExit(f'ERROR: {len(ans)} query results found; need at least {qcount}')
    rows = []
    for qi in range(qcount):
        source, requested = qs[qi]
        if qi not in ans or ans[qi][0] != source:
            raise SystemExit(f'ERROR: missing/mismatched result #{qi}')
        if requested < a.k + 1:
            raise SystemExit(f'ERROR: .qu query #{qi} requests {requested}, need at least {a.k+1} for source exclusion')
        raw = ans[qi][1]
        unique = len({v for _, v in raw}) == len(raw)
        valid_ids = all(v in obj and 1 <= v <= n for _, v in raw)
        actual = sorted((d, v) for d, v in raw if v != source)[:a.k]
        expected_all, dist = dijkstra_topk(adj, source, obj, a.k)
        expected = expected_all[:a.k]
        # If k is not achievable, exact count must still match.
        expected_count = len(expected)
        counts_ok = len(actual) == expected_count
        distances_ok = all(dist.get(v) == d for d, v in actual)
        if expected_count:
            threshold = expected[-1][0]
            better = {(d, v) for d, v in expected_all if d < threshold}
            selected = set(actual)
            rank_ok = better.issubset(selected) and all(d <= threshold for d, _ in actual)
            boundary_ties = sum(1 for d, _ in expected_all if d == threshold) > sum(1 for d, _ in expected if d == threshold)
        else:
            rank_ok, boundary_ties = (len(actual) == 0), False
        canonical_equal = actual == expected
        ok = unique and valid_ids and counts_ok and distances_ok and rank_ok
        rows.append(dict(query_id=qi, source=source, requested_k=requested,
                         raw_returned=len(raw), validated_returned=len(actual),
                         oracle_returned=expected_count, ids_unique=int(unique),
                         ids_are_objects=int(valid_ids), distances_exact=int(distances_ok),
                         topk_valid=int(rank_ok), canonical_ids_equal=int(canonical_equal),
                         cutoff_tie=int(boundary_ties), passed=int(ok)))
    csv_file = w / 'knn_verification.csv'
    with csv_file.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    passed = sum(r['passed'] for r in rows)
    summary = dict(graph_vertices=n, graph_undirected_edges=m, objects=len(obj),
                   selectivity=round(len(obj)/n, 8), query_count=qcount,
                   passed=passed, failed=qcount - passed,
                   canonical_equal=sum(r['canonical_ids_equal'] for r in rows),
                   cutoff_ties=sum(r['cutoff_tie'] for r in rows),
                   requested_k=a.k, source_excluded=True,
                   input_id_base=1, oracle='independent Dijkstra')
    (w / 'knn_verification_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps(summary, indent=2))
    print('Per-query:', csv_file)
    if passed != qcount:
        raise SystemExit(1)
    print(f'PASS: KNN-Index vs independent Dijkstra {passed}/{qcount} (tie-safe)')


if __name__ == '__main__':
    main()
