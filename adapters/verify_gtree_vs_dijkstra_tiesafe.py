#!/usr/bin/env python3
"""Validate G-tree fixed-object kNN against independent original-graph Dijkstra.

Preserves the existing adapter's 1-based knn.data/knn.object/knn.qu,
0-based G-tree ID output and query-center exclusion convention.

A different vertex at the kth cutoff is acceptable ONLY if all returned
vertices are eligible, unique, have verified exact distances, and their
sorted distance sequence equals the independently computed true Top-k
sorted distance sequence. Strict (distance, ID) agreement is also reported.
"""
import argparse
import csv
import heapq
import re
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('workdir', type=Path)
    p.add_argument('--limit', type=int, default=100, help='0 verifies all queries')
    p.add_argument('--results', type=Path, help='G-tree query log; default workdir/gtree_query.log')
    args = p.parse_args()
    w = args.workdir
    with (w / 'knn.data').open() as f:
        n, m = map(int, f.readline().split())
        adj = [[] for _ in range(n + 1)]
        for _ in range(m):
            u, v, weight = map(int, f.readline().split())
            adj[u].append((v, weight))
            adj[v].append((u, weight))
    with (w / 'knn.object').open() as f:
        num_objects = int(f.readline())
        objects = {int(f.readline()) for _ in range(num_objects)}
    if len(objects) != num_objects:
        raise SystemExit('ERROR: knn.object has duplicate IDs')
    with (w / 'knn.qu').open() as f:
        nq = int(f.readline())
        queries = [tuple(map(int, f.readline().split())) for _ in range(nq)]
    requested = nq if args.limit == 0 else min(args.limit, nq)

    log = args.results or w / 'gtree_query.log'
    entries, cur = [], []
    for line in log.read_text(encoding='utf-8', errors='replace').splitlines():
        mat = re.search(r'ID=(\d+)\s+DIS=(\d+)', line)
        if mat:
            cur.append((int(mat.group(1)) + 1, int(mat.group(2))))
        if 'KNN_SEARCH' in line and 'RESULT' in line:
            entries.append(cur)
            cur = []
    if len(entries) < requested:
        raise SystemExit(f'ERROR: log has {len(entries)} query records, need {requested}')
    if cur:
        raise SystemExit('ERROR: incomplete trailing G-tree result record')

    def all_distances(source):
        dist = [float('inf')] * (n + 1)
        dist[source] = 0
        pq = [(0, source)]
        while pq:
            d, u = heapq.heappop(pq)
            if d != dist[u]:
                continue
            for v, weight in adj[u]:
                nd = d + weight
                if nd < dist[v]:
                    dist[v] = nd
                    heapq.heappush(pq, (nd, v))
        return dist

    strict_matches = tie_safe_matches = failures = 0
    cutoff_tie_variants = 0
    rows = []
    for i in range(requested):
        source, asked = queries[i]
        k = asked - 1  # Original converter requests k+1; query source is excluded.
        if not (1 <= source <= n) or k < 1:
            raise SystemExit(f'ERROR: invalid query {i}: source={source}, asked={asked}')
        dist = all_distances(source)
        expected_all = sorted(
            ((v, dist[v]) for v in objects if v != source and dist[v] != float('inf')),
            key=lambda x: (x[1], x[0])
        )
        expected = expected_all[:k]
        raw = entries[i]
        # The original G-tree adapter requests one spare object; discard the center.
        actual_raw = [(v, d) for v, d in raw if v != source]
        actual = sorted(actual_raw, key=lambda x: (x[1], x[0]))[:k]
        exact_ids = (actual == expected)
        if exact_ids:
            strict_matches += 1

        # Reject duplicates (including in extra, non-center results), invalid object IDs,
        # fabricated distances, and insufficient returned neighbors.
        v_ids = [v for v, _ in actual_raw]
        unique = len(v_ids) == len(set(v_ids))
        members = all(v in objects and 1 <= v <= n for v in v_ids)
        distances_valid = all(dist[v] == d for v, d in actual_raw if 1 <= v <= n)
        correct_count = len(actual) == len(expected)
        distance_rank_valid = (
            correct_count and
            [d for _, d in actual] == [d for _, d in expected]
        )
        ok = unique and members and distances_valid and distance_rank_valid
        cutoff_variant = ok and not exact_ids
        if ok:
            tie_safe_matches += 1
            if cutoff_variant:
                cutoff_tie_variants += 1
        else:
            failures += 1
            if failures <= 5:
                print(f'FAIL query={i} source={source} k={k} '
                      f'unique={unique} members={members} exact_distances={distances_valid} '
                      f'count={correct_count} distance_ranks={distance_rank_valid} '
                      f'expected={expected} actual={actual}')
        rows.append({
            'query_id': i, 'source_1based': source, 'k': k,
            'strict_id_equal': str(exact_ids).lower(),
            'tie_safe_equal': str(ok).lower(),
            'cutoff_tie_variant': str(cutoff_variant).lower(),
            'expected_kth_distance': expected[-1][1] if expected else '',
            'returned_count': len(actual),
        })
    report = w / 'gtree_tiesafe_verification.csv'
    with report.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'Queries={requested} strict_id_equal={strict_matches} '
          f'tie_safe_equal={tie_safe_matches} cutoff_tie_variants={cutoff_tie_variants} failed={failures}')
    print(f'Report: {report}')
    if failures:
        raise SystemExit(f'FAIL: {failures}/{requested} not exact distance-top-k')
    print(f'PASS: G-tree vs independent Dijkstra {requested}/{requested} (tie-safe)')


if __name__ == '__main__':
    main()
