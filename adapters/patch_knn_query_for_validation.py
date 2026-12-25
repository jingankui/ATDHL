#!/usr/bin/env python3
"""Minimal, idempotent instrumentation of the upstream PVLDB KNN-Index query_up.cpp.
Only adds diagnostic output AFTER the timed query call. The query algorithm is untouched.
"""
import argparse
import pathlib
import shutil

p = argparse.ArgumentParser()
p.add_argument('source', type=pathlib.Path, help='path to KNN-Index/query_up.cpp')
a = p.parse_args()
text = a.source.read_text(encoding='utf-8')
if 'ATDHL_DUMP_KNN_RESULTS' in text:
    print('Already patched:', a.source)
    raise SystemExit(0)
needle = 'times.push_back(GetTime() - start_time);'
if text.count(needle) != 1:
    raise SystemExit(f'Expected exactly one query timing statement, found {text.count(needle)}. No file changed.')
fragment = '''
#ifdef ATDHL_DUMP_KNN_RESULTS
            // 1-based IDs: preserve raw author results; verification handles source exclusion.
            // Keep this output AFTER the timed region and in a separately compiled binary.
            std::cout << "KNN_RESULT " << i << " " << x;
            for (const auto& e : res) {
                std::cout << " " << e.first << ":" << e.second;
            }
            std::cout << "\\n";
#endif'''
backup = a.source.with_suffix(a.source.suffix + '.before_atdhl_verify.bak')
if not backup.exists():
    shutil.copy2(a.source, backup)
new = text.replace(needle, needle + fragment, 1)
a.source.write_text(new, encoding='utf-8')
print('Instrumented:', a.source)
print('Backup:', backup)
print('Build: g++ -std=c++11 -O3 -DATDHL_DUMP_KNN_RESULTS query_up.cpp -o qu_verify')
