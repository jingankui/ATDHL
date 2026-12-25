#pragma once
#include "atdhl/base.hpp"
#include <cstdint>
#include <string>
#include <vector>
#include <cstddef>
namespace atdhl {
struct CHMetrics {
    double ranking_seconds=0, construction_seconds=0, pack_seconds=0, save_seconds=0, validation_seconds=0;
    std::uint64_t batches=0, shortcut_candidates=0, shortcuts_committed=0;
    std::uint64_t final_undirected_edges=0, index_bytes=0;
    std::uint32_t threads_requested=1, threads_effective=1;
    std::uint32_t verified_pairs=0;
    double query_bench_seconds=0;
    std::uint32_t query_bench_pairs=0;
    std::string order_method="static";
    std::string to_json() const;
};
// CH node ranking modes:
//   static      : original degree / static fill / vertex-ID (previous code)
//   dynamic-ed  : Geisberger-inspired *surrogate* dynamic edge-difference
//                 (topological fill-degree, deleted neighbors, hierarchy level).
//                 NOT an exact reproduction of [21]/[34]'s tuned ordering.
//   external    : use a separately supplied, validated permutation of ranks.
struct CHOrderConfig {
    std::string method="static";
    std::vector<Id> external_rank; // internal vertex ID -> rank, length n if external
};

// File records are: Original_DIMACS_ID  Rank, 0-based rank expected.
// An external file may contain extra nodes (e.g. before largest-component
// extraction). Relative ranks are compacted for the current graph.
std::vector<Id> load_ch_order_file(const Graph& g,const std::string& path);

// Benchmark *only CH query*, no Dijkstra; stores results in a volatile sink.
double benchmark_ch_queries(const Graph& g, const class ParallelECH& ch,
                           std::uint32_t pairs, std::uint64_t seed);

class ParallelECH {
    Id n_=0;
    std::vector<Id> rank_;
    std::vector<std::uint64_t> row_ptr_;
    std::vector<Id> col_idx_;
    std::vector<Weight> weights_;
public:
    CHMetrics build(const Graph& g,unsigned threads=1,bool use_time=false,
                    const CHOrderConfig& order_config=CHOrderConfig{});
    Weight query(Id source,Id target) const;
    void save(const std::string& filename) const;
    void load(const std::string& filename);
    Id size() const {return n_;}
    const std::vector<Id>& ranks() const {return rank_;}
    std::uint64_t storage_bytes() const {
        return rank_.size()*sizeof(Id)+row_ptr_.size()*sizeof(std::uint64_t)
               +col_idx_.size()*sizeof(Id)+weights_.size()*sizeof(Weight);
    }
};
std::uint32_t verify_ch(const Graph& g,const ParallelECH& ch,std::uint32_t pairs,
                        std::uint64_t seed,bool time_weight);
}
