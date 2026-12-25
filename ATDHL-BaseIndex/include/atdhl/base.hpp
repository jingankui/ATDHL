#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace atdhl {
using Id = std::uint32_t;
using Weight = std::uint64_t;
constexpr Weight INF = UINT64_MAX / 4;
struct Edge { Id u, v; Weight distance, time; };
struct Diagnostics {
    std::uint64_t input_arcs = 0, self_loops = 0, duplicate_arcs = 0;
    std::uint64_t missing_reverse = 0, asymmetric_weight_pairs = 0;
    std::uint32_t components = 0, largest_component = 0;
    std::uint32_t directed_scc = 0, largest_directed_scc = 0;
    std::uint64_t original_disk_bytes = 0;
    std::uint64_t raw_arc_array_bytes = 0;
    double load_seconds = 0, scc_seconds = 0, normalize_seconds = 0, csr_seconds = 0;
    double attributes_seconds = 0, save_seconds = 0;
};
struct RawFile { std::uint32_t n = 0; bool has_header=false; bool zero_based=false; std::vector<struct Arc> arcs; };
struct Arc { Id from, to; Weight weight; };
struct Graph {
    Id n=0;
    std::vector<Edge> edges; // canonical u<v, no duplicates; both metrics aligned
    std::vector<Id> original_ids; // global 0-based index -> original DIMACS node ID
    std::vector<std::uint64_t> row_ptr;
    std::vector<Id> col_idx;
    std::vector<Weight> dist_w;
    std::vector<Weight> time_w; // empty unless supplied
    bool has_time=false;
    std::uint32_t max_degree=0;
    double avg_degree=0;
    std::uint64_t csr_bytes() const;
    void make_csr();
};
struct Attributes {
    std::uint32_t category_count=8;
    std::uint64_t seed=20261201;
    double density=0.01;
    std::vector<std::uint64_t> masks;
    std::vector<std::uint64_t> score_ptr; // only scores for set mask bits, ordered by attr ID
    std::vector<float> scores;
    std::uint64_t storage_bytes() const;
    bool score(Id vertex, std::uint32_t attr, float& result) const;
};
struct Options {
    std::string distance_path, time_path, coordinates_path, out_path;
    std::string symmetry="strict", component="require", attribute_mode="uniform";
    std::uint32_t categories=8;
    std::uint64_t seed=20261201;
    double density=0.01, zipf_s=1.0;
    bool export_punch=false, export_attribute_csv=false;
};
RawFile read_dimacs(const std::string& path);
Graph make_graph(const Options& options, Diagnostics& d);
Attributes create_attributes(const Graph& g, const Options& opt);
void save_base(const Graph& g, const Attributes& attrs, const std::string& filename);
void load_base(const std::string& filename, Graph& g, Attributes& a);
void save_outputs(const Graph& g, const Attributes& a, const Options& o, Diagnostics& d);
std::uint64_t peak_rss_bytes();
std::uint64_t current_rss_bytes();
Weight dijkstra(const Graph& g, Id source, Id target);
void write_report(const Graph& g, const Attributes& a, const Options& o,
                  const Diagnostics& d, const std::string& ch_json="");
} // namespace atdhl
