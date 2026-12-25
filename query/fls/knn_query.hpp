#pragma once
#include "full_index.hpp"
#include <cstdint>
#include <string>
#include <memory>
#include <vector>
namespace atdhl {
struct KNNPredicate {
    std::uint64_t mask=0;
    std::vector<float> minimum_quality; // exactly categories entries; empty means all zero
    Fraction minimum_lcc{0,1};
};
struct KNNAnswer {Id vertex=0; Weight distance=INF;};
struct KNNStats {
    std::uint64_t bitmap_nonempty=0,quality_empty=0,center_only=0,sparse_parts=0;
    std::uint64_t lb_checked=0,lb_pruned=0,lb_raised=0,checked_vertices=0;

    std::uint64_t screened=0,pruned=0;
    std::uint64_t summaries_examined=0, summaries_pruned=0;
    std::uint64_t candidate_partitions=0, candidate_vertices=0, quality_passed=0;
    std::uint64_t partitions_refined=0, partitions_expanded=0;
    std::uint64_t overlay_hub_updates=0, boundary_hub_probes=0, local_label_queries=0;
    std::uint64_t network_popped=0, network_relaxed=0;
    std::uint64_t source_candidates=0, source_eligible=0, source_early_stop=0;
    std::uint64_t quotient_seed_edges=0, quotient_relaxations=0;
    Weight source_exit_lb=INF, source_kth_distance=INF;
    // OPT4: hierarchy-based exact-distance pruning (per-query counters).
    std::uint64_t opt4_groups_seen=0, opt4_groups_pruned_summary=0;
    std::uint64_t opt4_groups_pruned_distance=0, opt4_groups_opened=0;
    std::uint64_t opt4_nodes_filtered=0, opt4_nodes_pruned_distance=0;
    std::uint64_t opt4_exact_candidate_calls=0, opt4_pivot_distance_calls=0;
    // OPT5: equal-bound aggregation, candidate group bound and optional seed probe.
    std::uint64_t opt5_hub_bounds=0, opt5_hub_terms=0, opt5_lb_equal_checks=0;
    std::uint64_t opt5_candidate_bounds=0, opt5_candidate_groups=0;
    std::uint64_t opt5_candidate_pruned=0, opt5_seed_partitions=0;
    double opt5_hub_bound_ms=0, opt5_candidate_bound_ms=0, opt5_seed_ms=0;
    double elapsed_ms=0;
};
struct KNNResult {std::vector<KNNAnswer> answers;KNNStats stats;};
struct LocalizationResult {bool found=false;Id center=0;std::uint32_t scanned_partitions=0;double elapsed_ms=0;};
struct LandmarkIndex;
class KNNEngine {
public:
    // Pilot modes 0 baseline, 1 F, 2 FL, 3 FS, 4 FLS.
    void pilot(int mode, unsigned eta, std::vector<Id>* trace=nullptr){
        variant_=mode; eta_=eta; trace_=trace;
    }
    void prepare_landmarks(unsigned L,const std::string& file);
    void enable_landmarks(bool active);
    KNNEngine(const FullIndex& index,const Graph& graph,const Attributes& attributes);
    KNNResult search_atdhl(Id center,std::uint32_t k,const KNNPredicate& predicate,
        bool use_hop_bound=true,bool use_opt2=true,bool use_lazy_projection=false,
        bool use_fast_bitmap=false,bool use_exit_quotient_bound=false,
        bool use_opt4=false, bool use_opt5_hub=false,
        bool use_opt5_candidate=false, bool use_opt5_seed=false,
        bool check_opt5_hub_equality=false, bool profile_opt5=false) const;
    // Build or load a predicate-independent, persistent partition-internal OPT4 accelerator.
    // Must run outside query timing. Path empty = build in memory only.
    void prepare_opt4(std::uint32_t group_size=64,std::uint32_t pivots=2,
                      const std::string& index_path="");
    // Query-independent min-plus partition Hub signatures, kept separate from FullIndex.
    void prepare_opt5_hubs(const std::string& index_path="",
                           std::uint64_t max_entries=40000000ULL);
    KNNResult search_ine(Id center,std::uint32_t k,const KNNPredicate& predicate) const;
    KNNResult search_filtered_scan(Id center,std::uint32_t k,const KNNPredicate& predicate) const;
    LocalizationResult localize_destination(Id source,std::uint32_t partition_hops,const KNNPredicate& destination_predicate) const;
    static bool same_answers(const KNNResult& a,const KNNResult& b);
private:
    std::shared_ptr<LandmarkIndex> lm_;
    int variant_=0;
    unsigned eta_=4;
    std::vector<Id>* trace_=nullptr;
    bool lm_on_=false;
    const FullIndex& ix_;
    const Graph& g_;
    const Attributes& a_;
    struct Opt4Index;
    struct Opt5HubIndex;
    std::shared_ptr<Opt4Index> opt4_;
    std::shared_ptr<Opt5HubIndex> opt5_hubs_;
    Weight min_cross_ = 0;
    struct ExitArc {Id boundary=0, next_part=0; Weight crossing=0;};
    std::vector<std::vector<ExitArc>> exit_arcs_;
    std::vector<std::vector<std::pair<Id,Weight>>> quotient_;
    void check(Id center,std::uint32_t k,const KNNPredicate& pred) const;
    bool summary_pass(Id partition,const KNNPredicate& pred) const;
    bool eligible(Id vertex,const KNNPredicate& pred) const;
    std::vector<std::uint64_t> candidate_bits(Id partition,const KNNPredicate& pred) const;
    std::vector<Id> candidates(Id partition,const KNNPredicate& pred,bool fast_bitmap=false) const;
};
}
