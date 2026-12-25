#pragma once
#include "atdhl/base.hpp"
#include "atdhl/parallel_ch.hpp"
#include <cstdint>
#include <vector>
#include <string>
#include <utility>
#include <memory>

namespace atdhl {
struct Fraction {std::uint64_t num=0,den=1;};
struct LCCNode {Fraction lo,hi;int left=-1,right=-1;std::vector<std::uint64_t> bits;};
struct Summary {std::uint64_t mask=0;std::vector<std::uint32_t> counts;std::vector<float> max_scores;Fraction max_lcc;};
struct LabelIndex {
  std::vector<Id> ids; // local ID -> normalized global ID
  std::vector<Id> rank,parent; // local vertex rank; parent == UINT32_MAX for root
  std::vector<std::vector<Id>> ancestors; // local IDs, from root to vertex
  std::vector<std::vector<Weight>> distances; // same order as ancestors
  std::uint64_t fill_edges=0,max_bag=0,label_entries=0;
  Weight query(Id a,Id b) const; // local IDs
};
struct PartitionIndex {
  std::vector<Id> vertices,boundaries;
  LabelIndex labels;
  Summary summary;
  std::vector<std::vector<std::uint64_t>> attribute_postings;
  std::vector<LCCNode> lcc_tree;
  std::vector<Id> leaf_for_vertex;
  std::uint64_t internal_edges=0,virtual_edges=0;
  bool connected=false;
};
struct FullIndex {
  Id n=0;unsigned categories=0;
  std::vector<Id> part_of,local_of,overlay_of;
  std::vector<PartitionIndex> parts;
  std::vector<Id> boundary_ids;
  std::vector<std::pair<Id,Id>> crossing_edges,partition_links;
  LabelIndex overlay;
  std::vector<Fraction> lcc;
  Weight query(Id source,Id target) const;
  std::vector<Id> eligible_in_partition(Id partition,std::uint64_t required_mask,const std::vector<float>& min_quality,Fraction min_lcc,const Attributes& attributes) const;
  void save(const std::string& path) const;
  static FullIndex load(const std::string& path);
};
struct TDInstanceTiming {double elimination_s=0.0, labeling_s=0.0;};
struct BuildConfig {
  std::string td_order="md-fill"; // md: (degree, ID); md-fill: (degree, fill, ID)
  std::uint64_t max_boundary_pairs=2000000;
  std::uint64_t max_fill_edges=10000000;
  std::uint64_t max_label_entries=50000000;
  unsigned threads=8;
  unsigned verify_pairs=1000;
  unsigned verify_boundary_pairs=100;
  unsigned verify_constraint_filters=100;
  std::uint64_t seed=20261201;
};
struct BuildMetrics {
  double oracle_init_s=0,partition_s=0,boundary_s=0,overlay_s=0,td_s=0,attributes_s=0,lcc_s=0,save_s=0,reload_s=0,verification_s=0;
  std::uint64_t input_partitions=0,boundary_vertices=0,cut_edges=0,boundary_pairs=0,overlay_edges=0;
  std::uint64_t augmented_edges=0,fill_edges=0,label_entries=0,lcc_tree_nodes=0,postings_bytes=0;
  std::uint64_t index_bytes=0,verified_same=0,verified_cross=0,verified_boundary=0,verified_constraints=0,verified_all_pairs=0;
  unsigned max_partition=0,unconnected_parts=0;
  std::vector<std::uint64_t> td_input_edges; // exact undirected weighted edges before elimination
  std::vector<TDInstanceTiming> td_instance_timings; // partitions, then overlay; worker-seconds, not wall-clock
  double td_elimination_work_s=0, td_labeling_work_s=0;
};
class DistanceOracle {
public:
 virtual ~DistanceOracle()=default;
 virtual Weight query(Id,Id)=0;
};
std::unique_ptr<DistanceOracle> make_oracle(const std::string& backend,const std::string& ch_path,const Graph& g);
std::vector<Id> read_punch_partition(const std::string& filename,Id n);
std::pair<FullIndex,BuildMetrics> build_full_index(const Graph& g,const Attributes& attrs,const std::vector<Id>& assignments,DistanceOracle& oracle,const BuildConfig& cfg);
void validate_full_index(const FullIndex& ix,const Graph& g,const Attributes& a,BuildMetrics& m,const BuildConfig& cfg);
void write_build_reports(const FullIndex& ix,const Graph& g,const BuildMetrics& m,const BuildConfig& cfg,const std::string& dir,const std::string& backend,const std::string& base_file,const std::string& ch_file);
}
