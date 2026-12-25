#include "full_index.hpp"
#include <chrono>
#include <filesystem>
#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <stdexcept>
#include <string>
using namespace atdhl;
namespace fs=std::filesystem;
// Visible build fingerprint: used to diagnose a stale Visual Studio executable.
static constexpr const char* kATDHLBuildId="ATDHL-FullIndex/MD-MDFill/2026-12-04-r3";
int main(int argc,char**argv){
 try{
  std::map<std::string,std::string> opts;
  for(int i=1;i<argc;++i){std::string k=argv[i];if(k=="--version"){std::cout<<kATDHLBuildId<<"\n";return 0;}if(k=="--help"){std::cout<<kATDHLBuildId<<"\n"<<R"(ATDHL_FullIndex --base ATDHL_BaseIndex.bin --partition PUNCH/node_clusters.txt
  --backend ech|spoch|legacy|dijkstra --ch ATDHL_CH_distance.bin|spoch_ch.bin --out DIR
  [--spoch-ids spoch_distance_ids.csv] required when backend=spoch
  [--threads 8] [--verify 1000] [--verify-boundary 100] [--verify-constraints 100] [--seed 20261201]
  [--max-boundary-pairs 2000000] [--max-fill-edges 10000000]
  [--max-label-entries 50000000] [--td-order md|md-fill]
All construction stages are exact. Limits abort instead of approximation.
--backend dijkstra is diagnostic only; do not present it as a CH baseline.
)";return 0;}if(i+1==argc)throw std::runtime_error("Missing value for "+k);opts[k]=argv[++i];}
  auto need=[&](const char*k)->std::string{auto it=opts.find(k);if(it==opts.end())throw std::runtime_error(std::string("Missing required option ")+k);return it->second;};
  auto get=[&](const char*k,const char*def)->std::string{auto it=opts.find(k);return it==opts.end()?def:it->second;};
  std::string base=need("--base"),partition=need("--partition"),backend=need("--backend"),out=need("--out"),ch=get("--ch","");
  BuildConfig cfg;cfg.threads=std::stoul(get("--threads","8"));cfg.verify_pairs=std::stoul(get("--verify","1000"));cfg.verify_boundary_pairs=std::stoul(get("--verify-boundary","100"));cfg.verify_constraint_filters=std::stoul(get("--verify-constraints","100"));cfg.seed=std::stoull(get("--seed","20261201"));
  cfg.max_boundary_pairs=std::stoull(get("--max-boundary-pairs","2000000"));cfg.max_fill_edges=std::stoull(get("--max-fill-edges","10000000"));cfg.max_label_entries=std::stoull(get("--max-label-entries","50000000"));
  cfg.td_order=get("--td-order","md-fill");
  if(cfg.td_order!="md" && cfg.td_order!="md-fill")throw std::runtime_error("--td-order must be md or md-fill");
  fs::create_directories(out);Graph g;Attributes attrs;
  std::cout<<"[1] Loading original base CSR and attributes...\n";load_base(base,g,attrs);
  std::cout<<"[2] Reading original PUNCH partition and checking coverage...\n";
  auto parts=read_punch_partition(partition,g.n);
  if(backend=="spoch"){
    auto map_file=need("--spoch-ids");std::ifstream mf(map_file);
    if(!mf)throw std::runtime_error("Cannot load SPoCH node ID mapping: "+map_file);
    std::string line;std::getline(mf,line); // CSV header
    for(Id v=0;v<g.n;++v){
      if(!std::getline(mf,line))throw std::runtime_error("SPoCH ID mapping truncated");
      auto comma=line.find(',');if(comma==std::string::npos)throw std::runtime_error("Invalid SPoCH node ID mapping");
      auto id=std::stoull(line.substr(0,comma));auto original=std::stoull(line.substr(comma+1));
      if(id!=v||original!=g.original_ids[v])throw std::runtime_error("SPoCH and base normalized IDs disagree at node "+std::to_string(v));
    }
    if(std::getline(mf,line) && !line.empty())throw std::runtime_error("SPoCH mapping has more nodes than base");
  }
  std::cout<<"[3] Loading global distance backend: "<<backend<<"\n";
  auto initial=std::chrono::steady_clock::now();auto oracle=make_oracle(backend,ch,g);
  double oracle_init_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-initial).count();
  std::cout<<"[4] Building boundaries, exact overlay/augmented graphs, parallel TDHL, attribute/LCC indexes...\n";
  auto [index,metrics]=build_full_index(g,attrs,parts,*oracle,cfg);metrics.oracle_init_s=oracle_init_s;
  std::cout<<"[5] Saving full derived index and reloading...\n";
  auto start=std::chrono::steady_clock::now();auto full=(fs::path(out)/"ATDHL_FullIndex.bin").string();index.save(full);
  metrics.save_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  start=std::chrono::steady_clock::now();FullIndex restored=FullIndex::load(full);
  metrics.reload_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  metrics.index_bytes=fs::file_size(full);
  std::cout<<"[6] Validating loaded hub labels against independent original-graph Dijkstra...\n";
  start=std::chrono::steady_clock::now();validate_full_index(restored,g,attrs,metrics,cfg);
  metrics.verification_s=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  write_build_reports(restored,g,metrics,cfg,out,backend,base,ch);
  std::cout<<"SUCCESS partitions="<<metrics.input_partitions<<" boundary_vertices="<<metrics.boundary_vertices
    <<" inter_edges="<<metrics.cut_edges<<" boundary_pairs="<<metrics.boundary_pairs
    <<" overlay_edges="<<metrics.overlay_edges<<" TDHL_label_entries="<<metrics.label_entries
    <<" td_order="<<cfg.td_order<<" overlay_width="<<(restored.overlay.max_bag?restored.overlay.max_bag-1:0)
    <<" all_pairs_verified="<<metrics.verified_all_pairs
    <<" same_part_verified="<<metrics.verified_same<<" cross_part_verified="<<metrics.verified_cross
    <<" boundary_verified="<<metrics.verified_boundary<<" constraint_filters_verified="<<metrics.verified_constraints<<" index_bytes="<<metrics.index_bytes<<"\n";
  return 0;
 }catch(const std::exception&e){std::cerr<<"ATDHL FULL INDEX ERROR: "<<e.what()<<"\n";return 1;}
}
