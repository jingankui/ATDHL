// Builds CH directly from existing ATDHL_BaseIndex.bin: no repeated DIMACS/attribute preprocessing.
#include "atdhl/base.hpp"
#include "atdhl/parallel_ch.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace atdhl;
namespace fs=std::filesystem;
int main(int argc,char**argv){
 try{
  std::string base,out,order="dynamic-ed";unsigned threads=8,verify=1000,bench=1000;std::uint64_t seed=20261201;
  for(int i=1;i<argc;++i){std::string k=argv[i];if(i+1==argc)throw std::runtime_error("Missing parameter "+k);std::string s=argv[++i];
   if(k=="--base")base=s;else if(k=="--out")out=s;else if(k=="--order")order=s;
   else if(k=="--threads")threads=(unsigned)std::stoul(s);else if(k=="--verify")verify=(unsigned)std::stoul(s);
   else if(k=="--bench")bench=(unsigned)std::stoul(s);else if(k=="--seed")seed=std::stoull(s);
   else throw std::runtime_error("Unknown CH option "+k);
  }
  if(base.empty()||out.empty()||(order!="static"&&order!="dynamic-ed"))throw std::runtime_error("Usage: ATDHL_CH_Standalone --base BIN --out DIR --order static|dynamic-ed --threads N --verify N --bench N --seed N");
  fs::create_directories(out);Graph g;Attributes a;load_base(base,g,a);CHOrderConfig cfg;cfg.method=order;
  ParallelECH ch;auto m=ch.build(g,threads,false,cfg);
  auto t=std::chrono::steady_clock::now();std::string path=(fs::path(out)/"ATDHL_CH_distance.bin").string();ch.save(path);
  m.save_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  if(verify){t=std::chrono::steady_clock::now();m.verified_pairs=verify_ch(g,ch,verify,seed,false);
   m.validation_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();}
  if(bench){m.query_bench_pairs=bench;m.query_bench_seconds=benchmark_ch_queries(g,ch,bench,seed+17);}
  std::ofstream f(fs::path(out)/"ch_metrics.csv");
  f<<"metric,order,ranking_s,construction_s,packing_s,saving_s,verification_s,batches,shortcut_candidates,shortcut_relaxations,final_edges,index_bytes,threads_requested,threads_effective,verified_pairs,query_bench_pairs,query_bench_s,query_mean_ms\n";
  f<<"distance,"<<order<<","<<m.ranking_seconds<<","<<m.construction_seconds<<","<<m.pack_seconds<<","<<m.save_seconds<<","<<m.validation_seconds<<","<<m.batches<<","<<m.shortcut_candidates<<","<<m.shortcuts_committed<<","<<m.final_undirected_edges<<","<<m.index_bytes<<","<<m.threads_requested<<","<<m.threads_effective<<","<<m.verified_pairs<<","<<m.query_bench_pairs<<","<<m.query_bench_seconds<<","<<(bench?1000*m.query_bench_seconds/bench:0)<<"\n";
  std::ofstream json(fs::path(out)/"ch_metrics.json");json<<m.to_json()<<"\n";
  std::cout<<"CH order="<<order<<" rank="<<m.ranking_seconds<<" build="<<m.construction_seconds<<" pack="<<m.pack_seconds<<" saved="<<path<<" verify="<<m.verified_pairs<<"\n";
 }catch(const std::exception&e){std::cerr<<"CH STANDALONE ERROR: "<<e.what()<<"\n";return 1;}return 0;
}
