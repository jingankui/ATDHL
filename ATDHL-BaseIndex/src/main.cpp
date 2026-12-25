#include "atdhl/base.hpp"
#include "atdhl/parallel_ch.hpp"
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
using namespace atdhl;
namespace fs=std::filesystem;
static void help(){
    std::cout<<R"(ATDHL-BaseIndex: native C++17, graph preprocessing + optional parallel ECHCons-P
Usage: ATDHL_BaseIndex --input-d FILE.gr[.gz] --out DIRECTORY [options]
  --input-t FILE.gr[.gz]          optional same-topology static time graph
  --coords FILE.co[.gz]          optional coordinates for PUNCH remapping
  --symmetry strict|min          reject missing/opposite arc mismatches (default strict)
  --component require|largest    require connected graph (default require)
  --density 0.01                probability vertex has a service attribute
  --categories 8                attribute types, 1..64
  --mode uniform|zipf            category assignment distribution
  --zipf-s 1.0                   attribute Zipf exponent
  --seed 20261201                reproducible random generator seed
  --export-punch                 export normalized DIMACS graph and coordinates
  --export-attributes            write full attributes.csv (default sample of 100)
  --ch                            build edge-centric parallel CH after base index
  --ch-time                       build CH using time weight instead of distance
  --ch-both                       build independent distance AND time CH indexes
  --ch-order static|dynamic-ed|external  CH rank selection (default static)
  --ch-order-file FILE.txt        OriginalDIMACS_ID rank lines, for external mode
  --ch-query-bench 100            optional CH-only query timing, no Dijkstra
  --ch-threads 8                 OpenMP worker count (default 1)
  --ch-verify 32                 Dijkstra-vs-CH random pairs (default 32)
  --help                         print these options
  Graph nodes use 0-based internal IDs; original DIMACS IDs preserved in mapping.
  Original graph is never overwritten. LCC and partition-dependent indexes are NOT built.
)";
}
int main(int argc,char**argv){
    try{
        Options opt;bool do_ch=false,ch_time=false,ch_both=false;unsigned ch_threads=1,ch_verify=32,ch_bench=0;
        CHOrderConfig ch_order;std::string ch_order_file;
        for(int i=1;i<argc;++i){
            std::string arg=argv[i];
            auto next=[&](){if(i+1>=argc)throw std::runtime_error("Missing value for "+arg);return std::string(argv[++i]);};
            if(arg=="--input-d")opt.distance_path=next();
            else if(arg=="--input-t")opt.time_path=next();
            else if(arg=="--coords")opt.coordinates_path=next();
            else if(arg=="--out")opt.out_path=next();
            else if(arg=="--symmetry")opt.symmetry=next();
            else if(arg=="--component")opt.component=next();
            else if(arg=="--density")opt.density=std::stod(next());
            else if(arg=="--categories")opt.categories=std::stoul(next());
            else if(arg=="--mode")opt.attribute_mode=next();
            else if(arg=="--zipf-s")opt.zipf_s=std::stod(next());
            else if(arg=="--seed")opt.seed=std::stoull(next());
            else if(arg=="--export-punch")opt.export_punch=true;
            else if(arg=="--export-attributes")opt.export_attribute_csv=true;
            else if(arg=="--ch")do_ch=true;
            else if(arg=="--ch-time"){do_ch=true;ch_time=true;}
            else if(arg=="--ch-both"){do_ch=true;ch_both=true;}
            else if(arg=="--ch-order")ch_order.method=next();
            else if(arg=="--ch-order-file"){ch_order_file=next();ch_order.method="external";}
            else if(arg=="--ch-query-bench")ch_bench=std::stoul(next());
            else if(arg=="--ch-threads")ch_threads=std::stoul(next());
            else if(arg=="--ch-verify")ch_verify=std::stoul(next());
            else if(arg=="--help"||arg=="-h"){help();return 0;}
            else throw std::runtime_error("Unknown option "+arg);
        }
        if(opt.distance_path.empty()||opt.out_path.empty()){help();return 2;}
        if((ch_time||ch_both)&&opt.time_path.empty())throw std::runtime_error("--ch-time / --ch-both require --input-t");
        Diagnostics d;
        Graph g=make_graph(opt,d);
        auto t=std::chrono::steady_clock::now();
        auto attributes=create_attributes(g,opt);
        d.attributes_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
        std::cout<<"Connected graph: n="<<g.n<<", undirected m="<<g.edges.size()
                 <<", avg_degree="<<g.avg_degree<<", max_degree="<<g.max_degree<<"\n";
        std::cout<<"CSR bytes="<<g.csr_bytes()<<", vertex metadata bytes="<<attributes.storage_bytes()<<"\n";
        save_outputs(g,attributes,opt,d);
        if(do_ch){
            if(ch_order.method=="external"){
                if(ch_order_file.empty()) throw std::runtime_error("--ch-order external requires --ch-order-file");
                ch_order.external_rank=load_ch_order_file(g,ch_order_file);
            } else if(ch_order.method!="static" && ch_order.method!="dynamic-ed"){
                throw std::runtime_error("--ch-order must be static|dynamic-ed|external");
            }
        }
        std::string ch_stats;
        if(do_ch){
            std::ofstream ch_csv(fs::path(opt.out_path)/"ch_metrics.csv");
            ch_csv<<"metric,order,ranking_s,construction_s,packing_s,saving_s,verification_s,batches,shortcut_candidates,shortcut_relaxations,final_edges,index_bytes,threads_requested,threads_effective,verified_pairs,query_bench_pairs,query_bench_s,query_mean_ms\n";
            auto one=[&](bool time_metric){
                std::cout<<"Building CH on original graph, metric="<<(time_metric?"time":"distance")
                         <<", OpenMP threads="<<ch_threads<<", order="<<ch_order.method<<"\n";
                ParallelECH ch;
                auto m=ch.build(g,ch_threads,time_metric,ch_order);
                // Export the actual ordering used by this CH index.
                // Format: original DIMACS vertex ID, zero-based rank.
                const auto rank_path = fs::path(opt.out_path) /
                    (time_metric?"CH_rank_time.txt":"CH_rank_distance.txt");
                {
                    std::ofstream rf(rank_path);
                    if(!rf)throw std::runtime_error("Cannot create CH rank file: "+rank_path.string());
                    for(Id v=0;v<g.n;++v)
                        rf<<g.original_ids[v]<<" "<<ch.ranks()[v]<<"\n";
                }
                auto filename=(fs::path(opt.out_path)/(time_metric?"ATDHL_CH_time.bin":"ATDHL_CH_distance.bin")).string();
                auto t_save=std::chrono::steady_clock::now();
                ch.save(filename);
                m.save_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t_save).count();
                if(ch_verify){
                    auto t0=std::chrono::steady_clock::now();
                    m.verified_pairs=verify_ch(g,ch,ch_verify,opt.seed,time_metric);
                    m.validation_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
                    std::cout<<"CH exactness: "<<m.verified_pairs<<"/"<<ch_verify<<" pairs match Dijkstra.\n";
                }
                if(ch_bench){
                    m.query_bench_pairs=ch_bench;
                    m.query_bench_seconds=benchmark_ch_queries(g,ch,ch_bench,opt.seed+17);
                    std::cout<<"CH query benchmark: "<<ch_bench<<" pairs in "<<m.query_bench_seconds
                             <<" s, mean "<<(1000.0*m.query_bench_seconds/ch_bench)<<" ms\n";
                }
                ch_csv<<(time_metric?"time":"distance")<<","<<m.order_method<<","<<m.ranking_seconds<<","<<m.construction_seconds<<","<<m.pack_seconds<<","<<m.save_seconds<<","<<m.validation_seconds<<","<<m.batches<<","<<m.shortcut_candidates<<","<<m.shortcuts_committed<<","<<m.final_undirected_edges<<","<<m.index_bytes<<","<<m.threads_requested<<","<<m.threads_effective<<","<<m.verified_pairs<<","<<m.query_bench_pairs<<","<<m.query_bench_seconds<<","<<(m.query_bench_pairs?1000.0*m.query_bench_seconds/m.query_bench_pairs:0)<<"\n";
                std::cout<<"CH ranking "<<m.ranking_seconds<<" s, construction "<<m.construction_seconds
                         <<" s, packing "<<m.pack_seconds<<" s, saving "<<m.save_seconds
                         <<" s, bytes "<<m.index_bytes<<"\n";
                return m.to_json();
            };
            if(ch_both){
                auto distance_stats=one(false);
                auto time_stats=one(true);
                ch_stats="{\"distance\":"+distance_stats+",\"time\":"+time_stats+"}";
            }else{
                auto one_stats=one(ch_time);
                ch_stats="{\""+std::string(ch_time?"time":"distance")+"\":"+one_stats+"}";
            }
        }
        write_report(g,attributes,opt,d,ch_stats);
        std::cout<<"Wrote "<<opt.out_path<<"; peak RSS="<<peak_rss_bytes()/1024.0/1024<<" MiB\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<"ATDHL ERROR: "<<e.what()<<"\n";return 1;}
}
