#include "atdhl/base.hpp"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

// ATDHL -> official SPoCH (ICS 2025) PBBS weighted adjacency format bridge.
// This component does NOT reimplement SPoCH. The original Linux SPoCH binary
// is launched separately by Run-SPoCH-NY.ps1 for scientific comparability.
namespace fs = std::filesystem;
using namespace atdhl;
static void require(bool ok, const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}
static void usage() {
    std::cout << R"(ATDHL-SPoCH-Bridge (C++17; uses ATDHL-BaseIndex/src/base.cpp)
  --input-d FILE.gr  --out DIR [--component require|largest]
  [--symmetry strict|min] [--input-t FILE.gr] [--metric distance|time]
  [--prefix spoch_distance] [--skip-map]
Creates PREFIX.adj, PREFIX_ids.csv (unless skipped), and PREFIX_manifest.json.
An official SPoCH build is run separately with Run-SPoCH-NY.ps1 on WSL2.
No CH is constructed by this converter; reported conversion time is separate.
)";
}
int main(int argc,char**argv) {
 try {
    Options opts;
    std::string metric="distance",prefix="spoch_distance";
    bool skip_map=false;
    for(int i=1;i<argc;++i) {
       const std::string a=argv[i];
       auto next=[&](){require(i+1<argc,"Missing argument after "+a);return std::string(argv[++i]);};
       if(a=="--input-d")opts.distance_path=next();
       else if(a=="--input-t")opts.time_path=next();
       else if(a=="--out")opts.out_path=next();
       else if(a=="--symmetry")opts.symmetry=next();
       else if(a=="--component")opts.component=next();
       else if(a=="--metric")metric=next();
       else if(a=="--prefix")prefix=next();
       else if(a=="--skip-map")skip_map=true;
       else if(a=="--help" || a=="-h"){usage();return 0;}
       else throw std::runtime_error("Unknown option: "+a);
    }
    if(opts.distance_path.empty()||opts.out_path.empty()){usage();return 2;}
    require(metric=="distance"||metric=="time","--metric must be distance|time");
    require(prefix.find_first_of("\\/:*?\"<>|")==std::string::npos,"Unsafe prefix");
    if(metric=="time")require(!opts.time_path.empty(),"--metric time requires --input-t");
    fs::create_directories(opts.out_path);
    using Clock=std::chrono::steady_clock;
    auto t=Clock::now(); Diagnostics d;
    Graph g=make_graph(opts,d);  // same normalization and IDs as ECHCons-P
    const double graph_load_s=std::chrono::duration<double>(Clock::now()-t).count();
    require(metric!="time"||g.has_time,"Time-weight data unavailable");
    require(g.row_ptr.size()==std::size_t(g.n)+1 && g.col_idx.size()==g.dist_w.size(),
            "Invalid normalized CSR");
    const auto& W=(metric=="time"?g.time_w:g.dist_w);
    const std::uint64_t arcs=g.row_ptr.back();
    require(arcs==W.size()&&arcs==g.col_idx.size(),"CSR arc/weight count mismatch");
    // Official SPoCH uses integer-weighted road graphs. Avoid lossy narrowing.
    for(auto weight:W)require(weight>0 && weight<=std::uint64_t(INT32_MAX),
                    "Edge weight outside positive signed 32-bit range: unsafe for SPoCH build");
    const auto out_dir=fs::absolute(opts.out_path);
    const auto adj_file=out_dir/(prefix+".adj");
    t=Clock::now();
    {
      std::ofstream f(adj_file,std::ios::binary);
      require(bool(f),"Cannot open .adj output");
      // GBBS/PBBS WeightedAdjacencyGraph: n,m,n offsets,m neighbor IDs,m weights;
      // all offsets and IDs are zero-based and separated by ASCII whitespace.
      f<<"WeightedAdjacencyGraph\n"<<g.n<<'\n'<<arcs<<'\n';
      for(Id v=0;v<g.n;++v) f<<g.row_ptr[v]<<'\n';
      for(Id x:g.col_idx) f<<x<<'\n';
      for(Weight w:W) f<<w<<'\n';
      f.flush();require(bool(f),"Failed while writing .adj");
    }
    const double export_s=std::chrono::duration<double>(Clock::now()-t).count();
    if(!skip_map){
      std::ofstream m(out_dir/(prefix+"_ids.csv"));
      require(bool(m),"Cannot write ID mapping");
      m<<"internal_id,original_dimacs_id\n";
      for(Id v=0;v<g.n;++v) m<<v<<','<<g.original_ids[v]<<'\n';
    }
    // Deterministic graph fingerprint, includes graph topology, weights, original ID map.
    std::uint64_t hash=14695981039346656037ULL;
    auto mix=[&](std::uint64_t x){for(int i=0;i<8;++i){hash^=std::uint8_t(x>>(i*8));hash*=1099511628211ULL;}};
    mix(g.n);mix(arcs);
    for(Id v=0;v<g.n;++v){mix(g.original_ids[v]);mix(g.row_ptr[v]);}
    for(std::size_t i=0;i<W.size();++i){mix(g.col_idx[i]);mix(W[i]);}
    std::ofstream meta(out_dir/(prefix+"_manifest.json"));
    require(bool(meta),"Cannot write manifest");
    meta<<std::setprecision(12);
    meta<<"{\n  \"format\": \"PBBS-WeightedAdjacencyGraph\",\n"
        <<"  \"metric\": \""<<metric<<"\",\n"
        <<"  \"vertices\": "<<g.n<<",\n"
        <<"  \"directed_arcs\": "<<arcs<<",\n"
        <<"  \"canonical_undirected_edges\": "<<g.edges.size()<<",\n"
        <<"  \"id_basis\": \"ATDHL normalized 0-based; original IDs in matching _ids.csv\",\n"
        <<"  \"graph_load_seconds\": "<<graph_load_s<<",\n"
        <<"  \"adj_export_seconds\": "<<export_s<<",\n"
        <<"  \"graph_hash_fnv1a64\": \""<<std::hex<<std::setw(16)<<std::setfill('0')<<hash<<std::dec<<"\"\n}\n";
    meta.close();
    std::cout<<"SPoCH input prepared: "<<adj_file.string()<<"\n"
             <<"n="<<g.n<<" undirected_edges="<<g.edges.size()
             <<" directed_arcs="<<arcs<<"\n"
             <<"normalization="<<graph_load_s<<" s, export="<<export_s<<" s\n"
             <<"These times are NOT part of the official SPoCH CH-construction benchmark.\n";
    return 0;
 }catch(const std::exception&e){std::cerr<<"SPoCH bridge ERROR: "<<e.what()<<'\n';return 1;}
}
