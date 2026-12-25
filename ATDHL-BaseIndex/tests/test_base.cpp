#include "atdhl/base.hpp"
#include "atdhl/parallel_ch.hpp"
#include <cassert>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
using namespace atdhl;
static void test(Id n,std::uint32_t seed){
    // Deterministic connected graph; positive weights and bidirectional DIMACS arcs.
    std::mt19937 rng(seed);
    namespace fs=std::filesystem;
    auto path=fs::temp_directory_path()/("atdhl_test_"+std::to_string(seed)+".gr");
    std::vector<Edge> edges;
    for(Id i=1;i<n;++i)edges.push_back({i-1,i,1+rng()%30,0});
    for(Id u=0;u<n;++u)for(Id v=u+2;v<n;++v)if(rng()%7<3)
        edges.push_back({u,v,1+rng()%30,0});
    {std::ofstream f(path);f<<"p sp "<<n<<" "<<edges.size()*2<<"\n";
     for(auto&e:edges){f<<"a "<<e.u+1<<" "<<e.v+1<<" "<<e.distance<<"\n";
                         f<<"a "<<e.v+1<<" "<<e.u+1<<" "<<e.distance<<"\n";}}
    Options o;o.distance_path=path.string();o.out_path=(fs::temp_directory_path()/("atdhl_out_"+std::to_string(seed))).string();
    Diagnostics d;auto g=make_graph(o,d);assert(g.n==n&&g.edges.size()==edges.size());
    auto a=create_attributes(g,o);
    fs::create_directories(o.out_path);
    auto bin=(fs::path(o.out_path)/"base.bin").string();save_base(g,a,bin);
    Graph loaded;Attributes al;load_base(bin,loaded,al);
    assert(loaded.n==g.n&&loaded.row_ptr==g.row_ptr&&loaded.col_idx==g.col_idx&&loaded.dist_w==g.dist_w);
    assert(al.masks==a.masks&&al.score_ptr==a.score_ptr&&al.scores==a.scores);
    assert(loaded.edges.size()==g.edges.size());
    for(std::size_t i=0;i<g.edges.size();++i){assert(loaded.edges[i].u==g.edges[i].u && loaded.edges[i].v==g.edges[i].v);}
    ParallelECH ch;auto st=ch.build(g,4,false);
    if(n<=10){for(Id s=0;s<n;++s)for(Id t=0;t<n;++t)assert(ch.query(s,t)==dijkstra(g,s,t));}
    else verify_ch(g,ch,100,seed,false);
    auto chbin=(fs::path(o.out_path)/"ch.bin").string();ch.save(chbin);
    ParallelECH ch2;ch2.load(chbin);
    for(Id s=0;s<n;++s)assert(ch2.query(s,0)==dijkstra(g,s,0));
    fs::remove_all(o.out_path);fs::remove(path);
    std::cout<<"passed connected "<<n<<"-node graph seed="<<seed
             <<" CH batches="<<st.batches<<"\n";
}
int main(){
    test(4,101);test(7,202);test(10,303);test(35,404);test(35,505);
    for(std::uint32_t seed=1000;seed<1040;++seed)test(12,seed);
    std::cout<<"ALL ATDHL BASE/CH TESTS PASSED\n";
}
