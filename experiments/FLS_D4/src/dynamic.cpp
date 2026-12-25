#include "landmarks.hpp"
#include <random>
#include <iomanip>
#include <tuple>
#include <string>
using namespace atdhl;
int main(int argc,char** argv)try{
 if(argc!=9)throw std::runtime_error("base full groups hubs landmarks n eta verify");
 Graph g; Attributes a;load_base(argv[1],g,a);auto ix=FullIndex::load(argv[2]);
 if(ix.categories!=8||g.n!=ix.n||a.density!=1||a.seed!=20261201)throw std::runtime_error("Expected categories=8 density=1 seed=20261201 and matching dimensions");
 KNNEngine eng(ix,g,a);
 eng.prepare_opt4(64,2,argv[3]);eng.prepare_opt5_hubs(argv[4],40000000);eng.prepare_landmarks(8,argv[5]);
 const unsigned n=std::stoul(argv[6]), eta=std::stoul(argv[7]);
 const bool verify=std::stoi(argv[8])!=0;
 const unsigned k[]={5,10,15,20}, masks[]={1,4,3,12}, den[]={10,6,4,3};
 const float rho[]={.10f,.20f,.25f,.30f};
 KNNPredicate pred[4];
 for(unsigned j=0;j<4;++j){
  auto &p=pred[j];p.mask=masks[j];p.minimum_lcc=Fraction{1,den[j]};p.minimum_quality.assign(8,0);
  for(int b=0;b<8;b++)if(masks[j]&(1u<<b))p.minimum_quality[b]=rho[j];
 }
 struct Job {unsigned m,r,j,i; Id c;unsigned ref,exp,calls;};
 std::vector<Job> jobs;
 std::ifstream input("jobs.txt");Job w;
 while(input>>w.m>>w.r>>w.j>>w.i>>w.c>>w.ref>>w.exp>>w.calls){
  if(w.c>=g.n||w.j<1||w.j>4||w.i>=n||w.m>1||!w.r||w.r>4)throw std::runtime_error("Bad replay");
  --w.j;jobs.push_back(w);
 }
 if(jobs.empty())throw std::runtime_error("No jobs");
 eng.pilot(4,eta);
 auto query=[&](Job b){
   return eng.search_atdhl(b.c,k[b.j],pred[b.j],true,true,true,true,true,true,true,false,false,false,false);
 };
 std::vector<Id> centers(n,UINT32_MAX);
 for(auto b:jobs){
    if(centers[b.i]!=UINT32_MAX&&centers[b.i]!=b.c)throw std::runtime_error("Source changed");
    centers[b.i]=b.c;
 }
 // Recreate original Windows D4 inputs for identity checks only.
 for(unsigned j=0;j<4;++j){
    std::vector<Id> ids;
    for(Id v=0;v<g.n;++v){
      if((a.masks[v]&masks[j])!=masks[j]||ix.lcc[v].num*den[j]<ix.lcc[v].den)continue;
      bool ok=true;
      for(unsigned b=0;b<8&&ok;b++)if(masks[j]&(1u<<b)){float val;ok=a.score(v,b,val)&&val>=rho[j];}
      if(ok)ids.push_back(v);
    }
    std::ofstream f("Q"+std::to_string(j+1)+".object",std::ios::binary);
    f.exceptions(std::ios::failbit|std::ios::badbit);
    f<<ids.size()<<"\r\n";for(auto v:ids)f<<v+1<<"\r\n";f.close();
 }
 {
    std::ofstream f("network.data",std::ios::binary);f.exceptions(std::ios::failbit|std::ios::badbit);
    f<<g.n<<" "<<g.edges.size()<<"\r\n";
    for(auto &e:g.edges)f<<e.u+1<<" "<<e.v+1<<" "<<e.distance<<"\r\n";
    f.close();
 }
 std::vector<KNNResult> first(4*n);
 for(unsigned j=0;j<4;++j)for(unsigned i=0;i<std::min(10u,n);++i)query(Job{0,1,j,i,centers[i],0,0,0});
 std::ofstream out("queries.csv");out.exceptions(std::ios::failbit|std::ios::badbit);
 out<<std::setprecision(12)<<"stream,round,seq,profile,id,source,ms,outer_ms,refined,expanded,sparse,visited,pivots,exact_calls,hub_terms,boundary_probes,returned\n";
 unsigned seq=0;
 for(auto b:jobs){
    auto start=Timer::now();auto res=query(b);double outer=elapsed(start);
    auto &s=res.stats;auto& orig=first[b.j*n+b.i];
    if(res.answers.size()!=k[b.j])throw std::runtime_error("Short answer");
    if(orig.answers.empty())orig=res;
    else if(!eng.same_answers(orig,res))throw std::runtime_error("FLS repeat mismatch");
    out<<(b.m?"mixed":"grouped")<<','<<b.r<<','<<seq<<",Q"<<b.j+1<<','<<b.i<<','<<b.c<<','<<s.elapsed_ms<<','<<outer
       <<','<<s.partitions_refined<<','<<s.partitions_expanded<<','<<s.sparse_parts<<','<<s.partitions_expanded+s.sparse_parts
       <<','<<s.opt4_pivot_distance_calls<<','<<s.opt4_exact_candidate_calls<<','<<s.opt5_hub_terms<<','<<s.boundary_hub_probes<<','<<res.answers.size()<<"\n";
    if(++seq%(4*n)==0)std::cout<<"FLS "<<seq<<"/"<<jobs.size()<<std::endl;
 }
 out.close();
 std::ofstream ans("answers.csv");ans.exceptions(std::ios::failbit|std::ios::badbit);
 ans<<"profile,id,source,rank,vertex,distance\n";
 for(unsigned j=0;j<4;++j)for(unsigned i=0;i<n;++i){
    auto& ref=first[j*n+i];
    if(verify&&!eng.same_answers(ref,eng.search_ine(centers[i],k[j],pred[j])))
      throw std::runtime_error("INE mismatch Q"+std::to_string(j+1)+" id="+std::to_string(i));
    unsigned rank=0;
    for(auto x:ref.answers)ans<<"Q"<<j+1<<','<<i<<','<<centers[i]<<','<<++rank<<','<<x.vertex<<','<<x.distance<<"\n";
 }
 ans.close();
 std::cout<<(verify?"Ordered INE checks passed":"FLS consistency only, INE not run")<<std::endl;
 return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
