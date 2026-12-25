#include "landmarks.hpp"
#include <random>
#include <iomanip>
#include <tuple>
#include <string>
using namespace atdhl;
int main(int argc,char** argv)try{
 if(argc!=9)throw std::runtime_error("base full groups hubs landmarks n eta ablation");
 Graph g; Attributes a;load_base(argv[1],g,a);auto ix=FullIndex::load(argv[2]);
 if(ix.categories!=8||g.n!=ix.n||a.density!=1||a.seed!=20261201)throw std::runtime_error("Expected categories=8 density=1 seed=20261201 and matching dimensions");
 KNNEngine eng(ix,g,a);
 eng.prepare_opt4(64,2,argv[3]);eng.prepare_opt5_hubs(argv[4],40000000);eng.prepare_landmarks(8,argv[5]);
 const unsigned n=std::stoul(argv[6]), eta=std::stoul(argv[7]);
 const bool ablate=std::stoi(argv[8])!=0;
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
 std::vector<int> modes=ablate?std::vector<int>{0,1,2,3,4}:std::vector<int>{0,4};
 const char* names[]={"L8","F","FL","FS","FLS"};
 auto query=[&](Job b,int mode,std::vector<Id>* trace){
   eng.pilot(mode,eta,trace);
   return eng.search_atdhl(b.c,k[b.j],pred[b.j],true,true,true,true,true,true,true,false,false,false,false);
 };
 auto fail=[&](Job b,int mode,std::string why){
   throw std::runtime_error(why+" "+names[mode]+" Q"+std::to_string(b.j+1)+" source="+std::to_string(b.c));
 };
 std::vector<KNNResult> truth(n*4);
 std::vector<Id> sources(n*4,UINT32_MAX);
 std::vector<unsigned> answer_parts(n*4),empty(n*4);
 // Diagnostics only. Counts never enter an online query.
 std::vector<std::vector<unsigned>> count(4,std::vector<unsigned>(ix.parts.size()));
 auto ok=[&](Id v,unsigned j){
    if((a.masks[v]&masks[j])!=masks[j]||uint64_t(ix.lcc[v].num)*den[j]<ix.lcc[v].den)return false;
    for(unsigned b=0;b<8;b++)if(masks[j]&(1u<<b)){
      float s;if(!a.score(v,b,s)||s<rho[j])return false;
    }
    return true;
 };
 std::ofstream profile("objects.txt");
 for(unsigned j=0;j<4;++j){
    unsigned total=0;
    for(Id v=0;v<g.n;++v)if(ok(v,j)){++total;++count[j][ix.part_of[v]];}
    profile<<g.n<<" "<<total<<"\n";
 }
 profile.close();
 unsigned done=0;
 for(auto b:jobs){
   unsigned idx=b.j*n+b.i;
   if(sources[idx]!=UINT32_MAX){
     if(sources[idx]!=b.c)fail(b,0,"Inconsistent source");
     continue;
   }
   sources[idx]=b.c;
   auto& ref=truth[idx];ref=eng.search_ine(b.c,k[b.j],pred[b.j]);
   std::vector<Id> parts;
   for(auto x:ref.answers)parts.push_back(ix.part_of[x.vertex]);
   std::sort(parts.begin(),parts.end());
   answer_parts[idx]=unsigned(std::unique(parts.begin(),parts.end())-parts.begin());
   for(int mode:modes){
     std::vector<Id> trace;auto res=query(b,mode,&trace);
     if(!eng.same_answers(res,ref))fail(b,mode,"INE mismatch");
     if(trace.size()!=res.stats.partitions_expanded+res.stats.sparse_parts)fail(b,mode,"Visit mismatch");
     std::sort(trace.begin(),trace.end());
     if(std::adjacent_find(trace.begin(),trace.end())!=trace.end())fail(b,mode,"Duplicate visit");
     for(Id p:trace)if(count[b.j][p]==unsigned(ix.part_of[b.c]==p&&ok(b.c,b.j))){
        if(mode)fail(b,mode,"Empty visit");
        ++empty[idx];
     }
   }
   if(++done%500==0)std::cout<<"INE verified "<<done<<std::endl;
 }
 if(done!=4*n)throw std::runtime_error("Incomplete validation");
 std::cout<<"[PASS] INE ordered answers "<<done<<" per method. Timing."<<std::endl;
 std::ofstream out("paired.csv");out.exceptions(std::ios::failbit|std::ios::badbit);
 out<<std::setprecision(12)<<"stream,round,seq,profile,id,source,method,ms,summary_passed,bitmap_nonempty,quality_empty,center_only,checked_vertices,lb_checked,lb_raised,lb_pruned,refined,expanded,sparse,visited,expanded_empty,pivots,exact_calls,hub_terms,boundary_probes,answer_partitions,returned,matched\n";
 unsigned seq=0;
 for(auto b:jobs){
   unsigned idx=b.j*n+b.i;
   // Alternate method order independently of predicate and center.
   for(size_t t=0;t<modes.size();++t){
     int mode=modes[(t+b.i+b.r+b.m)%modes.size()];
     auto start=Timer::now();auto res=query(b,mode,nullptr);double ms=elapsed(start);
     if(!eng.same_answers(res,truth[idx]))fail(b,mode,"Timed mismatch");
     auto &s=res.stats;
     if(!mode&&b.ref!=UINT32_MAX&&(s.partitions_refined!=b.ref||s.partitions_expanded!=b.exp||s.opt4_exact_candidate_calls!=b.calls))
       fail(b,mode,"Original D4 counters changed");
     out<<(b.m?"mixed":"grouped")<<','<<b.r<<','<<seq<<",Q"<<b.j+1<<','<<b.i<<','<<b.c<<','<<names[mode]<<','<<ms
        <<','<<s.summaries_examined-s.summaries_pruned<<','<<s.bitmap_nonempty<<','<<s.quality_empty<<','<<s.center_only
        <<','<<s.checked_vertices<<','<<s.lb_checked<<','<<s.lb_raised<<','<<s.lb_pruned<<','<<s.partitions_refined
        <<','<<s.partitions_expanded<<','<<s.sparse_parts<<','<<s.partitions_expanded+s.sparse_parts<<','<<(mode?0:empty[idx])
        <<','<<s.opt4_pivot_distance_calls<<','<<s.opt4_exact_candidate_calls<<','<<s.opt5_hub_terms<<','<<s.boundary_hub_probes
        <<','<<answer_parts[idx]<<','<<res.answers.size()<<",1\n";
   }
   if(++seq%(4*n)==0)std::cout<<"[PASS] "<<seq<<"/"<<jobs.size()<<std::endl;
 }
 out.close();return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
