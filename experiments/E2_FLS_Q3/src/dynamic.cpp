#include "landmarks.hpp"
#include <iomanip>
using namespace atdhl;
int main(int argc,char** argv)try{
 if(argc!=6)throw std::runtime_error("base full n rounds verify");
 Graph g;Attributes a;load_base(argv[1],g,a);auto ix=FullIndex::load(argv[2]);
 if(ix.categories!=8||g.n!=ix.n||a.density!=1||a.seed!=20261201)throw std::runtime_error("Unexpected metadata or dimensions");
 unsigned n=std::stoul(argv[3]),R=std::stoul(argv[4]);bool verify=std::stoi(argv[5]);
 KNNEngine eng(ix,g,a);
 auto prep=Timer::now();
 eng.prepare_opt4(64,2,"");eng.prepare_opt5_hubs("",40000000);eng.prepare_landmarks(8,"");eng.pilot(4,4);
 double prep_ms=elapsed(prep);
 KNNPredicate p;p.mask=3;p.minimum_quality.assign(8,0);p.minimum_quality[0]=p.minimum_quality[1]=.25f;p.minimum_lcc=Fraction{1,4};
 auto query=[&](Id c){return eng.search_atdhl(c,15,p,true,true,true,true,true,true,true,false,false,false,false);};
 std::ofstream meta("structure.csv");meta.exceptions(std::ios::badbit|std::ios::failbit);
 uint64_t pairs=0,labels=0,maxsize=0,maxb=0;
 for(auto& part:ix.parts){
   uint64_t b=part.boundaries.size();pairs+=b*(b-1)/2;labels+=part.labels.label_entries;
   maxsize=std::max<uint64_t>(maxsize,part.vertices.size());maxb=std::max(maxb,b);
 }
 meta<<"parts,max_size,boundary,max_boundary,cut,pairs,local_labels,overlay_labels,aux_ms\n"
 <<ix.parts.size()<<','<<maxsize<<','<<ix.boundary_ids.size()<<','<<maxb<<','<<ix.crossing_edges.size()<<','<<pairs<<','<<labels<<','<<ix.overlay.label_entries<<','<<prep_ms<<"\n";meta.close();
 std::ifstream in("jobs.txt");in.exceptions(std::ios::badbit|std::ios::failbit);
 std::vector<Id> centers(n),order(n*R);
 for(auto& c:centers){in>>c;if(c>=g.n)throw std::runtime_error("source");}
 for(auto& i:order){in>>i;if(i>=n)throw std::runtime_error("order");}
 for(unsigned i=0;i<std::min(50u,n);i++)query(centers[i]);
 std::vector<KNNResult> first(n);
 std::ofstream out("queries.csv");out.exceptions(std::ios::badbit|std::ios::failbit);
 out<<std::setprecision(12)<<"round,id,source,ms,outer_ms,refined,expanded,sparse,visited,pivots,exact_calls,hub_terms,boundary_probes,returned\n";
 for(unsigned j=0;j<n*R;j++){
   Id i=order[j],c=centers[i];auto t=Timer::now();auto res=query(c);double wall=elapsed(t);
   if(j<n)first[i]=res;
   else if(!eng.same_answers(first[i],res))throw std::runtime_error("repeat mismatch");
   auto&s=res.stats;
   out<<j/n+1<<','<<i<<','<<c<<','<<s.elapsed_ms<<','<<wall<<','<<s.partitions_refined<<','<<s.partitions_expanded<<','<<s.sparse_parts<<','<<s.partitions_expanded+s.sparse_parts<<','<<s.opt4_pivot_distance_calls<<','<<s.opt4_exact_candidate_calls<<','<<s.opt5_hub_terms<<','<<s.boundary_hub_probes<<','<<res.answers.size()<<"\n";
 }
 out.close();
 std::ofstream ans("answers.csv");ans.exceptions(std::ios::badbit|std::ios::failbit);
 ans<<"id,source,rank,vertex,distance\n";
 for(unsigned i=0;i<n;i++){
   if(verify&&!eng.same_answers(first[i],eng.search_ine(centers[i],15,p)))throw std::runtime_error("INE mismatch id="+std::to_string(i));
   unsigned r=0;
   for(auto x:first[i].answers){
    if(x.vertex==centers[i])throw std::runtime_error("Center included");
    ans<<i<<','<<centers[i]<<','<<++r<<','<<x.vertex<<','<<x.distance<<"\n";
   }
 }
 ans.close();std::cout<<"Repeat checks passed. INE checks "<<(verify?n:0)<<std::endl;
 return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
