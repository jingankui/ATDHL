#include "landmarks.hpp"
#include <random>
#include <iomanip>
#include <tuple>
#include <string>
using namespace atdhl;
int main(int argc,char** argv)try{
 if(argc!=7)throw std::runtime_error("base full groups hubs landmarks smoke");
 Graph g; Attributes a;load_base(argv[1],g,a);auto ix=FullIndex::load(argv[2]);
 if(ix.categories!=8||g.n!=ix.n||a.density!=1||a.seed!=20261201)throw std::runtime_error("Expected categories=8 density=1 seed=20261201 and matching dimensions");
 KNNEngine eng(ix,g,a);
 eng.prepare_opt4(64,2,argv[3]);eng.prepare_opt5_hubs(argv[4],40000000);eng.prepare_landmarks(8,argv[5]);
 const bool smoke=std::stoi(argv[6])!=0;
 std::mt19937_64 rng(20261222);
 const unsigned n=smoke?20:1000, rounds=smoke?1:4;
 const unsigned k[]={5,10,15,20}, masks[]={1,4,3,12}, den[]={10,6,4,3};
 const float rho[]={.10f,.20f,.25f,.30f};
 KNNPredicate pred[4];std::vector<Id> centers(n);
 for(auto& c:centers)c=std::uniform_int_distribution<Id>(0,g.n-1)(rng);
 auto openfile=[](std::string name){std::ofstream f(name);f.exceptions(std::ios::badbit|std::ios::failbit);f<<std::setprecision(12);return f;};
 auto meta=openfile("profiles.csv");
 meta<<"profile,k,mask,rho,lcc,vertices,objects,filter_ms,queries,rounds\n";
 for(unsigned j=0;j<4;++j){
  auto &p=pred[j];p.mask=masks[j];p.minimum_lcc=Fraction{1,den[j]};p.minimum_quality.assign(8,0);
  for(int b=0;b<8;b++)if(masks[j]&(1u<<b))p.minimum_quality[b]=rho[j];
  auto start=Timer::now();std::vector<Id> ids;
  for(Id v=0;v<g.n;v++){
   if((a.masks[v]&masks[j])!=masks[j]||ix.lcc[v].num*den[j]<ix.lcc[v].den)continue;
   bool pass=true;
   for(unsigned b=0;b<8&&pass;b++)if(masks[j]&(1u<<b)){float s;pass=a.score(v,b,s)&&s>=rho[j];}
   if(pass)ids.push_back(v);
  }
  double cost=elapsed(start);std::string tag="Q"+std::to_string(j+1);
  meta<<tag<<','<<k[j]<<','<<p.mask<<','<<std::setprecision(3)<<rho[j]<<",1/"<<den[j]<<','<<g.n<<','<<ids.size()<<','<<std::setprecision(12)<<cost<<','<<n<<','<<rounds<<std::endl;
  std::cout<<tag<<" objects="<<ids.size()<<" k="<<k[j]<<std::endl;
  if(ids.size()<k[j]+1)throw std::runtime_error("Insufficient objects for external k+1: "+tag+". See profiles.csv");
  auto obj=openfile(tag+".object");obj<<ids.size()<<"\n";for(auto v:ids)obj<<v+1<<"\n";obj.close();
  auto qu=openfile(tag+".qu");qu<<n<<"\n";for(auto v:centers)qu<<v+1<<" "<<k[j]+1<<"\n";qu.close();
 }
 meta.close();
 auto graph=openfile("network.data");graph<<g.n<<" "<<g.edges.size()<<"\n";
 for(auto &e:g.edges)graph<<e.u+1<<" "<<e.v+1<<" "<<e.distance<<"\n";
 graph.close();
 auto out=openfile("paired.csv");out<<"stream,round,seq,profile,id,source,atdhl_ms,ine_ms,refined,expanded,exact_calls,returned,matched\n";
 using Job=std::pair<unsigned,unsigned>;
 auto execute=[&](Job job,unsigned r,unsigned mode,unsigned seq,bool warm){
  auto [j,i]=job;auto c=centers[i];
  auto at=[&](){return eng.search_atdhl(c,k[j],pred[j],true,true,true,true,true,true,true,false,false,false,false);};
  auto in=[&](){return eng.search_ine(c,k[j],pred[j]);};KNNResult l,b;
  if(r%2){l=at();b=in();}else{b=in();l=at();}
  if(l.answers.size()!=k[j]||!eng.same_answers(l,b))throw std::runtime_error("Answer mismatch Q"+std::to_string(j+1)+" id="+std::to_string(i));
  if(!warm)out<<(mode?"mixed":"grouped")<<','<<r<<','<<seq<<",Q"<<j+1<<','<<i<<','<<c<<','<<l.stats.elapsed_ms<<','<<b.stats.elapsed_ms<<','<<l.stats.partitions_refined<<','<<l.stats.partitions_expanded<<','<<l.stats.opt4_exact_candidate_calls<<','<<l.answers.size()<<",1\n";
 };
 std::vector<Job> jobs;
 for(unsigned j=0;j<4;j++)for(unsigned i=0;i<n;i++){
  jobs.emplace_back(j,i);if(i<10)execute({j,i},1,0,0,true);
 }
 for(unsigned r=1;r<=rounds;r++){
  std::shuffle(jobs.begin(),jobs.end(),rng);
  for(unsigned t=0;t<2;t++){
   unsigned mode=(t+(r==2||r==3))%2;auto items=jobs;
   if(!mode)std::stable_sort(items.begin(),items.end(),[r](Job x,Job y){return (x.first+4-(r-1))%4<(y.first+4-(r-1))%4;});
   unsigned seq=0;for(auto job:items)execute(job,r,mode,seq++,false);
   out.flush();std::cout<<"[PASS] "<<(mode?"mixed":"grouped")<<" round "<<r<<" pairs="<<seq<<std::endl;
  }
 }
 out.close();return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
