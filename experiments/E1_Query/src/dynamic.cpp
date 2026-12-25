#include "landmarks.hpp"
#include <random>
#include <iomanip>
#include <tuple>
#include <string>
using namespace atdhl;
struct Trial {Id c;unsigned mask,q,t,id;};
int main(int argc,char** argv)try{
 if(argc!=7)throw std::runtime_error("base full groups hubs landmarks smoke");
 Graph g; Attributes a;load_base(argv[1],g,a);auto ix=FullIndex::load(argv[2]);
 if(ix.categories!=8||g.n!=ix.n||a.density!=1||a.seed!=20261201)throw std::runtime_error("Expected categories=8 density=1 seed=20261201 and matching dimensions");
 KNNEngine eng(ix,g,a);
 eng.prepare_opt4(64,2,argv[3]);eng.prepare_opt5_hubs(argv[4],40000000);eng.prepare_landmarks(8,argv[5]);
 const bool smoke=std::stoi(argv[6])!=0;
 std::mt19937_64 rng(20261222);
 std::vector<Trial> pool;
 for(unsigned i=0;i<8;i++)for(unsigned j=i+1;j<8;j++)for(unsigned q=0;q<3;q++)for(unsigned t=0;t<3;t++)for(int rep=0;rep<4;rep++)
  pool.push_back({std::uniform_int_distribution<Id>(0,g.n-1)(rng),(1u<<i)|(1u<<j),q,t,(unsigned)pool.size()});
 std::shuffle(pool.begin(),pool.end(),rng);
 if(smoke)pool.resize(24);
 const Fraction tau[]={{0,1},{1,3},{1,2}};
 std::ofstream out("dynamic.csv");out.exceptions(std::ios::badbit|std::ios::failbit);
 out<<"stream,k,id,source,mask,rho,tau_num,tau_den,round,first,returned,atdhl_ms,ine_ms,refined,expanded,hub_terms,exact_calls,popped,matched\n"<<std::setprecision(12);
 const char* names[]={"Fixed","Attr","Quality","LCC","Joint","Grouped"};
 for(unsigned k:{5u,20u}){
 std::vector<KNNResult> ref(1008);
 for(int r=1;r<=(smoke?1:6);r++){
 auto mix=pool;std::shuffle(mix.begin(),mix.end(),rng);
 for(int slot=0;slot<6;slot++){
 int mode=(slot+r-1)%6;
 auto items=mix;
 if(mode==5)std::stable_sort(items.begin(),items.end(),[](auto x,auto y){return std::tie(x.mask,x.q,x.t)<std::tie(y.mask,y.q,y.t);});
 auto process=[&](Trial x,bool warm){
 if(mode==0||mode==2||mode==3)x.mask=3;
 if(mode<4&&mode!=2)x.q=0;
 if(mode<4&&mode!=3)x.t=0;
 KNNPredicate p;p.mask=x.mask;p.minimum_lcc=tau[x.t];float rho=x.q*0.25f;
 p.minimum_quality.assign(8,0);for(int i=0;i<8;i++)if(x.mask&(1u<<i))p.minimum_quality[i]=rho;
 auto call=[&](){return eng.search_atdhl(x.c,k,p,true,true,true,true,true,true,true,false,false,false,false);};
 auto ine=[&](){return eng.search_ine(x.c,k,p);};
 KNNResult l,b;
 if(r%2){l=call();b=ine();}else{b=ine();l=call();}
 if(!eng.same_answers(l,b))throw std::runtime_error("Result mismatch: "+std::string(names[mode])+" id="+std::to_string(x.id));
 if(warm)return;
 if(mode>=4){
 auto& y=ref[x.id];if(!y.answers.empty()&&!eng.same_answers(y,l))throw std::runtime_error("Stream mismatch");
 y=l;
 }
 auto &s=l.stats;out<<names[mode]<<','<<k<<','<<x.id<<','<<x.c<<','<<x.mask<<','<<rho<<','<<p.minimum_lcc.num<<','<<p.minimum_lcc.den<<','<<r<<','<<(r%2?"ATDHL":"INE")<<','<<l.answers.size()<<','<<s.elapsed_ms<<','<<b.stats.elapsed_ms<<','<<s.partitions_refined<<','<<s.partitions_expanded<<','<<s.opt5_hub_terms<<','<<s.opt4_exact_candidate_calls<<','<<b.stats.network_popped<<",1\n";
 };
 if(r==1)for(unsigned j=0;j<12;j++)process(items[j],true);
 for(auto x:items)process(x,false);
 out.flush();std::cout<<"[PASS] "<<names[mode]<<" k="<<k<<" round="<<r<<" pairs="<<items.size()<<std::endl;
 }
 }
 }
 out.close();return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
