#include "knn_query.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace atdhl;
namespace {
std::map<std::string,std::string> parse(int argc,char** argv){
 std::map<std::string,std::string> m;
 for(int i=1;i<argc;++i){std::string key=argv[i];if(key=="--help")return {{"--help","1"}};
  if(key.size()<3||key.substr(0,2)!="--"||i+1==argc)throw std::runtime_error("Expect --key value: "+key);
  m[key]=argv[++i];}return m;
}
std::string get(const std::map<std::string,std::string>& m,const std::string&key,const std::string&fallback){auto it=m.find(key);return it==m.end()?fallback:it->second;}
std::string need(const std::map<std::string,std::string>&m,const std::string&key){auto it=m.find(key);if(it==m.end())throw std::runtime_error("Missing "+key);return it->second;}
std::uint64_t getnum(const std::map<std::string,std::string>&m,const std::string&key,std::uint64_t def){return std::stoull(get(m,key,std::to_string(def)),nullptr,0);}
Fraction fraction(const std::string&s){auto slash=s.find('/');if(slash!=std::string::npos){auto a=std::stoull(s.substr(0,slash)),b=std::stoull(s.substr(slash+1));if(!b)throw std::runtime_error("LCC denominator 0");return {a,b};}
 double d=std::stod(s);if(!std::isfinite(d)||d<0||d>1)throw std::runtime_error("LCC must be in [0,1]");return {(std::uint64_t)std::llround(d*1000000000.0),1000000000ULL};}
std::vector<float> qualities(const std::string&s,unsigned categories){std::vector<float> v(categories,0);if(s.empty())return v;
 std::istringstream ss(s);std::string token;unsigned j=0;while(std::getline(ss,token,',')){if(j>=categories)throw std::runtime_error("Too many quality thresholds");v[j++]=std::stof(token);}
 if(j!=categories)throw std::runtime_error("Quality threshold vector length must equal categories");return v;}
KNNPredicate predicate(const std::map<std::string,std::string>&m,unsigned categories,const std::string&prefix){KNNPredicate p;
 p.mask=getnum(m,"--"+prefix+"mask",0);p.minimum_quality=qualities(get(m,"--"+prefix+"quality",""),categories);
 p.minimum_lcc=fraction(get(m,"--"+prefix+"tau","0/1"));return p;}
std::string str(KNNResult const& r){std::ostringstream o;for(auto a:r.answers)o<<" ("<<a.vertex<<","<<a.distance<<")";return o.str();}
void help(){std::cout<<R"(ATDHL kNN executable - reads existing ATDHLFULL02 serialized index (0-based normalized IDs)
Single query:
  ATDHL_KNN --base PATH/ATDHL_BaseIndex.bin --index PATH/ATDHL_FullIndex.bin
     --source 0 --k 10 --mask 1 --quality 0,0,0,0,0,0,0,0 --tau 0/1
     --method atdhl|ine|scan|all --verify 1
Destination-centered: --center-mode destination --destination 12
Unknown destination: --center-mode localize --hop 2 --dest-mask 2 --dest-tau 0/1
Batch: --queries 100 --seed 20261201 --output path/to/results.csv [--method all]
Notes: --mask bit j requires attribute j; --source and --destination are normalized ZERO-based ids.
  atdhl: lazy safe bounds + ancestor hub projection + candidate filtering
  ine: independent incremental network expansion (Dijkstra) baseline
  scan: constrained bitmap filter, then exact ATDHL distance for each candidate
  --verify 1 compares exact vertex IDs AND distances with INE (additional baseline work).
  --use-opt2 1 prioritizes center partition and safely prunes remote partitions; 0=OPT1.
  --use-opt3 1 enables three optional improvements; default 0 retains OPT2.
  --use-opt3-lazy 0|1 defers overlay hub projection until first remote access.
  --use-opt3-bitmap 0|1 enumerates set bits directly in candidate bitmaps.
  --use-opt3-bound 0|1 enables source-boundary-seeded weighted quotient lower bounds.
  --use-opt4 1 enables indexed best-first group/vertex lower-bound pruning (default 0).
  --opt4-group-size 64  --opt4-pivots 2 (group size 2..4096, pivots 1..4).
  --opt4-index PATH persistent query-only cache (must match graph and partitions).
  --opt4-build-only 1 builds/loads auxiliary index without running queries.
  --landmarks N --landmark-index FILE enables global intervals (N=0 disables).
  --use-opt5 1 enables the OPT5 bundle (requires OPT4; default 0).
  --opt5-hub 0|1 preaggregates boundary Hubs and replaces exact partition bound.
  --opt5-candidate 0|1 applies attribute-aware group lower bounds BEFORE expensive Hub refinement.
  --opt5-seed 0|1 optionally pre-expands one close remote partition for multiattribute k>=10.
  --opt5-hub-index PATH keeps predicate-independent OPT5 Hubs separately on disk.
  --opt5-build-only 1 prepares the OPT5 auxiliary Hub index and exits.
  --opt5-max-entries N bounds signature size (default 40000000).
  --opt5-check-lb 1 compares every executed aggregate bound to original value (diagnostic only).
  --opt5-profile 1 records OPT5 substage timings; use 0 for official timing.
  --hop limits ONLY destination localization, not subsequent global kNN.
  --export-vldb-prefix PREFIX exports .data/.object/.qu for a STATIC predicate profile (external baseline).
)";}
}
int main(int argc,char**argv){try{
 auto opt=parse(argc,argv);if(opt.find("--help")!=opt.end()){help();return 0;}
 auto base=need(opt,"--base"), index_file=need(opt,"--index");
 Graph g;Attributes attrs;std::cerr<<"Loading base graph and attributes...\n";load_base(base,g,attrs);
 std::cerr<<"Loading persisted ATDHL index...\n";FullIndex ix=FullIndex::load(index_file);
 KNNEngine engine(ix,g,attrs);
 auto pred=predicate(opt,ix.categories,"");auto destination_pred=predicate(opt,ix.categories,"dest-");
 auto k=(std::uint32_t)getnum(opt,"--k",10);if(!k)throw std::runtime_error("k must be >=1");
 auto count=getnum(opt,"--queries",1),seed=getnum(opt,"--seed",20261201);auto source=getnum(opt,"--source",0);
 auto method=get(opt,"--method","atdhl");auto center_mode=get(opt,"--center-mode","source");
 bool verify=getnum(opt,"--verify",1)!=0;bool usehop=getnum(opt,"--use-hop-bound",1)!=0;
 bool use_opt2=getnum(opt,"--use-opt2",1)!=0; // 0=legacy OPT1, 1=source-first OPT2
 bool use_opt3=getnum(opt,"--use-opt3",0)!=0;
 bool lazy_projection=getnum(opt,"--use-opt3-lazy",use_opt3)!=0;
 bool fast_bitmap=getnum(opt,"--use-opt3-bitmap",use_opt3)!=0;
 bool exit_quotient_bound=getnum(opt,"--use-opt3-bound",use_opt3)!=0;
 bool use_opt4=getnum(opt,"--use-opt4",0)!=0;
 bool opt4_build_only=getnum(opt,"--opt4-build-only",0)!=0;
 const bool use_opt5=getnum(opt,"--use-opt5",0)!=0;
 const bool opt5_hub=getnum(opt,"--opt5-hub",use_opt5)!=0;
 const bool opt5_candidate=getnum(opt,"--opt5-candidate",use_opt5)!=0;
 const bool opt5_seed=getnum(opt,"--opt5-seed",use_opt5)!=0;
 const bool opt5_build_only=getnum(opt,"--opt5-build-only",0)!=0;
 const bool opt5_check_lb=getnum(opt,"--opt5-check-lb",0)!=0;
 const bool opt5_profile=getnum(opt,"--opt5-profile",0)!=0;
 if((use_opt5||opt5_candidate||opt5_seed)&&!use_opt4)
  throw std::runtime_error("OPT5 requires --use-opt4 1");
 if(use_opt4||opt4_build_only||opt5_build_only){
  engine.prepare_opt4((std::uint32_t)getnum(opt,"--opt4-group-size",64),
                      (std::uint32_t)getnum(opt,"--opt4-pivots",2),
                      get(opt,"--opt4-index",""));
  if(opt4_build_only&&!opt5_build_only)return 0;
 }
 if(opt5_hub||opt5_build_only){
  engine.prepare_opt5_hubs(get(opt,"--opt5-hub-index",""),
                           getnum(opt,"--opt5-max-entries",40000000ULL));
 }
 auto nl=getnum(opt,"--landmarks",0);
 if(nl>64)throw std::runtime_error("Use 0..64 landmarks");
 if(nl)engine.prepare_landmarks(unsigned(nl),get(opt,"--landmark-index",""));
 if(opt5_build_only)return 0;
 if(method!="atdhl"&&method!="ine"&&method!="scan"&&method!="all")throw std::runtime_error("Invalid method");
 if(center_mode!="source"&&center_mode!="destination"&&center_mode!="localize")throw std::runtime_error("Invalid center-mode");
 if(count==0||count>10000000)throw std::runtime_error("Invalid query count");
 std::string export_prefix=get(opt,"--export-vldb-prefix","");
 if(!export_prefix.empty()){
  // Export one fixed eligibility profile to the PVLDB 2024 KNN-Index graph/object/query format.
  // It DOES NOT implement the external algorithm; profile materialization must be accounted
  // for in independent index construction/maintenance time.
  auto start_export=std::chrono::steady_clock::now();
  auto makefile=[&](const std::string&extension){return export_prefix+extension;};
  auto parent=std::filesystem::path(export_prefix).parent_path();
  if(!parent.empty())std::filesystem::create_directories(parent);
  std::ofstream graphout(makefile(".data")), objout(makefile(".object")), queryout(makefile(".qu")), manifest(makefile(".manifest.txt"));
  if(!graphout||!objout||!queryout||!manifest)throw std::runtime_error("Cannot create external-baseline export files");
  graphout<<g.n<<" "<<g.edges.size()<<"\n";
  for(const auto& e:g.edges)graphout<<(std::uint64_t(e.u)+1)<<" "<<(std::uint64_t(e.v)+1)<<" "<<e.distance<<"\n";
  std::vector<Id> eligible_ids;
  auto qvec=pred.minimum_quality;
  if(qvec.empty())qvec.assign(ix.categories,0.0f);
  for(Id p=0;p<ix.parts.size();++p){
   auto filtered=ix.eligible_in_partition(p,pred.mask,qvec,pred.minimum_lcc,attrs);
   eligible_ids.insert(eligible_ids.end(),filtered.begin(),filtered.end());
  }
  std::sort(eligible_ids.begin(),eligible_ids.end());
  objout<<eligible_ids.size()<<"\n";
  for(Id v:eligible_ids)objout<<(std::uint64_t(v)+1)<<"\n";
  std::mt19937_64 r(seed);std::uniform_int_distribution<Id> dist(0,g.n-1);
  queryout<<count<<"\n";
  for(std::uint64_t i=0;i<count;++i){Id s=(Id)(count==1?source:dist(r));
   // Baseline candidate set may include the center. Ask for k+1, then discard center
   // externally and retain k; this also works if center is not a candidate.
   queryout<<(std::uint64_t(s)+1)<<" "<<(std::uint64_t(k)+1)<<"\n";}
  double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start_export).count();
  manifest<<"fixed_profile_mask="<<pred.mask<<"\nLCC="<<pred.minimum_lcc.num<<"/"<<pred.minimum_lcc.den<<"\n";
  manifest<<"quality=";for(auto v:qvec)manifest<<v<<",";manifest<<"\n";
  manifest<<"graph_vertices="<<g.n<<"\ngraph_edges="<<g.edges.size()<<"\nobjects="<<eligible_ids.size()<<"\n";
  manifest<<"profile_materialization_and_export_s="<<std::setprecision(12)<<seconds<<"\n";
  manifest<<"all_ids=normalized_id_plus_one\nqueries_request_k_plus_one_to_exclude_center_afterwards\n";
  manifest<<"CAUTION: index is static for this fixed predicate; arbitrary per-query attributes/LCC need separate index/update accounting\n";
  std::cout<<"EXPORTED fixed profile for external PVLDB KNN-Index: "<<export_prefix<<" objects="<<eligible_ids.size()<<" time_s="<<seconds<<"\n";
  return 0;
 }
 std::ofstream csv;std::string output=get(opt,"--output","");
 if(!output.empty()){
  auto dir=std::filesystem::path(output).parent_path();if(!dir.empty())std::filesystem::create_directories(dir);
  csv.open(output);if(!csv)throw std::runtime_error("Cannot open output CSV");
  csv<<"query_id,method,source,center,center_localization_ms,k,mask,tau_num,tau_den,returned,latency_ms,summaries_examined,summaries_pruned,candidate_partitions,candidates,refined_partitions,expanded_partitions,hub_updates,boundary_probes,local_label_queries,network_popped,network_relaxed,verified_equal_ine,source_candidates,source_eligible,source_early_stop,source_exit_lb,source_kth_distance,quotient_seed_edges,quotient_relaxations,opt4_groups_seen,opt4_groups_pruned_summary,opt4_groups_pruned_distance,opt4_groups_opened,opt4_nodes_filtered,opt4_nodes_pruned_distance,opt4_exact_candidate_calls,opt4_pivot_distance_calls,opt5_hub_bounds,opt5_hub_terms,opt5_lb_equal_checks,opt5_candidate_bounds,opt5_candidate_groups,opt5_candidate_pruned,opt5_seed_partitions,opt5_hub_bound_ms,opt5_candidate_bound_ms,opt5_seed_ms,lm_screened,lm_pruned\n";
 }
 std::mt19937_64 rng(seed);std::uniform_int_distribution<Id> pick(0,g.n-1);std::uint64_t checks=0;
 double sum_atdhl=0,sum_ine=0,sum_scan=0;std::uint64_t n_atdhl=0,n_ine=0,n_scan=0;
 for(std::uint64_t qi=0;qi<count;++qi){
  Id s=(Id)(count==1?source:pick(rng));if(s>=g.n)throw std::runtime_error("Source out of range");
  Id center=s;double localization_ms=0;
  if(center_mode=="destination"){center=(Id)getnum(opt,"--destination",0);if(center>=g.n)throw std::runtime_error("Destination out of range");}
  if(center_mode=="localize"){
   auto loc=engine.localize_destination(s,(std::uint32_t)getnum(opt,"--hop",2),destination_pred);
   localization_ms=loc.elapsed_ms;if(!loc.found){std::cout<<"query="<<qi<<" destination=NONE (hop/localization predicate)\n";continue;}
   center=loc.center;
  }
  KNNResult baseline;bool have_ine=false;
  if(verify||method=="ine"||method=="all"){baseline=engine.search_ine(center,k,pred);have_ine=true;}
  std::vector<std::pair<std::string,KNNResult>> results;
  if(method=="atdhl"||method=="all")results.emplace_back("atdhl",engine.search_atdhl(center,k,pred,usehop,use_opt2,
    lazy_projection,fast_bitmap,exit_quotient_bound,use_opt4,
    opt5_hub,opt5_candidate,opt5_seed,opt5_check_lb,opt5_profile));
  if(method=="ine"||method=="all")results.emplace_back("ine",baseline);
  if(method=="scan"||method=="all")results.emplace_back("scan",engine.search_filtered_scan(center,k,pred));
  for(auto&item:results){auto& name=item.first;auto& r=item.second;
   bool correct=!verify||(have_ine&&KNNEngine::same_answers(r,baseline));
   if(!correct){throw std::runtime_error("Query mismatch against independent INE: query="+std::to_string(qi)+" method="+name+" got="+str(r)+" expected="+str(baseline));}
   if(verify&&name!="ine")++checks;
   std::cout<<"query="<<qi<<" method="<<name<<" source="<<s<<" center="<<center<<" result="<<str(r)<<" time_ms="<<std::setprecision(9)<<r.stats.elapsed_ms<<" verified="<<(verify?"YES":"N/A")<<"\n";
   if(name=="atdhl"){sum_atdhl+=r.stats.elapsed_ms;++n_atdhl;}
   if(name=="ine"){sum_ine+=r.stats.elapsed_ms;++n_ine;}
   if(name=="scan"){sum_scan+=r.stats.elapsed_ms;++n_scan;}
   if(csv){auto&x=r.stats;
    csv<<qi<<","<<name<<","<<s<<","<<center<<","<<localization_ms<<","<<k<<","<<pred.mask<<","<<pred.minimum_lcc.num<<","<<pred.minimum_lcc.den<<","<<r.answers.size()<<","<<x.elapsed_ms<<","<<x.summaries_examined<<","<<x.summaries_pruned<<","<<x.candidate_partitions<<","<<x.candidate_vertices<<","<<x.partitions_refined<<","<<x.partitions_expanded<<","<<x.overlay_hub_updates<<","<<x.boundary_hub_probes<<","<<x.local_label_queries<<","<<x.network_popped<<","<<x.network_relaxed<<","<<(verify?"true":"not_checked")<<","<<x.source_candidates<<","<<x.source_eligible<<","<<x.source_early_stop<<","<<x.source_exit_lb<<","<<x.source_kth_distance<<","<<x.quotient_seed_edges<<","<<x.quotient_relaxations<<","<<x.opt4_groups_seen<<","<<x.opt4_groups_pruned_summary<<","<<x.opt4_groups_pruned_distance<<","<<x.opt4_groups_opened<<","<<x.opt4_nodes_filtered<<","<<x.opt4_nodes_pruned_distance<<","<<x.opt4_exact_candidate_calls<<","<<x.opt4_pivot_distance_calls<<","<<x.opt5_hub_bounds<<","<<x.opt5_hub_terms<<","<<x.opt5_lb_equal_checks<<","<<x.opt5_candidate_bounds<<","<<x.opt5_candidate_groups<<","<<x.opt5_candidate_pruned<<","<<x.opt5_seed_partitions<<","<<x.opt5_hub_bound_ms<<","<<x.opt5_candidate_bound_ms<<","<<x.opt5_seed_ms<<","<<x.screened<<","<<x.pruned<<"\n";
   }
  }
 }
 std::cout<<"SUMMARY queries="<<count<<" validated_comparisons="<<checks;
 if(n_atdhl)std::cout<<" mean_atdhl_ms="<<sum_atdhl/n_atdhl;
 if(n_ine)std::cout<<" mean_ine_ms="<<sum_ine/n_ine;
 if(n_scan)std::cout<<" mean_scan_ms="<<sum_scan/n_scan;
 std::cout<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"ATDHL KNN ERROR: "<<e.what()<<"\n";return 1;}
}
