#include "landmarks.hpp"
#include "knn_query.hpp"
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <cstring>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <unordered_map>
#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif
#include <numeric>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <utility>
namespace atdhl {
namespace {
using Clock=std::chrono::steady_clock;
using Key=std::pair<Weight,Id>;
using MaxTop=std::priority_queue<Key>;
Weight safeadd(Weight x,Weight y){return (x>=INF||y>=INF||x>INF-y)?INF:x+y;}
Weight safemul(Weight x,std::uint32_t n){return (x>=INF||(n && x>INF/n))?INF:x*n;}
double ms(Clock::time_point t){return std::chrono::duration<double,std::milli>(Clock::now()-t).count();}
int cmpfrac(Fraction x,Fraction y){
 if(!x.den||!y.den)throw std::runtime_error("Invalid LCC fraction denominator");
 bool inv=false;
 for(;;){auto qx=x.num/x.den,qy=y.num/y.den;if(qx!=qy)return inv?(qx<qy?1:-1):(qx<qy?-1:1);
  auto rx=x.num%x.den,ry=y.num%y.den;
  if(!rx||!ry){if(!rx&&!ry)return 0;int r=!rx?-1:1;return inv?-r:r;}
  x={x.den,rx};y={y.den,ry};inv=!inv;
 }
}
unsigned lowbit_index(std::uint64_t word){
#if defined(_MSC_VER) && defined(_M_X64)
 unsigned long i=0;_BitScanForward64(&i,word);return (unsigned)i;
#elif defined(__GNUC__) || defined(__clang__)
 return (unsigned)__builtin_ctzll(word);
#else
 unsigned i=0;while((word&1ULL)==0){word>>=1;++i;}return i;
#endif
}
void addtop(MaxTop& top,std::uint32_t k,Id v,Weight d){if(d>=INF)return;top.emplace(d,v);if(top.size()>k)top.pop();}
std::vector<KNNAnswer> ordered(MaxTop top){std::vector<KNNAnswer> ret;while(!top.empty()){auto [d,v]=top.top();ret.push_back({v,d});top.pop();}std::reverse(ret.begin(),ret.end());return ret;}
std::vector<int> hops(const FullIndex& ix,Id r,int limit=-1){
 std::vector<std::vector<Id>> links(ix.parts.size());for(auto [u,v]:ix.partition_links){
  if(u>=links.size()||v>=links.size())throw std::runtime_error("Invalid partition-adjacency edge");
  links[u].push_back(v);links[v].push_back(u);
 }
 std::vector<int> dist(ix.parts.size(),-1);dist[r]=0;std::queue<Id> q;q.push(r);
 while(!q.empty()){Id v=q.front();q.pop();if(limit>=0&&dist[v]>=limit)continue;
  for(Id u:links[v])if(dist[u]<0){dist[u]=dist[v]+1;q.push(u);}}
 return dist;
}
// Exact min-plus projection onto shared overlay ancestors:
// A[h] = min_{u in B_r} [d(c,u)+d_overlay(u,h)] for h in L(u).
// beta(b) = min_{h in L(b)} [A[h]+d_overlay(b,h)].
// The two-level minimum is equivalent to min_{u in B_r} d(c,u)+d_overlay(u,b).
struct CenterCache {
 const FullIndex& ix;
 Id center,source_partition;
 KNNStats& st;
 std::vector<Weight> hub_min,beta,source_alpha;
 std::vector<unsigned char> beta_ready;
 bool projected=false;
 Weight min_source_exit=INF; // ATDHL_OPT2_SOURCE_FIRST
 explicit CenterCache(const FullIndex& idx,Id c,KNNStats& stats,bool defer_projection=false):
    ix(idx),center(c),source_partition(idx.part_of[c]),st(stats),
    hub_min(idx.overlay.ids.size(),INF),beta(idx.overlay.ids.size(),INF),
    source_alpha(idx.overlay.ids.size(),INF),beta_ready(idx.overlay.ids.size(),0){
  const auto& part=idx.parts[source_partition];
  for(Id u:part.boundaries){
   Id loc=idx.overlay_of[u];
   if(loc==UINT32_MAX||loc>=source_alpha.size())throw std::runtime_error("Invalid overlay mapping for source boundary");
   Weight alpha=part.labels.query(idx.local_of[c],idx.local_of[u]);++st.local_label_queries;
   source_alpha[loc]=alpha;
   min_source_exit=std::min(min_source_exit,alpha);
  }
  // Preserves OPT2's eager projection unless explicitly switched on.
  if(!defer_projection)project();
 }
 Weight alpha(Id boundary_vertex) const {
  Id loc=ix.overlay_of[boundary_vertex];
  if(loc==UINT32_MAX||loc>=source_alpha.size()||source_alpha[loc]>=INF)
   throw std::runtime_error("Missing source boundary alpha distance");
  return source_alpha[loc];
 }
 void project(){
  if(projected)return;
  const auto& part=ix.parts[source_partition];
  for(Id u:part.boundaries){
   Id loc=ix.overlay_of[u];
   const auto& ar=ix.overlay.ancestors[loc];
   const auto& ds=ix.overlay.distances[loc];
   if(ar.size()!=ds.size())throw std::runtime_error("Overlay label size mismatch");
   for(std::size_t j=0;j<ar.size();++j){
    if(ar[j]>=hub_min.size())throw std::runtime_error("Invalid overlay ancestor");
    hub_min[ar[j]]=std::min(hub_min[ar[j]],safeadd(source_alpha[loc],ds[j]));
    ++st.overlay_hub_updates;
   }
  }
  projected=true;
 }
 Weight boundary(Id v){
  Id loc=ix.overlay_of[v];
  if(loc==UINT32_MAX||loc>=beta.size())throw std::runtime_error("Target is not boundary vertex");
  if(beta_ready[loc])return beta[loc];
  project(); // Exact hub projection is created only if remote distance access is needed.
  beta_ready[loc]=1;
  const auto& ar=ix.overlay.ancestors[loc];
  const auto& ds=ix.overlay.distances[loc];
  if(ar.size()!=ds.size())throw std::runtime_error("Overlay label size mismatch");
  Weight best=INF;
  for(std::size_t j=0;j<ar.size();++j){
   if(ar[j]>=hub_min.size())throw std::runtime_error("Invalid overlay ancestor");
   best=std::min(best,safeadd(hub_min[ar[j]],ds[j]));++st.boundary_hub_probes;
  }
  beta[loc]=best;return best;
 }
 Weight exact(Id v){
  Id pi=ix.part_of[v];const auto& part=ix.parts[pi];
  if(pi==source_partition){++st.local_label_queries;return part.labels.query(ix.local_of[center],ix.local_of[v]);}
  Weight best=INF;
  for(Id b:part.boundaries){Weight ab=boundary(b);if(ab>=best)continue;
   ++st.local_label_queries;
   best=std::min(best,safeadd(ab,part.labels.query(ix.local_of[b],ix.local_of[v])));
  }
  return best;
 }
 Weight lower_bound(Id partition){
  if(partition==source_partition)return 0;
  Weight best=INF;
  for(Id b:ix.parts[partition].boundaries)best=std::min(best,boundary(b));
  return best;
 }
};
}

// OPT4 auxiliary structure is built from an existing immutable FullIndex + CSR graph.
// It is never part of the fifth-chapter FullIndex serialization.
struct KNNEngine::Opt4Index {
 struct Group {
  std::vector<Id> members; // partition-local IDs
  std::uint64_t mask=0;
  std::vector<float> max_quality;
  Fraction max_lcc{0,1};
  std::vector<Weight> low,high; // distance interval to every partition pivot
 };
 struct Partition {
  std::vector<Id> pivots; // globally normalized vertex IDs
  std::vector<Weight> distances; // [local vertex][pivot], exact original-graph distance
  std::vector<Group> groups;
 };
 std::uint32_t group_size=64,pivot_count=2;
 std::uint64_t graph_fingerprint=0;
 std::vector<Partition> parts;
};
// Predicate-independent partition-min Overlay Hub label.
// signature[p][h] = min_{b in B_p, h in L(b)} d_overlay(b,h).
struct KNNEngine::Opt5HubIndex {
 std::vector<std::vector<std::pair<Id,Weight>>> signature;
 std::uint64_t graph_fingerprint=0, overlay_fingerprint=0, total_entries=0;
};
namespace {
// Query-independent Overlay label content fingerprint (also checks graph/partition context).
std::uint64_t opt5_overlay_fingerprint(const FullIndex& ix){
 std::uint64_t h=14695981039346656037ULL;
 auto mix=[&](std::uint64_t x){for(int j=0;j<8;++j){h^=x&255ULL;h*=1099511628211ULL;x>>=8;}};
 mix(ix.overlay.ids.size());mix(ix.parts.size());mix(ix.boundary_ids.size());
 for(Id b:ix.boundary_ids)mix(b);
 for(const auto& p:ix.parts){mix(p.boundaries.size());for(Id b:p.boundaries)mix(b);}
 for(std::size_t v=0;v<ix.overlay.ids.size();++v){
  mix(ix.overlay.ids[v]);const auto& a=ix.overlay.ancestors[v];const auto& d=ix.overlay.distances[v];
  if(a.size()!=d.size())throw std::runtime_error("OPT5: Overlay label size mismatch");
  mix(a.size());for(std::size_t j=0;j<a.size();++j){mix(a[j]);mix(d[j]);}
 }
 return h;
}
std::uint64_t opt5_hub_payload_hash(const std::vector<std::vector<std::pair<Id,Weight>>>& sig){
 std::uint64_t h=14695981039346656037ULL;
 auto mix=[&](std::uint64_t x){for(int j=0;j<8;++j){h^=x&255ULL;h*=1099511628211ULL;x>>=8;}};
 for(const auto& s:sig){mix(s.size());for(auto [hub,d]:s){mix(hub);mix(d);}}
 return h;
}
}
namespace {
template<class GroupIndex> std::uint64_t opt4_payload_hash(const GroupIndex& idx){
 std::uint64_t h=14695981039346656037ULL;
 auto mix=[&](std::uint64_t x){for(int j=0;j<8;++j){h^=x&255;h*=1099511628211ULL;x>>=8;}};
 for(const auto& p:idx.parts){
  mix(p.pivots.size());for(auto v:p.pivots)mix(v);
  mix(p.distances.size());for(auto d:p.distances)mix(d);
  mix(p.groups.size());
  for(const auto& g:p.groups){
   mix(g.members.size());for(auto loc:g.members)mix(loc);
   mix(g.low.size());for(auto x:g.low)mix(x);
   mix(g.high.size());for(auto x:g.high)mix(x);
  }
 }
 return h;
}
std::uint64_t opt4_fingerprint(const FullIndex& ix,const Graph& g){
 // Deterministic FNV-1a 64-bit, detects usual stale graph/partition cache misuse.
 std::uint64_t h=14695981039346656037ULL;
 auto mix=[&](std::uint64_t x){for(int k=0;k<8;++k){h^=(x&255);h*=1099511628211ULL;x>>=8;}};
 mix(ix.n);mix(ix.parts.size());mix(g.edges.size());mix(ix.categories);
 for(const auto& e:g.edges){mix(e.u);mix(e.v);mix(e.distance);}
 for(Id p:ix.part_of)mix(p);
 for(const auto& part:ix.parts){mix(part.vertices.size());for(Id v:part.vertices)mix(v);}
 return h;
}
template<class T>void opt4_write(std::ostream& f,const T& x){f.write(reinterpret_cast<const char*>(&x),sizeof(x));if(!f)throw std::runtime_error("OPT4 write failed");}
template<class T>T opt4_read(std::istream&f){T x{};f.read(reinterpret_cast<char*>(&x),sizeof(x));if(!f)throw std::runtime_error("Corrupt OPT4 cache");return x;}
template<class T>void opt4_vec_write(std::ostream&f,const std::vector<T>&v){
 std::uint64_t n=v.size();opt4_write(f,n);
 if(n)f.write(reinterpret_cast<const char*>(v.data()),std::streamsize(sizeof(T)*n));
 if(!f)throw std::runtime_error("OPT4 vector write failed");
}
template<class T>std::vector<T> opt4_vec_read(std::istream&f,std::size_t limit){
 auto n=opt4_read<std::uint64_t>(f);if(n>limit)throw std::runtime_error("OPT4 cache count exceeds safety limit");
 std::vector<T> v(std::size_t(n),T{});
 if(n)f.read(reinterpret_cast<char*>(v.data()),std::streamsize(sizeof(T)*n));
 if(!f)throw std::runtime_error("Truncated OPT4 cache vector");
 return v;
}
}
KNNEngine::KNNEngine(const FullIndex&ix,const Graph&g,const Attributes&a):ix_(ix),g_(g),a_(a){
 if(ix.n!=g.n||ix.n!=a.masks.size()||ix.categories!=a.category_count)throw std::runtime_error("Base and ATDHL index are incompatible: node/category mismatch");
 if(ix.parts.empty()||ix.part_of.size()!=g.n)throw std::runtime_error("Incomplete loaded index");
 min_cross_=INF;
 const auto part_count=ix_.parts.size();
 exit_arcs_.resize(part_count);quotient_.resize(part_count);
 std::vector<std::unordered_map<Id,Weight>> best_cross(part_count);
 for(const auto& e:g_.edges){
  Id pu=ix_.part_of[e.u],pv=ix_.part_of[e.v];
  if(pu==pv)continue;
  if(pu>=part_count||pv>=part_count)throw std::runtime_error("Bad partition ID");
  min_cross_=std::min(min_cross_,e.distance);
  exit_arcs_[pu].push_back({e.u,pv,e.distance});
  exit_arcs_[pv].push_back({e.v,pu,e.distance});
  auto update=[&](Id x,Id y){
   auto it=best_cross[x].find(y);
   if(it==best_cross[x].end()||e.distance<it->second)best_cross[x][y]=e.distance;
  };
  update(pu,pv);update(pv,pu);
 }
 if(min_cross_==INF)min_cross_=0;
 for(Id p=0;p<part_count;++p){
  quotient_[p].reserve(best_cross[p].size());
  for(const auto& item:best_cross[p])quotient_[p].push_back(item);
  std::sort(quotient_[p].begin(),quotient_[p].end(),
    [](const auto& a,const auto& b){return a.first<b.first;});
 }
}

void KNNEngine::prepare_opt4(std::uint32_t group_size,std::uint32_t pivots,
                             const std::string& index_path){
 if(group_size<2||group_size>4096||pivots<1||pivots>4)
  throw std::runtime_error("OPT4 group_size must be 2..4096 and pivots 1..4");
 auto start=Clock::now();
 auto idx=std::make_shared<Opt4Index>();
 idx->group_size=group_size;idx->pivot_count=pivots;
 idx->graph_fingerprint=opt4_fingerprint(ix_,g_);
 const auto total_parts=ix_.parts.size();
 auto enrich=[&](Id p,Opt4Index::Group& group){
  group.max_quality.assign(ix_.categories,-std::numeric_limits<float>::infinity());
  group.max_lcc={0,1};group.mask=0;
  for(Id loc:group.members){
   Id v=ix_.parts[p].vertices[loc];
   group.mask |= a_.masks[v];
   if(cmpfrac(ix_.lcc[v],group.max_lcc)>0)group.max_lcc=ix_.lcc[v];
   for(unsigned a=0;a<ix_.categories;++a)if(a_.masks[v]&(1ULL<<a)){
    float x=0;
    if(!a_.score(v,a,x))throw std::runtime_error("Missing attribute score in OPT4 group");
    group.max_quality[a]=std::max(group.max_quality[a],x);
   }
  }
 };
 if(!index_path.empty() && std::filesystem::exists(index_path)){
  std::ifstream f(index_path,std::ios::binary);
  if(!f)throw std::runtime_error("Cannot load OPT4 group cache: "+index_path);
  char magic[16]{};f.read(magic,16);
  if(!f||std::strncmp(magic,"ATDHL-OPT4-G02",14)!=0)
   throw std::runtime_error("Unknown OPT4 group cache format");
  const auto n=opt4_read<std::uint64_t>(f),np=opt4_read<std::uint64_t>(f),ne=opt4_read<std::uint64_t>(f);
  const auto checksum=opt4_read<std::uint64_t>(f);
  auto gr=opt4_read<std::uint32_t>(f),pv=opt4_read<std::uint32_t>(f);
  if(n!=g_.n||np!=total_parts||ne!=g_.edges.size()||checksum!=idx->graph_fingerprint||gr!=group_size||pv!=pivots)
   throw std::runtime_error("OPT4 cache does not match current graph/partition/options (fail closed): "+index_path);
  idx->parts.resize(total_parts);
  for(Id p=0;p<total_parts;++p){
   auto& dest=idx->parts[p];const auto num=ix_.parts[p].vertices.size();
   dest.pivots=opt4_vec_read<Id>(f,pivots);
   dest.distances=opt4_vec_read<Weight>(f,num*pivots);
   if(dest.pivots.size()!=pivots||dest.distances.size()!=num*pivots)
    throw std::runtime_error("OPT4 pivot distance count mismatch");
   const auto ng=opt4_read<std::uint64_t>(f);
   if(ng>num)throw std::runtime_error("OPT4 group count invalid");
   dest.groups.resize(std::size_t(ng));
   std::vector<std::uint8_t> seen(num,0);
   for(auto& group:dest.groups){
    group.members=opt4_vec_read<Id>(f,group_size);
    if(group.members.empty())throw std::runtime_error("OPT4 empty group");
    group.low=opt4_vec_read<Weight>(f,pivots);
    group.high=opt4_vec_read<Weight>(f,pivots);
    if(group.low.size()!=pivots||group.high.size()!=pivots)
     throw std::runtime_error("OPT4 group interval dimension mismatch");
    for(Id loc:group.members){if(loc>=num||seen[loc]++)throw std::runtime_error("OPT4 duplicate/invalid local ID");}
    enrich(p,group);
   }
   for(auto x:seen)if(!x)throw std::runtime_error("OPT4 cache missing local vertex");
   for(Id v:dest.pivots)if(v>=g_.n||ix_.part_of[v]!=p)throw std::runtime_error("OPT4 pivot outside partition");
  }
  const auto stored_hash=opt4_read<std::uint64_t>(f);
  if(stored_hash!=opt4_payload_hash(*idx))throw std::runtime_error("OPT4 cache payload checksum mismatch");
  if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("OPT4 cache has trailing unexpected bytes");
  opt4_=std::move(idx);
  std::cerr<<"OPT4 auxiliary index loaded: "<<index_path<<" parts="<<total_parts
           <<" load_ms="<<ms(start)<<" (excluded from query timing)\n";
  return;
 }
 // Offline: group each induced-partition subgraph by bounded BFS. Each group is
 // connected in the original induced subgraph, not an arbitrary global-ID interval.
 idx->parts.resize(total_parts);
 std::uint64_t total_groups=0,total_label_calls=0;
 for(Id p=0;p<total_parts;++p){
  const auto& part=ix_.parts[p];auto& dest=idx->parts[p];
  const auto n=part.vertices.size();
  if(n==0)throw std::runtime_error("OPT4 cannot build empty partition");
  std::vector<unsigned char> seen(n,0);
  for(Id seed=0;seed<n;++seed){
   if(seen[seed])continue;
   Opt4Index::Group group;
   std::queue<Id> q;q.push(seed);seen[seed]=1;
   while(!q.empty()){
    Id loc=q.front();q.pop();group.members.push_back(loc);
    Id v=part.vertices[loc];
    if(group.members.size()>=group_size)continue;
    for(std::uint64_t e=g_.row_ptr[v];e<g_.row_ptr[v+1];++e){
     Id u=g_.col_idx[e];if(ix_.part_of[u]!=p)continue;
     Id ul=ix_.local_of[u];if(ul>=n)throw std::runtime_error("OPT4 local mapping invalid");
     if(!seen[ul]){
      if(group.members.size()+q.size()>=group_size)break;
      seen[ul]=1;q.push(ul);
     }
    }
   }
   dest.groups.push_back(std::move(group));
  }
  total_groups+=dest.groups.size();
  // Select far-apart anchors within the same partition, using exact augmented TDHL.
  dest.pivots.push_back(part.vertices.front());
  for(unsigned j=1;j<pivots;++j){
   Id best=part.vertices.front();Weight bestd=0;
   for(Id v:part.vertices){
    Weight mind=INF;
    for(Id anchor:dest.pivots){
     Weight d=part.labels.query(ix_.local_of[anchor],ix_.local_of[v]);++total_label_calls;
     mind=std::min(mind,d);
    }
    if(mind>bestd){bestd=mind;best=v;}
   }
   dest.pivots.push_back(best);
  }
  dest.distances.resize(n*std::size_t(pivots));
  for(Id loc=0;loc<n;++loc)for(unsigned j=0;j<pivots;++j){
   dest.distances[std::size_t(loc)*pivots+j]=
    part.labels.query(ix_.local_of[dest.pivots[j]],loc);
   ++total_label_calls;
  }
  for(auto& group:dest.groups){
   group.low.assign(pivots,INF);group.high.assign(pivots,0);
   for(Id loc:group.members)for(unsigned j=0;j<pivots;++j){
    Weight d=dest.distances[std::size_t(loc)*pivots+j];
    group.low[j]=std::min(group.low[j],d);
    group.high[j]=std::max(group.high[j],d);
   }
   enrich(p,group);
  }
 }
 if(!index_path.empty()){
  const auto target=std::filesystem::path(index_path);
  if(!target.parent_path().empty())std::filesystem::create_directories(target.parent_path());
  const auto tmp=index_path+".tmp";
  {std::ofstream f(tmp,std::ios::binary|std::ios::trunc);
   if(!f)throw std::runtime_error("Cannot create OPT4 group cache: "+tmp);
   char magic[16]{};std::memcpy(magic,"ATDHL-OPT4-G02",14);f.write(magic,16);
   opt4_write(f,std::uint64_t(g_.n));opt4_write(f,std::uint64_t(total_parts));
   opt4_write(f,std::uint64_t(g_.edges.size()));opt4_write(f,idx->graph_fingerprint);
   opt4_write(f,group_size);opt4_write(f,pivots);
   for(const auto& part:idx->parts){
    opt4_vec_write(f,part.pivots);opt4_vec_write(f,part.distances);
    opt4_write(f,std::uint64_t(part.groups.size()));
    for(const auto& group:part.groups){
     opt4_vec_write(f,group.members);opt4_vec_write(f,group.low);opt4_vec_write(f,group.high);
    }
   }
   opt4_write(f,opt4_payload_hash(*idx));
  }
  std::filesystem::rename(tmp,index_path);
 }
 opt4_=std::move(idx);
 std::cerr<<"OPT4 auxiliary index built: parts="<<total_parts<<" groups="<<total_groups
          <<" landmark_label_calls="<<total_label_calls<<" build_ms="<<ms(start)
          <<" cache="<<(index_path.empty()?"memory-only":index_path)
          <<" (excluded from query timing)\n";
}
void KNNEngine::prepare_opt5_hubs(const std::string& index_path,std::uint64_t max_entries){
 const auto start=Clock::now();
 if(max_entries==0||max_entries>200000000ULL)throw std::runtime_error("OPT5 max hub entries must be 1..200000000");
 const std::uint64_t graph_hash=opt4_fingerprint(ix_,g_);
 const std::uint64_t overlay_hash=opt5_overlay_fingerprint(ix_);
 auto idx=std::make_shared<Opt5HubIndex>();
 idx->graph_fingerprint=graph_hash;idx->overlay_fingerprint=overlay_hash;
 const auto n=ix_.parts.size(),b=ix_.overlay.ids.size();
 if(!index_path.empty() && std::filesystem::exists(index_path)){
  std::ifstream f(index_path,std::ios::binary);
  if(!f)throw std::runtime_error("Cannot open OPT5 Hub cache: "+index_path);
  char magic[16]{};f.read(magic,16);
  if(!f || std::strncmp(magic,"ATDHL-OPT5-H01",14)!=0)
   throw std::runtime_error("Unknown OPT5 Hub cache format");
  auto nn=opt4_read<std::uint64_t>(f),np=opt4_read<std::uint64_t>(f),nb=opt4_read<std::uint64_t>(f);
  auto fg=opt4_read<std::uint64_t>(f),fo=opt4_read<std::uint64_t>(f);
  const auto entries=opt4_read<std::uint64_t>(f);
  if(nn!=g_.n||np!=n||nb!=b||fg!=graph_hash||fo!=overlay_hash||entries>max_entries)
   throw std::runtime_error("OPT5 Hub cache mismatches graph/Overlay or exceeds entry limit (fail closed)");
  idx->signature.resize(n);
  std::uint64_t total=0;
  for(Id p=0;p<n;++p){
   auto count=opt4_read<std::uint64_t>(f);
   if(count>b || count>entries-total || count>max_entries-total)
    throw std::runtime_error("OPT5 Hub cache invalid per-partition entry count");
   auto& v=idx->signature[p];v.reserve(std::size_t(count));
   Id prev=0;
   for(std::uint64_t t=0;t<count;++t){
    Id hub=opt4_read<Id>(f);Weight d=opt4_read<Weight>(f);
    if(hub>=b || (t && hub<=prev) || d>=INF)
     throw std::runtime_error("OPT5 Hub cache invalid/unsorted hub entry");
    v.emplace_back(hub,d);prev=hub;
   }
   total+=count;
  }
  if(total!=entries || opt4_read<std::uint64_t>(f)!=opt5_hub_payload_hash(idx->signature)
     || f.peek()!=std::char_traits<char>::eof())
   throw std::runtime_error("OPT5 Hub cache corrupt payload or trailing data");
  idx->total_entries=entries;opt5_hubs_=std::move(idx);
  std::cerr<<"OPT5 Hub signatures loaded: parts="<<n<<" entries="<<entries
           <<" load_ms="<<ms(start)<<" cache="<<index_path<<" (excluded from queries)\n";
  return;
 }
 idx->signature.resize(n);
 std::uint64_t total=0,raw=0;
 for(Id p=0;p<n;++p){
  std::unordered_map<Id,Weight> best;
  for(Id boundary:ix_.parts[p].boundaries){
   Id loc=ix_.overlay_of[boundary];
   if(loc==UINT32_MAX||loc>=b)throw std::runtime_error("OPT5 missing overlay boundary mapping");
   const auto& ar=ix_.overlay.ancestors[loc];
   const auto& ds=ix_.overlay.distances[loc];
   for(std::size_t t=0;t<ar.size();++t){
    Id h=ar[t];Weight d=ds[t];++raw;
    if(h>=b||d>=INF)throw std::runtime_error("OPT5 invalid Overlay Hub label");
    auto it=best.find(h);
    if(it==best.end()||d<it->second)best[h]=d;
   }
  }
  auto& v=idx->signature[p];v.reserve(best.size());
  for(auto [hub,d]:best)v.emplace_back(hub,d);
  std::sort(v.begin(),v.end(),[](const auto&a,const auto&b){return a.first<b.first;});
  if(best.size()>max_entries-total)throw std::runtime_error("OPT5 Hub signature exceeds max_entries; no index file written");
  total+=best.size();
 }
 idx->total_entries=total;
 if(!index_path.empty()){
  auto path=std::filesystem::path(index_path);
  if(!path.parent_path().empty())std::filesystem::create_directories(path.parent_path());
  auto tmp=index_path+".tmp";
  try{
   std::ofstream f(tmp,std::ios::binary|std::ios::trunc);
   if(!f)throw std::runtime_error("Cannot create OPT5 Hub cache: "+tmp);
   char magic[16]{};std::memcpy(magic,"ATDHL-OPT5-H01",14);f.write(magic,16);
   opt4_write(f,std::uint64_t(g_.n));opt4_write(f,std::uint64_t(n));opt4_write(f,std::uint64_t(b));
   opt4_write(f,graph_hash);opt4_write(f,overlay_hash);opt4_write(f,total);
   for(const auto& v:idx->signature){
    opt4_write(f,std::uint64_t(v.size()));
    for(auto [hub,d]:v){opt4_write(f,hub);opt4_write(f,d);}
   }
   opt4_write(f,opt5_hub_payload_hash(idx->signature));
   f.close();if(!f)throw std::runtime_error("OPT5 Hub cache write failed");
   std::filesystem::rename(tmp,index_path);
  }catch(...){std::error_code ec;std::filesystem::remove(tmp,ec);throw;}
 }
 opt5_hubs_=std::move(idx);
 std::cerr<<"OPT5 Hub signatures built: parts="<<n<<" entries="<<total
          <<" raw_boundary_labels="<<raw<<" compression="
          <<(raw?double(total)/double(raw):0.0)
          <<" approx_ram_bytes="<<total*sizeof(std::pair<Id,Weight>)
          <<" build_ms="<<ms(start)<<" cache="<<(index_path.empty()?"memory-only":index_path)
          <<" (excluded from queries)\n";
}

void KNNEngine::check(Id c,std::uint32_t k,const KNNPredicate&p)const{
 if(c>=ix_.n||k==0||ix_.categories>64||p.minimum_lcc.den==0)throw std::runtime_error("Invalid center/k/categories/LCC");
 if(p.mask>>(ix_.categories))throw std::runtime_error("Query mask contains unknown attribute category");
 if(!p.minimum_quality.empty()&&p.minimum_quality.size()!=ix_.categories)throw std::runtime_error("Quality vector length must equal categories");
}
bool KNNEngine::summary_pass(Id p,const KNNPredicate&pred)const{
 const auto& s=ix_.parts[p].summary;
 if((s.mask&pred.mask)!=pred.mask||cmpfrac(s.max_lcc,pred.minimum_lcc)<0)return false;
 for(unsigned a=0;a<ix_.categories;++a)if(pred.mask&(1ULL<<a)){
  float minimum=pred.minimum_quality.empty()?0.0f:pred.minimum_quality[a];
  if(s.max_scores[a]<minimum)return false;
 }
 return true;
}
bool KNNEngine::eligible(Id v,const KNNPredicate&pred)const{
 if((a_.masks[v]&pred.mask)!=pred.mask||cmpfrac(ix_.lcc[v],pred.minimum_lcc)<0)return false;
 for(unsigned a=0;a<ix_.categories;++a)if(pred.mask&(1ULL<<a)){
  float val=0;float required=pred.minimum_quality.empty()?0.0f:pred.minimum_quality[a];
  if(!a_.score(v,a,val)||val<required)return false;
 }return true;
}
std::vector<std::uint64_t> KNNEngine::candidate_bits(Id p,const KNNPredicate&pred)const{
 const auto& part=ix_.parts[p];
 const std::size_t blocks=(part.vertices.size()+63)/64;
 std::vector<std::uint64_t> bits(blocks,0);
 if(part.lcc_tree.empty())throw std::runtime_error("Missing LCC tree");
 std::function<void(int)> traverse=[&](int pos){
  if(pos<0)return;const auto& node=part.lcc_tree[(std::size_t)pos];
  if(cmpfrac(node.hi,pred.minimum_lcc)<0)return;
  if(cmpfrac(node.lo,pred.minimum_lcc)>=0){
   for(std::size_t b=0;b<blocks;++b)bits[b]|=node.bits[b];return;
  }
  traverse(node.left);traverse(node.right);
 };
 traverse((int)part.lcc_tree.size()-1);
 for(unsigned a=0;a<ix_.categories;++a)if(pred.mask&(1ULL<<a)){
  const auto& posting=part.attribute_postings[a];
  if(posting.size()!=blocks)throw std::runtime_error("Invalid attribute bitmap size");
  for(std::size_t b=0;b<blocks;++b)bits[b]&=posting[b];
 }
 return bits;
}
std::vector<Id> KNNEngine::candidates(Id p,const KNNPredicate&pred,bool fast_bitmap)const{
 const auto& part=ix_.parts[p];
 const auto bits=candidate_bits(p,pred);
 const std::size_t blocks=bits.size();
 std::vector<Id> ids;
 if(!fast_bitmap){
  for(std::size_t i=0;i<part.vertices.size();++i)
   if(bits[i>>6]&(1ULL<<(i&63)))ids.push_back(part.vertices[i]);
 }else{
  // Enumerate only set bits in ascending vertex order, preserving deterministic ties.
  for(std::size_t b=0;b<blocks;++b){
   std::uint64_t word=bits[b];
   while(word){
    const std::size_t i=b*64+lowbit_index(word);
    if(i<part.vertices.size())ids.push_back(part.vertices[i]);
    word&=(word-1);
   }
  }
 }
 return ids;
}
KNNResult KNNEngine::search_atdhl(Id center,std::uint32_t k,const KNNPredicate&pred,
 bool use_hop_bound,bool use_opt2,bool use_lazy_projection,bool use_fast_bitmap,bool use_exit_quotient_bound,bool use_opt4,
 bool use_opt5_hub,bool use_opt5_candidate,bool use_opt5_seed,bool check_opt5_hub_equality,bool profile_opt5)const{
 check(center,k,pred);auto start=Clock::now();KNNResult result;auto& st=result.stats;
 if(use_opt4 && !opt4_)throw std::runtime_error("OPT4 index not initialized: call prepare_opt4 before query");
 if((use_opt5_candidate||use_opt5_seed)&&!use_opt4)
  throw std::runtime_error("OPT5 candidate and seeding require OPT4 group index");
 if(use_opt5_hub && !opt5_hubs_)throw std::runtime_error("OPT5 Hub index not initialized");
 if(check_opt5_hub_equality && !use_opt5_hub)throw std::runtime_error("OPT5 bound equality check requires aggregated Hubs");
 Id r=ix_.part_of[center];
 CenterCache cc(ix_,center,st,use_lazy_projection);
 std::vector<int> hop=(use_hop_bound&&!use_exit_quotient_bound)?hops(ix_,r):std::vector<int>(ix_.parts.size(),0);
 // Safe source-boundary-seeded weighted partition quotient bound:
 // for every remote target, first exit from source partition via (u,v), then
 // follow some sequence of crossing edges. The quotient underestimates the latter.
 std::vector<Weight> entry_lb(ix_.parts.size(),0);
 if(use_hop_bound&&use_exit_quotient_bound){
  entry_lb.assign(ix_.parts.size(),INF);
  using QItem=std::pair<Weight,Id>;
  std::priority_queue<QItem,std::vector<QItem>,std::greater<QItem>> q;
  for(const auto& a:exit_arcs_[r]){
   const Weight d=safeadd(cc.alpha(a.boundary),a.crossing);
   ++st.quotient_seed_edges;
   if(d<entry_lb[a.next_part]){entry_lb[a.next_part]=d;q.emplace(d,a.next_part);}
  }
  while(!q.empty()){
   auto [d,p]=q.top();q.pop();if(d!=entry_lb[p])continue;
   for(const auto& e:quotient_[p]){
    Weight nd=safeadd(d,e.second);
    if(nd<entry_lb[e.first]){
     entry_lb[e.first]=nd;q.emplace(nd,e.first);++st.quotient_relaxations;
    }
   }
  }
  entry_lb[r]=0;
 }
 Weight min_cross=use_hop_bound?min_cross_:0;
 // (key, stage, partition): 0 coarse, 1 candidate-bound, 2 exact-refined.
 // Stage-one reinsertion is essential: stronger bounds MUST rejoin global queue.
 using Entry=std::tuple<Weight,int,Id>;
 std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> pq;
 MaxTop top;
 // Cache source-to-pivot distances across candidate-bound refinement and group expansion.
 std::vector<std::vector<Weight>> opt5_pivot_dist;
 std::vector<unsigned char> opt5_pivot_ready;
 if(use_opt5_candidate){
  opt5_pivot_dist.resize(ix_.parts.size());opt5_pivot_ready.assign(ix_.parts.size(),0);
 }
 auto pivots_for=[&](Id p)->const std::vector<Weight>&{
  if(!use_opt5_candidate)throw std::runtime_error("OPT5 pivot cache disabled");
  if(!opt5_pivot_ready[p]){
   const auto& anchors=opt4_->parts[p].pivots;
   auto& v=opt5_pivot_dist[p];v.reserve(anchors.size());
   for(Id a:anchors){v.push_back(cc.exact(a));++st.opt4_pivot_distance_calls;}
   opt5_pivot_ready[p]=1;
  }
  return opt5_pivot_dist[p];
 };
 // Exact boundary-min identity using pre-aggregated per-partition min-plus Hub signatures.
 auto aggregated_lb=[&](Id p)->Weight{
  const auto t=profile_opt5?Clock::now():Clock::time_point{};cc.project();Weight best=INF;
  for(auto [hub,d]:opt5_hubs_->signature[p]){
   if(hub>=cc.hub_min.size())throw std::runtime_error("OPT5 out-of-bounds aggregated Hub ID");
   best=std::min(best,safeadd(cc.hub_min[hub],d));++st.opt5_hub_terms;
  }
  ++st.opt5_hub_bounds;if(profile_opt5)st.opt5_hub_bound_ms+=ms(t);
  if(check_opt5_hub_equality){
   Weight old=cc.lower_bound(p);++st.opt5_lb_equal_checks;
   if(old!=best)throw std::runtime_error("OPT5 aggregated Hub bound != original boundary bound: partition="+std::to_string(p)+" old="+std::to_string(old)+" new="+std::to_string(best));
  }
  return best;
 };
 auto candidate_lb=[&](Id p,const KNNPredicate& q)->Weight{
  const auto t=profile_opt5?Clock::now():Clock::time_point{};const auto& data=opt4_->parts[p];
  const auto& d=pivots_for(p);
  Weight best=INF;
  for(const auto& gr:data.groups){
   ++st.opt5_candidate_groups;
   if((gr.mask&q.mask)!=q.mask || cmpfrac(gr.max_lcc,q.minimum_lcc)<0)continue;
   bool pass=true;
   for(unsigned a=0;a<ix_.categories;++a)if(q.mask&(1ULL<<a)){
    float minimum=q.minimum_quality.empty()?0.0f:q.minimum_quality[a];
    if(gr.max_quality[a]<minimum){pass=false;break;}
   }
   if(!pass)continue;
   Weight lb=0;
   for(std::size_t j=0;j<d.size();++j){
    if(d[j]>=INF||gr.low[j]>=INF||gr.high[j]>=INF)continue;
    const auto v=(d[j]<gr.low[j])?gr.low[j]-d[j]:(d[j]>gr.high[j]?d[j]-gr.high[j]:0);
    lb=std::max(lb,v);
   }
   best=std::min(best,lb);
  }
  ++st.opt5_candidate_bounds;if(profile_opt5)st.opt5_candidate_bound_ms+=ms(t);
  return best;
 };
 std::vector<std::vector<Id>> filtered(ix_.parts.size());
 const bool joint=variant_!=0, useL=variant_==2||variant_==4, useS=variant_>=3;
 if(joint&&(!use_opt4||!use_opt2||!lm_on_||use_opt5_seed||use_opt5_candidate))
    throw std::runtime_error("Incompatible OPT7 pilot configuration");
 // Lazy bitmaps, shared by coarse screening and group-level node enumeration.
 std::vector<std::vector<std::uint64_t>> opt4_bits;
 std::vector<unsigned char> opt4_bits_ready;
 if(use_opt4){opt4_bits.resize(ix_.parts.size());opt4_bits_ready.assign(ix_.parts.size(),0);}
 auto bits_for=[&](Id p)->const std::vector<std::uint64_t>&{
  if(!opt4_bits_ready[p]){
    auto& bits=opt4_bits[p];
    bits=candidate_bits(p,pred);opt4_bits_ready[p]=1;
    if(joint){
     bool raw=false, other=false;
     for(size_t b=0;b<bits.size();++b){
      auto word=bits[b];
      while(word){
       raw=true;
       unsigned j=lowbit_index(word);word&=word-1;
       Id v=ix_.parts[p].vertices[b*64+j];
       if(v!=center){other=true;++st.checked_vertices;}
       if(v==center||!eligible(v,pred))bits[b]&=~(1ULL<<j);
       else filtered[p].push_back(v);
      }
     }
     st.bitmap_nonempty+=raw;
     st.center_only+=raw&&!other;
     st.quality_empty+=other&&filtered[p].empty();
    }
  }
  return opt4_bits[p];
 };
 // Sparse entries are vertices in the global priority queue (stage 3).
 auto landmark_key=[&](Id v){
    Weight key=0;
    for(unsigned j=0;j<lm_->count;++j){
      Weight x=lm_->dist[size_t(center)*lm_->count+j];
      Weight y=lm_->dist[size_t(v)*lm_->count+j];
      if(x<INF&&y<INF)key=std::max(key,x>y?x-y:y-x);
    }
    return key;
 };
 auto direct=[&](Id v){
    Id p=ix_.part_of[v];
    if(opt4_bits_ready[p]!=2){
      opt4_bits_ready[p]=2;++st.sparse_parts;
      if(trace_)trace_->push_back(p);
    }
    ++st.opt4_exact_candidate_calls;
    addtop(top,k,v,cc.exact(v));
 };
 // OPT4 best-first hierarchy: group bound -> vertex landmark bound -> exact TDHL.
 // Every key is a guaranteed lower bound on d_G(center,v), so strict > pruning is safe.
 auto expand_partition=[&](Id p,Weight partition_lb){
  if(trace_)trace_->push_back(p);
  if(!use_opt4){
   for(Id v:filtered[p]){
    if(v==center||!eligible(v,pred))continue;
    ++st.quality_passed;
    if(p==r)++st.source_eligible;
    Weight d=cc.exact(v);addtop(top,k,v,d);
   }
   return;
  }
  const auto& pdata=opt4_->parts[p];
  const auto& part=ix_.parts[p];
  const auto& bits=bits_for(p);
  if(std::none_of(bits.begin(),bits.end(),[](std::uint64_t x){return x!=0;}))return;
  std::vector<Weight> c2pivot;
  if(use_opt5_candidate){c2pivot=pivots_for(p);}
  else{
   c2pivot.assign(pdata.pivots.size(),INF);
   for(std::size_t j=0;j<pdata.pivots.size();++j){
    c2pivot[j]=cc.exact(pdata.pivots[j]);++st.opt4_pivot_distance_calls;
   }
  }
  struct Node {Weight lb;std::uint32_t kind;Id id;}; // kind 0: group, 1: vertex-local-id
  auto less=[](const Node& a,const Node& b){
   return std::tie(a.lb,a.kind,a.id)>std::tie(b.lb,b.kind,b.id);
  };
  std::priority_queue<Node,std::vector<Node>,decltype(less)> pending(less);
  for(Id gi=0;gi<pdata.groups.size();++gi){
   ++st.opt4_groups_seen;
   const auto& group=pdata.groups[gi];
   if((group.mask&pred.mask)!=pred.mask || cmpfrac(group.max_lcc,pred.minimum_lcc)<0){
    ++st.opt4_groups_pruned_summary;continue;
   }
   bool ok=true;
   for(unsigned a=0;a<ix_.categories;++a)if(pred.mask&(1ULL<<a)){
    float rq=pred.minimum_quality.empty()?0.0f:pred.minimum_quality[a];
    if(group.max_quality[a]<rq){ok=false;break;}
   }
   if(!ok){++st.opt4_groups_pruned_summary;continue;}
   Weight lb=partition_lb;
   for(std::size_t j=0;j<c2pivot.size();++j){
    Weight d=c2pivot[j];if(d>=INF)continue;
    Weight minv=group.low[j],maxv=group.high[j];
    if(minv>=INF||maxv>=INF)continue;
    Weight edge=(d<minv)?minv-d:(d>maxv?d-maxv:0);
    lb=std::max(lb,edge);
   }
   // Avoid group work whenever a complete current top-k safely dominates its bound.
   if(top.size()==k && lb>top.top().first){++st.opt4_groups_pruned_distance;continue;}
   pending.push({lb,0,gi});
  }
  while(!pending.empty()){
   const auto e=pending.top();pending.pop();
   if(top.size()==k && e.lb>top.top().first){
    // Heap is sorted by valid lower bounds; the entire unprocessed tail is safely pruned.
    while(!pending.empty()){
     if(pending.top().kind==0)++st.opt4_groups_pruned_distance;
     else ++st.opt4_nodes_pruned_distance;
     pending.pop();
    }
    if(e.kind==0)++st.opt4_groups_pruned_distance;
    else ++st.opt4_nodes_pruned_distance;
    break;
   }
   if(e.kind==0){
    ++st.opt4_groups_opened;
    const auto& group=pdata.groups[e.id];
    for(Id loc:group.members){
     if(!(bits[loc>>6]&(1ULL<<(loc&63)))){++st.opt4_nodes_filtered;continue;}
     Id v=part.vertices[loc];
     ++st.candidate_vertices;
     if(p==r)++st.source_candidates;
     if(!joint&&(v==center||!eligible(v,pred))){++st.opt4_nodes_filtered;continue;}
     Weight lb=e.lb; // preserve group lower bound for this vertex
     for(std::size_t j=0;j<c2pivot.size();++j){
      Weight d=c2pivot[j],dv=pdata.distances[std::size_t(loc)*pdata.pivots.size()+j];
      if(d>=INF||dv>=INF)continue;
      Weight dd=(d>dv)?d-dv:dv-d;
      lb=std::max(lb,dd);
     }
     if(top.size()==k && lb>top.top().first){++st.opt4_nodes_pruned_distance;continue;}
     pending.push({lb,1,loc});
    }
   }else{
    Id v=part.vertices[e.id];
    ++st.quality_passed;
    if(p==r)++st.source_eligible;
    ++st.opt4_exact_candidate_calls;
    Weight d=cc.exact(v);
    addtop(top,k,v,d);
   }
  }
 };
 // ATDHL_OPT2_SOURCE_FIRST: produce a valid kNN upper bound inside the source partition.
 // For any remote vertex v, every source-to-v route first leaves the source partition
 // at some boundary b; hence min_b d(center,b) <= d(center,v).
 if(use_opt2){
  ++st.summaries_examined;
  if(summary_pass(r,pred)){
   ++st.candidate_partitions;
   if(use_opt4){
    // Candidate IDs are NOT materialized for OPT4; bitmap/group enumeration is delayed.
    if(joint)bits_for(r);
    if(joint&&filtered[r].empty()){ /* no source hits */ }
    else if(useS&&filtered[r].size()<=eta_){
     for(Id v:filtered[r])direct(v);
    }else{
     ++st.partitions_refined;++st.partitions_expanded;
     expand_partition(r,0);
    }
   }else{
    filtered[r]=candidates(r,pred,use_fast_bitmap);st.candidate_vertices+=filtered[r].size();
    st.source_candidates=filtered[r].size();
    if(!filtered[r].empty()){
     ++st.partitions_refined;++st.partitions_expanded;
     for(Id v:filtered[r]){
      if(v==center||!eligible(v,pred))continue;
      ++st.quality_passed;++st.source_eligible;
      Weight d=cc.exact(v);addtop(top,k,v,d);
     }
    }
   }
  }else{++st.summaries_pruned;}
  st.source_exit_lb=cc.min_source_exit;
  if(top.size()==k)st.source_kth_distance=top.top().first;
  // Strict > retains all possible distance ties (smallest vertex ID wins).
  if(top.size()==k && cc.min_source_exit>top.top().first){
   st.source_early_stop=1;
   result.answers=ordered(std::move(top));st.elapsed_ms=ms(start);return result;
  }
 }
 // Optional, strictly exact upper-bound seeding from one near neighbor partition.
 // This is a completed partition search (not an unsafe precomputed answer).
 // It only runs for complex/high-k predicates; it may increase work and is ablatable.
 std::vector<unsigned char> seeded(ix_.parts.size(),0);
 if(use_opt5_seed && use_opt2 && use_opt4 && k>=10 &&
    (pred.mask && (pred.mask&(pred.mask-1)))){
  const auto seedStart=profile_opt5?Clock::now():Clock::time_point{};Id picked=UINT32_MAX;Weight closest=INF;
  for(Id p=0;p<ix_.parts.size();++p){
   if(p==r || !summary_pass(p,pred))continue;
   Weight lb=0;
   if(use_hop_bound){
    if(use_exit_quotient_bound)lb=entry_lb[p];
    else if(hop[p]>=0)lb=safemul(min_cross,(std::uint32_t)hop[p]);
   }
   lb=std::max(lb,cc.min_source_exit);
   if(lb<closest || (lb==closest && p<picked)){
    if(top.size()!=k || lb<=top.top().first){picked=p;closest=lb;}
   }
  }
  if(picked!=UINT32_MAX && closest<INF){
   const auto& b=bits_for(picked);
   if(std::any_of(b.begin(),b.end(),[](std::uint64_t x){return x!=0;})){
    ++st.candidate_partitions;++st.partitions_expanded;++st.opt5_seed_partitions;
    expand_partition(picked,closest);
    seeded[picked]=1;
   }
  }
  if(profile_opt5)st.opt5_seed_ms+=ms(seedStart);
 }
 for(Id p=0;p<ix_.parts.size();++p){
  if(seeded[p])continue;
  if(use_opt2 && p==r)continue; // already processed source partition exactly
  ++st.summaries_examined;
  if(!summary_pass(p,pred)){++st.summaries_pruned;continue;}
  Weight lb=0;
  if(use_hop_bound){
   if(use_exit_quotient_bound)lb=entry_lb[p];
   else if(p!=r&&hop[p]>=0)lb=safemul(min_cross,(std::uint32_t)hop[p]);
  }
  if(use_opt2)lb=std::max(lb,cc.min_source_exit); // valid for every other partition
  if(lm_on_ && p!=r){
      ++st.screened;
      const Weight limit=top.size()==k?top.top().first:INF;
      lb=lm_->bound(center,p,lb,limit);
      if(lb>limit){++st.pruned;continue;}
  }
  pq.emplace(lb,0,p);
 }
 while(!pq.empty()){
  auto [lb,stage,p]=pq.top();pq.pop();
  if(top.size()==k && lb>top.top().first)break; // strict: preserve smallest-ID tie breaking
  if(stage==3){direct(p);continue;} // p is a vertex here
  if(stage==0){++st.candidate_partitions;
   if(use_opt4){
    const auto& bits=bits_for(p);
    if(std::none_of(bits.begin(),bits.end(),[](std::uint64_t x){return x!=0;}))continue;
   }else{
    filtered[p]=candidates(p,pred,use_fast_bitmap);
    st.candidate_vertices+=filtered[p].size();
    if(filtered[p].empty())continue;
   }
   const bool sparse=useS&&filtered[p].size()<=eta_;
   if(useL||sparse){
     Weight best=INF;
     for(Id v:filtered[p]){
       Weight key=useL?std::max(lb,landmark_key(v)):lb;
       best=std::min(best,key);
       if(sparse&&(top.size()<k||key<=top.top().first))pq.emplace(key,3,v);
     }
     if(useL){
       ++st.lb_checked;
       st.lb_raised+=best>lb;
       if(top.size()==k&&best>top.top().first){++st.lb_pruned;continue;}
     }
     if(sparse)continue;
     if(best>lb){pq.emplace(best,1,p);continue;}
   }
   if(use_opt5_candidate){
    Weight candidate= candidate_lb(p,pred);
    if(top.size()==k && candidate>top.top().first){++st.opt5_candidate_pruned;continue;}
    pq.emplace(std::max(lb,candidate),1,p);continue;
   }
   Weight exactlb=use_opt5_hub?aggregated_lb(p):cc.lower_bound(p);
   ++st.partitions_refined;pq.emplace(std::max(lb,exactlb),2,p);continue;
  }
  if(stage==1){ // Candidate-aware lower bound was already applied; now refine if necessary.
   Weight exactlb=use_opt5_hub?aggregated_lb(p):cc.lower_bound(p);
   ++st.partitions_refined;pq.emplace(std::max(lb,exactlb),2,p);continue;
  }
  ++st.partitions_expanded;
  expand_partition(p,lb);
 }
 result.answers=ordered(std::move(top));result.stats.elapsed_ms=ms(start);return result;
}
KNNResult KNNEngine::search_ine(Id center,std::uint32_t k,const KNNPredicate&pred)const{
 check(center,k,pred);auto start=Clock::now();KNNResult result;auto& st=result.stats;
 std::vector<Weight> d(g_.n,INF);std::vector<unsigned char> settled(g_.n,0);
 using Entry=std::pair<Weight,Id>;
 std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> pq;d[center]=0;pq.emplace(0,center);
 while(!pq.empty()&&result.answers.size()<k){auto [dv,v]=pq.top();pq.pop();if(settled[v]||dv!=d[v])continue;
  settled[v]=1;++st.network_popped;
  if(v!=center && eligible(v,pred)){result.answers.push_back({v,dv});++st.quality_passed;}
  for(std::uint64_t j=g_.row_ptr[v];j<g_.row_ptr[v+1];++j){Id u=g_.col_idx[j];Weight nd=safeadd(dv,g_.dist_w[j]);
   if(nd<d[u]){d[u]=nd;pq.emplace(nd,u);++st.network_relaxed;}}
 }
 result.stats.elapsed_ms=ms(start);return result;
}
KNNResult KNNEngine::search_filtered_scan(Id center,std::uint32_t k,const KNNPredicate&pred)const{
 check(center,k,pred);auto start=Clock::now();KNNResult result;auto& st=result.stats;MaxTop top;
 for(Id p=0;p<ix_.parts.size();++p){++st.summaries_examined;
  if(!summary_pass(p,pred)){++st.summaries_pruned;continue;}
  ++st.candidate_partitions;auto vs=candidates(p,pred);st.candidate_vertices+=vs.size();
  for(Id v:vs){if(v==center||!eligible(v,pred))continue;++st.quality_passed;
   Weight distance=ix_.query(center,v);++st.local_label_queries;addtop(top,k,v,distance);}
 }
 result.answers=ordered(std::move(top));result.stats.elapsed_ms=ms(start);return result;
}
LocalizationResult KNNEngine::localize_destination(Id source,std::uint32_t max_hops,const KNNPredicate&pred)const{
 check(source,1,pred);auto start=Clock::now();LocalizationResult res;
 Id r=ix_.part_of[source];auto hd=hops(ix_,r,(int)max_hops);
 struct Part{double cosine;Id id;};std::vector<Part> ranked;
 unsigned bit_count=0;for(auto m=pred.mask;m;m&=(m-1))++bit_count;
 double nq=std::sqrt((double)bit_count);
 for(Id p=0;p<ix_.parts.size();++p){if(hd[p]<0||!summary_pass(p,pred))continue;++res.scanned_partitions;
  double dot=0,norm2=0;auto& cnt=ix_.parts[p].summary.counts;
  for(unsigned j=0;j<cnt.size();++j){norm2+=double(cnt[j])*cnt[j];if(pred.mask&(1ULL<<j))dot+=cnt[j];}
  double score=pred.mask?((nq>0&&norm2>0)?dot/(nq*std::sqrt(norm2)):0):0;
  ranked.push_back({score,p});
 }
 std::sort(ranked.begin(),ranked.end(),[](const Part&a,const Part&b){if(a.cosine!=b.cosine)return a.cosine>b.cosine;return a.id<b.id;});
 KNNStats work;CenterCache cc(ix_,source,work);
 for(std::size_t i=0;i<ranked.size();){std::size_t j=i+1;
  while(j<ranked.size()&&ranked[j].cosine==ranked[i].cosine)++j;
  Key best={INF,UINT32_MAX};
  for(std::size_t t=i;t<j;++t){Id p=ranked[t].id;auto vs=candidates(p,pred);
   for(Id v:vs)if(eligible(v,pred))best=std::min(best,Key{cc.exact(v),v});}
  if(best.first<INF){res.found=true;res.center=best.second;break;}i=j;
 }
 res.elapsed_ms=ms(start);return res;
}
bool KNNEngine::same_answers(const KNNResult& a,const KNNResult& b){
 if(a.answers.size()!=b.answers.size())return false;
 for(std::size_t i=0;i<a.answers.size();++i)if(a.answers[i].vertex!=b.answers[i].vertex||a.answers[i].distance!=b.answers[i].distance)return false;
 return true;
}
}

namespace atdhl {
void KNNEngine::enable_landmarks(bool active){
    if(active&&!lm_)throw std::logic_error("Landmark index not prepared");
    lm_on_=active;
}
void KNNEngine::prepare_landmarks(unsigned L,const std::string& file){
    if(!L||L>64||L>g_.n)throw std::invalid_argument("Landmark count outside [1,min(64,n)]");
    const auto start=Clock::now();
    auto u=std::make_shared<LandmarkIndex>();
    const bool load=!file.empty()&&std::filesystem::exists(file);
    const std::uint64_t tag=0x314d4c3644544101ULL, fp=opt4_fingerprint(ix_,g_);
    const auto payload=[&](){
        std::uint64_t h=14695981039346656037ULL;
        auto mix=[&](std::uint64_t x){h=(h^x)*1099511628211ULL;};
        for(Id v:u->ids)mix(v);
        for(auto x:u->dist)mix(x);
        for(auto x:u->range){mix(x.lo);mix(x.hi);}
        return h;
    };
    if(load){
        std::ifstream f(file,std::ios::binary);
        if(opt4_read<std::uint64_t>(f)!=tag||opt4_read<std::uint64_t>(f)!=fp||opt4_read<unsigned>(f)!=L)
            throw std::runtime_error("Wrong landmark cache version, graph, partition or L: "+file);
        const auto check=opt4_read<std::uint64_t>(f);
        u->count=L;u->ids=opt4_vec_read<Id>(f,L);
        u->dist=opt4_vec_read<Weight>(f,size_t(g_.n)*L);
        u->range=opt4_vec_read<Interval>(f,ix_.parts.size()*L);
        if(u->ids.size()!=L||u->dist.size()!=size_t(g_.n)*L||u->range.size()!=ix_.parts.size()*L||
           payload()!=check||f.peek()!=EOF)throw std::runtime_error("Invalid landmark payload: "+file);
    }else{
        auto t=Clock::now();u->build(g_,ix_,L);
        std::cerr<<"LM compute_ms="<<ms(t)<<"\n";
        if(!file.empty()){
            auto parent=std::filesystem::path(file).parent_path();
            if(!parent.empty())std::filesystem::create_directories(parent);
            auto temp=file+".tmp";
            std::ofstream f(temp,std::ios::binary);
            opt4_write(f,tag);opt4_write(f,fp);opt4_write(f,L);opt4_write(f,payload());
            opt4_vec_write(f,u->ids);opt4_vec_write(f,u->dist);opt4_vec_write(f,u->range);
            f.close();if(!f)throw std::runtime_error("Error saving landmarks");
            std::filesystem::rename(temp,file);
        }
    }
    std::cerr<<"LM "<<(load?"loaded":"built")<<" L="<<L<<" prepare_ms="<<ms(start)<<" ids";
    for(auto v:u->ids)std::cerr<<" "<<v;
    std::cerr<<"\n";lm_=u;lm_on_=true;
}
}
