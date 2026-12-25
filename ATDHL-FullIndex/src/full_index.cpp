#include "full_index.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace atdhl {
namespace {
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;
using Adj=std::vector<std::unordered_map<Id,Weight>>;
void req(bool v,const std::string& msg){if(!v)throw std::runtime_error(msg);}
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
Weight plusw(Weight a,Weight b){return a>=INF || b>=INF || a>INF-b?INF:a+b;}
std::uint64_t edgekey(Id a,Id b){if(a>b)std::swap(a,b);return (std::uint64_t(a)<<32)|b;}
Fraction reduce_fraction(std::uint64_t x,std::uint64_t y){if(y==0)throw std::runtime_error("Zero LCC denominator");auto d=std::gcd(x,y);return {x/d,y/d};}
int cmp(Fraction x,Fraction y){
  // Exact comparison without 128-bit integers (also valid with MSVC):
  // compare continued-fraction quotients, reversing order at each reciprocal.
  bool inverted=false;
  for(;;){
    const auto qx=x.num/x.den, qy=y.num/y.den;
    if(qx!=qy)return inverted?(qx<qy?1:-1):(qx<qy?-1:1);
    const auto rx=x.num%x.den,ry=y.num%y.den;
    if(rx==0||ry==0){
      if(rx==0&&ry==0)return 0;
      const int r=rx==0?-1:1;return inverted?-r:r;
    }
    x={x.den,rx};y={y.den,ry};inverted=!inverted;
  }
}

void setbit(std::vector<std::uint64_t>& bs,std::size_t i){bs[i>>6]|=1ULL<<(i&63);}
void addedge(Adj& a,Id u,Id v,Weight w){req(u!=v,"Self-edge in transformed graph");auto update=[&](Id x,Id y){auto it=a[x].find(y);if(it==a[x].end()||w<it->second)a[x][y]=w;};update(u,v);update(v,u);}
std::uint64_t adj_edges(const Adj& adj){std::uint64_t m=0;for(auto &x:adj)m+=x.size();return m/2;}

struct SPOCHOracle : DistanceOracle {
 // Binary's .bin suffix is historical: the official writer emits a text PBBS/CH format.
 std::uint32_t n=0;std::vector<Id> rank,level;
 std::vector<std::uint64_t> up_ptr,dn_ptr;
 struct SEdge{Id v;Weight w;};
 std::vector<SEdge> up,dn;
 std::vector<Weight> d;std::vector<std::uint32_t> stamp;std::uint32_t generation=0;
 explicit SPOCHOracle(const std::string& path,Id expected){
  std::ifstream f(path);req(bool(f),"Cannot open SPoCH index: "+path);
  std::string magic;f>>magic;req(magic=="WeightedAdjacency","SPoCH index is not official PBBS-text CH format");
  std::size_t N,M,RM,L,C;f>>N>>M>>RM>>L>>C;
  req(f.good()&&N==expected&&N>0&&L>0&&C>=2,"Invalid SPoCH dimensions or normalized IDs");
  req(M<1000000000ULL&&RM<1000000000ULL&&L<=N+1&&C<=N+2,"Unreasonable SPoCH index dimensions");
  n=(Id)N;
  up_ptr.resize(N+1);dn_ptr.resize(N+1);rank.resize(N);up.resize(M);dn.resize(RM);level.assign(N,0);
  for(std::size_t i=0;i<N;++i)f>>up_ptr[i];up_ptr[N]=M;
  for(auto&x:rank)f>>x;
  for(auto&x:up)f>>x.v;
  for(auto&x:up)f>>x.w;
  std::vector<Id> layerOffset(L);
  for(auto&x:layerOffset)f>>x;
  for(std::size_t i=0;i<N;++i)f>>dn_ptr[i];dn_ptr[N]=RM;
  for(auto&x:dn)f>>x.v;
  for(auto&x:dn)f>>x.w;
  std::vector<Id> ccOffset(C),ccRank(N);std::vector<Id> ccflags(C-1);
  for(auto&x:ccOffset)f>>x;
  for(auto&x:ccRank)f>>x;
  for(auto&x:ccflags)f>>x;
  req(bool(f),"Truncated SPoCH CH index");
  for(std::size_t i=0;i<N;++i){req(rank[i]<N&&up_ptr[i]<=up_ptr[i+1]&&dn_ptr[i]<=dn_ptr[i+1],"Invalid SPoCH rank/offset");}
  req(ccOffset.back()<=L-1,"SPoCH cc layer offsets out of range");
  for(std::size_t i=0;i<C-1;++i){
   req(ccOffset[i]<=ccOffset[i+1]&&ccOffset[i+1]<L,"SPoCH layer ranges invalid");
   for(std::size_t j=ccOffset[i];j<ccOffset[i+1];++j){
    req(layerOffset[j]<=layerOffset[j+1]&&layerOffset[j+1]<=N,"SPoCH vertex layer range invalid");
    for(std::size_t k=layerOffset[j];k<layerOffset[j+1];++k)level[k]=(Id)(ccflags[i]+j-ccOffset[i]);
   }
  }
  for(const auto&x:up)req(x.v<N&&x.w>0,"Invalid SPoCH outgoing edge");
  for(const auto&x:dn)req(x.v<N&&x.w>0,"Invalid SPoCH incoming edge");
  d.resize(N*2);stamp.assign(N*2,0);
 }
 Weight query(Id s,Id t) override {
  req(s<n&&t<n,"SPoCH oracle query out of range");if(s==t)return 0;
  s=rank[s];t=rank[t];
  if(++generation==0){std::fill(stamp.begin(),stamp.end(),0);generation=1;}
  using Q=std::pair<Weight,Id>;std::priority_queue<Q,std::vector<Q>,std::greater<Q>> pq;
  Id sd=(s<<1),td=(t<<1)|1;d[sd]=d[td]=0;stamp[sd]=stamp[td]=generation;
  pq.push({0,sd});pq.push({0,td});Weight ans=INF;
  int active=(level[s]!=0)+(level[t]!=0);
  while(!pq.empty()){
   auto [du,ud]=pq.top();pq.pop();if(du!=d[ud])continue;
   if(active==0&&du>=ans/2 + (ans&1))break;
   if(du>=ans)break;
   Id u=ud>>1,dir=ud&1;
   if(level[u]!=0){
    --active;
    const auto& p=dir?up_ptr:dn_ptr;const auto& e=dir?up:dn;
    bool stall=false;
    for(std::uint64_t i=p[u];i<p[u+1];++i){Id vd=(e[i].v<<1)|dir;
      if(stamp[vd]==generation&&plusw(d[vd],e[i].w)<=du){stall=true;break;}}
    if(stall)continue;
   }else{if(du>=ans/2+(ans&1))continue;}
   const auto& p=dir?dn_ptr:up_ptr;const auto& e=dir?dn:up;
   for(std::uint64_t i=p[u];i<p[u+1];++i){Id vd=(e[i].v<<1)|dir;Weight w=e[i].w;
     if(stamp[vd]!=generation){stamp[vd]=generation;d[vd]=INF;if(level[e[i].v]!=0)++active;}
     Weight nd=plusw(du,w);
     if(nd<d[vd]){
      d[vd]=nd;if(nd>=ans)continue;
      if(stamp[vd^1]==generation)ans=std::min(ans,plusw(nd,d[vd^1]));
      if(level[e[i].v]==0&&nd>=ans/2+(ans&1))continue;
      pq.push({nd,vd});
     }
   }
  }
  return ans;
 }
};
struct ECHOracle : DistanceOracle {ParallelECH ch;ECHOracle(const std::string& p,Id n){ch.load(p);req(ch.size()==n,"ECH index vertex count differs from base");}Weight query(Id a,Id b)override{return ch.query(a,b);}};
struct DijkstraOracle : DistanceOracle {const Graph& g;explicit DijkstraOracle(const Graph& x):g(x){}Weight query(Id a,Id b)override{return dijkstra(g,a,b);}};

// TD weighted elimination: select min (degree,ID) or min (degree,fill,ID) on the evolving graph.
struct HeapItem {std::uint64_t degree,fill;Id v;unsigned rev;};
struct HeapCmp {
 bool use_fill=true;
 bool operator()(const HeapItem&a,const HeapItem&b)const{
  if(a.degree!=b.degree)return a.degree>b.degree;
  if(use_fill && a.fill!=b.fill)return a.fill>b.fill;
  return a.v>b.v;
 }
};
std::uint64_t fill_count(const Adj& adj,Id v){
 const auto& ns=adj[v];std::uint64_t absent=0;
 for(auto it=ns.begin();it!=ns.end();++it){auto jt=it;++jt;for(;jt!=ns.end();++jt)
    if(adj[it->first].find(jt->first)==adj[it->first].end())++absent;}
 return absent;
}
LabelIndex tree_decompose(const std::vector<Id>& ids,Adj adj,const BuildConfig& cfg,TDInstanceTiming& timing){
 auto stage_start=Clock::now();
 const bool use_fill=(cfg.td_order=="md-fill");
 const Id n=(Id)ids.size();LabelIndex ret;ret.ids=ids;ret.rank.resize(n);ret.parent.assign(n,UINT32_MAX);
 ret.ancestors.resize(n);ret.distances.resize(n);
 if(!n)return ret;
 std::vector<std::vector<std::pair<Id,Weight>>> bags(n);
 std::vector<unsigned> rev(n,0);std::priority_queue<HeapItem,std::vector<HeapItem>,HeapCmp> pq(HeapCmp{use_fill});
 for(Id v=0;v<n;++v)pq.push({adj[v].size(),use_fill?fill_count(adj,v):0,v,rev[v]});
 std::vector<bool> alive(n,true);
 std::vector<Id> rank_to_vertex(n);
 std::vector<Id> markflag(n,0);
 std::uint64_t fill_total=0;
 for(Id step=0;step<n;++step){
  HeapItem item{};bool found=false;
  while(!pq.empty()){
   item=pq.top();pq.pop();if(alive[item.v]&&item.rev==rev[item.v]){found=true;break;}}
  req(found,"TD priority queue unexpectedly empty");Id v=item.v;alive[v]=false;ret.rank[v]=step;rank_to_vertex[step]=v;
  auto& bag=bags[v];bag.reserve(adj[v].size());for(const auto&kv:adj[v])bag.push_back(kv);
  std::sort(bag.begin(),bag.end());
  ret.max_bag=std::max<std::uint64_t>(ret.max_bag,bag.size()+1);
  req(ret.max_bag<=cfg.max_label_entries,"TD bag exceeds max_label_entries safety limit");
  std::vector<Id> ns;ns.reserve(bag.size());for(auto [u,w]:bag)ns.push_back(u);
  std::vector<Id> dirty;dirty.reserve(ns.size()*2+1);
  auto mark=[&](Id x){if(!markflag[x]){markflag[x]=1;dirty.push_back(x);}};
  for(Id u:ns)mark(u);
  for(std::size_t i=0;i<bag.size();++i)for(std::size_t j=i+1;j<bag.size();++j){
    auto [a,aw]=bag[i];auto [b,bw]=bag[j];Weight cand=plusw(aw,bw);
    const auto it=adj[a].find(b);
    if(it==adj[a].end()){
      req(++fill_total<=cfg.max_fill_edges,"TD fill edges exceed max_fill_edges (abort rather than approximate)");
      // Candidate new edge changes fill scores of vertices adjacent to both endpoints.
      const auto& na=adj[a]; const auto& nb=adj[b];
      if(use_fill)for(const auto& nbv:(na.size()<nb.size()?na:nb)) {
        Id x=nbv.first;
        if(x!=v&&alive[x] && (na.size()<nb.size()?nb:na).find(x)!=(na.size()<nb.size()?nb:na).end())mark(x);
      }
      addedge(adj,a,b,cand);mark(a);mark(b);
    } else if(cand<it->second) addedge(adj,a,b,cand);
  }
  for(Id u:ns)adj[u].erase(v);
  adj[v].clear();
  for(Id u:dirty){markflag[u]=0;if(alive[u]){++rev[u];pq.push({adj[u].size(),use_fill?fill_count(adj,u):0,u,rev[u]});}}
 }
 ret.fill_edges=fill_total;
 timing.elimination_s=elapsed(stage_start);
 stage_start=Clock::now();
 // Every remaining neighbor of eliminated vertex is an ancestor of its bag parent.
 for(Id v=0;v<n;++v){Id p=UINT32_MAX;for(const auto&x:bags[v])if(p==UINT32_MAX||ret.rank[x.first]<ret.rank[p])p=x.first;ret.parent[v]=p;}
 auto get=[&](Id v,Id ancestor)->Weight{
  const auto& ar=ret.ancestors[v];const auto& dr=ret.distances[v];
  auto it=std::find(ar.begin(),ar.end(),ancestor);
  req(it!=ar.end(),"TD ancestor structure inconsistent");return dr[std::size_t(it-ar.begin())];
 };
 for(Id step=n;step>0;){
  --step;Id v=rank_to_vertex[step];
  Id p=ret.parent[v];if(p!=UINT32_MAX)ret.ancestors[v]=ret.ancestors[p];
  ret.ancestors[v].push_back(v);
  auto& distance=ret.distances[v];distance.assign(ret.ancestors[v].size(),INF);distance.back()=0;
  for(std::size_t j=0;j+1<ret.ancestors[v].size();++j){Id a=ret.ancestors[v][j];Weight best=INF;
   for(auto [u,w]:bags[v]){
    Weight du= (a==u)?0:(ret.rank[u]<ret.rank[a]?get(u,a):get(a,u));
    best=std::min(best,plusw(w,du));
   }distance[j]=best;req(best<INF,"TD ancestor distance unexpectedly infinite");
  }
  ret.label_entries+=distance.size();req(ret.label_entries<=cfg.max_label_entries,"TD label entries exceed limit (abort rather than approximate)");
 }
 timing.labeling_s=elapsed(stage_start);
 return ret;
}

void save_u64(std::ofstream&f,std::uint64_t x){f.write((char*)&x,sizeof(x));}
std::uint64_t read_u64(std::ifstream&f){std::uint64_t x;req(bool(f.read((char*)&x,8)),"Truncated index file");return x;}
template<typename T>void write_vec(std::ofstream&f,const std::vector<T>&v){static_assert(std::is_trivially_copyable_v<T>);save_u64(f,v.size());if(!v.empty())f.write((char*)v.data(),v.size()*sizeof(T));}
template<typename T>std::vector<T> read_vec(std::ifstream&f,std::size_t max=200000000){static_assert(std::is_trivially_copyable_v<T>);auto n=read_u64(f);req(n<=max,"Index vector length unreasonably large");std::vector<T>v(n);if(n)req(bool(f.read((char*)v.data(),n*sizeof(T))),"Truncated vector in index");return v;}
void write_pairs(std::ofstream&f,const std::vector<std::pair<Id,Id>>&v){save_u64(f,v.size());for(auto [a,b]:v){f.write((char*)&a,4);f.write((char*)&b,4);}}
std::vector<std::pair<Id,Id>> read_pairs(std::ifstream&f){auto n=read_u64(f);req(n<=1000000000ULL,"Invalid pair array");std::vector<std::pair<Id,Id>> v(n);for(auto&x:v){req(bool(f.read((char*)&x.first,4)),"Truncated pair array");req(bool(f.read((char*)&x.second,4)),"Truncated pair array");}return v;}
void write_label(std::ofstream&f,const LabelIndex& t){write_vec(f,t.ids);write_vec(f,t.rank);write_vec(f,t.parent);save_u64(f,t.ancestors.size());for(auto&x:t.ancestors)write_vec(f,x);save_u64(f,t.distances.size());for(auto&x:t.distances)write_vec(f,x);save_u64(f,t.fill_edges);save_u64(f,t.max_bag);save_u64(f,t.label_entries);}
LabelIndex read_label(std::ifstream&f){LabelIndex t;t.ids=read_vec<Id>(f);t.rank=read_vec<Id>(f);t.parent=read_vec<Id>(f);auto n=read_u64(f);req(n==t.ids.size(),"Invalid label size");t.ancestors.resize(n);for(auto&x:t.ancestors)x=read_vec<Id>(f);req(read_u64(f)==n,"Invalid label distance size");t.distances.resize(n);for(auto&x:t.distances)x=read_vec<Weight>(f);t.fill_edges=read_u64(f);t.max_bag=read_u64(f);t.label_entries=read_u64(f);return t;}
void write_summary(std::ofstream&f,const Summary&s){save_u64(f,s.mask);write_vec(f,s.counts);write_vec(f,s.max_scores);f.write((char*)&s.max_lcc,sizeof(Fraction));}
Summary read_summary(std::ifstream&f){Summary s;s.mask=read_u64(f);s.counts=read_vec<std::uint32_t>(f);s.max_scores=read_vec<float>(f);req(bool(f.read((char*)&s.max_lcc,sizeof(Fraction))),"Truncated partition summary");return s;}
}

Weight LabelIndex::query(Id a,Id b)const{
 req(a<ids.size()&&b<ids.size(),"Hub local ID out of bounds");if(a==b)return 0;
 const auto&x=ancestors[a],&y=ancestors[b];const auto&dx=distances[a],&dy=distances[b];Weight best=INF;
 for(std::size_t i=0;i<x.size()&&i<y.size()&&x[i]==y[i];++i)best=std::min(best,plusw(dx[i],dy[i]));
 return best;
}
std::unique_ptr<DistanceOracle> make_legacy_oracle(const std::string& path,const Graph&g);
std::unique_ptr<DistanceOracle> make_oracle(const std::string& s,const std::string& path,const Graph&g){
 if(s=="legacy")return make_legacy_oracle(path,g);
 if(s=="ech")return std::make_unique<ECHOracle>(path,g.n);
 if(s=="spoch")return std::make_unique<SPOCHOracle>(path,g.n);
 if(s=="dijkstra")return std::make_unique<DijkstraOracle>(g);
 throw std::runtime_error("Unknown oracle backend (ech|spoch|legacy|dijkstra): "+s);
}
std::vector<Id> read_punch_partition(const std::string& filename,Id n){
 std::ifstream f(filename);req(bool(f),"Cannot open PUNCH node_clusters file: "+filename);
 std::string line;std::vector<Id> who(n,UINT32_MAX);Id p=UINT32_MAX;std::size_t count=0;
 while(std::getline(f,line)){
  auto pos=line.find("partition ");
  if(pos!=std::string::npos){
   std::string t=line.substr(pos+10);std::istringstream ss(t);unsigned id;char sep;
   req(bool(ss>>id>>sep)&&sep==':',"Invalid partition header: "+line);p=(Id)id;continue;
  }
  if(p==UINT32_MAX||line.empty()||line[0]=='='||line[0]=='t'||line[0]=='T')continue;
  std::istringstream ss(line);std::uint64_t id;if(!(ss>>id))continue;
  // Original PUNCH R_Graph.cpp writes normalized 1-based IDs, not original DIMACS IDs.
  req(id>=1&&id<=n,"PUNCH node ID out of normalized range");req(who[id-1]==UINT32_MAX,"Duplicate PUNCH node assignment");
  who[id-1]=p;++count;
 }
 req(count==n,"PUNCH output does not cover all normalized graph nodes");
 std::vector<Id> seen;for(auto id:who)seen.push_back(id);
 std::sort(seen.begin(),seen.end());seen.erase(std::unique(seen.begin(),seen.end()),seen.end());
 for(Id j=0;j<seen.size();++j)req(seen[j]==j,"PUNCH partition IDs must be consecutive from 0");
 return who;
}
Weight FullIndex::query(Id s,Id t)const{
 req(s<n&&t<n,"ATDHL distance query out of range");
 Id ps=part_of[s],pt=part_of[t],ls=local_of[s],lt=local_of[t];
 if(ps==pt)return parts[ps].labels.query(ls,lt);
 Weight best=INF;
 const auto&bs=parts[ps].boundaries;const auto&bt=parts[pt].boundaries;
 for(Id b:bs){Weight s2b=parts[ps].labels.query(ls,local_of[b]);if(s2b>=best)continue;
  for(Id c:bt){Weight bc=overlay.query(overlay_of[b],overlay_of[c]);
   Weight ct=parts[pt].labels.query(local_of[c],lt);
   best=std::min(best,plusw(plusw(s2b,bc),ct));
  }
 }
 return best;
}

std::vector<Id> FullIndex::eligible_in_partition(Id p,std::uint64_t mask,const std::vector<float>& min_quality,Fraction min_lcc,const Attributes& attrs) const{
 req(p<parts.size()&&min_quality.size()==categories&&min_lcc.den>0,"Invalid constrained filter arguments");
 const auto& part=parts[p];
 if((part.summary.mask&mask)!=mask||cmp(part.summary.max_lcc,min_lcc)<0)return {};
 for(unsigned j=0;j<categories;++j)if(mask&(1ULL<<j)){
  if(part.summary.max_scores[j]<min_quality[j])return {};
 }
 const std::size_t blocks=(part.vertices.size()+63)/64;
 std::vector<std::uint64_t> bits(blocks,0);
 std::function<void(int)> get_lcc=[&](int pos){
  if(pos<0)return;
  const auto& nd=part.lcc_tree[(std::size_t)pos];
  if(cmp(nd.hi,min_lcc)<0)return;
  if(cmp(nd.lo,min_lcc)>=0){for(std::size_t i=0;i<blocks;++i)bits[i]|=nd.bits[i];return;}
  get_lcc(nd.left);get_lcc(nd.right);
 };
 req(!part.lcc_tree.empty(),"Partition has no LCC tree");
 get_lcc((int)part.lcc_tree.size()-1);
 for(unsigned j=0;j<categories;++j)if(mask&(1ULL<<j)){
  const auto& posting=part.attribute_postings[j];
  for(std::size_t b=0;b<blocks;++b)bits[b]&=posting[b];
 }
 std::vector<Id> result;
 for(std::size_t i=0;i<part.vertices.size();++i)if(bits[i>>6]&(1ULL<<(i&63))){
  Id v=part.vertices[i];bool ok=true;
  for(unsigned j=0;j<categories;++j)if(mask&(1ULL<<j)){
   float val=0;
   if(!attrs.score(v,j,val)||val<min_quality[j]){ok=false;break;}
  }
  if(ok)result.push_back(v);
 }
 return result;
}

void FullIndex::save(const std::string& path)const{
 std::ofstream f(path,std::ios::binary);req(bool(f),"Cannot create full index "+path);
 const char magic[12]={'A','T','D','H','L','F','U','L','L','0','2',0};f.write(magic,12);
 save_u64(f,n);save_u64(f,categories);write_vec(f,part_of);write_vec(f,local_of);write_vec(f,overlay_of);write_vec(f,boundary_ids);write_pairs(f,crossing_edges);write_pairs(f,partition_links);write_vec(f,lcc);
 save_u64(f,parts.size());for(const auto&p:parts){write_vec(f,p.vertices);write_vec(f,p.boundaries);write_label(f,p.labels);write_summary(f,p.summary);
  save_u64(f,p.attribute_postings.size());for(auto&v:p.attribute_postings)write_vec(f,v);
  save_u64(f,p.lcc_tree.size());for(auto&t:p.lcc_tree){f.write((char*)&t.lo,sizeof(Fraction));f.write((char*)&t.hi,sizeof(Fraction));f.write((char*)&t.left,sizeof(int));f.write((char*)&t.right,sizeof(int));write_vec(f,t.bits);}
  write_vec(f,p.leaf_for_vertex);save_u64(f,p.internal_edges);save_u64(f,p.virtual_edges);save_u64(f,p.connected?1:0);
 }
 write_label(f,overlay);req(bool(f),"Failed to write full index "+path);
}
FullIndex FullIndex::load(const std::string& path){
 std::ifstream f(path,std::ios::binary);req(bool(f),"Cannot open full index "+path);
 char magic[12];req(bool(f.read(magic,12)),"Truncated full index header");req(std::string(magic,11)=="ATDHLFULL02","Invalid full index version/magic");
 FullIndex ix;ix.n=(Id)read_u64(f);ix.categories=(unsigned)read_u64(f);
 ix.part_of=read_vec<Id>(f);ix.local_of=read_vec<Id>(f);ix.overlay_of=read_vec<Id>(f);ix.boundary_ids=read_vec<Id>(f);
 ix.crossing_edges=read_pairs(f);ix.partition_links=read_pairs(f);ix.lcc=read_vec<Fraction>(f);
 std::size_t pn=read_u64(f);req(pn<=ix.n,"Invalid partition count in index");ix.parts.resize(pn);
 for(auto&p:ix.parts){p.vertices=read_vec<Id>(f);p.boundaries=read_vec<Id>(f);p.labels=read_label(f);p.summary=read_summary(f);
  auto a=read_u64(f);req(a==ix.categories,"Attribute postings count differs from index categories");p.attribute_postings.resize(a);
  for(auto&v:p.attribute_postings)v=read_vec<std::uint64_t>(f);
  auto z=read_u64(f);req(z<=ix.n*2ULL,"LCC tree node count invalid");p.lcc_tree.resize(z);
  for(auto&t:p.lcc_tree){req(bool(f.read((char*)&t.lo,sizeof(Fraction))),"Bad LCC tree node");req(bool(f.read((char*)&t.hi,sizeof(Fraction))),"Bad LCC tree node");req(bool(f.read((char*)&t.left,sizeof(int))),"Bad LCC tree node");req(bool(f.read((char*)&t.right,sizeof(int))),"Bad LCC tree node");t.bits=read_vec<std::uint64_t>(f);}
  p.leaf_for_vertex=read_vec<Id>(f);p.internal_edges=read_u64(f);p.virtual_edges=read_u64(f);p.connected=read_u64(f)!=0;
 }
 ix.overlay=read_label(f);req(ix.part_of.size()==ix.n&&ix.local_of.size()==ix.n&&ix.overlay_of.size()==ix.n&&ix.lcc.size()==ix.n,"Full index directory size invalid");return ix;
}

std::pair<FullIndex,BuildMetrics> build_full_index(const Graph&g,const Attributes&a,const std::vector<Id>&assign,DistanceOracle&oracle,const BuildConfig&cfg){
 req(g.n==assign.size(),"Partition assignment size differs from graph");req(a.masks.size()==g.n,"Attributes size differs from graph");
 FullIndex ix;BuildMetrics m;ix.n=g.n;ix.categories=a.category_count;
 ix.part_of=assign;ix.overlay_of.assign(g.n,UINT32_MAX);auto pmax=*std::max_element(assign.begin(),assign.end());req(pmax<g.n,"Invalid partition ID");
 ix.parts.resize(pmax+1);ix.local_of.resize(g.n,UINT32_MAX);ix.lcc.resize(g.n);
 auto t=Clock::now();
 for(Id v=0;v<g.n;++v){Id p=assign[v];ix.local_of[v]=(Id)ix.parts[p].vertices.size();ix.parts[p].vertices.push_back(v);}
 m.input_partitions=ix.parts.size();for(auto&pi:ix.parts){req(!pi.vertices.empty(),"Empty PUNCH partition");m.max_partition=std::max(m.max_partition,(unsigned)pi.vertices.size());}
 m.partition_s=elapsed(t);
 // Cut edges: derive FROM immutable original Graph, not coordinate-only cut_edges.txt.
 t=Clock::now();std::vector<bool> boundary(g.n,false);std::set<std::pair<Id,Id>> partlinks;
 for(const auto&e:g.edges){Id p=assign[e.u],q=assign[e.v];if(p!=q){boundary[e.u]=boundary[e.v]=true;ix.crossing_edges.push_back({e.u,e.v});partlinks.insert(std::minmax(p,q));}else ++ix.parts[p].internal_edges;}
 ix.partition_links.assign(partlinks.begin(),partlinks.end());
 for(Id v=0;v<g.n;++v)if(boundary[v])ix.parts[assign[v]].boundaries.push_back(v);
 for(const auto&p:ix.parts)for(Id b:p.boundaries)ix.boundary_ids.push_back(b);
 m.boundary_vertices=ix.boundary_ids.size();m.cut_edges=ix.crossing_edges.size();
 // Explicit BFS connectivity audit per PUNCH cell, using original CSR only.
 for(Id p=0;p<ix.parts.size();++p){
  const auto&vs=ix.parts[p].vertices;std::queue<Id> q;std::vector<char> seen(vs.size(),0);
  seen[0]=1;q.push(vs[0]);std::size_t reached=0;
  while(!q.empty()){auto u=q.front();q.pop();++reached;
   for(std::size_t j=g.row_ptr[u];j<g.row_ptr[u+1];++j){Id v=g.col_idx[j];
    if(assign[v]!=p)continue;Id li=ix.local_of[v];if(!seen[li]){seen[li]=1;q.push(v);}}
  }
  ix.parts[p].connected=(reached==vs.size());if(!ix.parts[p].connected)++m.unconnected_parts;
 }
 req(m.unconnected_parts==0,"PUNCH produced disconnected cell(s); abort before TDHL");
 std::uint64_t pairs=0;for(auto&p:ix.parts){auto k=p.boundaries.size();pairs+=k*(k-1ULL)/2;}
 m.boundary_pairs=pairs;req(pairs<=cfg.max_boundary_pairs,"Boundary pair count exceeds max_boundary_pairs: adjust U or budget; no approximation used");
 m.boundary_s=elapsed(t);
 // Construct each augmented graph independently; copy input weights for nonboundary edges.
 t=Clock::now();
 std::vector<Adj> adjs(ix.parts.size()+1);
 for(std::size_t i=0;i<ix.parts.size();++i)adjs[i].resize(ix.parts[i].vertices.size());
 adjs.back().resize(ix.boundary_ids.size());
 std::vector<Id> overlay_local(g.n,UINT32_MAX);
 for(Id k=0;k<ix.boundary_ids.size();++k){overlay_local[ix.boundary_ids[k]]=k;ix.overlay_of[ix.boundary_ids[k]]=k;}
 for(const auto&e:g.edges){Id a_=e.u,b_=e.v;if(assign[a_]==assign[b_])addedge(adjs[assign[a_]],ix.local_of[a_],ix.local_of[b_],e.distance);
  else addedge(adjs.back(),overlay_local[a_],overlay_local[b_],e.distance);
 }
 for(std::size_t i=0;i<ix.parts.size();++i){auto& bs=ix.parts[i].boundaries;
  for(std::size_t x=0;x<bs.size();++x)for(std::size_t y=x+1;y<bs.size();++y){
   Id u=bs[x],v=bs[y];Weight w=oracle.query(u,v);
   req(w<INF,"Global CH oracle returned infinite boundary distance");
   addedge(adjs[i],ix.local_of[u],ix.local_of[v],w);
   addedge(adjs.back(),overlay_local[u],overlay_local[v],w);
  }
  ix.parts[i].virtual_edges=bs.size()*(bs.size()-1ULL)/2;
  m.augmented_edges+=adj_edges(adjs[i]);
 }
 m.overlay_edges=adj_edges(adjs.back());m.overlay_s=elapsed(t);
 // Independent tree decomposition + ancestor hub labels; OpenMP partitions plus overlay.
 t=Clock::now();
 m.td_input_edges.resize(adjs.size());
 for(std::size_t i=0;i<adjs.size();++i)m.td_input_edges[i]=adj_edges(adjs[i]);
 std::vector<LabelIndex> labels(adjs.size());std::vector<std::string> errors(adjs.size());
 m.td_instance_timings.resize(adjs.size());
#ifdef _OPENMP
 omp_set_num_threads((int)std::max(1u,cfg.threads));
#pragma omp parallel for schedule(dynamic,1) if(adjs.size()>1)
#endif
 for(std::int64_t i=0;i<(std::int64_t)adjs.size();++i){
  try{std::vector<Id> ids=i==(std::int64_t)ix.parts.size()?ix.boundary_ids:ix.parts[(std::size_t)i].vertices;
   labels[(std::size_t)i]=tree_decompose(ids,std::move(adjs[(std::size_t)i]),cfg,m.td_instance_timings[(std::size_t)i]);
  }catch(const std::exception&e){errors[(std::size_t)i]=e.what();}
 }
 for(const auto&err:errors)req(err.empty(),"TDHL construction failed: "+err);
 for(std::size_t i=0;i<ix.parts.size();++i){ix.parts[i].labels=std::move(labels[i]);m.fill_edges+=ix.parts[i].labels.fill_edges;m.label_entries+=ix.parts[i].labels.label_entries;}
 ix.overlay=std::move(labels.back());m.fill_edges+=ix.overlay.fill_edges;m.label_entries+=ix.overlay.label_entries;
 // The global-boundary -> overlay-local directory is persisted separately.
 m.td_s=elapsed(t);
 for(const auto& tm:m.td_instance_timings){m.td_elimination_work_s+=tm.elimination_s;m.td_labeling_work_s+=tm.labeling_s;}
 // Metadata and LCC derive exclusively from immutable base CSR.
 t=Clock::now();
 for(Id v=0;v<g.n;++v){
  auto b=g.row_ptr[v],e=g.row_ptr[v+1];std::uint64_t triangles=0;
  for(auto i=b;i<e;++i){Id u=g.col_idx[i];
   for(auto j=i+1;j<e;++j){Id z=g.col_idx[j];
    auto lo=g.col_idx.begin()+(std::ptrdiff_t)g.row_ptr[u];auto hi=g.col_idx.begin()+(std::ptrdiff_t)g.row_ptr[u+1];
    if(std::binary_search(lo,hi,z))++triangles;
   }
  }
  std::uint64_t degree=e-b;
  ix.lcc[v]=degree>=2?reduce_fraction(triangles,degree*(degree-1)/2):Fraction{0,1};
 }
 m.lcc_s=elapsed(t);
 t=Clock::now();
 for(auto&p:ix.parts){
  auto count=p.vertices.size(),blocks=(count+63)/64;
  p.summary.counts.assign(a.category_count,0);
  p.summary.max_scores.assign(a.category_count,-std::numeric_limits<float>::infinity());
  p.attribute_postings.assign(a.category_count,std::vector<std::uint64_t>(blocks,0));
  std::map<std::pair<std::uint64_t,std::uint64_t>,std::vector<Id>,std::function<bool(const std::pair<std::uint64_t,std::uint64_t>&,const std::pair<std::uint64_t,std::uint64_t>&)>> by_lcc(
    [](const auto& x,const auto&y){return cmp({x.first,x.second},{y.first,y.second})<0;});
  for(Id pos=0;pos<count;++pos){Id v=p.vertices[pos];std::uint64_t mask=a.masks[v];p.summary.mask|=mask;
   for(unsigned j=0;j<a.category_count;++j)if(mask&(1ULL<<j)){
     setbit(p.attribute_postings[j],pos);++p.summary.counts[j];
     float score=0;req(a.score(v,j,score),"Attribute mask/score mismatch");p.summary.max_scores[j]=std::max(p.summary.max_scores[j],score);
   }
   auto c=ix.lcc[v];by_lcc[{c.num,c.den}].push_back(pos);
   if(cmp(c,p.summary.max_lcc)>0)p.summary.max_lcc=c;
  }
  p.leaf_for_vertex.assign(count,UINT32_MAX);
  std::vector<Id> current;current.reserve(by_lcc.size());
  for(const auto& [pair,locations]:by_lcc){LCCNode nd;nd.lo=nd.hi={pair.first,pair.second};nd.bits.assign(blocks,0);
   Id idx=(Id)p.lcc_tree.size();for(Id pos:locations){setbit(nd.bits,pos);p.leaf_for_vertex[pos]=idx;}
   current.push_back(idx);p.lcc_tree.push_back(std::move(nd));
  }
  while(current.size()>1){std::vector<Id> next;for(std::size_t j=0;j<current.size();j+=2){
    if(j+1>=current.size()){next.push_back(current[j]);continue;}
    LCCNode nd;nd.left=(int)current[j];nd.right=(int)current[j+1];
    nd.lo=p.lcc_tree[current[j]].lo;nd.hi=p.lcc_tree[current[j+1]].hi;
    nd.bits=p.lcc_tree[current[j]].bits;
    const auto& other=p.lcc_tree[current[j+1]].bits;
    for(std::size_t k=0;k<nd.bits.size();++k)nd.bits[k]|=other[k];
    next.push_back((Id)p.lcc_tree.size());p.lcc_tree.push_back(std::move(nd));
   }current.swap(next);
  }
  req(!p.lcc_tree.empty(),"Empty LCC tree");
  for(auto&x:p.attribute_postings)m.postings_bytes+=x.size()*8;
  m.lcc_tree_nodes+=p.lcc_tree.size();
 }
 m.attributes_s=elapsed(t);
 return {std::move(ix),m};
}

void validate_full_index(const FullIndex&ix,const Graph&g,const Attributes&a,BuildMetrics&m,const BuildConfig&cfg){
 req(ix.n==g.n,"Reloaded index graph size mismatch");req(ix.categories==a.category_count,"Reloaded index attribute dictionary mismatch");
 for(Id v=0;v<g.n;++v){Id p=ix.part_of[v];req(p<ix.parts.size()&&ix.local_of[v]<ix.parts[p].vertices.size()&&ix.parts[p].vertices[ix.local_of[v]]==v,"Global vertex directory invalid");}
 // Validation all boundary shortcut weights as computed global distances is essential.
 std::mt19937_64 rng(cfg.seed+1234);
 // Never compare a CH oracle against itself: independent original CSR Dijkstra.
 auto compare_pair=[&](Id s,Id t,const char*group){Weight got=ix.query(s,t),correct=dijkstra(g,s,t);
  req(got==correct,std::string("ATDHL ")+group+" distance mismatch for pair "+std::to_string(s)+","+std::to_string(t)+" got="+std::to_string(got)+" dijkstra="+std::to_string(correct));};
 // Exhaustive directed node-pair checks for tiny graphs (covers all 14*14 sample pairs).
 if(g.n<=128){for(Id s=0;s<g.n;++s)for(Id t=0;t<g.n;++t){compare_pair(s,t,"all-pairs");++m.verified_all_pairs;}}
 // Force both categories even on graphs with thousands of small partitions.
 std::uniform_int_distribution<std::size_t> pickpart(0,ix.parts.size()-1);
 for(unsigned i=0;i<cfg.verify_pairs;++i){
  auto p=pickpart(rng);const auto&v=ix.parts[p].vertices;
  std::uniform_int_distribution<std::size_t> pick(0,v.size()-1);
  Id s=v[pick(rng)],t=v[pick(rng)];compare_pair(s,t,"same-partition");++m.verified_same;
 }
 if(ix.parts.size()>1){for(unsigned i=0;i<cfg.verify_pairs;++i){
  std::size_t p=pickpart(rng),q=pickpart(rng);if(p==q)q=(q+1)%ix.parts.size();
  const auto&left=ix.parts[p].vertices;const auto&right=ix.parts[q].vertices;
  Id s=left[std::uniform_int_distribution<std::size_t>(0,left.size()-1)(rng)];
  Id t=right[std::uniform_int_distribution<std::size_t>(0,right.size()-1)(rng)];
  compare_pair(s,t,"cross-partition");++m.verified_cross;
 }}
 // Validate LCC tree, attribute postings, score thresholds against a direct scan.
 std::uniform_int_distribution<Id> pickvertex(0,g.n-1);
 for(unsigned i=0;i<cfg.verify_constraint_filters;++i){
  Id part=(Id)pickpart(rng);
  unsigned cat=(unsigned)(rng()%ix.categories);
  std::uint64_t reqmask=(i%4==0)?0:(1ULL<<cat);
  if(i%7==0&&ix.categories>=2)reqmask|=1ULL<<((cat+1)%ix.categories);
  std::vector<float> quality(ix.categories,0.0f);
  for(unsigned k=0;k<ix.categories;++k)quality[k]=i%2?0.5f:0.0f;
  Fraction tau=i%3==0?Fraction{0,1}:i%3==1?Fraction{1,3}:ix.lcc[pickvertex(rng)];
  auto got=ix.eligible_in_partition(part,reqmask,quality,tau,a);
  std::vector<Id> expected;
  for(Id v:ix.parts[part].vertices){
    bool ok=cmp(ix.lcc[v],tau)>=0;
    for(unsigned k=0;k<ix.categories&&ok;++k)if(reqmask&(1ULL<<k)){
      float score=0;ok=a.score(v,k,score)&&score>=quality[k];
    }
    if(ok)expected.push_back(v);
  }
  req(got==expected,"Attribute/LCC constrained candidate filtering mismatch");
  ++m.verified_constraints;
 }
 // Explicit boundary-pair validation uses same-partition labels and global CSR Dijkstra.
 std::vector<std::pair<Id,Id>> pairs;for(const auto&p:ix.parts)for(std::size_t i=0;i<p.boundaries.size();++i)for(std::size_t j=i+1;j<p.boundaries.size();++j)pairs.emplace_back(p.boundaries[i],p.boundaries[j]);
 std::shuffle(pairs.begin(),pairs.end(),rng);
 for(std::size_t i=0;i<std::min<std::size_t>(pairs.size(),cfg.verify_boundary_pairs);++i){auto [s,t]=pairs[i];
  Weight got=ix.query(s,t),correct=dijkstra(g,s,t);req(got==correct,"Boundary distance mismatch");++m.verified_boundary;
 }
}

void write_build_reports(const FullIndex&ix,const Graph&g,const BuildMetrics&m,const BuildConfig&cfg,const std::string&dir,const std::string&backend,const std::string&base_file,const std::string&ch_file){
 fs::create_directories(dir);
 std::ofstream csv(fs::path(dir)/"stages.csv");csv<<"stage,seconds\n";
 for(auto [key,val]:std::vector<std::pair<std::string,double>>{{"td_elimination_worker_seconds_sum",m.td_elimination_work_s},{"td_labeling_worker_seconds_sum",m.td_labeling_work_s},{"oracle_init",m.oracle_init_s},{"partition_parse",m.partition_s},{"boundary_and_connectivity",m.boundary_s},{"overlay_and_augmented",m.overlay_s},{"parallel_td_hub",m.td_s},{"original_lcc",m.lcc_s},{"attributes_postings_summary_lcc_tree",m.attributes_s},{"save",m.save_s},{"reload",m.reload_s},{"validation",m.verification_s}})csv<<key<<","<<std::setprecision(12)<<val<<"\n";
 auto size_file=[&](const std::string&p)->std::uint64_t{return (p.empty()||!fs::exists(p))?0:fs::file_size(p);};
 auto serialized_label_bytes=[](const LabelIndex& labels)->std::uint64_t{
   std::uint64_t n=labels.ids.size();
   std::uint64_t size=3*(8+n*sizeof(Id))+16+24;
   for(const auto& a:labels.ancestors)size+=8+a.size()*sizeof(Id);
   for(const auto& d:labels.distances)size+=8+d.size()*sizeof(Weight);
   return size;
 };
 std::ofstream out(fs::path(dir)/"metrics.json");req(bool(out),"Cannot write metrics.json");
 const auto ch_file_bytes=backend=="legacy"?0:size_file(ch_file);
 const char* ch_format=backend=="ech"?"ATDHECH1 binary":(backend=="spoch"?"SPoCH PBBS text":"none (legacy in-memory CH)");
 out<<std::fixed<<std::setprecision(8)<<"{\n"
 <<"  \"backend\": \""<<backend<<"\",\n"<<"  \"td_order\": \""<<cfg.td_order<<"\",\n"<<"  \"n\": "<<ix.n<<", \"m_undirected\": "<<g.edges.size()<<",\n"
 <<"  \"partitions\": "<<m.input_partitions<<", \"max_partition\": "<<m.max_partition<<", \"disconnected_partitions\": "<<m.unconnected_parts<<",\n"
 <<"  \"boundary_vertices\": "<<m.boundary_vertices<<", \"crossing_edges\": "<<m.cut_edges<<", \"boundary_pairs\": "<<m.boundary_pairs<<",\n"
 <<"  \"overlay_edges\": "<<m.overlay_edges<<", \"augmented_edges\": "<<m.augmented_edges<<", \"td_fill_edges\": "<<m.fill_edges<<",\n"
 <<"  \"overlay_treewidth\": "<<(ix.overlay.max_bag?ix.overlay.max_bag-1:0)<<", \"overlay_max_bag\": "<<ix.overlay.max_bag<<", \"overlay_fill_edges\": "<<ix.overlay.fill_edges<<", \"overlay_hub_entries\": "<<ix.overlay.label_entries<<",\n"
 <<"  \"td_elimination_worker_seconds_sum\": "<<m.td_elimination_work_s<<", \"td_labeling_worker_seconds_sum\": "<<m.td_labeling_work_s<<",\n"
 <<"  \"hub_label_entries\": "<<m.label_entries<<", \"lcc_tree_nodes\": "<<m.lcc_tree_nodes<<", \"attribute_postings_bytes\": "<<m.postings_bytes<<",\n"
 <<"  \"verification_all_pairs\": "<<m.verified_all_pairs<<", \"verification_same_partition\": "<<m.verified_same<<", \"verification_cross_partition\": "<<m.verified_cross<<", \"verification_boundary\": "<<m.verified_boundary<<", \"verification_constraints\": "<<m.verified_constraints<<",\n"
 <<"  \"bytes_td_labels_serialized\": "<<[&](){std::uint64_t bytes=serialized_label_bytes(ix.overlay);for(const auto&part:ix.parts)bytes+=serialized_label_bytes(part.labels);return bytes;}()<<",\n"
 <<"  \"bytes_base_file\": "<<size_file(base_file)<<", \"bytes_ch_file\": "<<ch_file_bytes<<", \"bytes_derived_index\": "<<m.index_bytes<<",\n"
 <<"  \"ch_file_format\": \""<<ch_format<<"\", \"bytes_total_saved_files\": "<<(size_file(base_file)+ch_file_bytes+m.index_bytes)<<",\n"
 <<"  \"threads_requested\": "<<cfg.threads<<", \"max_boundary_pairs\": "<<cfg.max_boundary_pairs<<", \"max_fill_edges\": "<<cfg.max_fill_edges<<", \"max_label_entries\": "<<cfg.max_label_entries<<",\n"
 <<"  \"times\": {\"oracle_init_s\": "<<m.oracle_init_s<<", \"partition_parse_s\": "<<m.partition_s<<", \"boundary_and_connectivity_s\": "<<m.boundary_s<<", \"overlay_and_augmented_s\": "<<m.overlay_s<<", \"parallel_td_hub_s\": "<<m.td_s<<", \"original_lcc_s\": "<<m.lcc_s<<", \"constraint_indexes_s\": "<<m.attributes_s<<", \"save_s\": "<<m.save_s<<", \"reload_s\": "<<m.reload_s<<", \"verification_s\": "<<m.verification_s<<"}\n}\n";
 std::ofstream pp(fs::path(dir)/"partitions.csv");pp<<"partition,nodes,internal_edges,boundary_nodes,boundary_pair_shortcuts,connected,max_bag,fill_edges,hub_entries,lcc_tree_nodes,td_order,treewidth,td_elimination_s,hub_label_s,td_input_edges,label_serialized_bytes\n";
 for(std::size_t i=0;i<ix.parts.size();++i){const auto&p=ix.parts[i];const auto&time=m.td_instance_timings.at(i);
  pp<<i<<","<<p.vertices.size()<<","<<p.internal_edges<<","<<p.boundaries.size()<<","<<p.virtual_edges<<","<<(p.connected?1:0)<<","<<p.labels.max_bag<<","<<p.labels.fill_edges<<","<<p.labels.label_entries<<","<<p.lcc_tree.size()<<","<<cfg.td_order<<","<<(p.labels.max_bag?p.labels.max_bag-1:0)<<","<<std::setprecision(12)<<time.elimination_s<<","<<time.labeling_s<<","<<m.td_input_edges.at(i)<<","<<serialized_label_bytes(p.labels)<<"\n";
 }
 // Per-partition and overlay width/time/size, kept separately from the stored index format.
 std::ofstream wt(fs::path(dir)/"td_widths.csv");req(bool(wt),"Cannot write td_widths.csv");
 wt<<"td_order,instance,partition_id,vertices,td_input_edges,boundary_nodes,max_bag,treewidth,fill_edges,hub_entries,label_serialized_bytes,elimination_s,labeling_s,connected\n";
 auto emit=[&](const char* type,std::int64_t pid,std::uint64_t nodes,std::uint64_t input_edges,std::uint64_t bd,const LabelIndex& labels,const TDInstanceTiming& timing,int connected){
  wt<<cfg.td_order<<","<<type<<","<<pid<<","<<nodes<<","<<input_edges<<","<<bd<<","<<labels.max_bag<<","<<(labels.max_bag?labels.max_bag-1:0)<<","<<labels.fill_edges<<","<<labels.label_entries<<","<<serialized_label_bytes(labels)<<","<<std::setprecision(12)<<timing.elimination_s<<","<<timing.labeling_s<<","<<connected<<"\n";
 };
 std::vector<std::uint64_t> widths; widths.reserve(ix.parts.size());
 std::uint64_t part_fills=0,part_labels=0,part_label_bytes=0;
 for(std::size_t i=0;i<ix.parts.size();++i){const auto&part=ix.parts[i];
  widths.push_back(part.labels.max_bag?part.labels.max_bag-1:0);
  part_fills+=part.labels.fill_edges;part_labels+=part.labels.label_entries;part_label_bytes+=serialized_label_bytes(part.labels);
  emit("partition",(std::int64_t)i,part.vertices.size(),m.td_input_edges.at(i),part.boundaries.size(),part.labels,m.td_instance_timings.at(i),part.connected?1:0);
 }
 emit("overlay",-1,ix.overlay.ids.size(),m.td_input_edges.at(ix.parts.size()),ix.boundary_ids.size(),ix.overlay,m.td_instance_timings.at(ix.parts.size()),1);
 std::sort(widths.begin(),widths.end());
 auto quantile_nearest=[&](double q)->std::uint64_t{if(widths.empty())return 0; auto i=std::max<std::size_t>(1,(std::size_t)std::ceil(q*widths.size()))-1;return widths[std::min(i,widths.size()-1)];};
 const double mean_width=widths.empty()?0:double(std::accumulate(widths.begin(),widths.end(),std::uint64_t(0)))/widths.size();
 std::ofstream sum(fs::path(dir)/"td_summary.csv");req(bool(sum),"Cannot write td_summary.csv");
 sum<<"td_order,partitions,partition_width_min,partition_width_mean,partition_width_p50,partition_width_p95,partition_width_max,overlay_width,partition_fill_edges,overlay_fill_edges,total_fill_edges,partition_hub_entries,overlay_hub_entries,total_hub_entries,partition_label_bytes,overlay_label_bytes,total_label_bytes,elimination_worker_seconds_sum,labeling_worker_seconds_sum,parallel_tdhl_wall_s\n";
 sum<<cfg.td_order<<","<<widths.size()<<","<<(widths.empty()?0:widths.front())<<","<<std::setprecision(12)<<mean_width<<","<<quantile_nearest(.5)<<","<<quantile_nearest(.95)<<","<<(widths.empty()?0:widths.back())<<","<<(ix.overlay.max_bag?ix.overlay.max_bag-1:0)<<","<<part_fills<<","<<ix.overlay.fill_edges<<","<<m.fill_edges<<","<<part_labels<<","<<ix.overlay.label_entries<<","<<m.label_entries<<","<<part_label_bytes<<","<<serialized_label_bytes(ix.overlay)<<","<<part_label_bytes+serialized_label_bytes(ix.overlay)<<","<<m.td_elimination_work_s<<","<<m.td_labeling_work_s<<","<<m.td_s<<"\n";
 // Width CDF for each partition only; overlay is a separate workload, not part of the distribution.
 std::ofstream cdf(fs::path(dir)/"td_width_cdf.csv"); cdf<<"td_order,rank,treewidth,cdf\n";
 for(std::size_t i=0;i<widths.size();++i)cdf<<cfg.td_order<<","<<i+1<<","<<widths[i]<<","<<std::setprecision(12)<<double(i+1)/widths.size()<<"\n";

 std::ofstream vv(fs::path(dir)/"partition_of_vertex.csv");vv<<"normalized_0_based_id,original_dimacs_id,partition,local_id,is_boundary,lcc_numerator,lcc_denominator\n";
 std::vector<bool> bd(g.n,false);for(Id v:ix.boundary_ids)bd[v]=true;
 for(Id v=0;v<g.n;++v)vv<<v<<","<<g.original_ids[v]<<","<<ix.part_of[v]<<","<<ix.local_of[v]<<","<<(bd[v]?1:0)<<","<<ix.lcc[v].num<<","<<ix.lcc[v].den<<"\n";
 std::ofstream bb(fs::path(dir)/"boundary_edges.csv");bb<<"u_normalized,v_normalized,partition_u,partition_v,original_distance\n";
 std::unordered_map<std::uint64_t,Weight> edge_lookup;for(const auto&e:g.edges)if(ix.part_of[e.u]!=ix.part_of[e.v])edge_lookup[edgekey(e.u,e.v)]=e.distance;
 for(auto [u,v]:ix.crossing_edges)bb<<u<<","<<v<<","<<ix.part_of[u]<<","<<ix.part_of[v]<<","<<edge_lookup[edgekey(u,v)]<<"\n";
 std::ofstream pg(fs::path(dir)/"partition_adjacency.csv");pg<<"partition_u,partition_v\n";for(auto [u,v]:ix.partition_links)pg<<u<<","<<v<<"\n";
 std::ofstream ts(fs::path(dir)/"summary.csv");ts<<"partition,union_mask,max_lcc_numerator,max_lcc_denominator\n";for(std::size_t i=0;i<ix.parts.size();++i){const auto&p=ix.parts[i];ts<<i<<","<<p.summary.mask<<","<<p.summary.max_lcc.num<<","<<p.summary.max_lcc.den<<"\n";}
 std::ofstream cm(fs::path(dir)/"build_summary.csv");cm<<"backend,td_order,n,partitions,boundary_vertices,cut_edges,overlay_edges,augmented_edges,fill_edges,hub_entries,overlay_width,index_bytes,verified_same,verified_cross,verified_boundary\n";
 cm<<backend<<","<<cfg.td_order<<","<<g.n<<","<<ix.parts.size()<<","<<m.boundary_vertices<<","<<m.cut_edges<<","<<m.overlay_edges<<","<<m.augmented_edges<<","<<m.fill_edges<<","<<m.label_entries<<","<<(ix.overlay.max_bag?ix.overlay.max_bag-1:0)<<","<<m.index_bytes<<","<<m.verified_same<<","<<m.verified_cross<<","<<m.verified_boundary<<"\n";
}
}
