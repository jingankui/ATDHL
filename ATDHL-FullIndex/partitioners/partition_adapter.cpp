// Independent partition adapters for the existing ATDHL node_clusters.txt contract.
// C++17, no third-party dependency. KaHIP itself is external (official implementation).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;
using P=pair<int,int>;
static void ck(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
struct Graph{
 int n=0;vector<vector<int>> adj;vector<P> xy;vector<P> edges;
 void load(const string& nodes,const string& arcs){
  ifstream f(nodes);ck(bool(f),"Cannot open PUNCH_input.cnode: "+nodes);ck(bool(f>>n)&&n>0,"Invalid number of nodes");adj.resize(n);xy.resize(n); vector<char> seen(n,0);
  string line;getline(f,line);
  for(int i=0;i<n;i++){ck(bool(getline(f,line)),"Truncated cnode");istringstream ss(line);char c;int id,x,y;ck(bool(ss>>c>>id>>x>>y)&&c=='v'&&id>=1&&id<=n,"Malformed cnode entry");ck(!seen[id-1],"Duplicated cnode ID");seen[id-1]=1;xy[id-1]={x,y};}
  ifstream e(arcs);ck(bool(e),"Cannot open PUNCH_input.cedge: "+arcs);long long m;ck(bool(e>>m)&&m>0,"Invalid cedge header");getline(e,line);
  while(getline(e,line)){
   if(line.empty()||line[0]!='a')continue;
   istringstream ss(line);char c;int a,b;long long w;
   ck(bool(ss>>c>>a>>b>>w)&&a>=1&&a<=n&&b>=1&&b<=n,"Malformed edge line");
   if(a!=b){int u=a-1,v=b-1;if(u<v)edges.push_back({u,v});}
  }
  sort(edges.begin(),edges.end());edges.erase(unique(edges.begin(),edges.end()),edges.end());
  for(auto [u,v]:edges){adj[u].push_back(v);adj[v].push_back(u);}
  ck(!edges.empty(),"No undirected edges");
 }
};
struct Dinic{
 struct Edge{int to,rev,cap;}; vector<vector<Edge>> g;vector<int> level,it;
 explicit Dinic(int n):g(n),level(n),it(n){}
 void add(int a,int b,int c){Edge x{b,(int)g[b].size(),c},y{a,(int)g[a].size(),0};g[a].push_back(x);g[b].push_back(y);}
 bool bfs(int s,int t){fill(level.begin(),level.end(),-1);queue<int>q;q.push(s);level[s]=0;while(!q.empty()){int x=q.front();q.pop();for(auto&e:g[x])if(e.cap>0&&level[e.to]<0){level[e.to]=level[x]+1;q.push(e.to);}}return level[t]>=0;}
 int dfs(int x,int t,int f){if(x==t)return f;for(int&i=it[x];i<(int)g[x].size();i++){auto &e=g[x][i];if(e.cap>0&&level[e.to]==level[x]+1){int d=dfs(e.to,t,min(f,e.cap));if(d){e.cap-=d;g[e.to][e.rev].cap+=d;return d;}}}return 0;}
 int maxflow(int s,int t){int flow=0;while(bfs(s,t)){fill(it.begin(),it.end(),0);while(int d=dfs(s,t,numeric_limits<int>::max()))flow+=d;}return flow;}
 vector<char> reachable(int s){vector<char>v(g.size(),0);queue<int>q;q.push(s);v[s]=1;while(!q.empty()){int x=q.front();q.pop();for(auto&e:g[x])if(e.cap&& !v[e.to]){v[e.to]=1;q.push(e.to);}}return v;}
};
struct Partition{
 Graph &g;int U;vector<int> part;vector<int> local;vector<vector<int>> blocks; long long flows=0,repairs=0;
 Partition(Graph&g,int u):g(g),U(u),part(g.n,-1),local(g.n,-1){}
 void put(vector<int> vertices){if(vertices.empty())return;int p=(int)blocks.size();for(int v:vertices){ck(part[v]<0,"Duplicate vertex partition");part[v]=p;}blocks.push_back(move(vertices));}
 vector<vector<int>> components(const vector<int>& v){
  for(int i=0;i<(int)v.size();i++)local[v[i]]=i;
  vector<char>seen(v.size(),0);vector<vector<int>>out;
  for(int i=0;i<(int)v.size();i++)if(!seen[i]){
   out.emplace_back();queue<int>q;q.push(v[i]);seen[i]=1;
   while(!q.empty()){int u=q.front();q.pop();out.back().push_back(u);for(int w:g.adj[u])if(local[w]>=0&&!seen[local[w]]){seen[local[w]]=1;q.push(w);}}
  }
  for(int x:v)local[x]=-1;
  return out;
 }
 // BFS extraction partitions any oversized connected region into connected blocks <= U.
 // New cuts are counted in the emitted final metrics, never concealed.
 void split_bfs(vector<int> v){
  for(int x:v)local[x]=1;
  for(int x:v)if(local[x]==1){
   vector<int>out;queue<int>q;q.push(x);local[x]=2;
   while(!q.empty()&&(int)out.size()<U){int u=q.front();q.pop();out.push_back(u);for(int w:g.adj[u])if(local[w]==1){local[w]=2;q.push(w);} }
   // queued-but-not-extracted vertices stay available for the next region
   while(!q.empty()){int u=q.front();q.pop();local[u]=1;}
   for(int u:out)local[u]=0;
   put(move(out));repairs++;
  }
  for(int x:v)local[x]=-1;
 }
 void insert_verified(vector<int> v){auto cc=components(v);for(auto&c:cc){if((int)c.size()<=U)put(move(c));else split_bfs(move(c));}}
 void load_kahip(const string& filename){ifstream f(filename);ck(bool(f),"Cannot open KaHIP partition file");vector<int>raw(g.n);int pmax=-1;for(int i=0;i<g.n;i++){ck(bool(f>>raw[i])&&raw[i]>=0,"KaHIP output must have one 0-based block ID per vertex");pmax=max(pmax,raw[i]);}int extra;ck(!(f>>extra),"KaHIP partition file has too many entries");ck(pmax<g.n,"KaHIP partition ID invalid");vector<vector<int>>bins(pmax+1);for(int i=0;i<g.n;i++)bins[raw[i]].push_back(i);for(auto&b:bins)if(!b.empty())insert_verified(move(b));}
 // Exact unit-capacity max-flow for each of four inertial projections;
 // recursive balanced cuts. Candidate solutions checked for nontriviality.
 bool inertial_split(const vector<int>&v,vector<int>&left,vector<int>&right){
  const int k=(int)v.size(), t=max(1,(int)floor(k*0.25));
  if(2*t>=k)return false;
  for(int i=0;i<k;i++)local[v[i]]=i;
  vector<P>es;es.reserve((size_t)k*3);
  for(int i=0;i<k;i++)for(int w:g.adj[v[i]])if(local[w]>i)es.push_back({i,local[w]});
  int bestCut=numeric_limits<int>::max(),bestImbalance=numeric_limits<int>::max();vector<char>best;
  for(int dir=0;dir<4;dir++){
   vector<int>order(k);iota(order.begin(),order.end(),0);
   auto proj=[&](int j)->long long {auto [x,y]=g.xy[v[j]];switch(dir){case 0:return x;case 1:return y;case 2:return (long long)x+y;default:return (long long)x-y;}};
   sort(order.begin(),order.end(),[&](int a,int b){auto aa=proj(a),bb=proj(b);return aa!=bb?aa<bb:a<b;});
   // If all projections are identical, no geographic separator is available.
   if(proj(order.front())==proj(order.back()))continue;
   Dinic flow(k+2);int s=k,d=k+1;
   for(auto [a,b]:es){flow.add(a,b,1);flow.add(b,a,1);}
   const int inf=(int)es.size()+1;
   for(int i=0;i<t;i++){flow.add(s,order[i],inf);flow.add(order[k-1-i],d,inf);}
   int cut=flow.maxflow(s,d);flows++;
   auto reach=flow.reachable(s);int count=0;for(int i=0;i<k;i++)count+=reach[i];
   if(count==0||count==k)continue;
   int imb=abs(k-2*count);
   if(cut<bestCut||(cut==bestCut&&imb<bestImbalance)){bestCut=cut;bestImbalance=imb;best=move(reach);}
  }
  for(int x:v)local[x]=-1;
  if(best.empty())return false;
  left.clear();right.clear();left.reserve(k);right.reserve(k);
  for(int i=0;i<k;i++)(best[i]?left:right).push_back(v[i]);
  return !left.empty()&&!right.empty();
 }
 void inertial(){
  long long nonzero=0;unordered_set<unsigned long long> uniq;
  for(auto [x,y]:g.xy){if(x||y)nonzero++;if(uniq.size()<8)uniq.insert((uint64_t)(uint32_t)x<<32|(uint32_t)y);}
  ck(nonzero>0&&uniq.size()>1,"Inertial Flow requires real, varying coordinates; PUNCH placeholder zeros are invalid");
  vector<int>all(g.n);iota(all.begin(),all.end(),0);auto comps=components(all);
  vector<vector<int>>todo;for(auto&c:comps)todo.push_back(move(c));
  while(!todo.empty()){
   auto v=move(todo.back());todo.pop_back();
   if((int)v.size()<=U){put(move(v));continue;}
   vector<int>l,r;
   if(!inertial_split(v,l,r)){split_bfs(move(v));continue;}
   auto lc=components(l),rc=components(r);
   for(auto&c:lc)todo.push_back(move(c));
   for(auto&c:rc)todo.push_back(move(c));
  }
 }
 void export_metis(const string&filename){
  ofstream f(filename);ck(bool(f),"Cannot create METIS graph");
  f<<g.n<<" "<<g.edges.size()<<"\n";
  for(auto&nbr:g.adj){for(size_t i=0;i<nbr.size();i++){if(i)f<<" ";f<<nbr[i]+1;}f<<"\n";}
 }
 void save(const string&filename,const string&metrics,const string&mode){
  ck((int)part.size()==g.n,"Invalid partition vector size");
  for(int i=0;i<g.n;i++)ck(part[i]>=0,"Unassigned vertex");
  long long cut=0;for(auto [u,v]:g.edges)cut+=(part[u]!=part[v]);
  int maxSize=0,bad=0;for(auto&v:blocks){maxSize=max(maxSize,(int)v.size());if(components(v).size()!=1)bad++;}
  ck(bad==0&&maxSize<=U,"Partition connectivity/size invariant failed");
  ofstream f(filename);ck(bool(f),"Cannot write node_clusters.txt");
  f<<"there are total "<<blocks.size()<<" partitions\n"<<"they are:\n"<<"============================\n";
  for(size_t i=0;i<blocks.size();i++){f<<"partition "<<i<<":\n";for(int v:blocks[i])f<<v+1<<" "<<fixed<<setprecision(6)<<(double)g.xy[v].first<<", "<<(double)g.xy[v].second<<"\n";f<<"============================\n";}
  ofstream m(metrics);ck(bool(m),"Cannot write partition metrics");
  m<<"partitioner,vertices,original_edges,partitions,cut_edges,max_partition,disconnected_partitions,flow_calls,repair_chunks\n";
  m<<mode<<","<<g.n<<","<<g.edges.size()<<","<<blocks.size()<<","<<cut<<","<<maxSize<<",0,"<<flows<<","<<repairs<<"\n";
  cout<<"PASS partitioner="<<mode<<" partitions="<<blocks.size()<<" cut_edges="<<cut<<" max_size="<<maxSize<<" disconnected=0\n";
 }
};
int main(int argc,char**argv){
 try{
  string mode,nodes,edges,out,metric,part;int U=4096;
  for(int i=1;i<argc;i++){string a=argv[i];ck(i+1<argc,"Missing value after "+a);string v=argv[++i];
   if(a=="--mode")mode=v;else if(a=="--nodes")nodes=v;else if(a=="--edges")edges=v;else if(a=="--out")out=v;else if(a=="--metrics")metric=v;else if(a=="--partition")part=v;else if(a=="--U")U=stoi(v);else throw runtime_error("Unknown flag: "+a);
  }
  ck(U>1,"U must exceed 1");Graph g;g.load(nodes,edges);Partition p(g,U);
  if(mode=="metis-export"){p.export_metis(out);cout<<"Exported METIS n="<<g.n<<" m="<<g.edges.size()<<"\n";return 0;}
  ck(!metric.empty()&&!out.empty(),"--out and --metrics required");
  if(mode=="kahip")p.load_kahip(part);else if(mode=="inertial-flow")p.inertial();else throw runtime_error("Invalid --mode (kahip|inertial-flow|metis-export)");
  p.save(out,metric,mode);return 0;
 }catch(const exception&e){cerr<<"ERROR partition_adapter: "<<e.what()<<"\n";return 1;}
}
