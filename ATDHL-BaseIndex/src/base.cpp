#include "atdhl/base.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cctype>
#include <tuple>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <cstring>
#ifdef ATDHL_HAVE_ZLIB
#include <zlib.h>
#endif
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#include <unistd.h>
#endif

namespace atdhl {
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
static void require(bool ok, const std::string& msg){if(!ok) throw std::runtime_error(msg);}
class LineReader {
    std::ifstream file_;
#ifdef ATDHL_HAVE_ZLIB
    gzFile gz_=nullptr;
#endif
    bool compressed_=false;
public:
    explicit LineReader(const std::string& path){
        compressed_=fs::path(path).extension()==".gz";
        if(!compressed_){file_.open(path);require(bool(file_),"Cannot open "+path);}
        else {
#ifdef ATDHL_HAVE_ZLIB
            gz_=gzopen(path.c_str(),"rb");require(gz_!=nullptr,"Cannot open gzip "+path);
#else
            throw std::runtime_error(".gz not supported in this build; unpack to .gr/.co or enable ZLIB in CMake: "+path);
#endif
        }
    }
    ~LineReader(){
#ifdef ATDHL_HAVE_ZLIB
        if(gz_)gzclose(gz_);
#endif
    }
    bool getline(std::string& line){
        if(!compressed_)return bool(std::getline(file_,line));
#ifdef ATDHL_HAVE_ZLIB
        line.clear();char buf[8192];
        while(true){
            char* p=gzgets(gz_,buf,sizeof(buf));
            if(!p)return !line.empty();
            line.append(buf);
            if(!line.empty()&&line.back()=='\n'){line.pop_back();return true;}
            require(line.size()<100000,"Unexpected long input line");
        }
#else
        return false;
#endif
    }
};

RawFile read_dimacs(const std::string& path) {
    LineReader in(path);
    RawFile ret;
    std::string line;

    std::uint64_t declared_arcs = 0;
    std::uint64_t raw_arcs = 0;
    std::uint64_t self_loop_arcs = 0;

    Id min_id = UINT32_MAX, max_id = 0;
    std::size_t line_num = 0;

    while (in.getline(line)) {
        ++line_num;

        if (line.empty() || line[0] == 'c' ||
            line[0] == '#')
            continue;

        std::istringstream ss(line);
        char type = 0;
        ss >> type;

        if (type == 'p') {
            std::string sp;
            std::uint64_t n, m;

            require(
                bool(ss >> sp >> n >> m) &&
                sp == "sp" && n <= UINT32_MAX,
                "Invalid DIMACS 'p sp' line in " + path
            );

            ret.n = static_cast<Id>(n);
            declared_arcs = m;
            ret.has_header = true;

            ret.arcs.reserve(static_cast<std::size_t>(m));

        }
        else if (type == 'a') {
            std::uint64_t u, v, w;

            // Step 1: Validate basic arc fields.
            require(
                bool(ss >> u >> v >> w) &&
                u <= UINT32_MAX &&
                v <= UINT32_MAX &&
                w < INF,
                "Bad arc at " + path + ":" +
                std::to_string(line_num) +
                ", content: [" + line + "]"
            );

            // Count every original arc, including self-loops.
            ++raw_arcs;

            // Step 2: Remove self-loops before checking w > 0.
            if (u == v) {
                ++self_loop_arcs;
                continue;
            }

            // Step 3: Require positive weights for real edges.
            require(
                w > 0,
                "Non-self-loop zero-weight arc at " +
                path + ":" + std::to_string(line_num)
            );

            // Step 4: Retain valid road arcs.
            ret.arcs.push_back({
                Id(u), Id(v), Weight(w)
                });

            min_id = std::min(min_id, Id(std::min(u, v)));
            max_id = std::max(max_id, Id(std::max(u, v)));

        }
        else if (type == 'v') {
            // Coordinates are supplied separately via --coords.

        }
        else {
            throw std::runtime_error(
                "Unsupported record in " + path + ":" +
                std::to_string(line_num)
            );
        }
    }

    require(!ret.arcs.empty(), "No arcs: " + path);

    // Keep the original ID-conversion convention.
    ret.zero_based = (min_id == 0);

    if (!ret.has_header) {
        ret.n = ret.zero_based ? max_id + 1 : max_id;
    }

    // Compare the header with all original arc records,
    // not with the number remaining after loop removal.
    if (ret.has_header) {
        require(
            raw_arcs == declared_arcs,
            "DIMACS arc count doesn't match p header: " +
            path
        );
    }

    // Convert to internal zero-based node IDs.
    for (auto& arc : ret.arcs) {
        if (!ret.zero_based) {
            require(
                arc.from > 0 && arc.to > 0,
                "Expected positive 1-based IDs"
            );
            --arc.from;
            --arc.to;
        }

        require(
            arc.from < ret.n && arc.to < ret.n,
            "Arc endpoint outside declared node range"
        );
    }

    std::cout
        << "DIMACS input: " << path << "\n"
        << "  Declared arcs: " << declared_arcs << "\n"
        << "  Read arcs: " << raw_arcs << "\n"
        << "  Removed self-loop arcs: " << self_loop_arcs << "\n"
        << "  Retained arcs: " << ret.arcs.size() << "\n";

    return ret;
}

// Exact iterative Kosaraju SCC on the raw *directed* DIMACS arc set.
// Needed to distinguish weak undirected connectivity from strong directed
// connectivity when reverse arcs may be missing.
static void compute_directed_scc(const RawFile& raw, Diagnostics& diag){
    const auto start=Clock::now();
    Id n=raw.n;
    std::vector<std::uint64_t> out_ptr(std::size_t(n)+1,0),in_ptr(std::size_t(n)+1,0);
    for(const auto&e:raw.arcs){++out_ptr[e.from+1];++in_ptr[e.to+1];}
    for(Id i=1;i<=n;++i){out_ptr[i]+=out_ptr[i-1];in_ptr[i]+=in_ptr[i-1];}
    std::vector<Id> out(raw.arcs.size()),in(raw.arcs.size());
    auto oc=out_ptr,ic=in_ptr;
    for(const auto&e:raw.arcs){out[oc[e.from]++]=e.to;in[ic[e.to]++]=e.from;}
    std::vector<std::uint8_t> seen(n,0);
    std::vector<Id> finish;finish.reserve(n);
    struct Frame{Id v;std::uint64_t next;};
    std::vector<Frame> stack;
    for(Id root=0;root<n;++root){
        if(seen[root])continue;
        seen[root]=1;stack.push_back({root,out_ptr[root]});
        while(!stack.empty()){
            auto& f=stack.back();
            if(f.next==out_ptr[f.v+1]){finish.push_back(f.v);stack.pop_back();continue;}
            Id u=out[f.next++];
            if(!seen[u]){seen[u]=1;stack.push_back({u,out_ptr[u]});}
        }
    }
    std::fill(seen.begin(),seen.end(),0);
    std::vector<Id> todo;
    for(auto it=finish.rbegin();it!=finish.rend();++it){
        Id root=*it;if(seen[root])continue;
        ++diag.directed_scc;
        std::uint32_t count=0;
        seen[root]=1;todo.push_back(root);
        while(!todo.empty()){
            Id v=todo.back();todo.pop_back();++count;
            for(auto e=in_ptr[v];e<in_ptr[v+1];++e){
                Id u=in[e];if(!seen[u]){seen[u]=1;todo.push_back(u);}
            }
        }
        diag.largest_directed_scc=std::max(diag.largest_directed_scc,count);
    }
    diag.scc_seconds=seconds(start);
}
struct CanonicalArc {Id u,v;Weight w;bool flipped;};
static std::vector<Edge> canonicalize(const RawFile& raw,const std::string& mode,Diagnostics& diag){
    std::vector<CanonicalArc> arcs;arcs.reserve(raw.arcs.size());
    for(auto a:raw.arcs){
        if(a.from==a.to){++diag.self_loops;continue;}
        bool f=a.from>a.to;
        arcs.push_back({std::min(a.from,a.to),std::max(a.from,a.to),a.weight,f});
    }
    std::sort(arcs.begin(),arcs.end(),[](const auto&a,const auto&b){
        if(a.u!=b.u)return a.u<b.u;
        if(a.v!=b.v)return a.v<b.v;
        return a.flipped<b.flipped;
    });
    std::vector<Edge> edges;edges.reserve(arcs.size()/2+1);
    for(std::size_t i=0;i<arcs.size();){
        std::size_t j=i;Weight low=INF,high=INF;
        unsigned lowcount=0,highcount=0;
        while(j<arcs.size()&&arcs[j].u==arcs[i].u&&arcs[j].v==arcs[i].v){
            if(!arcs[j].flipped){low=std::min(low,arcs[j].w);++lowcount;}
            else {high=std::min(high,arcs[j].w);++highcount;}
            ++j;
        }
        if(!lowcount||!highcount)++diag.missing_reverse;
        if(lowcount&&highcount&&low!=high)++diag.asymmetric_weight_pairs;
        diag.duplicate_arcs+= (lowcount>1?lowcount-1:0) + (highcount>1?highcount-1:0);
        if(mode=="strict") require(lowcount&&highcount&&low==high,
              "Non-reciprocal or asymmetric undirected edge "+std::to_string(arcs[i].u)+","+std::to_string(arcs[i].v)+
              "; use --symmetry min only if explicitly acceptable for the experiment");
        auto w=std::min(low,high);
        edges.push_back({arcs[i].u,arcs[i].v,w,0});i=j;
    }
    return edges;
}
class DSU{
    std::vector<Id> pa,sz;
public:
    explicit DSU(Id n):pa(n),sz(n,1){std::iota(pa.begin(),pa.end(),0);}
    Id root(Id x){while(pa[x]!=x){pa[x]=pa[pa[x]];x=pa[x];}return x;}
    void unite(Id u,Id v){u=root(u);v=root(v);if(u!=v){if(sz[u]<sz[v])std::swap(u,v);pa[v]=u;sz[u]+=sz[v];}}
    Id size(Id u){return sz[root(u)];}
};
Graph make_graph(const Options& o,Diagnostics& d){
    const auto t0=Clock::now();
    RawFile raw=read_dimacs(o.distance_path);
    d.input_arcs=raw.arcs.size();d.raw_arc_array_bytes=raw.arcs.capacity()*sizeof(Arc);
    d.load_seconds=seconds(t0);
    compute_directed_scc(raw,d);
    d.original_disk_bytes=fs::file_size(o.distance_path);
    if(!o.time_path.empty())d.original_disk_bytes+=fs::file_size(o.time_path);
    auto t1=Clock::now();
    Id n=raw.n;bool input_zero_based=raw.zero_based;
    auto edges=canonicalize(raw,o.symmetry,d);
    std::vector<Arc>().swap(raw.arcs);
    bool has_time=!o.time_path.empty();
    if(has_time){
        RawFile rawt=read_dimacs(o.time_path);
        require(rawt.n==n&&rawt.zero_based==input_zero_based,"Time file node IDs/base differ from distance file");
        Diagnostics td;
        auto tim=canonicalize(rawt,o.symmetry,td);
        require(tim.size()==edges.size(),"Time and distance edge-set sizes differ");
        for(std::size_t i=0;i<edges.size();++i){
            require(edges[i].u==tim[i].u&&edges[i].v==tim[i].v,
                    "Time and distance files have different undirected edge sets");
            edges[i].time=tim[i].distance;
        }
        std::cout<<"Time weight file matched: "<<tim.size()<<" undirected edge pairs.\n";
    }
    DSU dsu(n);
    for(const auto &e:edges)dsu.unite(e.u,e.v);
    std::unordered_map<Id,Id> counts;
    for(Id u=0;u<n;++u)++counts[dsu.root(u)];
    d.components=Id(counts.size());
    Id biggest=0,largest=0;
    for(const auto &kv:counts){
        if(kv.second>biggest||(kv.second==biggest&&kv.first<largest)){
            biggest=kv.second;largest=kv.first;
        }
    }
    d.largest_component=biggest;
    std::cout<<"Raw directed SCC="<<d.directed_scc<<", largest SCC="<<d.largest_directed_scc<<"/"<<n<<"\n";
    std::cout<<"Raw weak/undirected components="<<d.components
             <<", largest="<<biggest<<"/"<<n<<"; missing_reverse="<<d.missing_reverse
             <<", unequal_reverse_weights="<<d.asymmetric_weight_pairs<<"\n";
    if(o.component=="require"){
        require(d.components==1,"Input graph is disconnected. Use --component largest to record and extract largest component.");
    }else if(o.component!="largest")throw std::runtime_error("--component must be require|largest");
    Graph g;g.n=(o.component=="largest"?biggest:n);g.has_time=has_time;
    std::vector<Id> remap(n,UINT32_MAX);g.original_ids.reserve(g.n);
    for(Id u=0;u<n;++u){
        if(o.component=="require"||dsu.root(u)==largest){
            remap[u]=Id(g.original_ids.size());g.original_ids.push_back(u+(input_zero_based?0:1));
        }
    }
    g.edges.reserve(edges.size());
    for(auto e:edges){
        if(remap[e.u]!=UINT32_MAX&&remap[e.v]!=UINT32_MAX){
            e.u=remap[e.u];e.v=remap[e.v];g.edges.push_back(e);
        }
    }
    g.edges.shrink_to_fit();
    d.normalize_seconds=seconds(t1);
    const auto t2=Clock::now();g.make_csr();d.csr_seconds=seconds(t2);
    return g;
}
void Graph::make_csr(){
    row_ptr.assign(std::size_t(n)+1,0);
    for(auto &e:edges){require(e.u<e.v&&e.v<n,"Bad canonical edge");++row_ptr[e.u+1];++row_ptr[e.v+1];}
    for(std::size_t v=1;v<row_ptr.size();++v)row_ptr[v]+=row_ptr[v-1];
    col_idx.resize(row_ptr.back());dist_w.resize(row_ptr.back());
    if(has_time)time_w.resize(row_ptr.back());
    auto cur=row_ptr;
    for(const auto& e:edges){
        auto i=cur[e.u]++,j=cur[e.v]++;
        col_idx[i]=e.v;dist_w[i]=e.distance;
        col_idx[j]=e.u;dist_w[j]=e.distance;
        if(has_time){time_w[i]=e.time;time_w[j]=e.time;}
    }
    std::uint64_t total_degree=0;max_degree=0;
    for(Id v=0;v<n;++v){
        auto deg=row_ptr[v+1]-row_ptr[v];total_degree+=deg;
        max_degree=std::max<std::uint32_t>(max_degree,std::uint32_t(deg));
    }
    avg_degree=n?double(total_degree)/n:0.0;
    // Since canonical edges are sorted by (u,v), each vertex's adjacency is ordered.
#ifndef NDEBUG
    for(Id v=0;v<n;++v)for(auto k=row_ptr[v]+1;k<row_ptr[v+1];++k)
        require(col_idx[k-1]<col_idx[k],"CSR neighborhood order bug");
#endif
}
std::uint64_t Graph::csr_bytes() const{
    return row_ptr.size()*sizeof(std::uint64_t)+col_idx.size()*sizeof(Id)
           +dist_w.size()*sizeof(Weight)+time_w.size()*sizeof(Weight);
}
std::uint64_t Attributes::storage_bytes() const{
    return masks.size()*sizeof(std::uint64_t)+score_ptr.size()*sizeof(std::uint64_t)+scores.size()*sizeof(float);
}
bool Attributes::score(Id v,std::uint32_t a,float& result)const{
    if(v>=masks.size()||a>=category_count||!(masks[v]&(1ull<<a)))return false;
    std::uint64_t smaller=masks[v]&((1ull<<a)-1);
#if defined(__GNUC__)||defined(__clang__)
    auto rank=__builtin_popcountll(smaller);
#else
    unsigned rank=0;while(smaller){smaller&=smaller-1;++rank;}
#endif
    result=scores[score_ptr[v]+rank];return true;
}
Attributes create_attributes(const Graph& g,const Options& o){
    require(o.categories>=1&&o.categories<=64,"Attribute categories must be 1..64");
    require(o.density>=0&&o.density<=1,"Attribute density must be [0,1]");
    require(o.zipf_s>=0,"Zipf exponent must be nonnegative");
    Attributes a;a.category_count=o.categories;a.seed=o.seed;a.density=o.density;
    a.masks.resize(g.n);a.score_ptr.resize(std::size_t(g.n)+1,0);
    std::mt19937_64 rng(o.seed);
    std::bernoulli_distribution active(o.density);
    const std::array<double,4> sizes{{0.65,0.25,0.08,0.02}};
    std::discrete_distribution<unsigned> number(sizes.begin(),sizes.end());
    std::uniform_real_distribution<float> score(0.0f,1.0f);
    std::vector<double> weights(o.categories,1.0);
    if(o.attribute_mode=="zipf"){
        for(std::uint32_t i=0;i<o.categories;++i)weights[i]=1.0/std::pow(double(i)+1.0,o.zipf_s);
    }else require(o.attribute_mode=="uniform","Attribute mode must be uniform|zipf");
    std::vector<std::uint32_t> cats(o.categories);
    std::iota(cats.begin(),cats.end(),0);
    for(Id v=0;v<g.n;++v){
        std::uint64_t mask=0;
        if(active(rng)){
            unsigned count=std::min<unsigned>(o.categories,number(rng)+1);
            std::vector<double> temp=weights;
            for(unsigned j=0;j<count;++j){
                std::discrete_distribution<std::uint32_t> pick(temp.begin(),temp.end());
                auto idx=pick(rng);mask|=(1ull<<idx);temp[idx]=0;
            }
        }
        a.masks[v]=mask;
        for(std::uint32_t k=0;k<o.categories;++k)if(mask&(1ull<<k))a.scores.push_back(score(rng));
        a.score_ptr[v+1]=a.scores.size();
    }
    return a;
}
namespace {
template<class T>void put(std::ofstream& f,const T&v){f.write(reinterpret_cast<const char*>(&v),sizeof(T));require(bool(f),"Binary write failed");}
template<class T>void read(std::ifstream& f,T&v){f.read(reinterpret_cast<char*>(&v),sizeof(T));require(bool(f),"Truncated binary file");}
template<class T>void put_array(std::ofstream& f,const std::vector<T>&a){
    if(!a.empty())f.write(reinterpret_cast<const char*>(a.data()),std::streamsize(a.size()*sizeof(T)));
    require(bool(f),"Binary array write failed");
}
template<class T>void read_array(std::ifstream& f,std::vector<T>&a,std::size_t n){
    a.resize(n);
    if(n)f.read(reinterpret_cast<char*>(a.data()),std::streamsize(n*sizeof(T)));
    require(bool(f),"Truncated array");
}
}
void save_base(const Graph& g,const Attributes& a,const std::string& path){
    std::ofstream f(path,std::ios::binary);require(bool(f),"Can't write "+path);
    const char magic[8]={'A','T','D','H','B','S','0','1'};
    f.write(magic,8);std::uint32_t version=1,has_time=g.has_time?1:0;
    put(f,version);put(f,g.n);put(f,std::uint64_t(g.edges.size()));put(f,has_time);
    put(f,a.category_count);put(f,a.seed);put(f,a.density);put(f,std::uint64_t(a.scores.size()));
    put_array(f,g.row_ptr);put_array(f,g.col_idx);put_array(f,g.dist_w);
    if(g.has_time)put_array(f,g.time_w);
    put_array(f,g.original_ids);put_array(f,a.masks);put_array(f,a.score_ptr);put_array(f,a.scores);
}
void load_base(const std::string& path,Graph&g,Attributes&a){
    std::ifstream f(path,std::ios::binary);require(bool(f),"Can't read "+path);
    char magic[8];f.read(magic,8);require(std::memcmp(magic,"ATDHBS01",8)==0,"Base-index magic differs");
    std::uint32_t version=0,has_time=0;std::uint64_t m=0,score_count=0;
    read(f,version);require(version==1,"Unsupported base version");
    read(f,g.n);read(f,m);read(f,has_time);g.has_time=has_time!=0;
    read(f,a.category_count);read(f,a.seed);read(f,a.density);read(f,score_count);
    read_array(f,g.row_ptr,std::size_t(g.n)+1);
    require(g.row_ptr.back()==2*m,"CSR size header mismatch");
    read_array(f,g.col_idx,std::size_t(2*m));read_array(f,g.dist_w,std::size_t(2*m));
    if(g.has_time)read_array(f,g.time_w,std::size_t(2*m));
    read_array(f,g.original_ids,g.n);read_array(f,a.masks,g.n);
    read_array(f,a.score_ptr,std::size_t(g.n)+1);
    require(a.score_ptr.back()==score_count,"Scores header mismatch");
    read_array(f,a.scores,std::size_t(score_count));
    std::uint64_t total=0;for(Id v=0;v<g.n;++v){
        auto deg=g.row_ptr[v+1]-g.row_ptr[v];g.max_degree=std::max<std::uint32_t>(g.max_degree,Id(deg));total+=deg;
    }
    g.avg_degree=g.n?double(total)/g.n:0;
    // Reconstruct one canonical undirected edge per pair so CH can also build
    // from a saved base index (without rereading the original .gr file).
    g.edges.clear();g.edges.reserve(std::size_t(m));
    for(Id u=0;u<g.n;++u){
        for(auto k=g.row_ptr[u];k<g.row_ptr[u+1];++k){
            Id v=g.col_idx[k];if(u<v)
                g.edges.push_back({u,v,g.dist_w[k],g.has_time?g.time_w[k]:0});
        }
    }
    require(g.edges.size()==m,"Saved CSR does not contain the declared edge count");
}
Weight dijkstra(const Graph&g,Id s,Id t){
    require(s<g.n&&t<g.n,"Query vertex out of graph");
    std::vector<Weight> d(g.n,INF);
    using Q=std::pair<Weight,Id>;std::priority_queue<Q,std::vector<Q>,std::greater<Q>> pq;
    pq.push({0,s});d[s]=0;
    while(!pq.empty()){
        auto [du,u]=pq.top();pq.pop();if(du!=d[u])continue;
        if(u==t)return du;
        for(auto k=g.row_ptr[u];k<g.row_ptr[u+1];++k){
            Id v=g.col_idx[k];Weight w=g.dist_w[k];
            if(du+w<d[v]){d[v]=du+w;pq.push({d[v],v});}
        }
    }
    return INF;
}
static void write_punch_graph(const Graph& g,const std::string& out){
    std::ofstream f(out);require(bool(f),"Can't export "+out);
    f<<"c ATDHL normalized bidirectional undirected graph, 1-based IDs\n";
    f<<"p sp "<<g.n<<" "<<2*g.edges.size()<<"\n";
    for(const auto&e:g.edges){f<<"a "<<e.u+1<<" "<<e.v+1<<" "<<e.distance<<"\n";
                               f<<"a "<<e.v+1<<" "<<e.u+1<<" "<<e.distance<<"\n";}
}
static void write_punch_filter_inputs(const Graph&g,const std::string&co_file,
                                     const std::string&output_dir){
    // Matches the *existing* PUNCH Filter input parser:
    // .cnode: first line vertex count, then 'v id X Y'
    // .cedge: first line directed arc count, then 'a u v w'
    std::unordered_map<Id,std::pair<std::int64_t,std::int64_t>> coords;
    if(!co_file.empty()){
        LineReader f(co_file);std::string line;
        while(f.getline(line)){
            if(line.empty()||line[0]=='c'||line[0]=='p')continue;
            std::istringstream ss(line);char tag=line[0];std::uint64_t id=0;
            std::int64_t x=0,y=0;
            if(tag=='v'){
                if(ss>>tag>>id>>x>>y)coords[Id(id)]={x,y};
            }else if(std::isdigit(static_cast<unsigned char>(tag))){
                // PUNCH legacy .co: 'n', then 'original_id x y', possibly footer.
                std::string t1,t2,t3;
                if(ss>>t1>>t2>>t3){
                    try{id=std::stoull(t1);x=std::stoll(t2);y=std::stoll(t3);
                        coords[Id(id)]={x,y};}catch(...){/* footer */}
                }
            }
        }
    }
    const auto dir=fs::path(output_dir);
    std::ofstream nodes(dir/"PUNCH_input.cnode");require(bool(nodes),"Cannot write PUNCH .cnode");
    nodes<<g.n<<"\n";
    for(Id v=0;v<g.n;++v){
        auto it=coords.find(g.original_ids[v]);
        // The supplied PUNCH Filter uses only node IDs, not coordinates.
        // If coords are absent, zeros are placeholders, NEVER geographic data.
        auto x=it==coords.end()?0:it->second.first;
        auto y=it==coords.end()?0:it->second.second;
        nodes<<"v "<<v+1<<" "<<x<<" "<<y<<"\n";
    }
    if(co_file.empty())std::cerr<<"NOTICE: PUNCH .cnode has placeholder 0,0 coordinates; do not use these as geography.\n";
    else require(coords.size()>0,"Coordinate input was provided but no records were parsed");
    std::ofstream arcs(dir/"PUNCH_input.cedge");require(bool(arcs),"Cannot write PUNCH .cedge");
    arcs<<2*g.edges.size()<<"\n";
    arcs<<"Original Edges: "<<2*g.edges.size()<<". Duplicated edges: 0\n";
    std::vector<std::tuple<Id,Id,Weight>> ordered;
    ordered.reserve(g.edges.size()*2);
    for(const auto& e:g.edges){
        require(e.distance<=UINT32_MAX,"Legacy PUNCH uses 32-bit edge weights");
        ordered.emplace_back(e.u+1,e.v+1,e.distance);
        ordered.emplace_back(e.v+1,e.u+1,e.distance);
    }
    std::sort(ordered.begin(),ordered.end());
    for(const auto& e:ordered)
        arcs<<"a "<<std::get<0>(e)<<" "<<std::get<1>(e)<<" "<<std::get<2>(e)<<"\n";
}
static void write_legacy_ch(const Graph&g,const std::string&output){
    std::ofstream f(output);require(bool(f),"Cannot write legacy CH input");
    f<<g.n<<" "<<2*g.edges.size()<<"\n";
    for(const auto&e:g.edges){
        f<<e.u+1<<" "<<e.v+1<<" "<<e.distance<<"\n";
        f<<e.v+1<<" "<<e.u+1<<" "<<e.distance<<"\n";
    }
}
void save_outputs(const Graph&g,const Attributes&a,const Options&o,Diagnostics&d){
    const auto t=Clock::now();fs::create_directories(o.out_path);
    save_base(g,a,(fs::path(o.out_path)/"ATDHL_BaseIndex.bin").string());
    {
        std::ofstream f(fs::path(o.out_path)/"node_id_mapping.csv");
        f<<"internal_zero_based_id,original_dimacs_id\n";
        for(Id v=0;v<g.n;++v)f<<v<<","<<g.original_ids[v]<<"\n";
    }
    {
        std::ofstream f(fs::path(o.out_path)/(o.export_attribute_csv?"attributes.csv":"attributes_sample.csv"));
        f<<"internal_id,original_id,mask_hex,attribute_count,score_list_ascending_ids\n";
        auto limit=o.export_attribute_csv?g.n:std::min<Id>(g.n,100);
        for(Id v=0;v<limit;++v){
            f<<v<<","<<g.original_ids[v]<<",0x"<<std::hex<<a.masks[v]<<std::dec<<","
              <<a.score_ptr[v+1]-a.score_ptr[v]<<",\"";
            auto ofs=a.score_ptr[v];
            for(std::uint32_t j=0;j<a.category_count;++j)if(a.masks[v]&(1ull<<j)){
                if(ofs>a.score_ptr[v])f<<";";
                f<<j<<":"<<std::fixed<<std::setprecision(6)<<a.scores[ofs++];
            }
            f<<"\"\n";
        }
    }
    if(o.export_punch){
        write_punch_graph(g,(fs::path(o.out_path)/"PUNCH_normalized.gr").string());
        write_punch_filter_inputs(g,o.coordinates_path,o.out_path);
        write_legacy_ch(g,(fs::path(o.out_path)/"CH_legacy_graph.txt").string());
    }
    d.save_seconds=seconds(t);
}
std::uint64_t peak_rss_bytes(){
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS c{};if(GetProcessMemoryInfo(GetCurrentProcess(),&c,sizeof(c)))return c.PeakWorkingSetSize;
    return 0;
#else
    struct rusage ru{};if(getrusage(RUSAGE_SELF,&ru)==0)return std::uint64_t(ru.ru_maxrss)*1024;
    return 0;
#endif
}
std::uint64_t current_rss_bytes(){
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS c{};if(GetProcessMemoryInfo(GetCurrentProcess(),&c,sizeof(c)))return c.WorkingSetSize;
    return 0;
#elif defined(__linux__)
    std::ifstream f("/proc/self/statm");std::size_t all=0,res=0;f>>all>>res;
    return res*std::uint64_t(sysconf(_SC_PAGESIZE));
#else
    return 0;
#endif
}
static std::string escape_json(const std::string&s){
    std::string out;out.reserve(s.size()+8);
    for(char c:s){
        if(c=='\\')out+="\\\\";
        else if(c=='"')out+="\\\"";
        else if(c=='\n')out+="\\n";
        else if(c=='\r')out+="\\r";
        else if(c=='\t')out+="\\t";
        else out+=c;
    }
    return out;
}
void write_report(const Graph&g,const Attributes&a,const Options&o,const Diagnostics&d,const std::string&ch_json){
    namespace fs=std::filesystem;
    std::ofstream f(fs::path(o.out_path)/"metrics.json");require(bool(f),"Can't write metrics.json");
    std::size_t act=0;for(auto m:a.masks)act+=m!=0;
    f<<std::fixed<<std::setprecision(6);
    f<<"{\n  \"dataset\": \""<<fs::path(o.distance_path).filename().string()<<"\",\n";
    f<<"  \"distance_source\": \""<<escape_json(o.distance_path)<<"\",\n";
    f<<"  \"time_supplied\": "<<(g.has_time?"true":"false")<<",\n";
    f<<"  \"symmetry_mode\": \""<<o.symmetry<<"\",\n";
    f<<"  \"component_mode\": \""<<o.component<<"\",\n";
    f<<"  \"input_arcs\": "<<d.input_arcs<<", \"components_before\": "<<d.components<<",\n";
    f<<"  \"largest_component_before\": "<<d.largest_component<<",\n";
    f<<"  \"raw_directed_scc_count\": "<<d.directed_scc<<",\n";
    f<<"  \"raw_largest_scc_size\": "<<d.largest_directed_scc<<",\n";
    f<<"  \"missing_reverse_edges\": "<<d.missing_reverse<<",\n";
    f<<"  \"asymmetric_weight_pairs\": "<<d.asymmetric_weight_pairs<<",\n";
    f<<"  \"duplicate_directed_arcs\": "<<d.duplicate_arcs<<",\n";
    f<<"  \"discarded_self_loops\": "<<d.self_loops<<",\n";
    f<<"  \"n\": "<<g.n<<", \"m_undirected\": "<<g.edges.size()<<",\n";
    f<<"  \"avg_degree\": "<<g.avg_degree<<", \"max_degree\": "<<g.max_degree<<",\n";
    f<<"  \"categories\": "<<a.category_count<<",\n";
    f<<"  \"attribute_density_requested\": "<<o.density<<",\n";
    f<<"  \"attribute_density_observed\": "<<(g.n?double(act)/g.n:0)<<",\n";
    f<<"  \"attribute_occurrences\": "<<a.scores.size()<<",\n";
    f<<"  \"seed\": "<<o.seed<<", \"attribute_mode\": \""<<o.attribute_mode<<"\",\n";
    f<<"  \"disk_input_bytes\": "<<d.original_disk_bytes<<",\n";
    f<<"  \"raw_arcs_allocated_bytes_at_load\": "<<d.raw_arc_array_bytes<<",\n";
    f<<"  \"canonical_edge_records_bytes\": "<<g.edges.capacity()*sizeof(Edge)<<",\n";
    f<<"  \"csr_allocated_bytes\": "<<g.csr_bytes()<<",\n";
    f<<"  \"vertex_metadata_bytes\": "<<a.storage_bytes()<<",\n";
    f<<"  \"base_csr_and_metadata_bytes\": "<<g.csr_bytes()+a.storage_bytes()<<",\n";
    f<<"  \"current_rss_bytes\": "<<current_rss_bytes()<<", \"peak_rss_bytes\": "<<std::max(current_rss_bytes(),peak_rss_bytes())<<",\n";
    f<<"  \"timings_seconds\": {\"load\": "<<d.load_seconds
     <<", \"scc\": "<<d.scc_seconds<<", \"normalize\": "<<d.normalize_seconds<<", \"csr\": "<<d.csr_seconds
     <<", \"attributes\": "<<d.attributes_seconds<<", \"base_save\": "<<d.save_seconds<<"}";
    if(!ch_json.empty())f<<",\n  \"ch\": "<<ch_json;
    f<<"\n}\n";
    std::ofstream csv(fs::path(o.out_path)/"metrics.csv");
    csv<<"n,m_undirected,input_arcs,directed_scc,undirected_components,avg_degree,max_degree,"
       <<"disk_bytes,csr_bytes,attributes_bytes,peak_rss_bytes,load_s,scc_s,normalize_s,csr_s,attributes_s,base_save_s\n";
    csv<<g.n<<","<<g.edges.size()<<","<<d.input_arcs<<","<<d.directed_scc<<","<<d.components<<","<<g.avg_degree<<","<<g.max_degree<<","<<d.original_disk_bytes<<","<<g.csr_bytes()<<","<<a.storage_bytes()<<","<<std::max(current_rss_bytes(),peak_rss_bytes())<<","<<d.load_seconds<<","<<d.scc_seconds<<","<<d.normalize_seconds<<","<<d.csr_seconds<<","<<d.attributes_seconds<<","<<d.save_seconds<<"\n";
}
} // namespace atdhl
