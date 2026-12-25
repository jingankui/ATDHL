#include <numeric>
#include <algorithm>
#include <iomanip>
// Build this translation unit instead of compiling full_index.cpp separately.
// Access the existing internal TDHL builder without changing the original project.
#include "full_index.cpp"
#include <array>
#include <type_traits>
#include <cstdlib>
namespace atdhl {
std::unique_ptr<DistanceOracle> make_legacy_oracle(const std::string&,const Graph&){
    throw std::logic_error("Legacy CH is not used in Experiment B");
}
}
namespace expb {
using namespace atdhl;
namespace fs=std::filesystem;
using U=std::uint64_t;
using Timer=std::chrono::steady_clock;
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
// Both r3 and the exact-preflight release use the same induced graph.
template<class Builder>
LabelIndex build_plain(Builder fn,const std::vector<Id>& ids,Adj&& adj,
                       const BuildConfig& cfg,TDInstanceTiming& timer,Id p){
    if constexpr(std::is_invocable_v<Builder,decltype(ids),Adj&&,decltype(cfg),
                                    TDInstanceTiming&,const std::string&>){
        return fn(ids,std::move(adj),cfg,timer,"plain-"+std::to_string(p));
    }else{
        return fn(ids,std::move(adj),cfg,timer);
    }
}
struct Counts { U src=0,dst=0,overlay=0; };
// Mirror FullIndex::query for AUG and both cross-partition variants.
// For PLAIN, keep the local path as an upper bound even in the same block.
// Count invocations in a separate untimed replay.
template<bool Count>
Weight dist(const FullIndex& x,const std::vector<LabelIndex>& plain,bool aug,Id s,Id t,Counts& c){
    Id p=x.part_of[s],q=x.part_of[t],i=x.local_of[s],j=x.local_of[t];
    const auto& a=x.parts[p]; const auto& b=x.parts[q];
    const auto& la=aug?a.labels:plain[p]; const auto& lb=aug?b.labels:plain[q];
    Weight ans=INF;
    if(p==q){
        ans=la.query(i,j);
        if(aug)return ans;
    }
    for(Id u:a.boundaries){
        if constexpr(Count) ++c.src;
        auto du=la.query(i,x.local_of[u]);
        if(du>=ans)continue;
        for(Id v:b.boundaries){
            if constexpr(Count){++c.overlay;++c.dst;}
            auto mid=x.overlay.query(x.overlay_of[u],x.overlay_of[v]);
            auto dv=lb.query(x.local_of[v],j);
            ans=std::min(ans,plusw(plusw(du,mid),dv));
        }
    }
    return ans;
}

// Experiment B v3
// Exact boundary compensation with cached target distances.

template<bool Count>
Weight optimized_dist(
    const FullIndex& x,
    const std::vector<LabelIndex>& plain,
    bool aug,
    Id s,
    Id t,
    Counts& c)
{
    const Id p=x.part_of[s];
    const Id q=x.part_of[t];

    const Id i=x.local_of[s];
    const Id j=x.local_of[t];

    const auto& a=x.parts[p];
    const auto& b=x.parts[q];

    const auto& la=aug?a.labels:plain[p];
    const auto& lb=aug?b.labels:plain[q];

    Weight ans=INF;

    if(p==q){
        ans=la.query(i,j);

        if(aug)
            return ans;

        if(ans==0)
            return ans;
    }

    thread_local std::vector<Weight> cache;

    cache.resize(b.boundaries.size());

    Weight minimum=INF;

    for(std::size_t k=0;k<b.boundaries.size();++k){

        Id v=b.boundaries[k];

        if constexpr(Count)
            ++c.dst;

        Weight dv=lb.query(x.local_of[v],j);

        cache[k]=dv;

        minimum=std::min(minimum,dv);
    }

    for(Id u:a.boundaries){

        if constexpr(Count)
            ++c.src;

        Weight du=la.query(i,x.local_of[u]);

        if(plusw(du,minimum)>=ans)
            continue;

        for(std::size_t k=0;k<b.boundaries.size();++k){

            Weight dv=cache[k];

            if(plusw(du,dv)>=ans)
                continue;

            Id v=b.boundaries[k];

            if constexpr(Count)
                ++c.overlay;

            Weight mid=x.overlay.query(
                x.overlay_of[u],
                x.overlay_of[v]
            );

            Weight candidate=plusw(
                plusw(du,mid),
                dv
            );

            ans=std::min(ans,candidate);
        }
    }

    return ans;
}

U bytes(const LabelIndex& l){
    U n=3*(8+l.ids.size()*sizeof(Id))+16+24;
    for(const auto& a:l.ancestors)n+=8+a.size()*sizeof(Id);
    for(const auto& a:l.distances)n+=8+a.size()*sizeof(Weight);
    return n;
}
double quant(std::vector<double> v,double p){
    std::sort(v.begin(),v.end());
    if(p==.5)return (v[(v.size()-1)/2]+v[v.size()/2])/2;
    return v[std::size_t(std::ceil(p*v.size()))-1];
}
struct Case{
    Id s,t;
    Weight truth=INF,local=INF;
    Counts calls[2];
    Weight got[2]={INF,INF};
    std::vector<double> us[2];
};
void demo(const fs::path& d){
    // 0 and 2 belong to the same block. Their shortest route is 0-3-4-2.
    Graph g;g.n=6;g.original_ids={1,2,3,4,5,6};
    g.edges={{0,1,10,0},{0,3,1,0},{1,2,10,0},{2,4,1,0},{3,4,1,0},{4,5,2,0}};
    g.make_csr();Options o;o.density=1;auto a=create_attributes(g,o);
    BuildConfig cfg;cfg.threads=1;DijkstraOracle oracle(g);
    auto built=build_full_index(g,a,{0,0,0,1,1,1},oracle,cfg);
    save_base(g,a,(d/"demo_base.bin").string());built.first.save((d/"demo_full.bin").string());
}
int run(int argc,char** argv){
    check(argc==9,"usage: expb BASE FULL ORDER PER_GROUP REPEATS SEED STRESS NEW_DIRECTORY");
    fs::path out=argv[8]; check(fs::create_directory(out),"Output directory exists. Choose a fresh path.");
    std::string base=argv[1],full=argv[2];BuildConfig cfg;cfg.td_order=argv[3];
    check(cfg.td_order=="md"||cfg.td_order=="md-fill","Invalid order");
    int n=std::stoi(argv[4]),reps=std::stoi(argv[5]),stress=std::stoi(argv[7]);
    auto seed=std::stoull(argv[6]);std::mt19937_64 gen(seed);
    check(n>0&&n<=1000000&&reps>0&&reps<=100&&stress>=0&&stress<=1000000,"Invalid sampling parameters");
    if(base=="DEMO"){demo(out);base=(out/"demo_base.bin").string();full=(out/"demo_full.bin").string();}
    Graph g;{Attributes a;load_base(base,g,a);}
    FullIndex x=FullIndex::load(full);
    check(g.n==x.n&&x.parts.size()>1,"Incompatible inputs or fewer than two partitions");
    std::cout<<"Loaded n="<<x.n<<" blocks="<<x.parts.size()<<". Rebuilding induced local labels only."<<std::endl;
    std::vector<LabelIndex> plain(x.parts.size());
    std::vector<Id> sources;
    U augBytes=0,plainBytes=0;
    cfg.max_label_entries=650000000;
    for(Id p=0;p<x.parts.size();++p){
        const auto& a=x.parts[p];check(a.connected&&a.vertices==a.labels.ids,"Disconnected block or incompatible IDs");
        Adj adj(a.vertices.size());
        for(Id v:a.vertices){
            check(v<g.n&&x.part_of[v]==p&&x.local_of[v]<a.vertices.size()&&a.vertices[x.local_of[v]]==v,"Bad vertex mapping");
            if(a.vertices.size()>1)sources.push_back(v);
            for(auto z=g.row_ptr[v];z<g.row_ptr[v+1];++z){
                Id w=g.col_idx[z];
                if(v<w&&x.part_of[w]==p)addedge(adj,x.local_of[v],x.local_of[w],g.dist_w[z]);
            }
        }
        check(adj_edges(adj)==a.internal_edges,"Induced edge count mismatch");
        TDInstanceTiming timer;
        plain[p]=build_plain(&tree_decompose,a.vertices,std::move(adj),cfg,timer,p);
        augBytes+=bytes(a.labels);plainBytes+=bytes(plain[p]);
    }
    check(!sources.empty(),"No non-singleton partition");
    U baseBytes=fs::file_size(base),fullBytes=fs::file_size(full);
    check(fullBytes>=augBytes+bytes(x.overlay),"Incompatible index format");
    std::ofstream space(out/"space.csv");
    space<<"method,base_bytes,shared_overlay_label_bytes,local_label_bytes,shared_other_derived_bytes,online_bytes,aug_minus_plain_bytes\n";
    for(int a=0;a<2;++a){
        U l=a?augBytes:plainBytes;
        space<<(a?"AUG":"PLAIN")<<','<<baseBytes<<','<<bytes(x.overlay)<<','<<l<<','<<fullBytes-augBytes-bytes(x.overlay)<<','<<baseBytes+fullBytes-augBytes+l<<','<<std::int64_t(augBytes)-std::int64_t(plainBytes)<<'\n';
    }
    space.close();check(bool(space),"Cannot write space.csv");
    std::array<std::vector<Case>,3> sets;
    auto draw=[&](std::size_t count){return std::uniform_int_distribution<std::size_t>(0,count-1)(gen);};
    for(int i=0;i<n;++i){
        Id s=sources[draw(sources.size())];const auto& vs=x.parts[x.part_of[s]].vertices;
        Id t;do{t=vs[draw(vs.size())];}while(s==t);
        sets[0].push_back(Case{s,t});
        do{s=Id(draw(g.n));t=Id(draw(g.n));}while(x.part_of[s]==x.part_of[t]);
        sets[1].push_back(Case{s,t});
    }
    // Reservoir over boundary pairs for which leaving the block strictly helps.
    U witnesses=0;
    if(stress>0)for(Id p=0;p<x.parts.size();++p){
        const auto& bs=x.parts[p].boundaries;
        for(std::size_t i=0;i<bs.size();++i)for(std::size_t j=0;j<i;++j){
            Id s=bs[i],t=bs[j];
            if(plain[p].query(x.local_of[s],x.local_of[t])<=x.overlay.query(x.overlay_of[s],x.overlay_of[t]))continue;
            ++witnesses;
            if(sets[2].size()<std::size_t(stress))sets[2].push_back(Case{s,t});
            else{auto pos=draw(witnesses);if(pos<sets[2].size())sets[2][pos]=Case{s,t};}
        }
    }
    
    // Experiment B v3
    // Independent verification and batch timing.

    std::ofstream summary(out/"summary.csv");
    std::ofstream rounds(out/"rounds.csv");
    std::ofstream detail(out/"pairs.csv");
    std::ofstream structural(out/"structure.csv");

    check(
        summary.good()&&rounds.good()&&
        detail.good()&&structural.good(),
        "Cannot create output CSV files"
    );

    summary<<std::setprecision(12);
    rounds<<std::setprecision(12);

    summary
        <<"group,method,n,repeats,mean_us,"
        <<"median_batch_us,min_batch_us,max_batch_us,"
        <<"mean_source_calls,mean_target_calls,"
        <<"mean_overlay_calls,mean_boundary_calls,"
        <<"verified,matches,accuracy,local_only_errors,"
        <<"stress_population\n";

    rounds
        <<"group,round,position,method,n,"
        <<"batch_ns,mean_us,checksum\n";

    detail
        <<"group,id,source,target,source_block,"
        <<"target_block,dijkstra,induced_only,"
        <<"plain,plain_opt,aug\n";

    U boundaryPairs=0;

    for(const auto& part:x.parts){
        U b=part.boundaries.size();
        if(b>1)
            boundaryPairs+=b*(b-1)/2;
    }

    structural
        <<"vertices,blocks,boundary_pairs,"
        <<"detour_pairs,detour_ratio\n";

    structural
        <<g.n<<","
        <<x.parts.size()<<","
        <<boundaryPairs<<",";

    if(stress>0){
        structural<<witnesses<<","
                  <<std::setprecision(12)
                  <<(boundaryPairs?
                     double(witnesses)/boundaryPairs:0.0);
    }
    else{
        structural<<",";
    }

    structural<<"\n";

    const char* groups[]={
        "within","cross","detour"
    };

    const char* methods[]={
        "PLAIN","PLAIN_OPT","AUG"
    };

    std::size_t verifyLimit=100;

    if(const char* env=std::getenv("ATDHL_VERIFY")){
        verifyLimit=std::stoull(env);
        check(
            verifyLimit>0,
            "Verification count must be positive"
        );
    }

    for(int h=0;h<3;++h){

        auto& cases=sets[h];

        if(cases.empty())
            continue;

        const std::size_t count=cases.size();

        const std::size_t verifyCount=
            std::min(count,verifyLimit);

        std::cout
            <<"\n[Experiment B v3] "
            <<groups[h]
            <<" queries="<<count
            <<" Dijkstra="<<verifyCount
            <<std::endl;

        std::vector<std::size_t> perm(count);

        std::iota(
            perm.begin(),
            perm.end(),
            0
        );

        std::shuffle(
            perm.begin(),
            perm.end(),
            gen
        );

        std::vector<unsigned char> verify(count,0);

        for(std::size_t k=0;k<verifyCount;++k)
            verify[perm[k]]=1;

        std::array<std::vector<double>,3> times;

        std::array<Counts,3> totals{};

        U correct[3]={0,0,0};

        U wrongLocal=0;

        std::vector<Weight> expected(count);

        // Validation and counters are outside timers.

        for(std::size_t k=0;k<count;++k){

            auto& v=cases[k];

            Counts c0{},c1{},c2{};

            Weight p0=dist<true>(
                x,plain,false,v.s,v.t,c0
            );

            Weight p1=optimized_dist<true>(
                x,plain,false,v.s,v.t,c1
            );

            Weight p2=optimized_dist<true>(
                x,plain,true,v.s,v.t,c2
            );

            check(
                p0==p1&&p1==p2&&p2!=INF,
                "PLAIN/PLAIN_OPT/AUG disagreement"
            );

            check(
                p2==x.query(v.s,v.t),
                "AUG differs from production query"
            );

            expected[k]=p2;

            Counts row[3]={c0,c1,c2};

            for(int m=0;m<3;++m){
                totals[m].src+=row[m].src;
                totals[m].dst+=row[m].dst;
                totals[m].overlay+=row[m].overlay;
            }

            Weight local=INF;

            if(h!=1){

                local=plain[x.part_of[v.s]].query(
                    x.local_of[v.s],
                    x.local_of[v.t]
                );

                if(local!=p2)
                    ++wrongLocal;
            }

            Weight truth=INF;

            if(verify[k]){

                truth=dijkstra(g,v.s,v.t);

                correct[0]+=p0==truth;
                correct[1]+=p1==truth;
                correct[2]+=p2==truth;

                check(
                    truth==p2&&truth!=INF,
                    "Dijkstra verification failed"
                );
            }

            detail
                <<groups[h]<<","
                <<k<<","
                <<v.s<<","
                <<v.t<<","
                <<x.part_of[v.s]<<","
                <<x.part_of[v.t]<<",";

            if(verify[k])
                detail<<truth;

            detail<<",";

            if(h!=1)
                detail<<local;

            detail<<","
                  <<p0<<","
                  <<p1<<","
                  <<p2<<"\n";
        }

        std::cout
            <<"Validation PASS. Starting timing."
            <<std::endl;

        // All six possible method orders.

        const int orders[6][3]={
            {0,1,2},
            {1,2,0},
            {2,0,1},
            {2,1,0},
            {1,0,2},
            {0,2,1}
        };

        // One warm-up round followed by measured rounds.

        for(int r=-1;r<reps;++r){

            std::shuffle(
                perm.begin(),
                perm.end(),
                gen
            );

            U expectedSum=0;

            for(auto idx:perm)
                expectedSum+=U(expected[idx]);

            for(int pass=0;pass<3;++pass){

                int m=orders[
                    r<0?0:r%6
                ][pass];

                U checksum=0;

                Counts ignored{};

                auto start=Timer::now();

                if(m==0){

                    for(auto idx:perm){

                        const auto& v=cases[idx];

                        checksum+=U(
                            dist<false>(
                                x,plain,false,
                                v.s,v.t,ignored
                            )
                        );
                    }
                }
                else if(m==1){

                    for(auto idx:perm){

                        const auto& v=cases[idx];

                        checksum+=U(
                            optimized_dist<false>(
                                x,plain,false,
                                v.s,v.t,ignored
                            )
                        );
                    }
                }
                else{

                    for(auto idx:perm){

                        const auto& v=cases[idx];

                        checksum+=U(
                            optimized_dist<false>(
                                x,plain,true,
                                v.s,v.t,ignored
                            )
                        );
                    }
                }

                auto stop=Timer::now();

                check(
                    checksum==expectedSum,
                    "Timed checksum mismatch"
                );

                if(r<0)
                    continue;

                double ns=
                    std::chrono::duration<
                        double,std::nano
                    >(stop-start).count();

                double avg=ns/(1000.0*count);

                times[m].push_back(avg);

                rounds
                    <<groups[h]<<","
                    <<r<<","
                    <<pass<<","
                    <<methods[m]<<","
                    <<count<<","
                    <<ns<<","
                    <<avg<<","
                    <<checksum<<"\n";
            }

            if(r>=0){

                std::cout
                    <<"Round "
                    <<r+1<<"/"<<reps
                    <<" completed."
                    <<std::endl;
            }
        }

        for(int m=0;m<3;++m){

            const auto& t=times[m];

            double mean=
                std::accumulate(
                    t.begin(),t.end(),0.0
                )/t.size();

            double med=quant(t,0.5);

            double lo=*std::min_element(
                t.begin(),t.end()
            );

            double hi=*std::max_element(
                t.begin(),t.end()
            );

            double srcCalls=
                double(totals[m].src)/count;

            double dstCalls=
                double(totals[m].dst)/count;

            double overlayCalls=
                double(totals[m].overlay)/count;

            summary
                <<groups[h]<<","
                <<methods[m]<<","
                <<count<<","
                <<reps<<","
                <<mean<<","
                <<med<<","
                <<lo<<","
                <<hi<<","
                <<srcCalls<<","
                <<dstCalls<<","
                <<overlayCalls<<","
                <<srcCalls+dstCalls+overlayCalls<<","
                <<verifyCount<<","
                <<correct[m]<<","
                <<double(correct[m])/verifyCount
                <<",";

            if(h!=1)
                summary<<wrongLocal;

            summary<<",";

            if(h==2)
                summary<<witnesses;

            summary<<"\n";

            std::cout
                <<methods[m]
                <<" mean_us="<<mean
                <<" median_batch_us="<<med
                <<" verified="<<correct[m]
                <<"/"<<verifyCount
                <<std::endl;
        }

        summary.flush();
        rounds.flush();
        detail.flush();
    }

    summary.close();
    rounds.close();
    detail.close();
    structural.close();

    check(
        summary&&rounds&&detail&&structural,
        "CSV write failed"
    );

    std::cout
        <<"PASS. Experiment B v3 completed."
        <<std::endl;

    return 0;

}
}
int main(int argc,char** argv){
    try{return expb::run(argc,argv);}catch(const std::exception& e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}
}
