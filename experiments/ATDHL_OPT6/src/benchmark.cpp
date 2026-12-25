#include <filesystem>
#include "landmarks.hpp"
#include <random>
#include <iomanip>
#include <string>
using namespace atdhl;

int main(int argc,char**argv)try{
    if(argc!=12)throw std::runtime_error("base index groups hubs queries rounds checks L seed cache smoke");
    unsigned n=std::stoul(argv[5]), rounds=std::stoul(argv[6]),checks=std::stoul(argv[7]),L=std::stoul(argv[8]);
    auto seed=std::stoull(argv[9]);
    if(!n||!rounds||checks>n||!L||L>64)throw std::invalid_argument("Invalid benchmark parameters");
    Graph g;Attributes attrs;load_base(argv[1],g,attrs);
    auto ix=FullIndex::load(argv[2]);
    KNNEngine eng(ix,g,attrs);
    bool smoke=std::stoi(argv[11])!=0;
    std::ofstream meta("setup.csv");
    meta<<"stage,status,wall_ms,file_bytes,vertices,parts,L,seed\n";
    auto prep=[&](const std::string& name,const std::string& path,auto task){
        bool existed=std::filesystem::exists(path);auto t=Timer::now();task();
        meta<<name<<','<<(existed?"load":"build")<<','<<elapsed(t)<<','<<std::filesystem::file_size(path)<<','<<g.n<<','<<ix.parts.size()<<','<<L<<','<<seed<<std::endl;
    };
    prep("groups",argv[3],[&](){eng.prepare_opt4(64,2,argv[3]);});
    prep("hubs",argv[4],[&](){eng.prepare_opt5_hubs(argv[4],40000000);});
    prep("landmarks",argv[10],[&](){eng.prepare_landmarks(L,argv[10]);});
    std::ofstream out("queries.csv"),diag("profile.csv");
    for(auto f:{&out,&diag})*f<<std::setprecision(12)<<"mask,k,round,method,query,source,ms,refined,expanded,hub_terms,boundary_probes,exact_calls,screened,pruned,hub_ms,early\n";
    // Recreate E1 source order independently for every mask/k.
    std::mt19937_64 rng(seed);std::uniform_int_distribution<Id> pick(0,g.n-1);
    std::vector<Id> src(n);for(auto&v:src)v=pick(rng);
    if(!smoke){
        std::ofstream graph("match.data");graph<<g.n<<" "<<g.edges.size()<<"\n";
        for(auto &e:g.edges)graph<<std::uint64_t(e.u)+1<<" "<<std::uint64_t(e.v)+1<<" "<<e.distance<<"\n";
        graph.close();if(!graph)throw std::runtime_error("Cannot create graph evidence");
        for(unsigned m:{0u,1u,3u}){
            std::ofstream objs("mask"+std::to_string(m)+".object");
            std::vector<Id> ids;
            for(Id i=0;i<ix.parts.size();++i){
                auto v=ix.eligible_in_partition(i,m,std::vector<float>(ix.categories,0),Fraction{0,1},attrs);
                ids.insert(ids.end(),v.begin(),v.end());
            }
            std::sort(ids.begin(),ids.end());objs<<ids.size()<<"\n";
            for(auto id:ids)objs<<std::uint64_t(id)+1<<"\n";
            objs.close();if(!objs)throw std::runtime_error("Cannot create object evidence");
        }
        for(int k:{5,20}){
            std::ofstream q("k"+std::to_string(k)+".qu");q<<n<<"\n";
            for(auto v:src)q<<std::uint64_t(v)+1<<" "<<k+1<<"\n";
            q.close();if(!q)throw std::runtime_error("Cannot create query evidence");
        }
    }
    for(auto [mask,k]:std::vector<std::pair<int,int>>{{3,20},{3,5},{1,20},{1,5},{0,20},{0,5}}){
        if(smoke && (mask!=3||k!=20))continue;
        KNNPredicate pred;pred.mask=mask;pred.minimum_quality.assign(ix.categories,0);
        auto call=[&](Id c,bool on,bool profile=false){
            eng.enable_landmarks(on);
            return eng.search_atdhl(c,k,pred,true,true,true,true,true,true,true,false,false,false,profile);
        };
        auto emit=[&](std::ostream& f,unsigned i,unsigned r,const char* method,const KNNStats& x){
            f<<mask<<','<<k<<','<<r<<','<<method<<','<<i<<','<<src[i]<<','<<x.elapsed_ms<<','<<x.partitions_refined<<','<<x.partitions_expanded<<','<<x.opt5_hub_terms<<','<<x.boundary_hub_probes<<','<<x.opt4_exact_candidate_calls<<','<<x.screened<<','<<x.pruned<<','<<x.opt5_hub_bound_ms<<','<<x.source_early_stop<<'\n';
        };
        std::vector<KNNResult> ref;ref.reserve(n);
        // One complete untimed warm-up per method, also supplies reference answers.
        for(auto v:src)ref.push_back(call(v,false));
        auto check=[&](unsigned i,const KNNResult& y){
            if(!KNNEngine::same_answers(ref[i],y))throw std::runtime_error("mismatch mask="+std::to_string(mask)+" k="+std::to_string(k)+" source="+std::to_string(src[i]));
        };
        for(unsigned i=0;i<n;++i)check(i,call(src[i],true));
        for(unsigned i=0;i<checks;++i)check(i,eng.search_ine(src[i],k,pred));
        std::cout<<"[PASS] mask="<<mask<<" k="<<k<<" paired="<<n<<" INE="<<checks<<std::endl;
        // Each method occupies each position twice, all six permutations.
        const char* names[]={"OPT5-H","OPT6-L","INE"};
        int order[][3]={{0,1,2},{1,0,2},{2,0,1},{2,1,0},{0,2,1},{1,2,0}};
        for(unsigned r=1;r<=rounds;++r){
            for(int j:order[(r-1)%6]){
                for(unsigned i=0;i<n;++i){
                    auto y=j==2?eng.search_ine(src[i],k,pred):call(src[i],j==1);
                    check(i,y);emit(out,i,r,names[j],y.stats);
                }
            }
            out.flush();std::cout<<"[ROUND] "<<r<<"/"<<rounds<<std::endl;
        }
        // Separate profiled pass. No cross-checking of old Hub bounds inside timers.
        for(bool on:{false,true})for(unsigned i=0;i<n;++i){
            auto y=call(src[i],on,true);check(i,y);emit(diag,i,0,on?"OPT6-L":"OPT5-H",y.stats);
        }
        diag.flush();
    }
    if(!out||!diag||!meta)throw std::runtime_error("result write failed");
    std::cout<<"[DONE] All requested workloads passed.\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
