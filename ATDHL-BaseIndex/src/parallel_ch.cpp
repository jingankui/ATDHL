#include "atdhl/parallel_ch.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
#include <unordered_set>
#include <iomanip>
#ifdef _MSC_VER
#include <intrin.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef ATDHL_ECHCONSP_SAFE_WINDOW
#define ATDHL_ECHCONSP_SAFE_WINDOW 1
#endif

namespace atdhl {
namespace {
using Clock = std::chrono::steady_clock;
using AdjMap = std::unordered_map<Id, Weight>;
using PairMap = std::unordered_map<std::uint64_t, Weight>;

double seconds_since(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}
void ensure(bool cond, const std::string& msg) {
    if (!cond) throw std::runtime_error(msg);
}
std::uint64_t pair_key(Id x, Id y) {
    if (x > y) std::swap(x, y);
    return (std::uint64_t(x) << 32) | std::uint64_t(y);
}
Id first_id(std::uint64_t k) { return Id(k >> 32); }
Id second_id(std::uint64_t k) { return Id(k); }
Weight safe_sum(Weight a, Weight b) {
    return (a >= INF || b >= INF || a > INF - b) ? INF : a + b;
}

struct Event {
    Weight w;
    Id u, v;
};

// A monotone 64-bit radix priority queue. All newly generated shortcuts
// have strictly greater weight than the edges processed in the current group
// because the road-network edge weights are strictly positive.
// Compared with a binary heap it avoids a log(queue_size) cost per insertion.
class RadixEvents {
    std::array<std::vector<Event>, 65> buckets_;
    Weight last_ = 0;
    std::uint64_t size_ = 0;
    Weight peek_cache_ = INF;
    bool peek_valid_ = false;

    static unsigned high_bit(Weight x) {
#ifdef _MSC_VER
#if defined(_M_X64) || defined(_M_ARM64)
        unsigned long bit = 0;
        _BitScanReverse64(&bit, x);
        return static_cast<unsigned>(bit) + 1;
#else
        unsigned long bit = 0;
        if (x >> 32) { _BitScanReverse(&bit, unsigned(x >> 32)); return unsigned(bit) + 33; }
        _BitScanReverse(&bit, unsigned(x)); return unsigned(bit) + 1;
#endif
#else
        return 64u - static_cast<unsigned>(__builtin_clzll(x));
#endif
    }
    unsigned bucket_id(Weight w) const {
        const Weight diff = w ^ last_;
        return diff == 0 ? 0u : high_bit(diff);
    }
    void prepare_min() {
        if (!buckets_[0].empty()) return;
        unsigned k = 1;
        while (k < buckets_.size() && buckets_[k].empty()) ++k;
        ensure(k < buckets_.size(), "RadixEvents is empty");
        Weight least = INF;
        for (const Event& e : buckets_[k]) least = std::min(least, e.w);
        last_ = least;
        std::vector<Event> moved;
        moved.swap(buckets_[k]);
        for (const Event& e : moved) buckets_[bucket_id(e.w)].push_back(e);
    }
public:
    void push(const Event& e) {
        ensure(e.w >= last_ && e.w < INF, "RadixEvents: non-monotone/invalid weight w=" + std::to_string(e.w) + " last=" + std::to_string(last_));
        buckets_[bucket_id(e.w)].push_back(e);
        if (peek_valid_) peek_cache_ = std::min(peek_cache_, e.w);
        ++size_;
    }
    bool empty() const { return size_ == 0; }
    std::uint64_t size() const { return size_; }
    // Non-mutating peek: unlike the usual radix-heap top(), this must NOT
    // advance last_ to the next unselected event. A safe multi-weight window
    // may generate a new candidate before that event.
    Weight peek_min_weight() {
        ensure(size_ != 0, "RadixEvents is empty");
        if (!buckets_[0].empty()) return last_;
        if (peek_valid_) return peek_cache_;
        for (unsigned i = 1; i < buckets_.size(); ++i) {
            if (buckets_[i].empty()) continue;
            Weight result = INF;
            for (const Event& e : buckets_[i]) result = std::min(result, e.w);
            peek_cache_ = result;
            peek_valid_ = true;
            return result;
        }
        throw std::runtime_error("RadixEvents lost elements");
    }
    Event pop() {
        prepare_min();
        Event e = buckets_[0].back();
        buckets_[0].pop_back();
        peek_valid_ = false;
        --size_;
        return e;
    }
};

struct ThreadCandidates {
    PairMap minima;
    std::uint64_t raw_pairs = 0;
};

// [34]-inspired dynamic edge-difference surrogate for a *fixed* order.
// The original [34] uses witness-based simulated contraction and additional
// calibrated priority terms; this reproducible and relatively inexpensive
// variant uses topological min-plus fill. It is NOT an exact reimplementation.
struct DynamicRankItem {
    std::int64_t priority;
    Id v;
    std::uint64_t stamp;
};
struct DynamicRankGreater {
    bool operator()(const DynamicRankItem& a,const DynamicRankItem& b)const {
        if(a.priority!=b.priority)return a.priority>b.priority;
        return a.v>b.v;
    }
};

std::vector<Id> make_dynamic_ed_ranks(const Graph& g) {
    const Id n=g.n;
    std::vector<std::unordered_set<Id>> live(n);
    for(Id v=0;v<n;++v) {
        const auto lo=g.row_ptr[v],hi=g.row_ptr[v+1];
        live[v].reserve(std::size_t(hi-lo)+2);
        for(auto e=lo;e<hi;++e) live[v].insert(g.col_idx[std::size_t(e)]);
    }
    std::vector<char> removed(n,0);
    std::vector<std::uint32_t> deleted(n,0),level(n,0);
    std::vector<std::uint64_t> stamp(n,0);
    std::priority_queue<DynamicRankItem,std::vector<DynamicRankItem>,DynamicRankGreater> pq;

    auto priority=[&](Id v)->std::int64_t {
        // All edges in 'live' are between currently uncontracted vertices.
        const auto& nbr=live[v];
        const std::int64_t deg=std::int64_t(nbr.size());
        std::int64_t missing=deg*(deg-1)/2;
        for(Id a:nbr)for(Id b:nbr)if(a<b && live[a].find(b)!=live[a].end())--missing;
        // Relative coefficients are *explicit design choices* for this proxy.
        // E: topological edge difference; D: deleted neighbors; L: level.
        return 16*(missing-deg)+8*std::int64_t(deleted[v])
             +2*std::int64_t(level[v]);
    };
    auto refresh=[&](Id v) {
        if(!removed[v]) {
            ++stamp[v];
            pq.push({priority(v),v,stamp[v]});
        }
    };
    for(Id v=0;v<n;++v)refresh(v);
    std::vector<Id> rank(n,0);
    auto t0=Clock::now(),last_progress=t0;
    std::uint64_t fill_insertions=0;
    for(Id step=0;step<n;++step) {
        Id v=Id(-1);
        while(!pq.empty()) {
            const auto top=pq.top();pq.pop();
            if(removed[top.v] || top.stamp!=stamp[top.v])continue;
            const auto current=priority(top.v);
            if(current!=top.priority) {refresh(top.v);continue;}
            v=top.v;break;
        }
        ensure(v!=Id(-1),"Dynamic ED ranking ran out of vertices");
        rank[v]=step;
        removed[v]=1;
        std::vector<Id> nbr(live[v].begin(),live[v].end());
        // CH ordering simulation: fill the surviving neighborhood.
        for(std::size_t i=0;i<nbr.size();++i) {
            const Id a=nbr[i];
            for(std::size_t j=i+1;j<nbr.size();++j) {
                const Id b=nbr[j];
                if(live[a].insert(b).second) {
                    live[b].insert(a);
                    ++fill_insertions;
                }
            }
        }
        for(Id u:nbr) {
            live[u].erase(v);
            ++deleted[u];
            level[u]=std::max(level[u],level[v]+1);
        }
        live[v].clear();
        // Only locally affected priorities are eagerly updated.
        for(Id u:nbr) refresh(u);
        if(seconds_since(last_progress)>=5.0) {
            std::cerr<<"[CH-ORDER dynamic-ed] contracted="<<(step+1)<<"/"<<n
                     <<" fill_edges="<<fill_insertions
                     <<" queue="<<pq.size()
                     <<" elapsed_s="<<seconds_since(t0)<<"\n";
            last_progress=Clock::now();
        }
    }
    std::cerr<<"[CH-ORDER dynamic-ed] completed: fill_edges="<<fill_insertions
             <<" order_s="<<seconds_since(t0)<<"\n";
    return rank;
}

}  // namespace

std::vector<Id> load_ch_order_file(const Graph& g,const std::string& path) {
    std::ifstream in(path);
    ensure(bool(in),"Cannot open CH rank file: "+path);
    std::unordered_map<Id,std::uint64_t> by_original;
    Id original;std::uint64_t rank;
    while(in>>original>>rank) {
        ensure(by_original.emplace(original,rank).second,
               "Duplicate original vertex ID in CH rank file: "+std::to_string(original));
    }
    ensure(in.eof(),"Invalid row in CH rank file: "+path);
    ensure(g.original_ids.size()==g.n,"Graph has no original-ID map");
    std::vector<std::pair<std::uint64_t,Id>> entries;entries.reserve(g.n);
    for(Id v=0;v<g.n;++v) {
        // Graph::original_ids already stores the original DIMACS ID.
        const Id dimacs=g.original_ids[v];
        auto it=by_original.find(dimacs);
        ensure(it!=by_original.end(),"CH rank missing DIMACS vertex "+std::to_string(dimacs));
        entries.emplace_back(it->second,v);
    }
    std::sort(entries.begin(),entries.end());
    for(std::size_t i=1;i<entries.size();++i)
        ensure(entries[i].first!=entries[i-1].first,"Duplicate external CH rank");
    std::vector<Id> result(g.n);
    for(std::size_t i=0;i<entries.size();++i)result[entries[i].second]=Id(i);
    return result;
}

CHMetrics ParallelECH::build(const Graph& g, unsigned threads, bool use_time,
                             const CHOrderConfig& order_config) {
    ensure(g.n > 0, "Cannot build CH for empty graph");
    ensure(!use_time || g.has_time, "No time weights supplied for CH");
    n_ = g.n;
    CHMetrics metrics;
    metrics.threads_requested = std::max(1u, threads);
#ifdef _OPENMP
    const unsigned usable_threads = std::min<unsigned>(
        metrics.threads_requested, std::max(1, omp_get_num_procs()));
    metrics.threads_effective = usable_threads;
    omp_set_dynamic(0);
    omp_set_num_threads(static_cast<int>(usable_threads));
#else
    const unsigned usable_threads = 1;
    metrics.threads_effective = 1;
    if (threads > 1) std::cerr << "[ECHCons-P] WARNING: compiled without OpenMP.\n";
#endif

    // Phase 1: all modes provide the same full permutation rank_[v].
    // These rankings are fixed during ECHCons-P, but dynamic-ed *computes* its
    // fixed order using simulated dynamic node elimination.
    const auto sort_start=Clock::now();
    metrics.order_method=order_config.method;
    if (order_config.method == "dynamic-ed") {
        rank_ = make_dynamic_ed_ranks(g);
    } else if (order_config.method == "external") {
        ensure(order_config.external_rank.size()==n_,"Bad external rank length");
        rank_=order_config.external_rank;
        std::vector<std::uint8_t> seen(n_,0);
        for(const Id rank:rank_){
            ensure(rank<n_ && !seen[rank],"External rank must be a permutation");
            seen[rank]=1;
        }
    } else if (order_config.method == "static") {
    const auto& rp = g.row_ptr;
    ensure(rp.size() == std::size_t(n_) + 1, "Missing original CSR");
    std::vector<std::uint64_t> fill(n_, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 512) if(n_ > 8192)
#endif
    for (std::int64_t vv = 0; vv < static_cast<std::int64_t>(n_); ++vv) {
        const Id v = Id(vv);
        const auto degree = rp[v + 1] - rp[v];
        const std::uint64_t total = degree * (degree - 1) / 2;
        std::uint64_t existing = 0;
        for (auto i = rp[v]; i < rp[v + 1]; ++i) {
            Id a = g.col_idx[std::size_t(i)];
            for (auto j = i + 1; j < rp[v + 1]; ++j) {
                Id b = g.col_idx[std::size_t(j)];
                Id lookup = a, target = b;
                if (rp[a + 1] - rp[a] > rp[b + 1] - rp[b]) {
                    lookup = b; target = a;
                }
                if (std::binary_search(
                    g.col_idx.begin() + std::ptrdiff_t(rp[lookup]),
                    g.col_idx.begin() + std::ptrdiff_t(rp[lookup + 1]), target)) ++existing;
            }
        }
        fill[v] = total - existing;
    }
    std::vector<Id> order(n_);
    std::iota(order.begin(), order.end(), Id(0));
    std::sort(order.begin(), order.end(), [&](Id a, Id b) {
        const auto da = rp[a + 1] - rp[a], db = rp[b + 1] - rp[b];
        if (da != db) return da < db;
        if (fill[a] != fill[b]) return fill[a] < fill[b];
        return a < b;
    });
    rank_.resize(n_);
    for (Id pos = 0; pos < n_; ++pos) rank_[order[pos]] = pos;
    std::vector<std::uint64_t>().swap(fill);
    std::vector<Id>().swap(order);

    } else {
        throw std::runtime_error("Unknown CH ordering mode: "+order_config.method);
    }
    metrics.ranking_seconds=seconds_since(sort_start);

    // Phase 2: ECHCons edge-centric construction.
    // processed: partial optimal subgraph G' of the original paper.
    // pending: one current best weight per pair in P (and a radix-event queue
    // with stale events lazily discarded).
    // Thread workers do ONLY read-only traversals of processed and write
    // thread-local minima. All updates to pending happen on the main thread.
    const auto build_start = Clock::now();
    std::vector<AdjMap> processed(n_);
    PairMap pending;
    pending.reserve(g.edges.size() * 2 + 1);
    RadixEvents events;
    for (const Edge& e : g.edges) {
        Weight w = use_time ? e.time : e.distance;
        ensure(w > 0 && w < INF, "CH requires positive finite edge weights");
        const auto k = pair_key(e.u, e.v);
        auto it = pending.find(k);
        if (it == pending.end()) {
            pending.emplace(k, w);
            events.push({w, e.u, e.v});
        } else if (w < it->second) {
            it->second = w;
            events.push({w, e.u, e.v});
        }
    }

    // Smallest weight among the already-processed UPWARD neighbors of each
    // vertex, needed for the safe conservative ECHCons-P* window.
    std::vector<Weight> minimum_up(n_, INF);
    std::vector<Event> selected;
    std::unordered_map<Id, std::vector<Id>> fresh_up;
    std::vector<Id> changed;
    std::vector<ThreadCandidates> thread_candidates(usable_threads);
    auto report_start = Clock::now();
    std::uint64_t optimal_pairs = 0;

    while (!events.empty()) {
        selected.clear();
        Weight first_weight = INF;
        Weight psi = INF;

        // Safe window: collect edges with weight w < psi. New shortcuts
        // created by any selected e=(v,u) have weight at least
        // w + min(minimum_up[v], first_weight), which is >= psi.
        // With this strictly conservative inequality no shortcut produced
        // by this window can invalidate an edge selected in the same window.
        // This is a correctness-preserving form of the lower-bound idea in
        // ECHCons-P* (Algorithm 4), while using Algorithm 3's operator.
        while (!events.empty() && events.peek_min_weight() < psi) {
            Event e = events.pop();
            const auto k = pair_key(e.u, e.v);
            auto it = pending.find(k);
            if (it == pending.end() || it->second != e.w) continue;  // stale event
            pending.erase(it);
            if (first_weight == INF) first_weight = e.w;
            const Id lo = rank_[e.u] < rank_[e.v] ? e.u : e.v;
#if ATDHL_ECHCONSP_SAFE_WINDOW
            const Weight least_neighbor = std::min(minimum_up[lo], first_weight);
            psi = std::min(psi, safe_sum(e.w, least_neighbor));
#else
            // Pure Algorithm 3: one weight class per parallel group.
            psi = safe_sum(first_weight, Weight(1));
#endif
            selected.push_back(e);
        }
        if (selected.empty()) continue;
        ++metrics.batches;

        fresh_up.clear();
        for (const Event& e : selected) {
            // Each pair enters processed only once; the pending minimum
            // is already optimal at the time it is popped.
            ensure(processed[e.u].find(e.v) == processed[e.u].end(),
                   "Repeated processed pair: edge-order invariant broken");
            processed[e.u].emplace(e.v, e.w);
            processed[e.v].emplace(e.u, e.w);
            ++optimal_pairs;
            const Id lo = rank_[e.u] < rank_[e.v] ? e.u : e.v;
            const Id hi = lo == e.u ? e.v : e.u;
            minimum_up[lo] = std::min(minimum_up[lo], e.w);
            fresh_up[lo].push_back(hi);
        }
        changed.clear();
        changed.reserve(fresh_up.size());
        for (const auto& kv : fresh_up) changed.push_back(kv.first);
        std::sort(changed.begin(), changed.end());

        for (ThreadCandidates& t : thread_candidates) {
            t.minima.clear();
            t.raw_pairs = 0;
        }
        // The graph is READ-ONLY during this region. Each worker aggregates
        // one minimum candidate per endpoint pair to prevent giant duplicate
        // vectors and a costly global sort (the previous implementation).
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8) if(changed.size() >= 2 * usable_threads)
#endif
        for (std::int64_t ii = 0; ii < std::int64_t(changed.size()); ++ii) {
            const Id v = changed[std::size_t(ii)];
            const auto& fresh = fresh_up.at(v);
#ifdef _OPENMP
            const unsigned worker = static_cast<unsigned>(omp_get_thread_num());
#else
            const unsigned worker = 0;
#endif
            ThreadCandidates& buffer = thread_candidates[worker];
            const auto& neighbors = processed[v];
            for (Id u : fresh) {
                const Weight uv = neighbors.at(u);
                const auto& u_adj = processed[u];
                for (const auto& zw : neighbors) {
                    const Id z = zw.first;
                    if (z == u || rank_[z] <= rank_[v]) continue;
                    if (u_adj.find(z) != u_adj.end()) continue;
                    const Weight candidate = safe_sum(uv, zw.second);
                    if (candidate >= INF) continue;
                    ++buffer.raw_pairs;
                    const auto k = pair_key(u, z);
                    auto at = buffer.minima.find(k);
                    if (at == buffer.minima.end()) buffer.minima.emplace(k, candidate);
                    else if (candidate < at->second) at->second = candidate;
                }
            }
        }

        // SERIAL commit, faithfully preserving ECHCons-P's collision rule.
        // Each event is an immutable snapshot; a better pending weight makes
        // the old event stale, never requiring arbitrary heap deletion.
        for (ThreadCandidates& buffer : thread_candidates) {
            metrics.shortcut_candidates += buffer.raw_pairs;
            for (const auto& kw : buffer.minima) {
                const Id a = first_id(kw.first), b = second_id(kw.first);
                if (processed[a].find(b) != processed[a].end()) continue;
                auto at = pending.find(kw.first);
                if (at == pending.end()) {
                    pending.emplace(kw.first, kw.second);
                    events.push({kw.second, a, b});
                    ++metrics.shortcuts_committed;
                } else if (kw.second < at->second) {
                    at->second = kw.second;
                    events.push({kw.second, a, b});
                    ++metrics.shortcuts_committed;
                }
            }
        }

        if (seconds_since(report_start) >= 5.0) {
            std::cerr << "[ECHCons-P] elapsed=" << seconds_since(build_start)
                      << "s, groups=" << metrics.batches
                      << ", optimal_pairs=" << optimal_pairs
                      << ", pending=" << pending.size()
                      << ", events=" << events.size()
                      << ", candidates=" << metrics.shortcut_candidates
                      << ", relaxations=" << metrics.shortcuts_committed << "\n";
            report_start = Clock::now();
        }
    }
    metrics.construction_seconds = seconds_since(build_start);

    // Phase 3: pack one upward directed arc per undirected optimal CH edge.
    const auto pack_start = Clock::now();
    row_ptr_.assign(std::size_t(n_) + 1, 0);
    for (Id v = 0; v < n_; ++v) {
        for (const auto& e : processed[v]) {
            if (rank_[e.first] > rank_[v]) ++row_ptr_[std::size_t(v) + 1];
        }
    }
    for (std::size_t i = 1; i < row_ptr_.size(); ++i) row_ptr_[i] += row_ptr_[i - 1];
    col_idx_.resize(row_ptr_.back());
    weights_.resize(row_ptr_.back());
    for (Id v = 0; v < n_; ++v) {
        std::vector<std::pair<Id, Weight>> up;
        up.reserve(processed[v].size());
        for (const auto& e : processed[v])
            if (rank_[e.first] > rank_[v]) up.emplace_back(e.first, e.second);
        std::sort(up.begin(), up.end());
        auto pos = row_ptr_[v];
        for (const auto& e : up) {
            col_idx_[std::size_t(pos)] = e.first;
            weights_[std::size_t(pos)] = e.second;
            ++pos;
        }
    }
    metrics.final_undirected_edges = optimal_pairs;
    metrics.pack_seconds = seconds_since(pack_start);
    metrics.index_bytes = storage_bytes();
    return metrics;
}

Weight ParallelECH::query(Id s, Id t) const {
    ensure(s < n_ && t < n_, "CH query ID out of bounds");
    if (s == t) return Weight(0);
    using Item = std::pair<Weight, Id>;
    auto upward = [&](Id start) {
        std::unordered_map<Id, Weight> dist;
        dist.reserve(128);
        dist[start] = 0;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
        pq.push({0, start});
        while (!pq.empty()) {
            auto item = pq.top(); pq.pop();
            const Weight du = item.first;
            const Id u = item.second;
            auto it = dist.find(u);
            if (it == dist.end() || it->second != du) continue;
            for (auto k = row_ptr_[u]; k < row_ptr_[u + 1]; ++k) {
                const Id v = col_idx_[std::size_t(k)];
                const Weight w = weights_[std::size_t(k)];
                const Weight nd = safe_sum(du, w);
                auto prev = dist.find(v);
                if (nd < INF && (prev == dist.end() || nd < prev->second)) {
                    dist[v] = nd;
                    pq.push({nd, v});
                }
            }
        }
        return dist;
    };
    auto x = upward(s), y = upward(t);
    if (x.size() > y.size()) x.swap(y);
    Weight answer = INF;
    for (const auto& kv : x) {
        auto at = y.find(kv.first);
        if (at != y.end()) answer = std::min(answer, safe_sum(kv.second, at->second));
    }
    return answer;
}

void ParallelECH::save(const std::string& file) const {
    std::ofstream f(file, std::ios::binary);
    ensure(bool(f), "Cannot save CH index");
    f.write("ATDHECH1", 8);
    const std::uint32_t version = 1;
    const std::uint64_t arcs = col_idx_.size();
    f.write(reinterpret_cast<const char*>(&version), sizeof(version));
    f.write(reinterpret_cast<const char*>(&n_), sizeof(n_));
    f.write(reinterpret_cast<const char*>(&arcs), sizeof(arcs));
    f.write(reinterpret_cast<const char*>(rank_.data()),
            std::streamsize(rank_.size() * sizeof(Id)));
    f.write(reinterpret_cast<const char*>(row_ptr_.data()),
            std::streamsize(row_ptr_.size() * sizeof(std::uint64_t)));
    f.write(reinterpret_cast<const char*>(col_idx_.data()),
            std::streamsize(col_idx_.size() * sizeof(Id)));
    f.write(reinterpret_cast<const char*>(weights_.data()),
            std::streamsize(weights_.size() * sizeof(Weight)));
    ensure(bool(f), "CH binary write failed");
}

void ParallelECH::load(const std::string& file) {
    std::ifstream f(file, std::ios::binary);
    ensure(bool(f), "Cannot read CH index");
    char magic[8];
    f.read(magic, 8);
    ensure(std::memcmp(magic, "ATDHECH1", 8) == 0, "Bad CH header");
    std::uint32_t version = 0;
    std::uint64_t arcs = 0;
    f.read(reinterpret_cast<char*>(&version), sizeof(version));
    ensure(version == 1, "Bad CH version");
    f.read(reinterpret_cast<char*>(&n_), sizeof(n_));
    f.read(reinterpret_cast<char*>(&arcs), sizeof(arcs));
    rank_.resize(n_);
    row_ptr_.resize(std::size_t(n_) + 1);
    col_idx_.resize(std::size_t(arcs));
    weights_.resize(std::size_t(arcs));
    f.read(reinterpret_cast<char*>(rank_.data()),
           std::streamsize(rank_.size() * sizeof(Id)));
    f.read(reinterpret_cast<char*>(row_ptr_.data()),
           std::streamsize(row_ptr_.size() * sizeof(std::uint64_t)));
    f.read(reinterpret_cast<char*>(col_idx_.data()),
           std::streamsize(col_idx_.size() * sizeof(Id)));
    f.read(reinterpret_cast<char*>(weights_.data()),
           std::streamsize(weights_.size() * sizeof(Weight)));
    ensure(bool(f) && row_ptr_.back() == arcs, "CH truncated/corrupt");
}

std::string CHMetrics::to_json() const {
    std::ostringstream ss;
    ss << "{\"order_method\":\""<<order_method<<"\",\"ranking_seconds\":" << ranking_seconds
       << ",\"construction_seconds\":" << construction_seconds
       << ",\"pack_seconds\":" << pack_seconds
       << ",\"save_seconds\":" << save_seconds
       << ",\"validation_seconds\":" << validation_seconds
       << ",\"batches\":" << batches
       << ",\"shortcut_candidates\":" << shortcut_candidates
       << ",\"shortcut_relaxations\":" << shortcuts_committed
       << ",\"final_undirected_edges\":" << final_undirected_edges
       << ",\"index_bytes\":" << index_bytes
       << ",\"threads_requested\":" << threads_requested
       << ",\"threads_effective\":" << threads_effective
       << ",\"verified_pairs\":" << verified_pairs
       << ",\"query_bench_pairs\":" << query_bench_pairs
       << ",\"query_bench_seconds\":" << query_bench_seconds << "}";
    return ss.str();
}

double benchmark_ch_queries(const Graph& g, const ParallelECH& ch,
                            std::uint32_t pairs, std::uint64_t seed) {
    if(pairs==0)return 0.;
    std::mt19937_64 rng(seed ^ UINT64_C(0x243f6a8885a308d3));
    std::uniform_int_distribution<Id> pick(0,g.n-1);
    std::vector<std::pair<Id,Id>> queries;queries.reserve(pairs);
    for(std::uint32_t i=0;i<pairs;++i)queries.emplace_back(pick(rng),pick(rng));
    volatile Weight checksum=0;
    for(std::size_t i=0;i<std::min<std::size_t>(queries.size(),32);++i)
        checksum=checksum^ch.query(queries[i].first,queries[i].second);
    const auto start=Clock::now();
    for(const auto& query:queries) checksum=checksum^ch.query(query.first,query.second);
    const auto duration=seconds_since(start);
    (void)checksum;
    return duration;
}

static Weight dijkstra_weighted(const Graph& g, Id s, Id t, bool time_weight) {
    std::vector<Weight> dist(g.n, INF);
    using Item = std::pair<Weight, Id>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
    const auto& weights = time_weight ? g.time_w : g.dist_w;
    dist[s] = 0;
    pq.push({0, s});
    while (!pq.empty()) {
        const auto item = pq.top(); pq.pop();
        const Weight d = item.first;
        const Id u = item.second;
        if (d != dist[u]) continue;
        if (u == t) return d;
        for (auto i = g.row_ptr[u]; i < g.row_ptr[u + 1]; ++i) {
            const Id v = g.col_idx[std::size_t(i)];
            const Weight nd = safe_sum(d, weights[std::size_t(i)]);
            if (nd < dist[v]) {
                dist[v] = nd;
                pq.push({nd, v});
            }
        }
    }
    return INF;
}

std::uint32_t verify_ch(const Graph& g, const ParallelECH& ch,
                        std::uint32_t pairs, std::uint64_t seed, bool time_weight) {
    ensure(ch.size() == g.n, "CH and graph size differ");
    std::mt19937_64 rng(seed ^ UINT64_C(0x9e3779b97f4a7c15));
    std::uniform_int_distribution<Id> choose(0, g.n - 1);
    for (std::uint32_t i = 0; i < pairs; ++i) {
        const Id s = choose(rng), t = choose(rng);
        const Weight exact = dijkstra_weighted(g, s, t, time_weight);
        const Weight answer = ch.query(s, t);
        if (exact != answer) {
            throw std::runtime_error(
                "CH verification FAILED pair=" + std::to_string(s) + "," +
                std::to_string(t) + " Dijkstra=" + std::to_string(exact) +
                " CH=" + std::to_string(answer));
        }
    }
    return pairs;
}

} // namespace atdhl
