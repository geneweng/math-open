// Construct and independently check ordinary endpoint requests on graph6 input.
// c++ -O3 -std=c++17 toughness/check_requests.cpp -o /tmp/requests
// for n in 1 2 3 4 5 6 7 8 9; do geng -cq "$n" | /tmp/requests; done
// SHOW=1 prints the certificate for each graph as mask/quota pairs.
// Failure to find a certificate is reported as unresolved.
// CAPACITY=1 instead tests the private-leaf inequality on maximal bad vectors.
// GROUPED=1 searches for ordinary requests with budget ceil((score-1)/4).
// The grouped construction in capacity.tex uses this tighter local bound.
// MAXIMUM=1 requires the selected cover to contain a maximum matching.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Mask = unsigned;
constexpr int N = 14, Size = 1 << N, Depth = 64;
int n, count[Size], bound[Size], spare[Depth][Size];
Mask full, adj[N], neighbors[Size], reach[N][Size];
long long graphs, nodes, failures, selections, capacity_tests;
const bool capacity_mode = std::getenv("CAPACITY") != nullptr;
const bool grouped_mode = std::getenv("GROUPED") != nullptr;
const bool maximum_mode = std::getenv("MAXIMUM") != nullptr;
int matching[Size];
const int node_limit = grouped_mode ? 2000000 : 10000;
int max_requests, explored;
Mask low(Mask x) { return x & -x; }
int index_of(Mask x) { return __builtin_ctz(x); }
int size_of(Mask x) { return __builtin_popcount(x); }

Mask component(Mask x) {
    Mask seen = low(x), todo = seen;
    while (todo) {
        Mask extra = adj[index_of(todo)] & x & ~seen;
        seen |= extra;
        todo = (todo ^ low(todo)) | extra;
    }
    return seen;
}

// A vector in {0,1,2}^n is represented by its two level sets.
struct Ends { Mask support, twice; };
bool contains(Ends x, Ends y) {
    return !(y.support & ~x.support) && !(y.twice & ~x.twice);
}
std::vector<Ends> covers[Size], bad;
void add_maximal(std::vector<Ends>& out, Ends x) {
    for (Ends y : out) if (contains(y, x)) return;
    int i = 0;
    for (Ends y : out) if (!contains(x, y)) out[i++] = y;
    out.resize(i);
    out.push_back(x);
}

void build() {
    // reach[i][S] lists last vertices of paths on S with first vertex i.
    for (int i = 0; i < n; ++i) {
        Mask x = 1u << i;
        auto row = reach[i];
        row[x] = x;
        for (Mask r = 1; r <= full; ++r) if (!(r & x)) {
            Mask ends = 0;
            for (Mask t = r; t; t &= t-1)
                if (row[(r ^ low(t)) | x] & adj[index_of(t)]) ends |= low(t);
            row[r | x] = ends;
        }
    }
    covers[0] = {{0,0}};
    for (Mask r = 1; r <= full; ++r) {
        if (maximum_mode) {
            // Leave the first vertex unmatched or pair it with a neighbor.
            Mask rem = r ^ low(r);
            matching[r] = matching[rem];
            for (Mask v = rem & adj[index_of(r)]; v; v &= v-1)
                matching[r] = std::max(matching[r], 1 + matching[rem ^ low(v)]);
        }
        auto &out = covers[r];
        out.clear();
        for (Mask a = r; a; a = (a-1) & r) if (a & low(r)) {
            Mask b = r ^ a;
            // A path on a supports floor(|a|/2) independent edges.
            if (maximum_mode && matching[b] + size_of(a)/2 != matching[r])
                continue;
            for (Mask t = a; t; t &= t-1) {
                Mask x = low(t);
                for (Mask z = reach[index_of(t)][a] & ~(x-1); z; z &= z-1) {
                    Mask y = low(z);
                    for (auto e : covers[b]) {
                        if (neighbors[x | y] & e.support) continue;
                        Ends next{e.support | x | y, e.twice | (x & y)};
                        bool skip = false;
                        for (auto old : out) if (contains(next, old)) {
                            skip = true;
                            break;
                        }
                        if (!skip) out.push_back(next);
                    }
                }
            }
        }
    }
    // Compute maximal vectors that do not contain any stored cover.
    auto &all = covers[full];
    std::sort(all.begin(), all.end(), [](Ends x, Ends y) {
        return size_of(x.support) + size_of(x.twice) <
               size_of(y.support) + size_of(y.twice);
    });
    bad = {{full, full}};
    for (Ends e : all) {
        std::vector<Ends> next;
        for (Ends f : bad) {
            if (!contains(f, e)) { add_maximal(next, f); continue; }
            for (Mask t = e.support; t; t &= t-1) {
                Mask x = low(t);
                add_maximal(next, {f.support & ~(x & ~e.twice), f.twice & ~x});
            }
        }
        bad.swap(next);
    }
}

struct Request { Mask set; int quota, slack; };
struct Inequality { Mask set; int rhs; };
std::vector<Request> requests, chosen;
std::vector<std::vector<int>> options;
std::vector<std::vector<Inequality>> tests;
int demand(Request r, Mask u) {
    return std::max(0, size_of(r.set & u) - r.slack);
}
bool excluded(int depth, int i) {
    for (auto e : tests[i])
        if (bound[e.set] - spare[depth][e.set] > e.rhs) return true;
    return false;
}
bool use(int depth, Request r) {
    if (depth+1 >= Depth) std::abort();
    for (Mask u = 1; u <= full; ++u) {
        spare[depth+1][u] = spare[depth][u] - demand(r, u);
        if (spare[depth+1][u] < 0) return false;
    }
    return true;
}
bool branch(int depth) {
    if (++explored > node_limit) return false;
    ++nodes;
    int best = -1;
    for (int i = 0; i < static_cast<int>(bad.size()); ++i) {
        if (!excluded(depth, i) &&
            (best == -1 || options[i].size() < options[best].size())) best = i;
    }
    if (best == -1) return true;
    if (!spare[depth][full]) return false;
    for (int k : options[best]) {
        Request r = requests[k];
        if (r.quota > spare[depth][full] || !use(depth, r)) continue;
        chosen.push_back(r);
        if (branch(depth+1)) return true;
        chosen.pop_back();
        if (explored > node_limit) return false;
    }
    return false;
}

// This verification does not use the search's bad vectors or Hall tests.
bool all_selections(size_t i, Ends x) {
    if (i == chosen.size()) {
        ++selections;
        for (auto e : covers[full]) if (contains(x, e)) return true;
        return false;
    }
    auto r = chosen[i];
    for (Mask t = r.set; t; t = (t-1) & r.set)
        if (size_of(t) == r.quota &&
            !all_selections(i+1, {x.support | t, x.twice | (x.support & t)}))
            return false;
    return true;
}
bool verify() {
    for (auto r : chosen)
        if (!r.set || (r.set & ~full) || r.quota < 1 ||
            r.quota > size_of(r.set)) return false;
    for (Mask u = 0; u <= full; ++u) {
        int g = 0;
        for (auto r : chosen) g += std::max(0, r.quota - size_of(r.set & ~u));
        if (g > bound[u]) return false;
    }
    return all_selections(0, {0,0});
}

// Try two explicit families before the more expensive request search.
// A failed attempt has no effect on the fallback or the reported totals.
bool star_requests() {
    if (n < 3) return false;
    Mask leaves = 0;
    for (int i = 0; i < n; ++i)
        if (size_of(adj[i]) == 1) leaves |= 1u << i;
    if (size_of(full ^ leaves) > 2) return false;
    for (Mask v = full ^ leaves; v; v &= v-1) {
        Mask ordinary = adj[index_of(v)] & leaves;
        if (!ordinary || size_of(leaves ^ ordinary) > 1) continue;
        chosen = {{leaves, size_of(leaves), 0}};
        if (size_of(ordinary) > 1)
            chosen.push_back({ordinary, size_of(ordinary)-1, 1});
        long long before = selections;
        if (verify()) return true;
        chosen.clear();
        selections = before;
    }
    return false;
}

void report_requests(const std::string &graph) {
    max_requests = std::max(max_requests, static_cast<int>(chosen.size()));
    if (std::getenv("SHOW")) {
        std::cout << graph;
        for (auto r : chosen) std::cout << ' ' << r.set << '/' << r.quota;
        std::cout << '\n';
    }
}

void run(const std::string &graph) {
    std::fill(adj, adj+n, 0u);
    int b = 0;
    for (int j = 1; j < n; ++j) for (int i = 0; i < j; ++i, ++b)
        if (((graph[1+b/6]-63) >> (5-b%6)) & 1) {
            adj[i] |= 1u << j;
            adj[j] |= 1u << i;
        }
    ++graphs;
    for (Mask a = 1; a <= full; ++a) {
        neighbors[a] = neighbors[a ^ low(a)] | adj[index_of(a)];
        count[a] = 1 + count[a ^ component(a)];
        int boundary = size_of(neighbors[a] & ~a);
        int h = grouped_mode ? (9*count[a]+2)/4 - boundary
                             : 9*count[a]/2 - 2*boundary;
        for (Mask t = a; t; t &= t-1) h = std::max(h, bound[a ^ low(t)]);
        spare[0][a] = bound[a] = h;
    }
    build();
    if (capacity_mode) {
        for (auto f : bad) {
            ++capacity_tests;
            Mask finite = full ^ f.twice;
            bool witnessed = false;
            for (Mask u = finite; u; u = (u-1) & finite) {
                if (9*count[u] >= 4*(size_of(neighbors[u] & ~u)
                                     + size_of(f.support & u)) + 2) {
                    witnessed = true;
                    break;
                }
            }
            if (!witnessed) {
                ++failures;
                std::cout << "UNRESOLVED " << graph << ' ' << f.support
                          << ' ' << f.twice << std::endl;
            }
        }
        return;
    }
    chosen.clear();
    if (grouped_mode && maximum_mode && star_requests()) {
        report_requests(graph);
        return;
    }
    options.clear();
    tests.clear();
    requests.clear();
    explored = 0;
    for (Ends f : bad) {
        std::vector<Inequality> q;
        Mask finite = full ^ f.twice;
        for (Mask u = finite; u; u = (u-1) & finite) {
            int k = size_of(u & f.support);
            if (bound[u] > k) q.push_back({u,k});
        }
        tests.push_back(q);
        options.emplace_back();
    }
    std::vector<int> hits;
    for (Mask a = 1; a <= full; ++a) {
        for (int k = 1; k <= std::min(size_of(a), bound[a]); ++k) {
            Request r{a,k,size_of(a)-k};
            bool ok = true;
            for (Mask t = a; t; t = (t-1) & a)
                if (bound[t] < demand(r,t)) { ok = false; break; }
            if (!ok) break;
            int val = 0;
            for (size_t i = 0; i < bad.size(); ++i) {
                auto f = bad[i];
                if (size_of(a & ~f.twice) > r.slack) {
                    options[i].push_back(static_cast<int>(requests.size()));
                    if (size_of(a & ~f.support) > r.slack) ++val;
                }
            }
            hits.push_back(val);
            requests.push_back(r);
        }
    }
    for (auto &list : options)
        std::sort(list.begin(), list.end(), [&](int i, int j) {
            int x = hits[i]*requests[j].quota, y = hits[j]*requests[i].quota;
            if (x != y) return x > y;
            if (requests[i].quota != requests[j].quota)
                return requests[i].quota < requests[j].quota;
            return requests[i].slack > requests[j].slack;
        });
    if (!branch(0) || !verify()) {
        ++failures;
        std::cout << "UNRESOLVED " << graph << std::endl;
        return;
    }
    report_requests(graph);
}
} // namespace

int main() {
    if (capacity_mode && grouped_mode) return 2;
    std::string graph;
    while (std::cin >> graph) {
        int m = graph[0]-63;
        if (m < 1 || m > N || (n && n != m) ||
            graph.size() != 1u+(m*(m-1)/2+5)/6) return 2;
        n = m;
        full = (1u << n)-1;
        run(graph);
    }
    if (!graphs) return 2;
    if (capacity_mode) {
        std::cout << n << ' ' << graphs << ' ' << capacity_tests << ' '
                  << failures << std::endl;
        return failures ? 1 : 0;
    }
    std::cout << n << ' ' << graphs << ' ' << nodes << ' ' << selections
              << ' ' << max_requests << ' ' << failures << std::endl;
    return failures ? 1 : 0;
}
