// Certify the assignment inequality for arbitrary lists on a fixed graph.
// c++ -std=c++17 -O3 toughness/check_insertion.cpp -o /tmp/assign
// for n in 1 2 3 4 5 6 7 8 9; do geng -q "$n" | /tmp/assign; done
// Set CLIQUE_TEST=1 for the stronger clique-separator test through order 8.
// A surviving branch is inconclusive. A zero last column certifies the run.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Mask = unsigned;
constexpr int N = 9, SIZE = 1 << N, LIMIT = 64;
constexpr int INF = 999;
int n;
const bool clique_test = std::getenv("CLIQUE_TEST") != nullptr;
Mask full, adj[N], reach[N][SIZE], neighbors[SIZE];
int components[SIZE];
Mask low(Mask x) { return x & -x; }
int size_of(Mask x) { return __builtin_popcount(x); }
int index_of(Mask x) { return __builtin_ctz(x); }
struct Bound { Mask set; int cost; };
struct Ends { Mask support, twice; };
std::vector<Ends> covers[SIZE];
std::vector<std::vector<Bound>> tests;
int lower[LIMIT][SIZE], upper[LIMIT][SIZE], depth;
long long inputs, easy, cases, nodes, failures;

Mask component(Mask x) {
    Mask seen = low(x), todo = seen;
    while (todo) {
        Mask add = adj[index_of(todo)] & x & ~seen;
        seen |= add;
        todo = (todo & (todo-1)) | add;
    }
    return seen;
}

// Every stored entry is realized by a cover. A subset of the possible
// covers suffices because we prove that at least one passes Hall's test.
void build() {
    for (int i = 0; i < n; ++i) {
        auto row = reach[i];
        Mask x = 1u << i;
        row[x] = x;
        for (Mask r = 1; r <= full; ++r) if (!(x & r)) {
            Mask ends = 0;
            for (Mask t = r; t; t &= t-1)
                if (row[(r ^ low(t)) | x] & adj[index_of(t)]) ends |= low(t);
            row[x | r] = ends;
        }
    }
    covers[0] = {{0,0}};
    for (Mask r = 1; r <= full; ++r) {
        auto &out = covers[r];
        out.clear();
        for (Mask a = r; a; a = (a-1) & r) if (a & low(r)) {
            Mask b = r ^ a;
            if (covers[b].empty()) continue;
            for (Mask t = a; t; t &= t-1) {
                Mask x = low(t);
                for (Mask z = reach[index_of(t)][a] & ~(x-1); z; z &= z-1) {
                    Mask y = low(z), pair = x | y;
                    for (auto e : covers[b]) {
                        if (neighbors[pair] & e.support) continue;
                        Ends next = {e.support | pair, e.twice | (x & y)};
                        bool skip = false;
                        for (auto old : out)
                            if (!(old.support & ~next.support) &&
                                !(old.twice & ~next.twice)) { skip = true; break; }
                        if (!skip) out.push_back(next);
                    }
                }
            }
        }
    }
}

// Impose rank(a) <= cost. Apply submodularity to a,t and
// subadditivity to a,t minus a. The parent arrays are unchanged.
bool impose(int d, Mask a, int cost) {
    if (d+1 >= LIMIT) std::abort();
    auto old = lower[d], next = lower[d+1], bound = upper[d+1];
    for (Mask t = 0; t <= full; ++t) {
        next[t] = std::max(old[t], old[t | a] - cost + old[t & a]);
        bound[t] = std::min(upper[d][t], upper[d][t & ~a] + cost);
        if (bound[t] < next[t]) return false;
    }
    return true;
}

// At a leaf all selected covers have a Hall obstruction. Try to
// refute the simultaneous bounds with elementary submodular squares.
bool propagate(int d) {
    auto need = lower[d], lim = upper[d];
    bool changed = true;
    while (changed) {
        changed = false;
        for (Mask s = 1; s <= full; ++s) {
            for (Mask t = s; t; t &= t-1) {
                Mask a = low(t), rest = s ^ a;
                int z = lim[rest] + lim[a];
                if (z < lim[s]) { lim[s] = z; changed = true; }
                if (need[s] > lim[s]) return false;
                if (lim[rest] > lim[s]) { lim[rest] = lim[s]; changed = true; }
                if (need[rest] > need[s]) { need[s] = need[rest]; changed = true; }
                for (Mask q = rest; q; q &= q-1) {
                    Mask b = low(q), x = s ^ b, y = rest ^ b;
                    int sum = lim[rest] + lim[x];
                    if (need[s] + need[y] > sum) return false;
                    if (sum - need[y] < lim[s]) { lim[s] = sum - need[y]; changed = true; }
                    if (sum - need[s] < lim[y]) { lim[y] = sum - need[s]; changed = true; }
                    int value = need[s] + need[y] - lim[x];
                    if (value > need[rest]) { need[rest] = value; changed = true; }
                }
            }
        }
        if (need[0] || lim[0] < 0) return false;
    }
    return true;
}

bool branch(int d) {
    ++nodes;
    depth = std::max(depth, d);
    auto need = lower[d], lim = upper[d];
    int best = SIZE + 1;
    const std::vector<Bound>* choice = nullptr;
    for (auto &options : tests) {
        int num = 0;
        bool done = false;
        for (auto o : options) {
            if (need[o.set] > o.cost) continue;
            if (lim[o.set] <= o.cost) { done = true; break; }
            if (++num >= best) break;
        }
        if (!done && num < best) {
            if (!num) return false;
            best = num;
            choice = &options;
        }
    }
    if (!choice) {
        if (!propagate(d)) return false;
        for (Mask t = full; t; t &= t-1) {
            Mask x = low(t);
            if (need[x] < lim[x] && lim[x] < INF) {
                if (impose(d, x, need[x]) && branch(d+1)) return true;
                int value = need[x]+1;
                for (Mask r = 1; r <= full; ++r)
                    if (r & x) need[r] = std::max(need[r], value);
                return branch(d);
            }
        }
        return true;
    }
    for (auto o : *choice) {
        if (need[o.set] > o.cost) continue;
        if (impose(d, o.set, o.cost) && branch(d+1)) return true;
    }
    return false;
}

void run(const std::string &graph) {
    std::fill(adj, adj+n, 0u);
    int k = 0;
    for (int j = 1; j < n; ++j) for (int i = 0; i < j; ++i, ++k) {
        if (((graph[1+k/6]-63) >> (5-k%6)) & 1) {
            adj[i] |= 1u << j;
            adj[j] |= 1u << i;
        }
    }
    ++inputs;
    for (Mask s = 1; s <= full; ++s) {
        components[s] = 1 + components[s ^ component(s)];
        neighbors[s] = neighbors[s ^ low(s)] | adj[index_of(s)];
        int z = clique_test ? (9*components[s]+2)/4 - size_of(neighbors[s] & ~s)
                            : 9*components[s]/2 - 2*size_of(neighbors[s] & ~s);
        for (Mask t = s; t; t &= t-1)
            z = std::max(z, lower[0][s ^ low(t)]);
        lower[0][s] = z;
    }
    build();
    // In the second mode run all smaller orders first. The component
    // elimination lemma reduces this case to an earlier order.
    if (clique_test) {
        for (Mask q = full; q;) {
            Mask c = component(q);
            q ^= c;
            bool hc = true;
            for (Mask t = c; t; t &= t-1)
                if ((reach[index_of(t)][c] | low(t)) != c) hc = false;
            if (hc) { ++easy; return; }
        }
    }
    tests.clear();
    for (auto e : covers[full]) {
        std::vector<Bound> choices;
        for (Mask t = e.support; t; t = (t-1) & e.support) {
            int c = size_of(t) + size_of(t & e.twice) - 1;
            if (c >= lower[0][t]) choices.push_back({t,c});
        }
        if (choices.empty()) { ++easy; return; }
        tests.push_back(choices);
    }
    ++cases;
    std::sort(tests.begin(), tests.end(),
              [](auto &a, auto &b) { return a.size() < b.size(); });
    std::fill(upper[0]+1, upper[0]+full+1, INF);
    if (branch(0)) {
        ++failures;
        std::cout << "UNRESOLVED " << graph << std::endl;
    }
}
} // namespace

int main() {
    std::string graph;
    while (std::cin >> graph) {
        int m = graph[0]-63;
        if (m < 1 || m > N || (n && n != m) ||
            graph.size() != 1u+(m*(m-1)/2+5)/6) return 2;
        n = m;
        full = (1u << n)-1;
        run(graph);
    }
    if (!inputs) return 2;
    std::cout << n << ' ' << inputs << ' ' << easy << ' ' << cases
              << ' ' << nodes << ' ' << depth << ' ' << failures << std::endl;
    return failures ? 1 : 0;
}
