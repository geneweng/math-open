// Check the three-neighborhood formulation in six_contacts.tex.
// c++ -O3 -std=c++17 toughness/check_six_contacts.cpp -o /tmp/six
// for n in 4 5 6 7 8 9 10; do geng -qC "$n" | /tmp/six; done
// Input is graph6, one order per run. Set LIST_SEEDS to print failed
// pair triples. Set AUDIT to verify them with a separate Hamilton DFS.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Mask = unsigned;
constexpr int N = 10, SIZE = 1 << N;
int n, order[SIZE], count[SIZE];
Mask full, adj[N+3], comp[SIZE], ends[N][SIZE];
Mask across[N][N][N];
std::vector<Mask> pairs;
unsigned long long inputs, interiors, seeds, extensions, failures, ears[4];
const bool list = std::getenv("LIST_SEEDS"), audit = std::getenv("AUDIT");
int first(Mask a) { return __builtin_ctz(a); }
Mask bit(int i) { return 1u << i; }
Mask low(Mask a) { return a & -a; }
std::string graph;

Mask component(Mask a) {
    Mask seen = low(a), todo = seen;
    while (todo) {
        Mask add = adj[first(todo)] & a & ~seen;
        seen |= add;
        todo = (todo & (todo-1)) | add;
    }
    return seen;
}

// Exactly the cut condition, including the empty remainder.
bool valid(Mask a, Mask b, Mask c) {
    for (Mask r = 0; r <= full; ++r) {
        int q = !(a & r) + !(b & r) + !(c & r);
        int slack = 13 + 4*(n-order[r]) - 9*(count[r]+q);
        if (slack < 0) return false;
        if (!q && slack < 3) {
            Mask targets = (a|b|c) & r;
            for (Mask t = r; t; t ^= comp[t])
                if (!(targets & ~comp[t])) return false;
        }
    }
    return true;
}

// Enumerate paths between two of the three additional marks independently.
bool visit(int v, Mask left) {
    if (!left) return v >= n;
    for (Mask t = left & adj[v]; t; t &= t-1)
        if (visit(first(t), left ^ low(t))) return true;
    return false;
}

bool direct(Mask a, Mask b, Mask c) {
    adj[n] = a;
    adj[n+1] = b;
    adj[n+2] = c;
    for (int v = 0; v < n; ++v) {
        adj[v] &= full;
        for (int j = n; j < n+3; ++j)
            if (adj[j] & bit(v)) adj[v] |= bit(j);
    }
    bool ok = false;
    for (int j = n; j < n+3 && !ok; ++j)
        ok = visit(j, (bit(n+3)-1) ^ bit(j));
    for (int v = 0; v < n; ++v) adj[v] &= full;
    return ok;
}

// across[x][y][u] lists v for which x-u and y-v, or x-v and
// y-u, are the ends of two disjoint paths spanning the interior.
// The two ends of an individual path may coincide for a singleton.
void table() {
    for (int x = 0; x < n; ++x) {
        Mask *d = ends[x];
        d[bit(x)] = bit(x);
        for (Mask z = 1; z <= full; ++z) if (!(z & bit(x))) {
            Mask e = 0;
            for (Mask t = z; t; t &= t-1)
                if (d[(z ^ low(t)) | bit(x)] & adj[first(t)]) e |= low(t);
            d[z | bit(x)] = e;
        }
    }
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        std::fill(across[i][j], across[i][j]+n, 0u);
    // Choose the side of the partition omitting vertex n-1.
    for (Mask s = 1; s <= full/2; ++s) {
        Mask r = full ^ s;
        for (Mask x = s; x; x &= x-1) {
            int i = first(x);
            Mask p = ends[i][s];
            if (!p) continue;
            for (Mask y = r; y; y &= y-1) {
                int j = first(y);
                Mask q = ends[j][r];
                if (!q) continue;
                for (Mask t = p; t; t &= t-1) {
                    across[i][j][first(t)] |= q;
                    across[j][i][first(t)] |= q;
                }
                for (Mask t = q; t; t &= t-1) {
                    across[i][j][first(t)] |= p;
                    across[j][i][first(t)] |= p;
                }
            }
        }
    }
}

Mask partners(Mask a, Mask b, Mask c) {
    Mask out = 0;
    for (Mask x = a; x; x &= x-1)
        for (Mask y = b; y; y &= y-1)
            for (Mask u = c; u; u &= u-1)
                out |= across[first(x)][first(y)][first(u)];
    return out;
}

bool paths(Mask a, Mask b, Mask c) {
    bool ok = (partners(a,b,c) & c) || (partners(a,c,b) & b)
           || (partners(b,c,a) & a);
    if (audit && ok != direct(a,b,c)) std::abort();
    return ok;
}

// Branch over additions in increasing order. Once paths exist, every
// superset has paths, even if some of the neighborhoods now overlap.
void grow(Mask a, Mask b, Mask c, Mask ma, Mask mb, Mask mc) {
    if (valid(a,b,c)) {
        ++failures;
        std::cout << "FAIL " << graph << ' ' << a << ' ' << b << ' ' << c << std::endl;
        return;
    }
    while (ma) {
        Mask i = low(ma);
        ma ^= i;
        if (!paths(a|i,b,c)) { ++extensions; grow(a|i,b,c,ma,mb,mc); }
    }
    while (mb) {
        Mask i = low(mb);
        mb ^= i;
        if (!paths(a,b|i,c)) { ++extensions; grow(a,b|i,c,0,mb,mc); }
    }
    while (mc) {
        Mask i = low(mc);
        mc ^= i;
        if (!paths(a,b,c|i)) { ++extensions; grow(a,b,c|i,0,0,mc); }
    }
}

void check() {
    ++inputs;
    std::fill(adj, adj+n, 0u);
    int k = 0;
    for (int j = 1; j < n; ++j) for (int i = 0; i < j; ++i, ++k) {
        if (((graph[1+k/6]-63) >> (5-k%6)) & 1) {
            adj[i] |= bit(j);
            adj[j] |= bit(i);
        }
    }
    for (Mask r = 1; r <= full; ++r) {
        comp[r] = component(r);
        count[r] = 1 + count[r ^ comp[r]];
        if (9*count[r] > 13+4*(n-order[r])) return;
    }
    ++interiors;
    table();
    if (n < 6) {
        for (Mask a = 1; a <= full; ++a)
            for (Mask b = a; b <= full; ++b)
                for (Mask c = b; c <= full; ++c)
                    if (valid(a,b,c) && !paths(a,b,c)) grow(a,b,c,0,0,0);
        return;
    }
    for (Mask a : pairs) for (Mask b : pairs) {
        if (b <= a || (a & b)) continue;
        // Discard any choice of a third pair containing a vertex
        // already sufficient to use a or b as middle neighborhood.
        Mask keep = full ^ (a | b);
        for (Mask t = keep; t; t &= t-1) {
            Mask v = low(t);
            if ((partners(a,v,b) & b) || (partners(b,v,a) & a)) keep ^= v;
        }
        for (Mask t = keep; t; t &= t-1) {
            Mask u = low(t);
            Mask allowed = (t ^ u) & ~partners(a,b,u);
            for (Mask rest = allowed; rest; rest &= rest-1) {
                Mask c = u | low(rest);
                if (c <= b) continue;
                if (paths(a,b,c)) std::abort();
                ++seeds;
                int e = 0;
                for (Mask pair : {a,b,c}) {
                    bool found = false;
                    for (Mask z = full ^ (a|b|c); z; z &= z-1)
                        if (adj[first(z)] == pair) found = true;
                    e += found;
                }
                ++ears[e];
                if (list) std::cerr << graph << ' ' << a << ' ' << b << ' ' << c << '\n';
                grow(a,b,c,full^a,full^b,full^c);
            }
        }
    }
}
} // namespace

int main() {
    while (std::cin >> graph) {
        int m = graph[0]-63;
        if (m < 4 || m > N || (n && n != m) ||
            graph.size() != 1u+(m*(m-1)/2+5)/6) return 2;
        if (!n) {
            n = m;
            full = bit(n)-1;
            for (Mask t = 1; t <= full; ++t) {
                order[t] = __builtin_popcount(t);
                if (order[t] == 2) pairs.push_back(t);
            }
        }
        check();
    }
    if (!inputs) return 2;
    std::cout << n << ' ' << inputs << ' ' << interiors << ' ' << seeds
              << ' ' << extensions << ' ' << failures << " |";
    for (auto e : ears) std::cout << ' ' << e;
    std::cout << '\n';
    return failures ? 1 : 0;
}
