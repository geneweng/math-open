// Audit the two-terminal conjecture on all connected interiors through order 10.
// Build with c++ -std=c++17 -O3 toughness/ports.cpp -o /tmp/ports
// Run for each n from 1 through 9 with geng -cq "$n" | /tmp/ports
// For order 10 use geng -cq -d2 10 | /tmp/ports (see endpoints.tex).
// Columns: interior order, inputs, two-terminal deletion survivors,
// nonempty maximal B tested, counterexamples.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <string>


using Mask = unsigned;
constexpr int LIMIT = 10;
constexpr int SIZE = 1 << LIMIT;
int n;
Mask full, nbr[LIMIT], ends[LIMIT][SIZE];
int cc[SIZE], size_of[SIZE];
std::uint64_t graphs, cut_ok, tests, failures;

int first(Mask x) { return __builtin_ctz(x); }
Mask bit(int i) { return 1u << i; }
Mask component(Mask S) {
    Mask seen = S & -S, pending = seen;
    while (pending) {
        const Mask extra = nbr[first(pending)] & S & ~seen;
        seen |= extra;
        pending = (pending & (pending-1)) | extra;
    }
    return seen;
}

// A is the union of the neighbors of surviving terminals in the interior.
// S is the remaining interior. Count components disjoint from A.
bool valid(Mask A, int removed) {
    for (Mask S=full; S; --S) {
        const int slack = 4*(n-size_of[S]+removed)+1;
        if (9*cc[S] <= slack) continue;
        Mask left = S & ~A;
        if (9*size_of[left] <= slack) continue;
        int score = 0;
        Mask rest = S;
        while (rest) {
            Mask C = component(rest);
            if (!(A & C)) score += 9;
            rest ^= C;
        }
        if (score > slack) return false;
    }
    return true;
}

void check(const std::string& line) {
    ++graphs;
    std::fill(nbr,nbr+n,0u);
    int k = 0;
    for (int j=1;j<n;++j) for(int i=0;i<j;++i,++k) {
        if (((line[1+k/6]-63)>>(5-k%6)) & 1) {
            nbr[i] |= bit(j);
            nbr[j] |= bit(i);
        }
    }
    // Deleting both terminals imposes a necessary test independent of A and B.
    for (Mask S=1; S<=full; ++S) {
        cc[S] = 1 + cc[S ^ component(S)];
        if (9*cc[S] > 4*(n-size_of[S])+9) return;
    }
    ++cut_ok;
    // ends[x][S] is the set of possible last vertices for paths starting at x
    // with vertex set exactly S.  Store only states with x in S.
    for (int x=0;x<n;++x) {
        Mask *dp = ends[x];
        dp[bit(x)] = bit(x);
        for (Mask Z=1; Z<=full; ++Z) if (!(Z & bit(x))) {
            Mask possible = 0;
            for (Mask tail=Z;tail;tail&=tail-1) {
                int y = first(tail);
                if (dp[(Z ^ bit(y)) | bit(x)] & nbr[y]) possible |= bit(y);
            }
            dp[Z|bit(x)] = possible;
        }
    }
    Mask forbidden[SIZE] = {};
    signed char memo[SIZE];
    std::fill(memo,memo+full+1,-1);
    for (Mask A=1;A<=full;++A) {
        forbidden[A] = forbidden[A & (A-1)] | ends[first(A)][full];
        Mask B = full ^ forbidden[A];
        if (!B) continue;
        ++tests;
        auto single = [&](Mask M) {
            if (memo[M]<0) memo[M] = valid(M,1);
            return memo[M] != 0;
        };
        if (single(A) && single(B) && valid(A|B,0)) {
            std::cout << "FAIL " << line << " A=" << A << " B=" << B << '\n';
            ++failures;
        }
    }
}

int main() {
    std::string line;
    while (std::getline(std::cin,line)) {
        if(line.empty() || line[0]<64 || line[0]>63+LIMIT) return 2;
        const int order = line[0]-63;
        if ((n && n!=order) || line.size()!=1u+(order*(order-1)/2+5)/6) return 2;
        if (!n) {
            n=order;
            full=bit(n)-1;
            for (Mask S=1;S<=full;++S) size_of[S]=__builtin_popcount(S);
        }
        check(line);
    }
    if (!graphs) return 2;
    std::cout << n << " " << graphs << " " << cut_ok << " " << tests << " " << failures << '\n';
    return failures ? 1 : 0;
}
