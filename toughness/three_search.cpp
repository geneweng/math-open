// Exhaustive extension of a spanning cycle cover under the cut bound.
// Build with c++ -std=c++17 -O3 toughness/three_search.cpp -lnauty -o /tmp/three_search
// Run /tmp/three_search 3 3 3 3 3 to start at five disjoint triangles.
#include <nauty/nauty.h>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using Mask = unsigned;
constexpr int MAX_ORDER = 22;
int n;
Mask full, adj[MAX_ORDER+2];
unsigned long long nodes, duplicates, by_paths, by_cut, blocked, fewer;
int cycles;
Mask base[MAX_ORDER], group[MAX_ORDER];
std::unordered_set<std::string> seen;
int first(Mask bits) { return __builtin_ctz(bits); }
int size(Mask bits) { return __builtin_popcount(bits); }
Mask mask_of(int i) { return 1u << i; }

void toggle(int i, int j) {
    adj[i] ^= mask_of(j);
    adj[j] ^= mask_of(i);
}

std::string canonical() {
    static DEFAULTOPTIONS_GRAPH(options);
    options.getcanon = TRUE;
    graph input[MAX_ORDER], canon[MAX_ORDER];
    int lab[MAX_ORDER], ptn[MAX_ORDER], orbits[MAX_ORDER];
    statsblk stats;
    EMPTYGRAPH(input,1,n);
    for (int i=0; i<n; ++i)
        for (Mask t=adj[i]; t; t&=t-1) ADDONEARC(input,i,first(t),1);
    densenauty(input,lab,ptn,orbits,&options,&stats,1,n,canon);
    return std::string(reinterpret_cast<const char*>(canon), n*sizeof(graph));
}

// Every newly created two-path cover must use the edge just added.
// Close such a cover to a cycle with two universal vertices and cut
// the new edge to obtain a spanning path with prescribed ends.
std::vector<Mask> tried;
std::vector<Mask> touched;
Mask ext[MAX_ORDER+2];
int target;
bool extend(Mask rest,int end) {
    if (!rest) return ext[end]&mask_of(target);
    if (tried[rest]&mask_of(end)) return false;
    if (!tried[rest]) touched.push_back(rest);
    tried[rest]|=mask_of(end);
    Mask next=ext[end]&rest;
    Mask exit=ext[target]&rest;
    if (!next || !exit) return false;
    if ((rest&(rest-1)) && !(exit&(exit-1))) next&=~exit;
    if ((rest&mask_of(n)) && (rest&mask_of(n+1))) next&=~mask_of(n+1);
    if (!next) return false;
    // All remaining vertices except the final target need two neighbors
    // among the remaining vertices and the two prescribed ends.
    Mask pool=rest|mask_of(end)|mask_of(target);
    if (size(pool&~full)<2) {
        for (Mask t=rest; t; t&=t-1) {
            int v=first(t);
            Mask avail=ext[v]&pool;
            if (!(avail&(avail-1))) return false;
            if (size(avail)==2 && (avail&mask_of(end))) next&=mask_of(v);
        }
    }
    for (;next;next&=next-1) {
        int v=first(next);
        if (extend(rest^mask_of(v),v)) return true;
    }
    return false;
}

bool by_extension(int from,int to) {
    if (from<0) return cycles<=2;  // initial disjoint union
    for (Mask s: touched) tried[s]=0;
    touched.clear();
    Mask extended=full|mask_of(n)|mask_of(n+1);
    for (int i=0; i<n; ++i) ext[i]=adj[i]|mask_of(n)|mask_of(n+1);
    ext[n]=extended^mask_of(n);
    ext[n+1]=extended^mask_of(n+1);
    if (size(adj[from])>size(adj[to])) std::swap(from,to);
    target=to;
    return extend(extended^mask_of(from)^mask_of(to), from);
}

// Optional separate check using sets of last vertices of spanning paths.
// This recurrence does not use the extra universal vertex.
bool by_partition() {
    static std::vector<Mask> ends(full+1);
    for (Mask s=1; s<=full; ++s) {
        if (!(s&(s-1))) { ends[s]=s; continue; }
        Mask possible=0;
        for (Mask t=s; t; t&=t-1)
            if (adj[first(t)]&ends[s^(t&-t)]) possible|=t&-t;
        ends[s]=possible;
    }
    if (ends[full]) return true;
    for (Mask s=1; s<full; s+=2)
        if (ends[s] && ends[full^s]) return true;
    return false;
}
bool two_paths(int from,int to) {
    bool value=by_extension(from,to);
    static bool compare = std::getenv("CHECK_PARTITIONS")!=nullptr;
    if (compare && value!=by_partition()) {
        std::cerr << "Inconsistent path tests\n";
        std::exit(3);
    }
    return value;
}

Mask component(Mask s) {
    Mask c=s&-s;
    for (Mask q=c; q;) {
        Mask a=adj[first(q)]&s&~c;
        c|=a;
        q=(q&(q-1))|a;
    }
    return c;
}

// Search for an obstruction whose 2-factor has as few cycles as
// possible. For five cycles the smaller case is excluded by the star
// theorem, and for six or more all smaller cases must be run first.
bool merges(int i, int j) {
    if (cycles<5 || group[i]==group[j]) return false;
    for (Mask t=base[i]; t; t&=t-1)
        if (adj[first(t)] & base[j]) return true;
    return false;
}

// Build paths by traversing entire original cycles in succession.
// For each set of cycles, store all attainable end vertices. Keeping
// only the last vertex suffices for extending such a path.
Mask cycle_id[MAX_ORDER], vertices[1<<8];
bool restrictions(Mask* banned) {
    Mask ends[1<<8]={};
    Mask all=mask_of(cycles)-1;
    for (int i=0;i<cycles;++i) ends[mask_of(i)]=vertices[mask_of(i)];
    for (Mask s=1; s<all; ++s) {
        if (!ends[s]) continue;
        if (ends[s^all]) return true;
        Mask next=0;
        for (Mask i=ends[s]; i; i&=i-1) next|=adj[first(i)];
        for (Mask t=next&~vertices[s]; t; t&=t-1) {
            int j=first(t);
            ends[s|cycle_id[j]]|=base[j];
        }
    }
    for (Mask a=1; a<all; ++a) {
        if (!ends[a]) continue;
        Mask rest=all^a;
        for (Mask b=(rest-1)&rest; b; b=(b-1)&rest) {
            Mask c=rest^b;
            if (b>c || !ends[b] || !ends[c]) continue;
            for (Mask i=ends[a]; i; i&=i-1)
                banned[first(i)]|=ends[b]|ends[c];
        }
    }
    return false;
}

// Keep the first and last vertex of every such traversal, so a
// closing edge in any union of at least two cycles is also forbidden.
bool closes(Mask* banned) {
    if (cycles<5) return false;
    Mask all=mask_of(cycles)-1;
    for (int i=0; i<n; ++i) {
        Mask last[1<<8]={};
        last[cycle_id[i]]=base[i];
        for (Mask s=cycle_id[i]; s<=all; ++s) {
            if (!last[s]) continue;
            if (s!=cycle_id[i]) {
                if (last[s]&adj[i]) return true;
                banned[i]|=last[s];
            }
            Mask next=0;
            for (Mask t=last[s]; t; t&=t-1) next|=adj[first(t)];
            for (Mask t=next&~vertices[s]; t; t&=t-1) {
                int j=first(t);
                last[s|cycle_id[j]]|=base[j];
            }
        }
    }
    return false;
}

std::vector<Mask> remaining_sets;
using Edges = std::vector<std::pair<int,int>>;
bool branch(Edges& best, Mask* banned) {
    static bool audit = std::getenv("CHECK_EDGES")!=nullptr;
    if (audit) {
        for (int i=0; i<n; ++i)
            for (Mask t=banned[i]&~adj[i]; t; t&=t-1) {
                int j=first(t);
                if (i>j) continue;
                toggle(i,j);
                if (!by_partition()) std::exit(5);
                toggle(i,j);
            }
    }
    if (closes(banned)) { ++fewer; return true; }
    for (int i=0; i<n; ++i) for (int j=0;j<n; ++j)
        if (merges(i,j)) {
            if (audit && i<j) {
                // Check independently for a Hamilton cycle on the union
                // using the new edge as its closing edge.
                Mask s=group[i]|group[j];
                auto path_to_j = [&](auto&& rec, Mask rest, int v) -> bool {
                    if (!rest) return v==j;
                    if (v==j) return false;
                    for (Mask t=adj[v]&rest; t; t&=t-1)
                        if (rec(rec, rest^(t&-t), first(t))) return true;
                    return false;
                };
                if (!path_to_j(path_to_j,s^mask_of(i),i)) std::exit(6);
            }
            banned[i]|=mask_of(j);
        }
    bool found=false;
    for (Mask s: remaining_sets) {
        int removed=n-size(s);
        if (found && removed>=4) break;
        int allowed=(12+4*removed)/9;
        Mask c=component(s);
        if (c==s) continue;
        Mask regions[MAX_ORDER]={c};
        int count=1;
        for (Mask t=s^c; t;) {
            Mask part=component(t);
            t^=part;
            regions[count++]=part;
        }
        if (count<=allowed) continue;
        // Any 'allowed' components must have at least one outgoing
        // or mutual edge, since an untouched component remains separate.
        int degrees[MAX_ORDER]={};
        for (int h=0; h<count; ++h)
            for (Mask i=regions[h]; i; i&=i-1)
                degrees[h]+=size((s^regions[h]) & ~banned[first(i)]);
        for (int h=0; h<allowed; ++h) {
            int j=int(std::min_element(degrees+h,degrees+count)-degrees);
            std::swap(degrees[h],degrees[j]);
            std::swap(regions[h],regions[j]);
        }
        if (found && degrees[allowed-1]>=int(best.size())) continue;
        Edges choices;
        for (int h=0; h<allowed; ++h) {
            s^=regions[h];
            for (Mask i=regions[h];i;i&=i-1)
                for (Mask j=s&~banned[first(i)];j;j&=j-1)
                    choices.emplace_back(first(i),first(j));
        }
        if (!found || choices.size()<best.size()) best.swap(choices);
        found=true;
        if (best.empty()) break;
    }
    return found;
}

bool visit(int from=-1,int to=-1) {
    if (++nodes>2000000) { std::cerr<<"node limit, incomplete"<<std::endl; std::exit(4); }
    if (!seen.insert(canonical()).second) { ++duplicates; return false; }
    Mask banned[MAX_ORDER]={};
    if (restrictions(banned)) {
        if (std::getenv("CHECK_PARTITIONS") && !by_partition()) std::exit(3);
        ++by_paths;
        return false;
    }
    if (two_paths(from,to)) { ++by_paths; return false; }
    Edges choices;
    if (!branch(choices,banned)) {
        std::cout << "No two paths and score at most twelve. Adjacency masks:";
        for (int i=0; i<n; ++i) std::cout << ' ' << adj[i];
        std::cout << std::endl;
        return true;
    }
    if (choices.empty()) { ++blocked; return false; }
    ++by_cut;
    for (auto [i,j]:choices) {
        toggle(i,j);
        if (visit(i,j)) return true;
        toggle(i,j);
    }
    return false;
}
}

int main(int argc,char** argv) {
    if (argc<2) return 2;
    for (int i=1; i<argc; ++i) {
        int k=std::stoi(argv[i]);
        if (k<3 || k>MAX_ORDER-n) return 2;
        for (int j=0; j<k; ++j) toggle(n+j,n+((j+1)%k));
        for (int j=0; j<k; ++j) {
            group[n+j]=(mask_of(k)-1)<<n;
            base[n+j]=adj[n+j];
            cycle_id[n+j]=mask_of(cycles);
            vertices[mask_of(cycles)]=group[n+j];
        }
        ++cycles;
        n+=k;
    }
    for (Mask s=1; s<mask_of(cycles); ++s)
        vertices[s]=vertices[s&(s-1)]|vertices[s&-s];
    if (SETWORDSNEEDED(n)!=1) return 2;
    nauty_check(WORDSIZE,1,n,NAUTYVERSIONID);
    full=mask_of(n)-1;
    tried.resize(mask_of(n+2));
    for (Mask t=0; t<full; ++t)
        if (9*(n-size(t))>12+4*size(t)) remaining_sets.push_back(full^t);
    std::stable_sort(remaining_sets.begin(),remaining_sets.end(),
                     [](Mask a,Mask b){return size(a)>size(b);});
    bool found=visit();
    std::cout << "order " << n << " examined " << seen.size()
              << " pruned by paths " << by_paths << " branched " << by_cut
              << " blocked " << blocked << " fewer " << fewer << " duplicates " << duplicates << " found " << found << std::endl;
    return found ? 1 : 0;
}
