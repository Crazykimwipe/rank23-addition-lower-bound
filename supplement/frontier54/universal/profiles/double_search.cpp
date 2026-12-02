#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Matrix = uint16_t;
using Basis = std::array<Matrix, 9>;
using Key = unsigned __int128;
struct Hash {
    size_t operator()(Key k) const {
        uint64_t x = static_cast<uint64_t>(k) ^ (static_cast<uint64_t>(k >> 64) * 0x9e3779b97f4a7c15ULL);
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        return x * 0x94d049bb133111ebULL;
    }
};
std::unordered_map<Key, int, Hash> bounds;
std::array<std::array<unsigned char,512>,512> pair_class{};
using Action = std::array<Matrix,512>;
struct PairRep {
    int a, b, label;
    std::vector<Action> stabilizer;
};
std::array<int,512> rank_matrix{};
Basis insert(Basis rows, Matrix value);
std::array<int,512> offsets{};
std::array<std::array<int,512>,512> packed{};
std::vector<unsigned char> dense;

void load_dense() {
    int total = 0;
    for (int mask=0; mask<512; ++mask) {
        offsets[mask] = total;
        int shift = 0;
        for (int j=0; j<9; ++j) if (mask & (1<<j)) {
            int start = shift;
            for (int i=0; i<j; ++i) if (!(mask & (1<<i))) {
                for (int row=1<<j; row<2<<j; ++row)
                    packed[mask][row] |= ((row>>i)&1) << shift;
                ++shift;
            }
            if (shift < start) throw std::runtime_error("invalid dimension");
        }
        total += 1<<shift;
    }
    if (total != 8283458) throw std::runtime_error("Gaussian count");
    std::ifstream file("indexed-ranks.bin",std::ios::binary);
    dense.resize(total);
    if (!file.read(reinterpret_cast<char*>(dense.data()), total)) throw std::runtime_error("run pack_table.py");
    if (dense[0] != 23 || dense.back() != 0) throw std::runtime_error("missing endpoint");
    for (int a=0; a<512; ++a) {
        Basis rows{};
        for (int i=0; i<3; ++i) rows=insert(rows,(a>>(3*i))&7);
        rank_matrix[a]=static_cast<int>(std::count_if(rows.begin(),rows.end(),[](int row){return row != 0;}));
    }
}

int full_lower(const Basis &rows) {
    unsigned mask=0;
    for (int j=0;j<9;++j) if (rows[j]) mask |= 1u<<j;
    int ix=offsets[mask];
    for (auto row: rows) ix += packed[mask][row];
    return dense[ix];
}

Basis insert(Basis rows, Matrix value) {
    for (int pivot = 8; pivot >= 0; --pivot) {
        if (!(value & (1 << pivot))) continue;
        if (rows[pivot]) {
            value ^= rows[pivot];
            continue;
        }
        for (int j = pivot - 1; j >= 0; --j)
            if ((value & (1 << j)) && rows[j]) value ^= rows[j];
        for (int j = pivot + 1; j != 9; ++j)
            if (rows[j] & (1 << pivot)) rows[j] ^= value;
        rows[pivot] = value;
        break;
    }
    return rows;
}

Key key(const Basis &rows) {
    Key result = 0;
    for (auto row : rows)
        if (row) result = (result << 9) | row;
    return result;
}

int lower(const Basis &rows) {
    const Key q = key(rows);
    static const Key full = [] {
        Basis b{};
        for (int i = 0; i < 9; ++i) b[i] = 1 << i;
        return key(b);
    }();
    if (q == full) return 0;
    auto it = bounds.find(q);
    return it == bounds.end() ? 24 : it->second;
}

int transpose(int a) {
    int out = 0;
    for (int i = 0; i != 3; ++i)
        for (int j = 0; j != 3; ++j)
            out |= ((a >> (3*i+j)) & 1) << (3*j+i);
    return out;
}

int multiply(int a, int b) {
    int result = 0;
    for (int i = 0; i != 3; ++i)
        for (int j = 0; j != 3; ++j)
            if (a & (1 << (3*i+j))) result ^= ((b >> (3*j)) & 7) << (3*i);
    return result;
}

bool invertible(int a) {
    int x = a & 7, y = (a >> 3) & 7, z = a >> 6;
    return x && y && z && x != y && x != z && y != z && (x ^ y) != z;
}

std::vector<PairRep> pair_orbits() {
    static bool visited[512][512]{};
    std::array<Basis,512> singles{};
    for (int i = 1; i < 512; ++i) singles[i] = insert({}, i);
    std::vector<Matrix> units;
    for (int i = 1; i < 512; ++i) if (invertible(i)) units.push_back(i);
    if (units.size() != 168) throw std::runtime_error("bad GL3");
    std::vector<PairRep> representatives;
    for (int a = 1; a < 512; ++a) {
        for (int b = a + 1; b < 512; ++b) {
            if (visited[a][b] || lower(insert(singles[a], b)) > 19) continue;
            int label = static_cast<int>(representatives.size()) + 1;
            representatives.push_back(PairRep{a,b,label,{}});
            for (int trans = 0; trans < 2; ++trans) {
                for (auto left : units) {
                    int x = multiply(left, trans ? transpose(a) : a);
                    int y = multiply(left, trans ? transpose(b) : b);
                    for (auto right : units) {
                        int u = multiply(x,right), v = multiply(y,right);
                        if (u > v) std::swap(u,v);
                        visited[u][v] = true;
                        pair_class[u][v] = pair_class[v][u] = label;
                        if (u == a && v == b) {
                            Action perm{};
                            for (int w=0; w<512; ++w)
                                perm[w]=multiply(multiply(left,trans?transpose(w):w),right);
                            representatives.back().stabilizer.push_back(perm);
                        }
                    }
                }
            }
        }
    }
    int admissible = 0;
    for (int a=1; a<512; ++a) for (int b=a+1; b<512; ++b) {
        bool compatible = lower(insert(singles[a], b)) <= 19;
        if (compatible != visited[a][b]) throw std::runtime_error("pair orbits incomplete");
        admissible += compatible;
    }
    std::cout << "admissible_unordered_pairs " << admissible << "\npair_orbits " << representatives.size() << "\n";
    return representatives;
}

std::array<std::vector<Basis>, 12> spaces;
std::vector<int> chosen;
std::array<uint64_t, 12> reached{}, attempted{};
int goal = 7;
int witness_count = 0;
const PairRep *anchor = nullptr;
uint64_t avoid_rank_deficit=0, possible_last_singles=0, completed_full_capacity=0;
std::map<std::array<int,4>,int> signatures;
std::ofstream listed_sets;

void complete_eleven() {
    std::vector<int> required;
    for (int chi=1; chi<512; ++chi) {
        int n=0;
        for (int v: chosen) n += __builtin_parity(chi & v);
        int deficit=3*rank_matrix[chi]-2*n;
        if (deficit > 1) return;
        if (deficit == 1) required.push_back(chi);
    }
    ++avoid_rank_deficit;
    for (int v=1; v<512; ++v) {
        if (std::find(chosen.begin(),chosen.end(),v) != chosen.end()) continue;
        if (!std::all_of(required.begin(),required.end(),[v](int c){return __builtin_parity(c&v);})) continue;
        ++possible_last_singles;
        bool accepted = true;
        for (unsigned mask=0; mask<spaces[11].size(); ++mask) {
            int occupied=2*__builtin_popcount(mask)+1;
            if (full_lower(insert(spaces[11][mask], v)) > 23-occupied) { accepted=false; break; }
        }
        if (accepted) {
            if (completed_full_capacity++ < 12) {
                std::cout << "complete11";
                for (int d: chosen) std::cout << " " << d;
                std::cout << " single " << v << "\n";
            }
        }
    }
}

bool possible_pair(int v) {
    for (int x: chosen)
        if (pair_class[x][v] < anchor->label) return false;
    return true;
}

bool extend(int size, int v) {
    auto &current = spaces[size], &next = spaces[size + 1];
    std::copy(current.begin(), current.end(), next.begin());
    for (unsigned mask = 0; mask < current.size(); ++mask) {
        auto b = insert(current[mask], v);
        const int terms = 2 * (1 + __builtin_popcount(mask));
        if (lower(b) > 23 - terms) return false;
        next[current.size()+mask] = b;
    }
    return true;
}

void search(int size, const std::vector<int> &candidates, const std::vector<int> &symmetries) {
    ++reached[size];
    if (size == goal) {
        if (listed_sets.is_open()) {
            for (size_t i=0;i<chosen.size();++i) listed_sets << (i ? " " : "") << chosen[i];
            listed_sets << "\n";
        }
        std::array<int,4> signature{};
        for (int x: chosen) ++signature[rank_matrix[x]-1];
        for (auto r: spaces[size].back()) signature[3] += (r != 0);
        ++signatures[signature];
        if (size == 11) complete_eleven();
        if (witness_count++ < 12) {
            std::cout << "witness";
            for (int v: chosen) std::cout << " " << v;
            std::cout << "\n";
        }
        return;
    }
    for (size_t j = 0; j < candidates.size(); ++j) {
        const int v = candidates[j];
        if (candidates.size()-j < static_cast<size_t>(goal-size)) break;
        if (!possible_pair(v)) continue;
        std::vector<int> stabilizer;
        bool canonical = true;
        for (int sym: symmetries) {
            int image = anchor->stabilizer[sym][v];
            if (image < v) { canonical = false; break; }
            if (image == v) stabilizer.push_back(sym);
        }
        if (!canonical) continue;
        ++attempted[size+1];
        if (!extend(size, v)) continue;
        chosen.push_back(v);
        std::vector<int> tail(candidates.begin() + j + 1, candidates.end());
        search(size+1, tail, stabilizer);
        chosen.pop_back();
    }
}

int main(int argc, char **argv) {
    if (argc > 1) goal = std::stoi(argv[1]);
    if (argc > 2) {
        listed_sets.open(argv[2]);
        if (!listed_sets) throw std::runtime_error("cannot write given output path");
    }
    if (goal < 3 || goal > 11) throw std::runtime_error("target must be 3 through 11");
    load_dense();
    std::ifstream input("double-spans.bin", std::ios::binary);
    if (!input) throw std::runtime_error("run prepare.py first");
    unsigned char buffer[10];
    while (input.read(reinterpret_cast<char *>(buffer), 10)) {
        uint64_t low;
        std::memcpy(&low, buffer, 8);
        bounds.emplace((static_cast<Key>(buffer[8]) << 64) | low, buffer[9]);
    }
    std::cout << "records " << bounds.size() << "\n";
    for (int i=0; i <= goal; ++i) spaces[i].resize(1u << i);
    auto reps = pair_orbits();
    for (const auto &rep : reps) {
        anchor = &rep;
        int a = rep.a, b = rep.b;
        if (!extend(0,a) || !extend(1,b)) throw std::runtime_error("invalid anchor");
        chosen = {a,b};
        std::vector<int> candidates;
        for (int v=1; v<512; ++v)
            if (v!=a && v!=b && possible_pair(v) && extend(2,v)) candidates.push_back(v);
        std::vector<int> stabilizer(rep.stabilizer.size());
        std::iota(stabilizer.begin(),stabilizer.end(),0);
        search(2,candidates,stabilizer);
    }
    for (int i=2; i<=goal; ++i)
        std::cout << "depth " << i << " reached " << reached[i] << " attempted " << attempted[i] << "\n";
    for (const auto &entry: signatures)
        std::cout << "doubled_ranks_span " << entry.first[0] << " " << entry.first[1] << " "
            << entry.first[2] << " " << entry.first[3] << " count " << entry.second << "\n";
    if (goal==11) std::cout << "all_rank_deficits_at_most_one " << avoid_rank_deficit
        << "\npossible_last_singles " << possible_last_singles
        << "\nfull_capacity_completions " << completed_full_capacity << "\n";
    return 0;
}
