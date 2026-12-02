#define main anchor_search_main
#include "double_search.cpp"
#undef main
#include <sstream>

namespace completion {
std::vector<int> doubles;
std::vector<int> candidates;
std::vector<int> selected;
std::vector<int> mandatory_duals;
std::vector<std::vector<int>> dual_lists;
uint64_t states=0, accepted=0;
std::ofstream valid_profiles;
int orbit_id=0;
std::array<int,512> deficit{};
std::array<std::vector<Basis>,24> stages;
std::array<std::vector<int>,24> weights;
int single_count;
bool enforce_flattening=false;
int double_excess=0;

bool augment(int level, int v, int weight){
    const auto &before=stages[level];
    const auto &old_weights=weights[level];
    auto &after=stages[level+1];
    auto &new_weights=weights[level+1];
    after.resize(2*before.size());
    new_weights.resize(2*before.size());
    for (size_t m=0;m<before.size();++m) {
        auto b=insert(before[m],v);
        auto w=old_weights[m]+weight;
        if (full_lower(b) > 23-w) return false;
        after[m+before.size()]=b;
        new_weights[m+before.size()]=w;
    }
    std::copy(before.begin(),before.end(),after.begin());
    std::copy(old_weights.begin(),old_weights.end(),new_weights.begin());
    return true;
}

void prep(){
    int d=doubles.size();
    single_count=23-2*d;
    int k=0;
    stages[0]={{}};
    weights[0]={0};
    for(int v:doubles){
        if(!augment(k,v,2)) throw std::runtime_error("invalid doubled subset");
        ++k;
    }
    double_excess=0;
    for(int v:doubles)double_excess+=2*(rank_matrix[v]-1);
    mandatory_duals.clear();
    deficit.fill(0);
    for(int chi=1;chi<512;++chi){
        int used=0;
        for(int v:doubles) used+=2*__builtin_parity(chi&v);
        deficit[chi]=std::max(0,3*rank_matrix[chi]-used);
        if(deficit[chi]==single_count) mandatory_duals.push_back(chi);
    }
    candidates.clear();
    dual_lists.clear();
    for(int v=1;v<512;++v){
        if(std::find(doubles.begin(),doubles.end(),v)!=doubles.end()) continue;
        if(!std::all_of(mandatory_duals.begin(),mandatory_duals.end(),[v](int chi){return __builtin_parity(v&chi);})) continue;
        if(!augment(d,v,1)) continue;
        candidates.push_back(v);
    }
    std::stable_sort(candidates.begin(),candidates.end(),[](int a,int b){return rank_matrix[a]>rank_matrix[b];});
    for(int v:candidates){
        dual_lists.emplace_back();
        for(int chi=1;chi<512;++chi) if(deficit[chi] && __builtin_parity(v&chi)) dual_lists.back().push_back(chi);
    }
}

void walk(size_t start){
    ++states;
    const int remain=single_count-static_cast<int>(selected.size());
    if(enforce_flattening){
        int excess=double_excess;
        bool saturated_impossible=double_excess!=0;
        for(int x:selected){
            excess+=rank_matrix[x]-1;
            if(rank_matrix[x]==3)saturated_impossible=true;
        }
        for(size_t j=start;j<candidates.size()&&j<start+remain;++j){
            excess+=rank_matrix[candidates[j]]-1;
            if(rank_matrix[candidates[j]]==3)saturated_impossible=true;
        }
        if(excess<4 || (excess==4 && saturated_impossible))return;
    }
    if(remain==0){
        if(*std::max_element(deficit.begin(),deficit.end())>0) throw std::runtime_error("rank test");
        ++accepted;
        if(valid_profiles.is_open()) {
            valid_profiles<<orbit_id;
            for(int x:doubles)valid_profiles<<" "<<x;
            valid_profiles<<" |";
            for(int y:selected)valid_profiles<<" "<<y;
            valid_profiles<<"\n";
        }
        return;
    }
    for(size_t i=start; i<candidates.size();++i) {
        if(candidates.size()-i < static_cast<size_t>(remain)) break;
        int v=candidates[i];
        bool possible=true;
        for(int h=1;h<512;++h) if(deficit[h]>=remain && !__builtin_parity(h&v)){possible=false;break;}
        if(!possible) continue;
        if(!augment(static_cast<int>(doubles.size()+selected.size()),v,1)) continue;
        for(int h:dual_lists[i]) --deficit[h];
        selected.push_back(v);
        walk(i+1);
        selected.pop_back();
        for(int h:dual_lists[i]) ++deficit[h];
    }
}
}

#ifndef PROFILE_COMPLETE_LIBRARY
int main(int argc,char**argv){
    if(argc<2) throw std::runtime_error("give a file listing doubled sets");
    bool use_exact=argc>=3 && (std::string(argv[2])=="--complete"||std::string(argv[2])=="--rank");
    completion::enforce_flattening=argc>=3 && std::string(argv[2])=="--rank";
    int limit=argc>=4?std::stoi(argv[3]):-1;
    if(argc>=5)completion::valid_profiles.open(argv[4]);
    load_dense();
    std::ifstream given(argv[1]);
    if(!given) throw std::runtime_error("missing list of doubled sets");
    int row=0;
    std::string line;
    std::map<int,int> histogram;
    while(std::getline(given,line) && (limit<0 || row<limit)){
        std::istringstream ss(line);
        int v;
        auto &d=completion::doubles;
        d.clear();
        while(ss>>v)d.push_back(v);
        if(d.empty()) continue;
        completion::prep();
        int n=completion::candidates.size();
        ++histogram[n];
        auto before=completion::accepted, previous=completion::states;
        completion::orbit_id=row;
        if(use_exact) completion::walk(0);
        std::cout<<"orbit "<<row++<<" candidate_singles "<<n<<" search_nodes "<<completion::states-previous
                    <<" complete "<<completion::accepted-before<<"\n"<<std::flush;
    }
    std::cout<<"single_candidate_hist";
    for(auto p:histogram)std::cout<<" "<<p.first<<":"<<p.second;
    std::cout<<"\n";
}
#endif
