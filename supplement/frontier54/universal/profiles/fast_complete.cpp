#define PROFILE_COMPLETE_LIBRARY
#include "complete.cpp"
#include "pencil_bounds.hpp"

struct Bitset {
    uint64_t lo=0,hi=0;
    int count()const{return __builtin_popcountll(lo)+__builtin_popcountll(hi);}
    bool empty()const{return !(lo|hi);}
    void mark(int j){if(j<64)lo|=1ULL<<j;else hi|=1ULL<<(j-64);}
    bool has(int j)const{return j<64?((lo>>j)&1):((hi>>(j-64))&1);}
    int first()const{return lo?__builtin_ctzll(lo):64+__builtin_ctzll(hi);}
    Bitset minus(Bitset other)const{return {lo&~other.lo,hi&~other.hi};}
    Bitset operator&(Bitset other)const{return {lo&other.lo,hi&other.hi};}
    void unite(Bitset other){lo|=other.lo;hi|=other.hi;}
    bool operator==(const Bitset &other)const{return lo==other.lo&&hi==other.hi;}
};
struct BSHash {
    size_t operator()(const Bitset&s)const{return Hash()(static_cast<Key>(s.hi)<<64|s.lo);}
};
using Original=std::array<uint64_t,8>;
std::vector<Original> members;

void enumerate_subspaces(){
    members.resize(dense.size());
    int total=0;
    for(int mask=0;mask<512;++mask){
        std::array<int,9> starts{},free{};
        int totalfree=0;
        for(int i=0;i<9;++i)if(mask&(1<<i)){
            starts[i]=totalfree;
            free[i]=((1<<i)-1)&~mask;
            totalfree+=__builtin_popcount(free[i]);
        }
        for(int k=0;k<(1<<totalfree);++k){
            int points[512]={0},used=1;
            for(int i=0;i<9;++i)if(mask&(1<<i)){
                int row=1<<i,jbit=starts[i];
                for(int j=0;j<i;++j)if(free[i]&(1<<j)){row|=((k>>jbit)&1)<<j;++jbit;}
                for(int j=0;j<used;++j)points[used+j]=points[j]^row;
                used*=2;
            }
            auto &bits=members.at(offsets[mask]+k);
            for(int j=1;j<used;++j)bits[points[j]>>6]|=1ULL<<(points[j]&63);
            ++total;
        }
    }
    if(total!=8283458)throw std::runtime_error("subspace enumeration incomplete");
}

struct Constraint{Bitset cells;int limit;};
std::vector<Constraint> constraints;
std::vector<Constraint> lower_priority;
std::array<std::array<std::vector<int>,12>,128> incident;
std::vector<int> directions,duplicates,chosen_single;
std::array<Bitset,128> bad_one;
std::array<std::array<Bitset,128>,128> bad_two;
std::vector<Bitset> bad_three;
size_t triple_key(int a,int b,int c){return (a*directions.size()+b)*directions.size()+c;}
Bitset all,high,units3;
int needed,excess_initial,id;
uint64_t nodes,solutions;
std::ofstream outfile;
using SmallAction=std::array<unsigned char,128>;
std::vector<Action> full_actions;
std::vector<SmallAction> stable_actions;
bool quotient_singles=false;
bool pencil_filter=false;
bool strong_search=false;

void refine_pencils(std::unordered_map<Bitset,int,BSHash>&limits){
    auto add=[&](Bitset set,int cap){
        if(cap<0)throw std::runtime_error("negative pencil cap");
        if(set.count()<=cap||cap>=needed)return;
        auto found=limits.find(set);
        if(found==limits.end())limits.emplace(set,cap);
        else found->second=std::min(found->second,cap);
    };
    for(const auto &p:pencil_bounds::pencils){
        int fixed[4]={},possible[4]={};
        Bitset groups[4]{};
        for(int v:duplicates)fixed[pencil_bounds::signature(p,v)]+=2;
        int inactive_limit=23-fixed[0]-p.rank;
        if(inactive_limit<0||inactive_limit>needed)continue;
        for(size_t i=0;i<directions.size();++i){
            int s=pencil_bounds::signature(p,directions[i]);groups[s].mark(i);++possible[s];
        }
        if(possible[0]<inactive_limit)continue;
        int req=needed-inactive_limit;
        std::array<int,4> maximum{{-1,-1,-1,-1}};
        for(int x=0; x<=std::min(req,possible[1]);++x)
        for(int y=0; y<=std::min(req-x,possible[2]);++y){
            int z=req-x-y;
            if(z>possible[3])continue;
            int n1=x+fixed[1],n2=y+fixed[2],n3=z+fixed[3];
            if(n1>p.cap[1]||n2>p.cap[2]||n3>p.cap[4]||n1+n2>p.cap[3]
                ||n1+n3>p.cap[5]||n2+n3>p.cap[6]||n1+n2+n3>p.cap[7])continue;
            maximum[1]=std::max(maximum[1],x);maximum[2]=std::max(maximum[2],y);maximum[3]=std::max(maximum[3],z);
        }
        if(maximum[1]<0){
            if(inactive_limit==0){ // No choice at this orbit can supply enough active terms.
                add(all,0);
                return;
            }
            add(groups[0],inactive_limit-1);
            continue;
        }
        for(int s=1;s<4;++s)if(maximum[s]==0){
            Bitset mask=groups[s];
            while(!mask.empty()){
                int v=mask.first();Bitset bit{};bit.mark(v);mask=mask.minus(bit);
                Bitset combined=groups[0];combined.mark(v);add(combined,inactive_limit);
            }
        }
    }
}

void make_actions(){
    std::vector<int> units;
    for(int i=1;i<512;++i)if(invertible(i))units.push_back(i);
    for(int tr=0;tr<=1;++tr)for(int left:units){
        Action tmp{};
        for(int v=0;v<512;++v)tmp[v]=multiply(left,tr?transpose(v):v);
        for(int right:units){
            Action perm{};
            for(int v=0;v<512;++v)perm[v]=multiply(tmp[v],right);
            full_actions.push_back(perm);
        }
    }
}

bool setup(){
    needed=23-2*duplicates.size();
    completion::doubles=duplicates;
    completion::prep();
    directions=completion::candidates;
    if(directions.size()<static_cast<size_t>(needed))return false;
    if(directions.size()>128)throw std::runtime_error("enlarge bitset");
    Original cand{};
    int where[512]={};
    all={};high={};units3={};excess_initial=-4;
    for(int d:duplicates)excess_initial+=2*(rank_matrix[d]-1);
    for(int i=0;i<(int)directions.size();++i){
        int d=directions[i];all.mark(i);where[d]=i;cand[d>>6]|=1ULL<<(d&63);
        if(rank_matrix[d]>=2)high.mark(i);
        if(rank_matrix[d]==3)units3.mark(i);
    }
    stable_actions.clear();
    if(quotient_singles){
        std::array<bool,512> taken{};
        for(int x:duplicates)taken[x]=true;
        for(const auto &g:full_actions){
            if(!std::all_of(duplicates.begin(),duplicates.end(),[&](int x){return taken[g[x]];}))continue;
            SmallAction perm{};
            for(int j=0;j<(int)directions.size();++j){
                int x=g[directions[j]],k=where[x];
                if(directions.at(k)!=x)throw std::runtime_error("single domain not invariant");
                perm[j]=k;
            }
            stable_actions.push_back(perm);
        }
    }
    std::unordered_map<Bitset,int,BSHash> minima;
    for(size_t i=0;i<dense.size();++i){
        auto &h=members[i];
        int margin=23-dense[i];
        for(int d:duplicates)margin-=2*((h[d>>6]>>(d&63))&1);
        if(margin<0) return false;
        if(margin>=needed)continue;
        int available=0;
        for(int j=0;j<8;++j)available+=__builtin_popcountll(h[j]&cand[j]);
        if((int)directions.size()-available<needed-margin)return false;
        if(available<=margin)continue;
        Bitset c{};
        for(int j=0;j<8;++j){
            uint64_t intersection=h[j]&cand[j];
            while(intersection){int k=__builtin_ctzll(intersection);intersection&=intersection-1;c.mark(where[64*j+k]);}
        }
        auto it=minima.find(c);
        if(it==minima.end())minima.emplace(c,margin);
        else it->second=std::min(it->second,margin);
    }
    if(pencil_filter)refine_pencils(minima);
    lower_priority.clear();
    if(strong_search){
        for(const auto &it:minima)lower_priority.push_back({it.first,it.second});
        auto lower_order=[](const Constraint &a,const Constraint &b){
            int x=a.cells.count()-a.limit,y=b.cells.count()-b.limit;
            if(x!=y)return x>y;
            if(a.limit!=b.limit)return a.limit<b.limit;
            if(a.cells.lo!=b.cells.lo)return a.cells.lo<b.cells.lo;
            return a.cells.hi<b.cells.hi;
        };
        size_t limit=std::min<size_t>(384,lower_priority.size());
        std::partial_sort(lower_priority.begin(),lower_priority.begin()+limit,lower_priority.end(),lower_order);
        lower_priority.resize(limit);
    }
    constraints.clear();
    bad_one={};bad_two={};
    bad_three.assign(directions.size()*directions.size()*directions.size(),Bitset{});
    for(auto &h:incident)for(auto &s:h)s.clear();
    for(auto &it:minima){
        Bitset c=it.first;int m=it.second;
        if(m==0){all=all.minus(c);continue;}
        if(m<=3){
            std::vector<int> points;
            Bitset remaining=c;
            while(!remaining.empty()){
                int v=remaining.first();Bitset bit{};bit.mark(v);remaining=remaining.minus(bit);
                points.push_back(v);
            }
            if(m==1)for(int v:points)bad_one[v].unite(c);
            if(m==2)for(size_t i=0;i<points.size();++i)for(size_t j=i+1;j<points.size();++j)
                bad_two[points[i]][points[j]].unite(c);
            if(m==3)for(size_t i=0;i<points.size();++i)for(size_t j=i+1;j<points.size();++j)
                for(size_t k=j+1;k<points.size();++k)bad_three[triple_key(points[i],points[j],points[k])].unite(c);
            continue;
        }
        int n=constraints.size();
        constraints.push_back({c,m});
        while(!c.empty()){
            int v=c.first();Bitset one{};one.mark(v);c=c.minus(one);
            incident[v][m].push_back(n);
        }
    }
    return true;
}

void dfs(Bitset selected,Bitset avail,int remaining,int excess,bool no_saturation,const std::vector<int>&symmetries){
    ++nodes;
    if(avail.count()<remaining)return;
    int n3=(avail&units3).count(), nh=(avail&high).count();
    int upper=excess+std::min(n3,remaining)+std::min(nh,remaining);
    if(upper<0 || (upper==0&&(no_saturation||(remaining&&n3))))return;
    if(remaining==0){
        ++solutions;
        outfile<<id;
        for(int v:duplicates)outfile<<" "<<v;
        outfile<<" |";
        for(int i:chosen_single)outfile<<" "<<directions[i];
        outfile<<"\n";
        return;
    }
    int forced_first=128;
    for(const auto &bound:lower_priority){
        int need=remaining-bound.limit+(selected&bound.cells).count();
        if(need<=0)continue;
        Bitset outside=avail.minus(bound.cells);
        int out=outside.count();
        if(out<need)return;
        if(out==need)forced_first=std::min(forced_first,outside.first());
    }
    int level=needed-remaining;
    while(avail.count()>=remaining){
        int v=avail.first();Bitset one{};one.mark(v);
        if(v>forced_first)break;
        avail=avail.minus(one);
        std::vector<int> next_sym;
        bool canonical=true;
        for(int s:symmetries){
            int im=stable_actions[s][v];
            if(im<v){canonical=false;break;}
            if(im==v)next_sym.push_back(s);
        }
        if(!canonical)continue;
        if(strong_search && chosen_single.size()>=1){
            Bitset original=selected;original.mark(v);
            for(const auto &action:stable_actions){
                Bitset moved{};moved.mark(action[v]);
                for(int s:chosen_single)moved.mark(action[s]);
                Bitset delta{original.lo^moved.lo,original.hi^moved.hi};
                if(!delta.empty()&&moved.has(delta.first())){canonical=false;break;}
            }
            if(!canonical)continue;
        }
        Bitset tail=avail.minus(bad_one[v]);
        for(size_t i=0;i<chosen_single.size();++i){
            int a=chosen_single[i];tail=tail.minus(bad_two[a][v]);
            for(size_t j=i+1;j<chosen_single.size();++j)
                tail=tail.minus(bad_three[triple_key(a,chosen_single[j],v)]);
        }
        for(int m=4;m<=std::min(needed-1,level+1);++m){
            for(int index:incident[v][m]){
                const Bitset &h=constraints[index].cells;
                if((selected&h).count()==m-1)tail=tail.minus(h);
            }
            if(tail.count()<remaining-1)break;
        }
        if(tail.count()<remaining-1)continue;
        chosen_single.push_back(v);
        Bitset next=selected;next.mark(v);
        dfs(next,tail,remaining-1,excess+rank_matrix[directions[v]]-1,no_saturation||rank_matrix[directions[v]]==3,next_sym);
        chosen_single.pop_back();
    }
}

int main(int argc,char **argv){
    if(argc<5)throw std::runtime_error("use list first-orbit stop-orbit output");
    load_dense();enumerate_subspaces();
    for(int i=5;i<argc;++i){
        if(std::string(argv[i])=="--stabilizer")quotient_singles=true;
        else if(std::string(argv[i])=="--pencil")pencil_filter=true;
        else if(std::string(argv[i])=="--strong")strong_search=true;
        else throw std::runtime_error("unknown option");
    }
    if(quotient_singles)make_actions();
    if(pencil_filter)pencil_bounds::init();
    std::ifstream file(argv[1]);outfile.open(argv[4]);
    if(!file||!outfile)throw std::runtime_error("file missing");
    int first=std::stoi(argv[2]),end=std::stoi(argv[3]);
    std::string row;id=0;
    while(std::getline(file,row)){
        if(id>=end)break;
        if(id<first){++id;continue;}
        std::istringstream in(row);duplicates.clear();
        int x;while(in>>x)duplicates.push_back(x);
        nodes=solutions=0;constraints.clear();
        if(setup()){
            bool high_double=false;for(int d:duplicates)if(rank_matrix[d]>1)high_double=true;
            std::vector<int> syms(stable_actions.size());std::iota(syms.begin(),syms.end(),0);
            dfs({},all,needed,excess_initial,high_double,syms);
        }
        outfile.flush();
        std::cout<<"orbit "<<id++<<" candidates "<<directions.size()<<" constraints "<<constraints.size()
                 <<" nodes "<<nodes<<" solutions "<<solutions<<"\n"<<std::flush;
    }
    return 0;
}
