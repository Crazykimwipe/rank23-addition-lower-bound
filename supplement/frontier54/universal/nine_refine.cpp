// Occupancy of every subset of the mandatory axes and the doubled directions.
#define main fanout_driver
#include "fanout.cpp"
#undef main
#include <bitset>
#include <sstream>
using Mask=bitset<512>;
struct Partial{Basis space; int weight;};
vector<Partial> levels[19];
long long feasible_fixed=0, can_grow=0, leaves=0;
map<int,long long> domain, by_orbit;
bool add_value(int stage,int v,int w,bool store){
    auto &prev=levels[stage],&next=levels[stage+1];
    if(store)next.resize(2*prev.size());
    for(int i=int(prev.size())-1;i>=0;i--){
        auto &s=prev[i];auto b=extend(s.space,v);int cost=s.weight+w;
        if(cost+rank_bound(b)>23)return false;
        if(store)next[prev.size()+i]={b,cost};
    }
    if(store)copy(prev.begin(),prev.end(),next.begin());
    return true;
}
// Reachability by XORs in the relaxed dictionary. The optional helper is
// represented by each possible value reached in one step from this closure.
Mask closure(Mask known,Mask allowed){
    List queue;for(int v=1;v<512;v++)if(known[v])queue.push_back(v);
    for(size_t i=0;i<queue.size();i++)for(size_t j=0;j<i;j++){
        int v=queue[i]^queue[j];if(allowed[v] && !known[v]){known.set(v);queue.push_back(v);}
    }
    return known;
}
Mask reachable(Mask allowed,Mask target,bool helper,int missing){
    Mask axes;for(int i=0;i<9;i++)axes.set(1<<i);
    Mask base=closure(axes,allowed);
    if(!helper)return (target&~base).any() || int((base&allowed).count())<missing ? Mask{}:base;
    Mask possible;
    if((target&~base).none() && int((base&allowed).count())>=missing)possible=base;
    Mask choices;for(int v=1;v<512;v++)if(base[v])for(int w=1;w<v;w++)if(base[w]&&!base[v^w])choices.set(v^w);
    for(int v=1;v<512;v++)if(choices[v]){
        auto seed=base;seed.set(v);auto suff=closure(seed,allowed);
        if((target&~suff).none() && int((suff&allowed).count())>=missing)possible|=suff;
    }
    return possible;
}
int main(int argc,char** argv){
    assert(argc>=2&&argc<=4);string k=argv[1];int gates=argc>=3?stoi(argv[2]):9;
    assert(gates==9||gates==10);string prefix=gates==9?"nine":"ten";init();
    string source=argc==4?argv[3]:"initial";
    ifstream in(prefix+"-"+source+"-"+k+".txt");ofstream out(prefix+"-refined-"+k+(source=="initial"?"":"-"+source)+".txt");assert(in&&out);
    levels[0]={Partial{Basis{},0}};
    string row;long long total=0;
    while(getline(in,row)){
        istringstream r(row);int id,hole,remaining,v;
        r>>id>>hole>>remaining;
        List d(k=="four"?4:k=="five"?5:6);for(int& a:d)r>>a;char bar;r>>bar;assert(bar=='|');
        Mask pool;while(r>>v)pool.set(v);
        bool ok=true;int stage=0;Mask fixed;
        for(int a:d){fixed.set(a);if(!add_value(stage++,a,2,true)){ok=false;break;}}
        for(int a:units(511^hole)){if(!ok)break;if(fixed[a])continue;fixed.set(a);
            if(!add_value(stage++,a,1,true))ok=false;}
        ++total;if(!ok)continue;++feasible_fixed;
        // Every possible new singleton must extend the already prescribed terms.
        for(int a=1;a<512;a++)if(pool[a]&&!add_value(stage,a,1,false))pool.reset(a);
        if(int(pool.count())<remaining)continue;
        int helpers=gates+int(d.size())-14-__builtin_popcount(hole);
        Mask all=pool|fixed;Mask seen=helpers>1?all:reachable(all,fixed,helpers!=0,23-int(d.size()));
        if(seen.none() || int((pool&seen).count())<remaining)continue;
        pool&=seen;++can_grow;domain[pool.count()]++;by_orbit[id]++;
        out<<id<<" "<<hole<<" "<<remaining;for(int a:d)out<<" "<<a;out<<" |";
        for(int a=1;a<512;a++)if(pool[a])out<<" "<<a;out<<"\n";
    }
    cout<<"input "<<total<<" all fixed subsets "<<feasible_fixed<<" possible growth "<<can_grow<<"\n";
    for(auto [v,n]:domain)cout<<v<<":"<<n<<" ";cout<<endl;
}
