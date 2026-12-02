// Independent checker: direct lookups in the author's compressed table,
// chronological gate enumeration, all subspaces on a local arm, and 0/1/2 multiplicities.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
using V=vector<int>;using Wide=unsigned __int128;
using Dict=vector<pair<int,int>>;
struct Hash{size_t operator()(Wide k)const{return uint64_t(k)^(uint64_t(k>>64)*0x9e3779b97f4a7c15ULL);}};
unordered_map<Wide,int,Hash> requests;
struct Space{
    V points;
    explicit Space(V gen={}):points{0}{for(int x:gen)add(x);}
    void add(int x){
        if(binary_search(points.begin(),points.end(),x))return;
        int n=points.size();for(int i=0;i<n;i++)points.push_back(points[i]^x);sort(points.begin(),points.end());
    }
    bool contains(int x)const{return binary_search(points.begin(),points.end(),x);}
    Wide key()const{
        // The smallest vector with a given leading bit is its fully reduced row.
        int rows[9]{};for(int v:points)if(v){int h=31-__builtin_clz(v);if(!rows[h])rows[h]=v;}
        Wide k=0;for(int v:rows)if(v)k=(k<<9)|v;return k;
    }
};
int rankof(Wide k){auto i=requests.find(k);assert(i!=requests.end()&&i->second>=0);return i->second;}
void read_table(){
    void* lib=dlopen("libzstd.so.1",RTLD_NOW);assert(lib);
    using F=size_t(*)(void*,size_t,const void*,size_t);
    auto inflate=reinterpret_cast<F>(dlsym(lib,"ZSTD_decompress"));assert(inflate);
    ifstream in("../lower-bound/tomar-quotient-ranks.zst",ios::binary);
    vector<char> z((istreambuf_iterator<char>(in)),{}),raw(198802968);
    assert(inflate(raw.data(),raw.size(),z.data(),z.size())==raw.size());
    for(size_t i=0;i<raw.size();i+=24){
        uint64_t hi,lo;memcpy(&hi,&raw[i],8);memcpy(&lo,&raw[i+8],8);
        auto it=requests.find((Wide(hi)<<64)|lo);if(it!=requests.end())it->second=raw[i+16];
    }
    requests[0]=23; Space full;for(int i=0;i<9;i++)full.add(1<<i);requests[full.key()]=0;
    for(auto [k,v]:requests)assert(v>=0);
}
V axes(int s){V v;for(int k=0;k<9;k++)if(s>>k&1)v.push_back(1<<k);return v;}
map<int,set<V>> dic;
const set<V>& circuits(int dim){
    if(dic.count(dim))return dic.at(dim);
    set<V> layer{axes((1<<dim)-1)};
    for(int t=0;t<dim-1;t++){
        set<V> next;
        for(const auto& state:layer){
            V comp(dim);iota(comp.begin(),comp.end(),0);
            auto merge=[&](int a,int b){int first=comp[a],last=comp[b];for(int& i:comp)if(i==last)i=first;};
            for(int g:state)for(int h=0;h<dim;h++)if(g>>h&1)merge(__builtin_ctz(g),h);
            for(size_t i=0;i<state.size();i++)for(size_t j=0;j<i;j++)if(comp[__builtin_ctz(state[i])]!=comp[__builtin_ctz(state[j])]){
                auto v=state;v.push_back(state[i]^state[j]);sort(v.begin(),v.end());next.insert(v);
            }
        }
        layer.swap(next);
    }
    return dic.emplace(dim,move(layer)).first->second;
}
map<int,set<V>> all_spaces;
const set<V>& local_spaces(int n){
    if(all_spaces.count(n))return all_spaces[n];
    set<V> found{{0}};vector<V> frontier{{0}};
    for(size_t i=0;i<frontier.size();i++)for(int v=1;v<1<<n;v++){
        Space s;s.points=frontier[i];if(s.contains(v))continue;s.add(v);
        if(found.insert(s.points).second)frontier.push_back(s.points);
    }
    return all_spaces.emplace(n,move(found)).first->second;
}
struct Local{V axes;int port,low,high;vector<tuple<uint32_t,uint32_t,Wide,Wide>> bounds;};
struct Case{int a,b,x,y;array<Local,3> arms;};
map<Wide,Space> killers;
V transform(const V& coords){
    V v(1<<coords.size());for(int i=1;i<int(v.size());i++)v[i]=v[i&(i-1)]^coords[__builtin_ctz(i)];return v;
}
void prepare(Case& c){
    for(int k=0;k<3;k++){
        auto &arm=c.arms[k];
        Space outside;for(int j=0;j<3;j++)if(j!=k)for(int x:c.arms[j].axes)outside.add(x);
        V map=transform(arm.axes);
        for(auto& rel:local_spaces(arm.axes.size())){
            Space local;for(int j:rel)local.add(map[j]);
            Space joint=outside;for(int j:rel)joint.add(map[j]);
            uint32_t inside=0,active=0;
            for(size_t j=0;j<map.size();j++){
                if(local.contains(map[j]))inside|=uint32_t(1)<<j;
                if(!joint.contains(map[j]))active|=uint32_t(1)<<j;
            }
            Wide l=local.key(),r=joint.key();requests[l]=requests[r]=-1;
            arm.bounds.emplace_back(inside,active,l,r);
        }
    }
}
vector<Dict> profiles(const Local& arm){
    V map=transform(arm.axes);set<Dict> result;
    for(auto& abstract:circuits(arm.axes.size())){
        V wires;for(int v:abstract)wires.push_back(map[v]);
        if(find(wires.begin(),wires.end(),arm.port)==wires.end())continue;
        int n=wires.size(),full=(1<<n)-1;
        V lo(full+1),hi(full+1,23);lo[full]=arm.low;hi[full]=arm.high;
        for(auto [in,act,l,r]:arm.bounds){int left=0,right=0;
            for(int i=0;i<n;i++){if(in>>abstract[i]&1)left|=1<<i;if(act>>abstract[i]&1)right|=1<<i;}
            hi[left]=min(hi[left],23-rankof(l));lo[right]=max(lo[right],rankof(r));}
        V possible;
        for(int s=0;s<=full;s++){if(lo[s]>min(hi[s],2*__builtin_popcount(s))){possible.clear();break;}
            if(lo[s]>0 || hi[s]<2*__builtin_popcount(s))possible.push_back(s);}
        if(possible.empty())continue;
        sort(possible.begin(),possible.end(),[&](int a,int b){return hi[a]-lo[a]<hi[b]-lo[b];});
        // The bit masks first and second indicate weight at least one and two.
        for(int first=1;first<=full;first++){
            int pop=__builtin_popcount(first),second=first;
            while(true){
                int total=pop+__builtin_popcount(second);
                if(total>=arm.low&&total<=arm.high){
                    bool ok=true;for(int s:possible){int n=__builtin_popcount(first&s)+__builtin_popcount(second&s);
                        if(n<lo[s]||n>hi[s]){ok=false;break;}}
                    if(ok){Dict d;for(int i=0;i<int(wires.size());i++)if(first>>i&1)d.emplace_back(wires[i],1+((second>>i)&1));
                        sort(d.begin(),d.end());result.insert(d);}
                }
                if(!second)break;second=(second-1)&first;
            }
        }
    }
    return {result.begin(),result.end()};
}
int matrix_rank(int v){Space rows({v&7,(v>>3)&7,(v>>6)&7});return __builtin_ctz(unsigned(rows.points.size()));}
int main(){
    ifstream f("conflicting-flats.txt");assert(f);int lb;
    while(f>>lb){V gens(9);for(int&x:gens)f>>x;Space s(gens);killers[s.key()]=s;requests[s.key()]=-1;}
    map<Wide,int> advertised;
    {ifstream t("marked-restrictions.txt");int a,b,r;while(t>>a>>b>>r){V gen=axes(511^a);gen.push_back(b);Wide k=Space(gen).key();advertised[k]=r;requests[k]=-1;}}
    int a,b,x,y,orbit;ifstream in("middle-cases.txt");vector<Case> cases;
    while(in>>a>>b>>x>>y){
        V low(3),high(3);for(int& i:low)in>>i;for(int& i:high)in>>i;in>>orbit;
        V third=axes(511^a^b);third.push_back(x^y);
        Case c{a,b,x,y,{{{axes(a),x},{axes(b),y},{third,x^y}}}};
        for(int k=0;k<3;k++){int j=(k+1)%3,l=(k+2)%3;c.arms[k].low=max(low[k],23-high[j]-high[l]);c.arms[k].high=min(high[k],23-low[j]-low[l]);}
        prepare(c);cases.push_back(move(c));
    }
    read_table();for(auto [k,r]:advertised)assert(rankof(k)==r);
    vector<array<uint8_t,512>> filters;V limits;
    for(auto& [k,s]:killers){array<uint8_t,512> hit{};for(int i:s.points)hit[i]=1;filters.push_back(hit);limits.push_back(23-rankof(k));}
    for(int mask=1;mask<512;mask++){array<uint8_t,512> hit{};for(int i=1;i<512;i++)hit[i]=!__builtin_parity(i&mask);
        filters.push_back(hit);limits.push_back(23-3*matrix_rank(mask));}
    long long viable=0;int complete=0;
    for(auto& c:cases){
        array<vector<Dict>,3> opts;
        int ids[]={0,1,2};sort(ids,ids+3,[&](int a,int b){return c.arms[a].axes.size()<c.arms[b].axes.size();});
        bool stop=false;for(int k:ids){opts[k]=profiles(c.arms[k]);if(opts[k].empty()){stop=true;break;}}
        if(stop)continue;complete++;
        sort(ids,ids+3,[&](int a,int b){return opts[a].size()<opts[b].size();});
        struct Count{int total=0,rank=0;bool conflict=false;vector<unsigned char> hit;};
        array<vector<Count>,3> pref;
        for(int i=0;i<3;i++)for(auto& d:opts[ids[i]]){
            Count e;e.hit.resize(filters.size());for(auto [v,w]:d){
                int r=matrix_rank(v);e.total+=w;e.rank+=r*w;e.conflict|=(r*w>3);
                for(size_t j=0;j<filters.size();j++)e.hit[j]+=w*filters[j][v];}
            pref[i].push_back(move(e));}
        for(auto& l:pref[0])for(auto& m:pref[1])for(auto& r:pref[2]){
            if(l.total+m.total+r.total!=23)continue;
            int sum=l.rank+m.rank+r.rank;if(sum<27 || (sum==27 && (l.conflict||m.conflict||r.conflict)))continue;
            bool ok=true;for(size_t j=0;j<limits.size();j++)if(l.hit[j]+m.hit[j]+r.hit[j]>limits[j]){ok=false;break;}
            if(ok)viable++;
        }
    }
    cout<<"independent centers "<<cases.size()<<" centers with three arms "<<complete<<" source keys "<<requests.size()
        <<" certificate flats "<<killers.size()<<" remaining profiles "<<viable<<endl;
    assert(cases.size()==131 && viable==0);
}
