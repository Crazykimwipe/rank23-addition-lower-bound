// All placements of the coordinate grid relative to candidate doubled directions.
#define main fanout_program
#include "fanout.cpp"
#undef main
#include <sstream>
#include <bitset>
using Mask=bitset<512>;
struct Restriction{Mask contains;int cap;};
vector<Restriction> cut;
vector<array<int,512>> transport,permutations;
vector<List> make_frames(){
    vector<List> out;for(int a=1;a<=7;a++)for(int b=a+1;b<=7;b++)for(int c=b+1;c<=7;c++)
        if((a^b)!=c)out.push_back({a,b,c});return out;
}
int outer3(int a,int b){int x=0;for(int k=0;k<3;k++)if(a>>k&1)x|=b<<(3*k);return x;}
void geometry(){
    auto frames=make_frames();
    for(auto& l:frames)for(auto& r:frames){
        List v;for(int a:l)for(int b:r)v.push_back(outer3(a,b));
        array<int,512> map{},inverse{};
        for(int k=1;k<512;k++){map[k]=map[k&(k-1)]^v[__builtin_ctz(k)];inverse[map[k]]=k;}
        transport.push_back(inverse);
    }
    List p{0,1,2};do{List q{0,1,2};do{for(int t=0;t<2;t++){
        array<int,512> m{};for(int v=1;v<512;v++){int j=__builtin_ctz(v),x=p[j/3],y=q[j%3];m[v]=m[v&(v-1)]^(1<<(t?3*y+x:3*x+y));}
        permutations.push_back(m);
    }}while(next_permutation(q.begin(),q.end()));}while(next_permutation(p.begin(),p.end()));
    set<Basis> flats;int lb,v;ifstream f("conflicting-flats.txt");while(f>>lb){
        Basis old;for(int& x:old)f>>x;for(auto& g:permutations){Basis b{};for(int x:old)b=extend(b,g[x]);flats.insert(b);}}
    for(int v=1;v<512;v++){List ker;for(int i=1;i<512;i++)if(!__builtin_parity(i&v))ker.push_back(i);flats.insert(span(ker));}
    for(int i=1;i<511;i++)flats.insert(span(units(i)));
    for(auto& b:flats){Restriction c;c.cap=23-rank_bound(b);for(int i=1;i<512;i++)if(!remainder(b,i))c.contains.set(i);cut.push_back(c);}
}
struct Stats{long long grids=0,placements=0,nonempty=0,complete=0;map<int,int> domain;};
// A saturated subspace cannot contain a further singleton. At fixed grid and doubled set
// iterate that restriction and its complement until the candidate pool no longer shrinks.
bool restrict_pool(const List& d,int hole,Mask& pool,List& fixed,int& left){
    int axis=511^hole;Mask doubled;
    for(int v:d){doubled.set(v);fixed.push_back(v);fixed.push_back(v);}
    for(int v:units(axis))if(!doubled[v])fixed.push_back(v);
    left=23-fixed.size();pool.set();pool.reset(0);for(int v:fixed)pool.reset(v);
    for(int v:units(hole))pool.reset(v);
    vector<pair<int,int>> bounds;bounds.reserve(cut.size());
    for(auto& r:cut){
        int already=0;for(int v:fixed)already+=r.contains[v];
        int spare=r.cap-already;if(spare<0)return false;
        if(spare<left)bounds.push_back({int(&r-cut.data()),spare});
    }
    Mask prev;
    do{
        prev=pool;
        for(auto [id,cap]:bounds){
            const auto& s=cut[id].contains;int outside=(pool&~s).count();
            if(outside+cap<left)return false;
            if(!cap)pool&=~s;
        }
    }while(pool!=prev);
    return int(pool.count())>=left;
}
#ifndef GRID_LIBRARY
int main(int argc,char** argv){
    assert(argc==2||argc==3);string k=argv[1];int gates=argc==3?stoi(argv[2]):9;
    assert(gates==9||gates==10);string prefix=gates==9?"nine":"ten";init();geometry();
    ifstream f("profiles/orbits-"+k+".txt");assert(f);ofstream out(prefix+"-initial-"+k+".txt");
    Stats stats;string line;int id=0;
    while(getline(f,line)){
        istringstream r(line);List d;int v;while(r>>v)d.push_back(v);assert(d.size()>=4&&d.size()<=6);
        set<List> placements;
        for(auto& m:transport){
            List e;for(int v:d)e.push_back(m[v]);List best;
            for(auto& g:permutations){List t;for(int v:e)t.push_back(g[v]);sort(t.begin(),t.end());if(best.empty()||t<best)best=t;}
            placements.insert(best);
        }
        for(auto& e:placements){
            stats.grids++;
            for(int hole=0;hole<512;hole++){
                if(__builtin_popcount(hole)>int(d.size())+gates-14)continue;
                if(any_of(e.begin(),e.end(),[&](int v){return !(v&(v-1)) && (hole&v);}))continue;
                stats.placements++;List fixed;int left;Mask candidates;
                if(!restrict_pool(e,hole,candidates,fixed,left))continue;
                stats.nonempty++;stats.domain[candidates.count()/10*10]++;
                out<<id<<" "<<hole<<" "<<left;
                for(int v:e)out<<" "<<v;out<<" |";for(int i=1;i<512;i++)if(candidates[i])out<<" "<<i;out<<"\n";
            }
        }
        id++;
    }
    cout<<k<<" orbits "<<id<<" frame_orbits "<<stats.grids<<" marked "<<stats.placements<<" surviving "<<stats.nonempty<<" restrictions "<<cut.size()<<"\n";
    for(auto [n,c]:stats.domain)cout<<n<<":"<<c<<" ";cout<<endl;
    return 0;
}
#endif
