// Complete a fixed frame by actual XOR reachability; learn subspace cuts at failed leaves.
#define main fanout_entry
#include "fanout.cpp"
#undef main
#include <bitset>
#include <sstream>
using Mask=bitset<512>;
struct Cut{Mask points;int limit;};
vector<Cut> global_cuts,local_cuts;
Mask axes,mandatory,extra_pool,mandatory_nonaxis;
List doubled;
long long nodes,finished,accepted;
int needed,initial_rank,id,hole;
ofstream witness;
set<List> distinct_outputs;
#ifdef NINE_GRAMMAR_TEST
set<unsigned> enumerated;
#endif
Mask members(const Basis& b){
    Mask has;List xs{0};has.set(0);
    for(int v:b)if(v){int n=xs.size();for(int j=0;j<n;j++){xs.push_back(xs[j]^v);has.set(xs.back());}}
    return has;
}
int occupancy(const Mask& hit){
    int n=(mandatory&hit).count();for(int v:doubled)n+=hit[v];return n;
}
void attach(const Cut& cut){
    int cap=cut.limit-occupancy(cut.points);Mask cells=cut.points&extra_pool;
    if(cap<needed && int(cells.count())>cap)local_cuts.push_back({cells,cap});
}
bool next_conflict(const List& v,const List& w,const Basis& h,int start,Basis& bad){
    int used=0;
    for(size_t i=0;i<v.size();i++)if(!remainder(h,v[i]))used+=w[i];
    if(used+rank_bound(h)>23){bad=h;return true;}
    for(int i=start;i<int(v.size());i++)if(remainder(h,v[i])){
        auto b=extend(h,v[i]);bool dupe=false;
        for(int j=0;j<i;j++)if(remainder(h,v[j])&&!remainder(b,v[j])){dupe=true;break;}
        if(!dupe&&next_conflict(v,w,b,i+1,bad))return true;
    }
    return false;
}
Mask sums(const Mask& known){
    Mask out;
    for(int a=known._Find_first();a<512;a=known._Find_next(a))
        for(int b=known._Find_next(a);b<512;b=known._Find_next(b))out.set(a^b);
    return out;
}
void complete(const Mask& chosen){
#ifdef NINE_GRAMMAR_TEST
    unsigned set_id=0;
    for(int x=chosen._Find_first();x<512;x=chosen._Find_next(x))set_id|=1u<<x;
    enumerated.insert(set_id);
    return;
#endif
    finished++;List v=doubled,w(doubled.size(),2),single;
    int rank_sum=0;bool incompatible=false;
    for(int a:doubled){rank_sum+=2*mrank(a);incompatible|=mrank(a)>1;}
    Mask all=mandatory|chosen;for(int a:doubled)all.reset(a);
    for(int a=all._Find_first();a<512;a=all._Find_next(a)){
        v.push_back(a);w.push_back(1);single.push_back(a);rank_sum+=mrank(a);incompatible|=mrank(a)==3;
    }
    if(rank_sum<27 || (rank_sum==27&&incompatible))return;
    Basis failed{};
    if(next_conflict(v,w,Basis{},0,failed)){
        Cut c{members(failed),23-rank_bound(failed)};attach(c);return;
    }
    if(!distinct_outputs.insert(single).second)return;
    ++accepted;witness<<id;for(int a:doubled)witness<<" "<<a;witness<<" |";for(int a:single)witness<<" "<<a;witness<<"\n";
}
void walk(Mask known,Mask chosen,Mask available,int left,int helpers){
    ++nodes;
    for(const Cut &c:local_cuts){
        int slack=c.limit-int((chosen&c.points).count());if(slack<0)return;
        if(!slack)available&=~c.points;
        if(slack<left && int((available&~c.points).count())+slack<left)return;
    }
    if(int(available.count())<left)return;
    Mask moves;
    while(true){moves=sums(known)&~known;auto free=moves&mandatory_nonaxis;
        if(free.none())break;known|=free;}
    if(left==0 && (mandatory_nonaxis&~known).none()){complete(chosen);return;}
    Mask reachable=moves&available;
    for(int a=reachable._Find_first();a<512;a=reachable._Find_next(a)){
        if(!left)break;available.reset(a);auto plus=known,now=chosen;plus.set(a);now.set(a);
        walk(plus,now,available,left-1,helpers);
        if(int(available.count())<left)break;
    }
    if(!helpers || int(available.count())<left)return;
    // A helper can have the same direction as an undecided singleton; in
    // this branch it is paid for as a helper and cannot subsequently be selected.
    Mask help=moves&~mandatory&~chosen;
    for(int a=help._Find_first();a<512;a=help._Find_next(a)){
        auto plus=known,tail=available;plus.set(a);tail.reset(a);
        walk(plus,chosen,tail,left,helpers-1);
    }
}
#if !defined(NINE_GRAMMAR_TEST) && !defined(NINE_KNOWN_FACE)
int main(int argc,char** argv){
    assert(argc>=5&&argc<=7);init();string k=argv[1];int first=stoi(argv[2]),end=stoi(argv[3]);string tag=argv[4];
    int gates=argc>=6?stoi(argv[5]):9;assert(gates==9||gates==10);string pref=gates==9?"nine":"ten";
    string suffix=argc==7?string("-")+argv[6]:"";
    ifstream in(pref+"-refined-"+k+suffix+".txt");witness.open(pref+"-profiles-"+tag+".txt");
    ofstream log(pref+"-walk-"+tag+".txt");assert(in&&log&&witness);
    for(int i=0;i<9;i++)axes.set(1<<i);
    for(int i=1;i<512;i++){Mask h;for(int j=1;j<512;j++)if(!__builtin_parity(i&j))h.set(j);
        global_cuts.push_back({h,23-3*mrank(i)});}
    ifstream src("conflicting-flats.txt");int q;
    while(src>>q){Basis h{};for(int& a:h)src>>a;global_cuts.push_back({members(h),23-rank_bound(h)});}
    string row;int line=0;
    while(getline(in,row)){
        if(line>=end)break;if(line++<first)continue;
        istringstream r(row);r>>id>>hole>>needed;doubled.assign(k=="four"?4:k=="five"?5:6,0);for(int& a:doubled)r>>a;
        mandatory=axes;for(int absent:units(hole))mandatory.reset(absent);
        for(int a:doubled)mandatory.set(a);mandatory_nonaxis=mandatory&~axes;
        extra_pool.reset();char bar;r>>bar;assert(bar=='|');int v;while(r>>v)extra_pool.set(v);
        local_cuts.clear();for(auto& cut:global_cuts)attach(cut);
        nodes=finished=accepted=0;distinct_outputs.clear();
        walk(axes,{},extra_pool,needed,gates+int(doubled.size())-14-__builtin_popcount(hole));
        log<<line-1<<" "<<id<<" "<<nodes<<" "<<finished<<" "<<accepted<<endl;
        witness.flush();
    }
    return 0;
}
#endif
