// Exhaust connected eight-XOR dictionaries in standard matrix coordinates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
using List=vector<int>;
using Basis=array<int,9>;
int base_offset[512],contribution[512][512],highbit[512];
vector<unsigned char> quotient;
set<Basis> conflicts;
long long passing_ranks=0;
void init(){
    int total=0;
    for(int i=1;i<512;i++)highbit[i]=31-__builtin_clz(i);
    for(int m=0;m<512;m++){
        base_offset[m]=total;int shift=0;
        for(int j=0;j<9;j++)if(m>>j&1){
            for(int v=1<<j;v<2<<j;v++){
                int pos=shift,h=0;
                for(int k=0;k<j;k++)if(!(m>>k&1))h|=((v>>k)&1)<<pos++;
                contribution[m][v]=h;
            }
            shift+=__builtin_popcount(((1<<j)-1)&~m);
        }
        total+=1<<shift;
    }
    quotient.resize(total);ifstream in("quotient-dense.bin",ios::binary);
    in.read((char*)quotient.data(),total);assert(in.gcount()==total && total==8283458);
}
int remainder(const Basis&b,int v){
    for(int i=8;i>=0;i--)if(v>>i&1)v^=b[i];
    return v;
}
Basis extend(Basis b,int v){
    v=remainder(b,v);
    if(v){int j=highbit[v];for(int i=j+1;i<9;i++)if(b[i]>>j&1)b[i]^=v;b[j]=v;}
    return b;
}
int rank_bound(const Basis&b){
    int m=0;for(int i=0;i<9;i++)if(b[i])m|=1<<i;
    int id=base_offset[m];for(int v:b)id+=contribution[m][v];
    return quotient[id];
}
List units(int m){List out;for(int i=0;i<9;i++)if(m>>i&1)out.push_back(1<<i);return out;}
Basis span(const List&x){Basis b{};for(int v:x)b=extend(b,v);return b;}
map<int,set<List>> memo;
const set<List>& dictionaries(int mask){
    auto [it,added]=memo.try_emplace(mask);auto &out=it->second;
    if(!added)return out;
    if((mask&(mask-1))==0){out.insert({mask});return out;}
    for(int a=(mask-1)&mask;a;a=(a-1)&mask){
        int b=mask^a;if(a>b)continue;
        for(auto& x:dictionaries(a))for(auto& y:dictionaries(b)){
            List v=x;v.insert(v.end(),y.begin(),y.end());
            for(int p:x)for(int q:y){auto w=v;w.push_back(p^q);sort(w.begin(),w.end());out.insert(w);}
        }
    }
    return out;
}
using Data=pair<List,List>; // wire directions with nonzero multiplicity; their counts.
using Key=tuple<List,int,Basis,int,int>;
map<Key,vector<Data>> cache;
long long face_count=0,label_count=0;
const vector<Data>& arm_options(List axes,int port,Basis outside,int total_lo,int total_hi){
    auto [it,fresh]=cache.try_emplace({axes,port,outside,total_lo,total_hi});auto& out=it->second;if(!fresh)return out;
    int dim=axes.size();int num=(1<<dim);
    List unpack(num);for(int i=1;i<num;i++)unpack[i]=unpack[i&(i-1)]^axes[__builtin_ctz(i)];
    set<Data> unique;
    for(auto &raw:dictionaries(num-1)){
        List wire;for(int x:raw)wire.push_back(unpack[x]);
        if(find(wire.begin(),wire.end(),port)==wire.end())continue;
        face_count++;
        int n=wire.size(),len=1<<n,all=len-1;
        List lower(len),upper(len,23),caps(n);
        vector<Basis> spaces(len),joint(len);joint[0]=outside;
        for(int s=1;s<len;s++){
            int g=__builtin_ctz(s),v=wire[g],prev=s&(s-1);
            spaces[s]=extend(spaces[prev],v);joint[s]=extend(joint[prev],v);
        }
        // The complement of the arm lies in 'outside'. Contract it and a
        // chosen local span, then count the remaining product occurrences.
        for(int s=0;s<len;s++){
            int flat=0,survive=0;
            for(int k=0;k<n;k++){
                if(!remainder(spaces[s],wire[k]))flat|=1<<k;
                if(remainder(joint[s],wire[k]))survive|=1<<k;
            }
            upper[flat]=min(upper[flat],23-rank_bound(spaces[s]));
            lower[survive]=max(lower[survive],rank_bound(joint[s]));
        }
        lower[all]=max(lower[all],total_lo);upper[all]=min(upper[all],total_hi);
        for(int s=0;s<len;s++)for(int k=0;k<n;k++)if(s>>k&1)
            lower[s]=max(lower[s],lower[s^(1<<k)]);
        for(int s=all;s>=0;s--)for(int k=0;k<n;k++)if(!(s>>k&1))
            upper[s]=min(upper[s],upper[s^(1<<k)]);
        for(int k=0;k<n;k++)caps[k]=upper[1<<k];
        // Every possible vector not yet assigned contributes between zero and its point cap.
        List vals(n),tot(len);
        for(int s=1;s<len;s++)tot[s]=tot[s&(s-1)]+caps[__builtin_ctz(s)];
        bool impossible=false;
        for(int s=0;s<len;s++)if(lower[s]>min(upper[s],tot[s]))impossible=true;
        if(impossible)continue;
        vector<List> check(n);
        for(int s=1;s<len;s++)if(lower[s]>0 || upper[s]<tot[s])check[highbit[s]].push_back(s);
        List sums(len);
        function<void(int)> dfs=[&](int k){
            if(k==n){List vs,ws;for(int i=0;i<n;i++)if(vals[i]){vs.push_back(wire[i]);ws.push_back(vals[i]);}
                vector<pair<int,int>> tmp;for(size_t i=0;i<vs.size();i++)tmp.emplace_back(vs[i],ws[i]);sort(tmp.begin(),tmp.end());
                for(size_t i=0;i<vs.size();i++)tie(vs[i],ws[i])=tmp[i];
                unique.emplace(vs,ws);return;}
            int nold=1<<k;
            for(vals[k]=0;vals[k]<=caps[k];vals[k]++){
                for(int s=0;s<nold;s++)sums[nold+s]=sums[s]+vals[k];
                bool ok=true;for(int s:check[k])if(sums[s]<lower[s]||sums[s]>upper[s]){ok=false;break;}
                if(ok)dfs(k+1);
            }
        };
        dfs(0);
    }
    out.assign(unique.begin(),unique.end());label_count+=out.size();
    return out;
}
int mrank(int x){
    int p[3]{};int d=0;
    for(int i=0;i<3;i++){int r=(x>>(i*3))&7;while(r){int h=highbit[r];if(p[h])r^=p[h];else{p[h]=r;d++;break;}}}
    return d;
}
// Every subspace with an occupied set F contains span(F), so the latter gives
// the strongest obstruction for exactly that set. DFS skips dependent generators.
bool quotient_feasible(const List& v,const List& w,const Basis& space,int start){
    int n=v.size(),occupied=0;List outside;
    for(int i=0;i<n;i++)if(!remainder(space,v[i]))occupied+=w[i];else if(i>=start)outside.push_back(i);
    if(occupied+rank_bound(space)>23){conflicts.insert(space);return false;}
    for(int i:outside){
        auto next=extend(space,v[i]);bool duplicate=false;
        for(int j=0;j<i;j++)if(remainder(space,v[j]) && !remainder(next,v[j])){duplicate=true;break;}
        if(!duplicate && !quotient_feasible(v,w,next,i+1))return false;
    }
    return true;
}
int main(){
    init();
    ifstream marked("marked-restrictions.txt");int s,m,lb;
    while(marked>>s>>m>>lb){auto v=units(511^s);v.push_back(m);assert(rank_bound(span(v))==lb);}
    ifstream cases("middle-cases.txt");int a,b,x,y,orbit;long long cnt=0,combined=0,after=0;
    ofstream report("fanout-exact-cases.txt"),survivors("fanout-exact-survivors.txt");
    while(cases>>a>>b>>x>>y){
        int lo[3],hi[3];for(int& l:lo)cases>>l;for(int& h:hi)cases>>h;cases>>orbit;
        int c=511^a^b,z=x^y;List outs=units(c);outs.push_back(z);
        auto ax=units(a),ay=units(b);
        array<List,3> input{ax,ay,outs};
        int port[]={x,y,z};
        array<const vector<Data>*,3> opts{};long long sizes[]={-1,-1,-1};
        array<int,3> order{0,1,2};sort(order.begin(),order.end(),[&](int p,int q){return input[p].size()<input[q].size();});
        bool stop=false;
        for(int k:order){
            Basis outside{};for(int j=0;j<3;j++)if(j!=k)for(int v:input[j])outside=extend(outside,v);
            int j=(k+1)%3,l=(k+2)%3;
            opts[k]=&arm_options(input[k],port[k],outside,max(lo[k],23-hi[j]-hi[l]),min(hi[k],23-lo[j]-lo[l]));sizes[k]=opts[k]->size();
            if(!sizes[k]){stop=true;break;}
        }
        long long n=0,surv=0;
        if(!stop){for(auto& d:*opts[0])for(auto& e:*opts[1])for(auto& f:*opts[2]){
            int w=0;for(auto opt:{&d,&e,&f})for(int v:opt->second)w+=v;
            if(w!=23)continue;
            bool good=true;
            for(int m=1;m<512&&good;m++){
                int active=0;for(auto opt:{&d,&e,&f})for(size_t i=0;i<opt->first.size();i++)
                    if(__builtin_parity(m&opt->first[i]))active+=opt->second[i];
                if(active<3*mrank(m))good=false;
            }
            if(good){
                n++;List v,wt;
                for(auto opt:{&d,&e,&f})for(size_t i=0;i<opt->first.size();i++){v.push_back(opt->first[i]);wt.push_back(opt->second[i]);}
                int rank_sum=0;for(size_t i=0;i<v.size();i++)rank_sum+=mrank(v[i])*wt[i];
                if(rank_sum<27)continue;
                if(rank_sum==27){
                    for(size_t i=0;i<v.size();i++)if(mrank(v[i])*wt[i]>3)good=false;
                    if(!good)continue;
                }
                passing_ranks++;
                if(!quotient_feasible(v,wt,Basis{},0))continue;
                surv++;survivors<<cnt;
                for(size_t i=0;i<v.size();i++)survivors<<" "<<v[i]<<":"<<wt[i];survivors<<endl;
            }
        }}
        report<<a<<" "<<b<<" "<<x<<" "<<y<<" "<<orbit<<" "<<sizes[0]<<" "<<sizes[1]<<" "<<sizes[2]<<" "<<n<<" "<<surv<<endl;
        combined+=n;after+=surv;cnt++;
    }
    cout<<"central cases "<<cnt<<" generated dictionaries "<<face_count<<" arm weight configurations "<<label_count
        <<" combinations after contractions "<<combined<<" after rank profiles "<<passing_ranks<<" after all flats "<<after<<"\n";
    ofstream witnesses("conflicting-flats.txt");
    for(auto& b:conflicts){witnesses<<rank_bound(b);for(int x:b)witnesses<<" "<<x;witnesses<<"\n";}
    return 0;
}
