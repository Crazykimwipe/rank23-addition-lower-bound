// Exhaust actual target subsets first, then test reachability allowing at most one helper.
// Compare this specification with nine_walk's chronological enumeration on small spaces.
#define NINE_GRAMMAR_TEST
#include "nine_walk.cpp"
#include <random>
unsigned close_set(unsigned seed,unsigned allowed){
    unsigned prev;
    do{
        prev=seed;
        for(int x=1;x<16;x++)if((seed>>x)&1)
            for(int y=1;y<x;y++)if((seed>>y)&1 && ((allowed>>(x^y))&1))seed|=1u<<(x^y);
    }while(prev!=seed);
    return seed;
}
unsigned encode(const Mask& v){
    unsigned n=0;for(int i=1;i<16;i++)if(v[i])n|=1u<<i;return n;
}
int main(){
    mt19937 gen(208011);
    for(int i:{1,2,4,8})axes.set(i);
    int total=0,positive=0,requires_helper=0;
    for(int trial=0;trial<200;trial++){
        mandatory=axes;extra_pool.reset();
        for(int v=1;v<16;v++)if(!axes[v]){
            int t=gen()%5;if(t==0)mandatory.set(v);else if(t<=3)extra_pool.set(v);
        }
        mandatory_nonaxis=mandatory&~axes;unsigned pool=encode(extra_pool);
        for(int n=0;n<=min(4,int(extra_pool.count()));n++)for(int use_help=0;use_help<=1;use_help++){
            needed=n;enumerated.clear();local_cuts.clear();walk(axes,{},extra_pool,n,use_help);
            set<unsigned> expected;
            for(unsigned s=pool;;s=(s-1)&pool){
                if(__builtin_popcount(s)==n){
                    unsigned goals=encode(mandatory)|s, from=encode(axes);
                    bool immediate=(close_set(from,goals)&goals)==goals,ok=immediate;
                    if(use_help&&!ok)for(int h=1;h<16;h++){
                        if((close_set(from,goals|(1u<<h))&goals)==goals){ok=true;break;}
                    }
                    if(ok){expected.insert(s);positive++;requires_helper+=!immediate;}
                }
                if(!s)break;
            }
            assert(enumerated==expected);total++;
        }
    }
    cout<<"verified instances "<<total<<" feasible subsets "<<positive<<" needing helper "<<requires_helper<<endl;
    return 0;
}
