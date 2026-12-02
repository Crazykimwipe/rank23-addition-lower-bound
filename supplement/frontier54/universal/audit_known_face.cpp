#define NINE_KNOWN_FACE
#include "nine_walk.cpp"
int main(){
    init();for(int i=0;i<9;i++)axes.set(1<<i);
    ifstream in("known-face-inputs.txt");assert(in);int gates,round=0;
    while(in>>gates){
        map<int,int> mult;for(int i=0;i<23;i++){int v;in>>v;++mult[v];}
        mandatory.reset();extra_pool.reset();doubled.clear();Mask expected;
        for(auto [v,m]:mult){
            expected.set(v);if(m==2)doubled.push_back(v);
            if(m==2 || axes[v])mandatory.set(v);else extra_pool.set(v);
        }
        mandatory_nonaxis=mandatory&~axes;needed=extra_pool.count();local_cuts.clear();
        distinct_outputs.clear();nodes=finished=accepted=0;
        int helpers=gates-int((expected&~axes).count());
        walk(axes,{},extra_pool,needed,helpers);
        assert(accepted==1);cout<<"published face "<<round++<<" gates "<<gates<<" helpers "<<helpers<<" accepted "<<accepted<<endl;
    }
    assert(round==3);return 0;
}
