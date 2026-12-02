#pragma once

// A necessary bound on each over F2 two-slice pencil at flattening equality.
// Requires the nine-dimensional RREF indexing and matrix helpers from double_search.
namespace pencil_bounds {
struct Pencil {
    int a,b,rank,annihilator_index;
    std::array<int,8> cap;
};
std::vector<Pencil> pencils;
int spaces[512],dims[256];

int span(int mask,int x){
    int out=mask;for(int v=0;v<8;++v)if(mask&(1<<v))out|=1<<(v^x);
    return out;
}
int physical(int m,int x){
    int y=0;for(int i=0;i<3;++i)y|=__builtin_parity(((m>>(3*i))&7)&x)<<i;
    return y;
}
int sum(int a,int b){
    for(int x=1;x<8;++x)if(b&(1<<x))a=span(a,x);
    return a;
}
int ann_index(int h,int j){
    auto coords=insert(insert({},h),j);
    Basis orth{};
    for(int i=0;i<9;++i)if(!coords[i]){
        int x=1<<i;
        for(int t=0;t<9;++t)if(coords[t]&(1<<i))x|=1<<t;
        orth=insert(orth,x);
    }
    int mask=0;
    for(int i=0;i<9;++i)if(orth[i])mask|=1<<i;
    int index=offsets[mask];
    for(auto row:orth)index+=packed[mask][row];
    return index;
}
int compound(int subset,const int domains[4]){
    Basis basis{};
    for(int s=1;s<4;++s)if(subset&(1<<(s-1))){
        for(int x=1;x<8;++x)if(domains[s]&(1<<x))
            basis=insert(basis,((s&1)?x:0)|((s&2)?(x<<3):0));
    }
    int d=0;for(auto v:basis)d+=(v!=0);
    return d;
}
void init(){
    for(int m=0;m<512;++m){
        int x=1;for(int i=0;i<3;++i)x=span(x,(m>>(3*i))&7);
        spaces[m]=x;dims[x]=rank_matrix[m];
    }
    for(int a=1;a<512;++a)for(int b=a+1;b<512;++b)if(b<(a^b)){
        int rows=sum(spaces[a],spaces[b]),cols=sum(spaces[transpose(a)],spaces[transpose(b)]);
        int left=3*dims[rows],right=3*dims[cols],m=std::max(left,right);
        Pencil p{a,b,m,ann_index(a,b),{}};
        if(dense[p.annihilator_index]>m)continue;
        int pb[4]={255,255,255,255},pc[4]={255,255,255,255};
        for(int s=1;s<4;++s){
            int qc=0,qb=0;
            for(int q=0;q<8;++q)for(int x=0;x<8;++x){
                int l=(s&1)?q:0,r=(s&2)?q:0;
                if(physical(a,x)==l&&physical(b,x)==r)qc|=1<<q;
                if(physical(transpose(a),x)==l&&physical(transpose(b),x)==r)qb|=1<<q;
            }
            if(left==m){pb[s]&=rows;pc[s]&=qc;}
            if(right==m){pc[s]&=cols;pb[s]&=qb;}
        }
        for(int sub=1;sub<8;++sub){
            int br=1,cr=1;
            for(int s=1;s<4;++s)if(sub&(1<<(s-1))){br=sum(br,pb[s]);cr=sum(cr,pc[s]);}
            int c=m;
            if(left==m)c=std::min({c,3*dims[br],3*compound(sub,pc)});
            if(right==m)c=std::min({c,3*dims[cr],3*compound(sub,pb)});
            p.cap[sub]=c;
        }
        p.cap[1]=std::min(p.cap[1],m-3*rank_matrix[b]);
        p.cap[2]=std::min(p.cap[2],m-3*rank_matrix[a]);
        p.cap[4]=std::min(p.cap[4],m-3*rank_matrix[a^b]);
        pencils.push_back(p);
    }
}
int signature(const Pencil &p,int x){
    return __builtin_parity(p.a&x)+2*__builtin_parity(p.b&x);
}
}
