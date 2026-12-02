#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <cstring>
#include <stdexcept>
#include <vector>

using Mask=unsigned;
int rank3[512], rowspace[512], colspace[512], dimension[256], sumspaces[256][256];
std::vector<int> subspaces;
int quotient_image[256][256][512], projected_rows[256][256][512], projected_cols[256][256][512];
std::vector<int> terms;
std::array<Mask,512> active{};
std::array<int,23> allowed_b,allowed_c;
struct Plane {
    int a,b,rows,cols;
    int on_b[4]{},on_c[4]{};
};
std::vector<Plane> planes;
struct ThreeSpace {
    std::array<int,3> h;
    int rows,cols;
    std::array<int,8> on_b{},on_c{};
};
std::vector<ThreeSpace> triples;
bool use_three=false;

int span(int a,int x){
    int out=a;
    for(int v=0;v<8;++v) if(a&(1<<v))out|=1<<(v^x);
    return out;
}
int trans(int m){
    int z=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)z|=((m>>(3*i+j))&1)<<(3*j+i);
    return z;
}
int annihilator(int a){
    int out=0;
    for(int x=0;x<8;++x){
        bool accept=true;
        for(int v=0;v<8;++v)if((a&(1<<v))&&__builtin_parity(v&x))accept=false;
        if(accept)out|=1<<x;
    }
    return out;
}
int apply(int m,int x){
    int y=0;
    for(int i=0;i<3;++i)y|=__builtin_parity(((m>>(3*i))&7)&x)<<i;
    return y;
}
void init(){
    for(int m=0;m<512;++m){
        int space=1;
        for(int i=0;i<3;++i)space=span(space,(m>>(3*i))&7);
        rowspace[m]=space;
        rank3[m]=__builtin_ctz(__builtin_popcount((unsigned)space));
        dimension[space]=rank3[m];
        if(std::find(subspaces.begin(),subspaces.end(),space)==subspaces.end())subspaces.push_back(space);
    }
    if(subspaces.size()!=16) throw std::runtime_error("wrong three-space lattice");
    for(int m=0;m<512;++m)colspace[m]=rowspace[trans(m)];
    for(int a:subspaces)for(int b:subspaces){
        int sum=a;
        for(int x=1;x<8;++x)if(b&(1<<x))sum=span(sum,x);
        sumspaces[a][b]=sum;
    }
    for(int kb:subspaces)for(int kc:subspaces)for(int m=1;m<512;++m){
        int annih_b=annihilator(kb),annih_c=annihilator(kc);
        int left=kc,right=kb;
        for(int x=1;x<8;++x){
            if(annih_b&(1<<x))left=span(left,apply(m,x));
            if(annih_c&(1<<x))right=span(right,apply(trans(m),x));
        }
        int r=dimension[left]-dimension[kc];
        if(r!=dimension[right]-dimension[kb])throw std::runtime_error("transpose convention");
        quotient_image[kb][kc][m]=3*r;
        projected_rows[kb][kc][m]=right;
        projected_cols[kb][kc][m]=left;
    }
    for(int a=1;a<512;++a)for(int b=a+1;b<512;++b)if(b<(a^b)){
        Plane p{a,b,sumspaces[rowspace[a]][rowspace[b]],sumspaces[colspace[a]][colspace[b]]};
        for(int sig=1;sig<=3;++sig)for(int q=0;q<8;++q)for(int x=0;x<8;++x){
            int lhs=(sig&1)?q:0,rhs=(sig&2)?q:0;
            if(apply(a,x)==lhs&&apply(b,x)==rhs)p.on_c[sig]|=1<<q;
            if(apply(trans(a),x)==lhs&&apply(trans(b),x)==rhs)p.on_b[sig]|=1<<q;
        }
        planes.push_back(p);
    }
    if(planes.size()!=43435)throw std::runtime_error("dimension-two subspaces");
    if(!use_three)return;
    std::ifstream quotient("double-spans.bin",std::ios::binary);
    if(!quotient)throw std::runtime_error("missing subset-rank table");
    unsigned char bytes[10];
    while(quotient.read(reinterpret_cast<char*>(bytes),10)){
        if(bytes[8]||bytes[9]!=9)continue;
        uint64_t key=0;std::memcpy(&key,bytes,8);
        if(key>>54||!(key>>45))continue;
        int rref[9]{};
        while(key){
            int v=key&511;key>>=9;
            rref[31-__builtin_clz((unsigned)v)]=v;
        }
        ThreeSpace t{};int count=0;
        for(int i=0;i<9;++i)if(!rref[i]){
            int x=1<<i;
            for(int j=0;j<9;++j)if(rref[j]&(1<<i))x|=1<<j;
            t.h[count++]=x;
        }
        if(count!=3)throw std::runtime_error("invalid annihilator");
        t.rows=t.cols=1;
        for(int h:t.h){t.rows=sumspaces[t.rows][rowspace[h]];t.cols=sumspaces[t.cols][colspace[h]];}
        for(int sig=1;sig<8;++sig)for(int x=0;x<8;++x)for(int q=0;q<8;++q){
            bool on_b=true,on_c=true;
            for(int i=0;i<3;++i){
                int expected=sig&(1<<i)?q:0;
                on_b&=apply(trans(t.h[i]),x)==expected;
                on_c&=apply(t.h[i],x)==expected;
            }
            if(on_b)t.on_b[sig]|=1<<q;
            if(on_c)t.on_c[sig]|=1<<q;
        }
        triples.push_back(t);
    }
    if(triples.size()!=10157)throw std::runtime_error("dimension-three quotient count");
}

bool plane_constraints(){
    for(const auto &p:planes){
        const Mask both=active[p.a]|active[p.b];
        const int n=__builtin_popcount(both), r=3*dimension[p.rows], c=3*dimension[p.cols];
        if(n<std::max(r,c))return false;
        if(n!=r&&n!=c)continue;
        Mask used=both;
        while(used){
            int t=__builtin_ctz(used);used&=used-1;
            int sig=((active[p.a]>>t)&1)+2*((active[p.b]>>t)&1);
            if(n==r){allowed_b[t]&=p.rows;allowed_c[t]&=p.on_c[sig];}
            if(n==c){allowed_c[t]&=p.cols;allowed_b[t]&=p.on_b[sig];}
            if(allowed_b[t]==1||allowed_c[t]==1)return false;
        }
    }
    return true;
}

bool three_constraints(){
    for(const auto &p:triples){
        Mask used=active[p.h[0]]|active[p.h[1]]|active[p.h[2]];
        int n=__builtin_popcount(used),l=3*dimension[p.rows],r=3*dimension[p.cols];
        if(n<std::max(l,r))return false;
        if(n!=l&&n!=r)continue;
        while(used){
            int t=__builtin_ctz(used);used&=used-1;
            int sig=0;for(int i=0;i<3;++i)sig|=((active[p.h[i]]>>t)&1)<<i;
            if(n==l){allowed_b[t]&=p.rows;allowed_c[t]&=p.on_c[sig];}
            if(n==r){allowed_c[t]&=p.cols;allowed_b[t]&=p.on_b[sig];}
            if(allowed_b[t]==1||allowed_c[t]==1)return false;
        }
    }
    return true;
}

using Wide=unsigned __int128;
int pivot(Wide x){
    uint64_t hi=static_cast<uint64_t>(x>>64);
    return hi?127-__builtin_clzll(hi):63-__builtin_clzll(static_cast<uint64_t>(x));
}

bool brent_span(){
    std::array<Wide,81> basis{};
    auto absorb=[&](Wide x,bool save){
        while(x){
            int p=pivot(x);
            if(!basis[p]){if(save)basis[p]=x;return false;}
            x^=basis[p];
        }
        return true;
    };
    for(int t=0;t<23;++t){
        for(int p=1;p<8;++p)if(allowed_b[t]&(1<<p))for(int q=1;q<8;++q)if(allowed_c[t]&(1<<q)){
            int pq=0;for(int i=0;i<3;++i)if(p&(1<<i))pq|=q<<(3*i);
            Wide col=0;
            for(int i=0;i<9;++i)if(terms[t]&(1<<i))col|=static_cast<Wide>(pq)<<(9*i);
            absorb(col,true);
        }
    }
    Wide target=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)target|=static_cast<Wide>(1)<<(9*(3*i+j)+3*j+i);
    return absorb(target,false);
}

int test(bool refine,int &rounds,bool from_existing=false){
    if(!from_existing){
    for(int h=1;h<512;++h){
        Mask a=0;
        for(size_t t=0;t<terms.size();++t) if(__builtin_parity(terms[t]&h))a|=1u<<t;
        active[h]=a;
    }
    int sumrank=0,ninvert=0;
    for(auto m:terms){sumrank+=rank3[m];ninvert+=(rank3[m]==3);}
    if(sumrank<27 || (sumrank==27&&ninvert))return 1;
    allowed_b.fill(255);allowed_c.fill(255);
    if(refine&&!plane_constraints())return 5;
    if(refine&&use_three&&!three_constraints())return 8;
    }
    bool changed=true;
    while(changed){
        ++rounds;
        changed=false;
        for(int kb:subspaces) for(int kc:subspaces){
            if(kb==255 ||kc==255 || (!refine && (kb!=1 ||kc!=1)))continue;
            Mask available=0;
            for(int t=0;t<23;++t)if((allowed_b[t]&~kb)!=0&&(allowed_c[t]&~kc)!=0)available|=1u<<t;
            int bd=3-dimension[kb], cd=3-dimension[kc];
            int global=bd==1?3*cd:cd==1?3*bd:bd==2&&cd==2?11:bd==3&&cd==3?23:15;
            if(__builtin_popcount(available)<global)return 3;
            for(int h=1;h<512;++h){
                int required=quotient_image[kb][kc][h];
                if(required==0)continue;
                Mask used=available&active[h];
                int size=__builtin_popcount(used);
                if(size<required)return 4;
                if(size!=required)continue;
                while(used){
                    int t=__builtin_ctz(used);used&=used-1;
                    int pb=allowed_b[t]&projected_rows[kb][kc][h];
                    int pc=allowed_c[t]&projected_cols[kb][kc][h];
                    if((pb&~kb)==0||(pc&~kc)==0)return 2;
                    if(pb!=allowed_b[t]||pc!=allowed_c[t])changed=true;
                    allowed_b[t]=pb;allowed_c[t]=pc;
                }
            }
        }
    }
    if(refine&&!brent_span())return 6;
    return 0;
}

uint64_t near_nodes=0;
bool near_branch(){
    ++near_nodes;
    int chosen=0,score=-1,can_b=0,can_c=0;
    for(int h=1;h<512;++h){
        if(rank3[h]==3||__builtin_popcount(active[h])!=3*rank3[h]+1)continue;
        int okb=1,okc=1,mb=0,mc=0;
        Mask use=active[h];
        while(use){
            int t=__builtin_ctz(use);use&=use-1;
            int b=allowed_b[t]&rowspace[h],c=allowed_c[t]&colspace[h];
            okb&=(b!=1);okc&=(c!=1);
            mb+=dimension[allowed_b[t]]-dimension[b];
            mc+=dimension[allowed_c[t]]-dimension[c];
        }
        if(!okb&&!okc)return false;
        if((okb&&mb==0)||(okc&&mc==0))continue;
        int value=100*(2-okb-okc)+mb+mc;
        if(value>score){chosen=h;score=value;can_b=okb;can_c=okc;}
    }
    if(!chosen)return true;
    auto original_b=allowed_b,original_c=allowed_c;
    for(int side=0;side<2;++side){
        if((side==0&&!can_b)||(side==1&&!can_c))continue;
        allowed_b=original_b;allowed_c=original_c;
        Mask use=active[chosen];
        while(use){
            int t=__builtin_ctz(use);use&=use-1;
            if(side==0)allowed_b[t]&=rowspace[chosen];
            else allowed_c[t]&=colspace[chosen];
        }
        int rounds=0;
        if(test(true,rounds,true)==0&&near_branch())return true;
    }
    allowed_b=original_b;allowed_c=original_c;
    return false;
}

int main(int argc,char**argv){
    if(argc<2)throw std::runtime_error("give candidate profile file");
    use_three=argc>3&&std::string(argv[3])=="--three";
    init();
    std::ifstream file(argv[1]);
    if(!file)throw std::runtime_error("file missing");
    std::ofstream kept;
    if(argc>2)kept.open(argv[2]);
    std::map<int,int> reasons, basic;
    std::string l;
    while(std::getline(file,l)){
        size_t bar=l.find('|');
        if(bar==std::string::npos)throw std::runtime_error("bad row");
        std::istringstream a(l.substr(0,bar)),b(l.substr(bar+1));
        int id,x;a>>id;terms.clear();
        while(a>>x){terms.push_back(x);terms.push_back(x);}
        while(b>>x)terms.push_back(x);
        if(terms.size()!=23)throw std::runtime_error("wrong length");
        int count=0;
        int one=test(false,count);
        ++basic[one];
        int result=one;
        if(!one){count=0;result=test(true,count);}
        if(!result&&!near_branch())result=7;
        ++reasons[result];
        if(result==0 && kept.is_open())kept<<l<<"\n";
    }
    for(auto [k,n]:basic)std::cout<<"unprojected_reason "<<k<<" count "<<n<<"\n";
    for(auto [k,n]:reasons)std::cout<<"all_projected_reason "<<k<<" count "<<n<<"\n";
    std::cout<<"near_tight_search_nodes "<<near_nodes<<"\n";
    return 0;
}
