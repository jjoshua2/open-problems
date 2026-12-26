// CPU diagnostic of |P200 + i b|^2 for H102. Use with prepare_mixing.py.
// The real and imaginary phases drop out of Metropolis probabilities.
#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace std;
constexpr int n=102, width=64, checks=3072;
using Config=array<int,n>;
struct Meta { int off, rows, cols; };
Meta lookup[n][9][9][4];
double value[5208100], expected[checks], logbin[52][52];
Config samples[checks];
static_assert(sizeof(Meta)==12 && sizeof(Config)==408 && sizeof(double)==8);
struct alignas(64) Vec { double v[width]; };
Vec L[n+1], R[n+1];
double max_diff=0, max_cache=0;
int n_cache=0;

void advance(const Meta& b, const double* __restrict src, double* __restrict dst){
    const double* a=value+b.off;
    fill_n(dst,b.cols,0.);
    for(int r=0;r<b.rows;++r,a+=b.cols){
        double s=src[r];
        for(int c=0;c<b.cols;++c)dst[c]+=s*a[c];
    }
}

struct Path {
    Config x;
    Meta blocks[n]{};
    int q2=0,z2=0,doublons=0;
    bool ok=true;
    double logabs;
    explicit Path(const Config& bits):x(bits){
        int q=0,z=0,s=0,k=0;
        for(int i=0;i<n;++i){
            int a=x[i];
            if(ok){
                if(abs(q)>4 || abs(z)>4)ok=false;
                else{
                    blocks[i]=lookup[i][q+4][z+4][a];
                    ok=blocks[i].rows>0;
                }
            }
            q+=(a==3)-(a==0);
            z+=(a==1)-(a==2);
            q2+=q*q; z2+=z*z;
            doublons+=(a==3);
            if(a==1 || a==2){
                if(s%2==0 && a==2)++k;
                ++s;
            }
        }
        if(q || z)throw runtime_error("unbalanced");
        const double raw=q2/8.;
        logabs=-250*log(2.)-logbin[s/2][k]-raw/(1+raw/128.);
    }
    // Both outside segments are unchanged for a proposal touching sites i,j.
    void contract(int i,int j){
        if(!ok)return;
        Vec u,v;
        const double* src=L[i].v;
        for(int m=i;m<=j;++m){
            double* dst=m%2 ? u.v : v.v;
            advance(blocks[m],src,dst);
            src=dst;
        }
        double amp=0;
        for(int c=0;c<blocks[j].cols;++c)amp+=src[c]*R[j+1].v[c];
        logabs=log(hypot(amp,exp(logabs)));
        if(!isfinite(logabs))throw runtime_error("nonfinite");
    }
    // After accepted changes, refresh both sets of partial contractions.
    void cache(int lo=0, int hi=n-1){
        if(!ok)return;
        for(int i=lo;i<n;++i)advance(blocks[i],L[i].v,L[i+1].v);
        for(int i=hi;i>=0;--i){
            const auto& b=blocks[i];
            const double* a=value+b.off;
            for(int r=0;r<b.rows;++r,a+=b.cols){
                double s=0;
                #pragma omp simd reduction(+:s)
                for(int c=0;c<b.cols;++c)s+=a[c]*R[i+1].v[c];
                R[i].v[r]=s;
            }
        }
        Path full(x);
        full.logabs=log(hypot(L[n].v[0],exp(full.logabs)));
        ++n_cache;
        max_cache=max(max_cache, abs(logabs-full.logabs));
        if(!(max_cache<1e-8))throw runtime_error("cache mismatch");
        logabs=full.logabs;
    }
};

void report(const Path& p, int quarter, const char* start, int id, int sweep,
            int accepts=0, int first=0){
    cout<<quarter<<','<<start<<','<<id<<','<<sweep<<','<<p.logabs<<','
        <<p.doublons/double(n)<<','<<p.q2/double(n)<<','<<p.z2/double(n)<<','
        <<(!p.ok)<<','<<accepts<<','<<first<<'\n';
}

void chain(int quarter, bool born, int id, int sweeps){
    mt19937_64 rng(849315000ULL+10000*quarter+1000*born+id);
    uniform_int_distribution<int> site(0,n-1);
    uniform_real_distribution<double> unit(0.,1.);
    Config x{};
    if(born)x=samples[(quarter-1)*128+id];
    else for(int bit:{1,2}){
        Config row{};
        fill_n(row.begin(),51,bit);
        shuffle(row.begin(),row.end(),rng);
        for(int i=0;i<n;++i)x[i]+=row[i];
    }
    Path p(x);
    p.contract(0,n-1);
    p.cache();
    int accepts=0,first=p.ok?0:-1;
    const char* start=born?"born":"uniform";
    report(p,quarter,start,id,0,accepts,first);
    for(int t=1;t<=n*sweeps;++t){
        Config y=p.x;
        int i=site(rng),j=site(rng);
        if(unit(rng)<quarter/4.){
            while(i==j)j=site(rng);
            swap(y[i],y[j]);
        }else{
            int bit=(rng()&1)?1:2;
            while(!(y[i]&bit))i=site(rng);
            while(y[j]&bit)j=site(rng);
            y[i]^=bit;
            y[j]^=bit;
        }
        if(y[i]!=p.x[i]){
            Path next(y);
#ifdef DIRECT
            // Optional cross-check without any cached proposal contractions.
            next.contract(0,n-1);
#else
            if(p.ok)next.contract(min(i,j),max(i,j));
            else next.contract(0,n-1);
#endif
            if(log(unit(rng))<2*(next.logabs-p.logabs)){
                ++accepts;
#ifdef DIRECT
                next.cache();
#else
                if(p.ok)next.cache(min(i,j),max(i,j));
                else next.cache();
#endif
                p=next;
                if(first<0 && p.ok)first=t;
            }
        }
        int sweep=t/n;
        if(t%n==0 && ((sweep&(sweep-1))==0 || sweep==sweeps))
            report(p,quarter,start,id,sweep,accepts,first);
    }
}

int main(int argc,char** argv){
    if(argc!=5)throw runtime_error("usage: mixing table.bin count sweeps quarter (1,2,0 for both)");
    int count=stoi(argv[2]), sweeps=stoi(argv[3]), quarter=stoi(argv[4]);
    if(count<1 || count>128 || sweeps<1 || quarter<0 || quarter>2)throw runtime_error("invalid option");
    ifstream f(argv[1],ios::binary);
    auto load=[&](auto& a){if(!f.read(reinterpret_cast<char*>(&a),sizeof a))throw runtime_error("data");};
    load(lookup);load(value);load(samples);load(expected);
    for(auto& site:lookup)for(auto& q:site)for(auto& z:q)for(auto& b:z)
        if(b.rows<0 || b.rows>width || b.cols<0 || b.cols>width || b.off<0 ||
           b.off>5208100-b.rows*b.cols)throw runtime_error("invalid table");
    for(const auto& x:samples)for(int a:x)
        if(a<0 || a>3)throw runtime_error("invalid site");
    for(int m=0;m<=51;++m)
        for(int k=1;k<=m;++k)
            logbin[m][k]=logbin[m][k-1]+log(double(m-k+1)/k);
    L[0].v[0]=R[n].v[0]=1.;
    cout<<setprecision(14)<<"quarters,start,id,sweeps,logabs,double,q2,z2,off,accepted,first\n";
    for(int i=0;i<checks;++i){
        Path p(samples[i]);p.contract(0,n-1);
        max_diff=max(max_diff,abs(p.logabs-expected[i]));
        if(i>=256 && i<512)report(p,0,"iid",i,0);
    }
    cerr<<"logabs max error "<<max_diff<<" on "<<checks<<" checks\n";
    if(!(max_diff<1e-9))throw runtime_error("bad logabs");
    for(int k=0;k<count;++k){
        for(int q:{2,1})if(!quarter || quarter==q)
            for(bool born:{false,true})chain(q,born,k,sweeps);
        cout.flush();
        if(k<4 || k%8==7 || k+1==count)cerr<<k+1<<" per group, CPU seconds "<<clock()/double(CLOCKS_PER_SEC)
            <<", "<<n_cache<<" cached contractions checked, max error "<<max_cache<<'\n';
    }
}
