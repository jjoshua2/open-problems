// First entrance into a structurally supported occupation string.
// Stop *before* computing an acceptance probability for the hit.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
using namespace std;
constexpr int n=102;
using Config=array<int,n>;
unsigned char allowed[n][9][9][4];
double logbin[52][52];

bool path(const Config& x) {
    int q=4, z=4;
    for(int i=0;i<n;i++){
        int a=x[i];
        if(q<0 || q>8 || z<0 || z>8 || !allowed[i][q][z][a])return false;
        q+=(a==3)-(a==0);
        z+=(a==1)-(a==2);
    }
    return q==4 && z==4;
}

// log |b|, omitting the common -250 log(2) in the off-support region.
double log_tail(const Config& x,double penalty, double cap) {
    int q=0,s=0,k=0,cost=0;
    for(int a:x){
        q+=(a==3)-(a==0);
        cost+=q*q;
        if(a==1 || a==2){
            if(s%2==0 && a==2)++k;
            ++s;
        }
    }
    const double raw = penalty*cost;
    return -(cap>0 ? raw/(1+raw/cap) : raw)-logbin[s/2][k];
}

int main(int argc, char** argv){
    if(argc!=7)throw runtime_error("usage: first_hit mask count seed p_swap penalty cap");
    ifstream f(argv[1],ios::binary);
    if(!f.read(reinterpret_cast<char*>(allowed),sizeof allowed))throw runtime_error("mask");
    const int count=stoi(argv[2]), seed=stoi(argv[3]);
    const double swap_prob=stod(argv[4]), penalty=stod(argv[5]), cap=stod(argv[6]);
    for(int m=0;m<=51;++m)
        for(int k=1;k<=m;k++)
            logbin[m][k]=logbin[m][k-1]+log(double(m-k+1)/k);
    mt19937_64 rand(seed);
    uniform_int_distribution<int> site(0,n-1);
    uniform_real_distribution<double> unit(0.,1.);
    for(int r=0;r<count;r++){
        Config x{};
        for(int bit:{1,2}){
            Config row{};
            fill_n(row.begin(),51,bit);
            shuffle(row.begin(),row.end(),rand);
            for(int i=0;i<n;++i)x[i]+=row[i];
        }
        // Per-start proposal stream, paired across all penalties.
        mt19937_64 rng(static_cast<unsigned long long>(seed)*1000000+r);
        int steps=0;
        double prev=log_tail(x,penalty,cap);
        while(!path(x) && steps<n*256){
            steps++;
            Config y=x;
            if(unit(rng)<swap_prob){
                int i=site(rng), j=site(rng);
                while(i==j)j=site(rng);
                swap(y[i],y[j]);
            }else{
                int bit=(rng()&1)?1:2, i=site(rng),j=site(rng);
                while(!(y[i]&bit))i=site(rng);
                while(y[j]&bit)j=site(rng);
                y[i]^=bit;
                y[j]^=bit;
            }
            if(path(y)){x=y;break;}
            double next=log_tail(y,penalty,cap);
            if(log(unit(rng))<2*(next-prev)){x=y;prev=next;}
        }
        cout<<(path(x)?steps:-1)<<" ";
        for(int a:x)cout<<a;
        cout<<"\n";
    }
}
