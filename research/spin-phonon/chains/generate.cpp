// Deterministic integer proposal and exact componentwise spectral enclosures.
// g++ -O3 -std=c++17 generate.cpp -lgmpxx -lgmp -o generate
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z=mpz_class;
using V=vector<Z>;
const Z scale=Z(1)<<80;
struct Graph {
    int n,k,mask,edges;
    bool period;
    vector<int> id,reps,adj,offset;
    Graph(int n,int k,bool p): n(n),k(k),mask((1<<n)-1),edges(n-!p),period(p),id(1<<n,-1){
        assert(n%2==0 && n>=8 && n<=24 && 2*k<=n && k>=0);
        for(int m=0;m<=mask;m++) if(__builtin_popcount(m)==k && id[m]<0){
            int t=0;
            for(int j=0;j<n;j++) t=t*2+((m>>j)&1);
            for(int x:{m,t}) for(int j=0;j<(period?n:1);j++){
                assert(x>=m);
                id[x]=reps.size();
                if(2*k==n) {assert((mask^x)>=m); id[mask^x]=reps.size();}
                x=((x<<1)&mask)|(x>>(n-1));
            }
            reps.push_back(m);
        }
        offset.push_back(0);
        for(int x:reps){
            for(int j=0;j<edges;j++){
                int a=1<<j,b=1<<((j+1)%n);
                if(bool(a&x)!=bool(b&x)){
                    int dest=id[x^a^b]; assert(dest>=0);
                    adj.push_back(dest);
                }
            }
            offset.push_back(adj.size());
        }
    }
    void row(Z &s,int i,const V &v)const{
        s=(offset[i+1]-offset[i])*v[i];
        for(int j=offset[i];j<offset[i+1];j++) s+=v[adj[j]];
    }
    // Min and max ratios of Hx/x on strictly positive x. Integer floor and ceil.
    bool certify(const V& v,Z &L,Z &U)const{
        L=1000*scale; U=-L;
        Z s,z,h;
        for(int i=0;i<(int)v.size();i++){
            if(v[i]<=0)return false;
            row(s,i,v);
            h=scale*(edges*v[i]-2*s);
            mpz_fdiv_q(z.get_mpz_t(),h.get_mpz_t(),v[i].get_mpz_t()); if(z<L)L=z;
            mpz_cdiv_q(z.get_mpz_t(),h.get_mpz_t(),v[i].get_mpz_t()); if(z>U)U=z;
            if(U-L>4)return false;
        }
        return true;
    }
};

int main(int argc,char**argv){
    assert(argc==3);
    string cell=argv[1]; int n=stoi(cell),k=stoi(argv[2]);
    assert(cell==to_string(n)+"P" || cell==to_string(n)+"O");
    Graph G(n,k,cell.back()=='P');
    int size=G.reps.size();
    V v(size,Z(1)),u(size);
    Z x,old=1,best,L,U;
    int step=0,alpha=0;
    // A=(edges-H)/2. Warm up and choose a polynomial filter by a power ratio.
    // Only the exact interval test can terminate successfully.
    for(;step<=2200;step++){
        if(step%40==0 && G.certify(v,L,U))break;
        if(step==190){
            Z b=(best*1024)/old-95;
            assert(b>0);
            Z a=((Z(4)<<30)+b-1)/b;
            alpha=a.get_si();
            u=v;
        }
        old=best; best=0;
        for(int i=0;i<size;i++){
            G.row(x,i,v);
            if(step<190)u[i]=x;
            else u[i]=((alpha*x)>>20)-2*v[i]-u[i];
            if(u[i]>best)best=u[i];
        }
        v.swap(u);
        if(best>(Z(1)<<209)){
            for(int i=0;i<size;i++){u[i]>>=8; v[i]>>=8;}
            best>>=8;
            old>>=8;
        }
    }
    cout<<cell<<" "<<k<<" "<<size<<" "<<step<<" "<<alpha<<" "<<L<<" "<<U<<endl;
    assert(step<=2200 && L<=U && U-L<=4);
    string name="w/"+cell+"-"+to_string(k);
    ofstream f(name+".txt");
    for(int i=0;i<size;i++)f<<G.reps[i]<<" "<<v[i]<<"\n";
    f.close(); assert(f);
    ofstream b(name+".bounds");b<<L<<" "<<U<<"\n";b.close();assert(b);
}
