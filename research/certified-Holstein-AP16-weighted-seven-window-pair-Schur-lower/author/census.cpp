#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;using K=uint64_t;using U=uint32_t;using I=int64_t;
constexpr uint64_t PCAP=1500000,QCAP=4000000;
size_t pow2(size_t n){size_t p=1;while(p<n)p<<=1;return p;}
struct Map{
 vector<K> keys;vector<U> vals;size_t mask;U n=0;
 Map(size_t cap):keys(cap,UINT64_MAX),vals(cap),mask(cap-1){assert(cap&&(cap&(cap-1))==0);}
 static K hash(K x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
 U find(K k)const{size_t i=hash(k)&mask;while(keys[i]!=k){if(keys[i]==UINT64_MAX)return UINT32_MAX;i=(i+1)&mask;}return vals[i];}
 bool insert(K k){size_t i=hash(k)&mask;while(keys[i]!=UINT64_MAX){if(keys[i]==k)return false;i=(i+1)&mask;}keys[i]=k;vals[i]=n++;return true;}
};
I costs[7][2][71];constexpr K PMASK=(1ULL<<49)-1;
template<class F>void neighbors(K k,F func){
 int e=k>>49;K t=k&PMASK;
 for(int j=0;j<6;j++)if((e>>j&3)==1||(e>>j&3)==2)func((K(e^(3<<j))<<49)|t);
 for(int j=0;j<7;j++)if(e>>j&1){int r=(t>>(7*j))&127;K step=1ull<<(7*j);assert(r<70);if(r)func(k-step);func(k+step);}
}
int main(){
 auto t0=chrono::steady_clock::now();ifstream f("census-input.txt");string den;f>>den;
 for(int j=0;j<7;j++)for(int o=0;o<2;o++)for(int r=0;r<=70;r++)f>>costs[j][o][r];
 ofstream out("census.json");out<<"{\"sectors\":[";bool first=true;string status="all-censuses-passed";
 for(int sector=1;sector<=3;sector++){
  int n,ne;uint64_t expected;f>>n>>expected>>ne;assert(n==sector&&expected<=PCAP);
  vector<K> states;states.reserve(expected);Map P(pow2(2*expected));Map Q(pow2(2*(QCAP+1)));
  for(int i=0;i<ne;i++){
   int e;I B;f>>e>>B;assert(__builtin_popcount((unsigned)e)==n);
   I suff[8]={};for(int j=6;j>=0;j--)suff[j]=suff[j+1]+*min_element(costs[j][(e>>j)&1],costs[j][(e>>j)&1]+71);
   auto rec=[&](auto self,int j,I budget,K t)->void{
    if(j==7){K key=(K(e)<<49)|t;assert(P.insert(key));states.push_back(key);return;}
    for(int r=0;r<=70;r++){I v=costs[j][(e>>j)&1][r];if(v+suff[j+1]<=budget)self(self,j+1,budget-v,t|(K(r)<<(7*j)));}
   };rec(rec,0,B,0);
  }
  assert(states.size()==expected&&P.n==expected);uint64_t epp=0,epq=0;bool qok=true;
  try{for(K k:states){neighbors(k,[&](K z){if(P.find(z)!=UINT32_MAX)epp++;else{epq++;Q.insert(z);if(Q.n>QCAP)throw 1;}});}}catch(int){qok=false;status="Q-cap-blocked";}
  uint64_t bytes=0;if(qok){uint64_t pcap=pow2(2*P.n),qcap=pow2(2*Q.n);bytes=12*(pcap+qcap)+8*(P.n+Q.n)+12*(epp+2*epq)+8*(P.n+Q.n+2)+128*(P.n+Q.n)+512*1024*1024ULL;if(bytes>uint64_t(3.5*1024*1024*1024)){status="memory-cap-blocked";qok=false;}}
  if(!first)out<<",";first=false;out<<"{\"n\":"<<n<<",\"P\":"<<P.n<<",\"QcCountOrLower\":"<<Q.n<<",\"EPPDirected\":"<<epp<<",\"EPQDirected\":"<<epq<<",\"complete\":"<<(qok?"true":"false")<<",\"conservativeBytes\":"<<bytes<<"}";out.flush();
  cerr<<"n "<<n<<" P "<<P.n<<" Q "<<Q.n<<" EPP "<<epp<<" EPQ "<<epq<<" estimated bytes "<<bytes<<" "<<status<<"\n";
  if(!qok)break;
 }
 out<<"],\"status\":\""<<status<<"\",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"}\n";
}
