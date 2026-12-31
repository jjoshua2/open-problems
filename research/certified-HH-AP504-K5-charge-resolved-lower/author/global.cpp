#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using LL=long long;const LL INF=1LL<<62;const int NS=256,N=504;
LL C[4][NS][4];double t0,limit;
void req(bool x,const char*s){if(!x)throw runtime_error(s);}
double secs(){return omp_get_wtime()-t0;}
void guard(){ifstream f("/proc/meminfo");string s;long x;bool found=false;while(f>>s>>x){string z;getline(f,z);if(s=="MemAvailable:"){req(x>=1048576,"aggregate memory");found=true;break;}}req(found&&secs()<limit,"DP time/mem guard");}
LL add(LL a,LL b){if(a==INF)return INF;__int128 r=(__int128)a+b;req(r>-INF&&r<INF,"INF guard");return(LL)r;}
int main(){try{t0=omp_get_wtime();limit=stod(getenv("REMAINING_GLOBAL"));guard();ifstream f("global-costs.tsv");for(int s=0;s<NS;s++)for(int d=0;d<4;d++)for(int c=0;c<4;c++)req(bool(f>>C[c][s][d]),"missing costs");string excess;req(!(f>>excess),"extra costs");
 auto run=[&](int c,int start,bool reconstruct){LL a[NS],b[NS];fill(a,a+NS,INF);a[start]=0;vector<array<unsigned char,NS>> prev(reconstruct?N:0);
 for(int p=0;p<N;p++){fill(b,b+NS,INF);for(int s=0;s<NS;s++)if(a[s]!=INF)for(int d=0;d<4;d++){int v=(4*s+d)%NS;LL z=add(a[s],C[c][s][d]);if(z<b[v]){b[v]=z;if(reconstruct)prev[p][v]=s;}}copy(b,b+NS,a);}
 string w;if(reconstruct){int s=start;for(int p=N-1;p>=0;p--){w+=char('0'+s%4);s=prev[p][s];}req(s==start,"reconstruct closure");reverse(w.begin(),w.end());}return make_pair(a[start],w);};
 double worst=0;LL best[4];int arg[4]={0,0,0,0};
 for(int c=0;c<4;c++){guard();double st=secs();auto r=run(c,0,false);double dt=secs()-st;worst=max(worst,dt);best[c]=r.first;cerr<<"first "<<c<<" "<<dt<<endl;}
 double forecast=secs()+2*worst*1020+30;cerr<<"global forecast "<<forecast<<" remaining "<<limit<<endl;req(forecast<limit,"DP forecast");
 for(int c=0;c<4;c++){for(int s=1;s<NS;s++){guard();auto r=run(c,s,false);if(r.first<best[c]){best[c]=r.first;arg[c]=s;}}auto r=run(c,arg[c],true);req(r.first==best[c],"reconstruct");cout<<c<<" "<<best[c]<<" "<<r.second<<endl;}
 return 0;}catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}}
