// Orbital sums at rs=1. Hartree, per electron.
#include<bits/stdc++.h>
using namespace std;
struct Orb {int x,y,z,s; int sq()const{return x*x+y*y+z*z;}
 int key()const{return (((x+32)*65+y+32)*65+z+32)*4+s+1;}};
Orb diff(Orb x,Orb y,Orb z){return {x.x+y.x-z.x,x.y+y.y-z.y,x.z+y.z-z.z,x.s+y.s-z.s};}
int tab[65*65*65*4],N,M,dim;
double eps,coeff[600];vector<Orb> o;
int via(int a,int b,int i){return tab[diff(o[a],o[b],o[i]).key()];}
double pot(int a,int i){auto x=o[a],y=o[i];if(x.s!=y.s)return 0;
 int u=x.x-y.x,v=x.y-y.y,w=x.z-y.z;return coeff[u*u+v*v+w*w];}
// caller ensures conservation
double V(int a,int b,int i,int j){return pot(a,i)-pot(a,j);}
double den(int a,int b,int i,int j){return eps*(o[a].sq()+o[b].sq()-o[i].sq()-o[j].sq());}
vector<vector<int>> perms;
array<int,3> orbit(array<int,3> x){
 auto best=x;
 for(auto &p:perms){array<int,3>y={p[x[0]],p[x[1]],p[x[2]]};sort(y.begin(),y.end());best=min(y,best);}
 return best;
}
int main(int argc,char**argv){
 dim=atoi(argv[1]); N=atoi(argv[2]);double cut=atof(argv[3]);
 double vol=N*M_PI*(dim==2?1.:4./3.), L=pow(vol,1./dim), dk=2*M_PI/L;
 eps=dk*dk/2;
 double fermi=pow(N/(dim==2?2*M_PI:8*M_PI/3),1./dim);
 for(int i=1;i<600;i++) coeff[i]=(dim==2?2*M_PI:4*M_PI)/vol/pow(dk*sqrt(i),dim-1);
 for(int x=-12;x<=12;x++)for(int y=-12;y<=12;y++)for(int z=-12;z<=12;z++)for(int s:{0,1}){
 Orb a={x,y,z,s};if((dim==3||z==0)&&a.sq()<=cut*cut*fermi*fermi+1e-10)o.push_back(a);}
 sort(o.begin(),o.end(),[](Orb a,Orb b){return make_pair(a.sq(),a.key())<make_pair(b.sq(),b.key());});
 M=o.size();assert(M>N&&o[N].sq()>o[N-1].sq()&&o.back().sq()<144 && o[N-1].sq()<=17);
 fill(begin(tab),end(tab),-1);for(int i=0;i<M;i++)tab[o[i].key()]=i;
 int p[3]={0,1,2};
 do{for(int h=0;h<(1<<(dim+1));h++){vector<int> perm;
 for(int i=0;i<N;i++){Orb a=o[i];int t[3]={a.x,a.y,a.z};for(int j=0;j<dim;j++)if((h>>j)&1)t[j]=-t[j];
 Orb b={t[p[0]],t[p[1]],t[p[2]],a.s^(h>>dim)};perm.push_back(tab[b.key()]);assert(perm.back()>=0&&perm.back()<N);}
 perms.push_back(perm);}}while(next_permutation(p,p+dim));
 long double e2=0,n2=0,ep=0,eh=0,et=0,n3=0;long long doubles=0,triples=0,holes=0;
 map<array<int,3>,int> orbs;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
 for(int a=N;a<M;a++){int b=via(i,j,a);if(b<=a)continue;
 double v=V(a,b,i,j),D=den(a,b,i,j);e2+=v*v/D;n2+=v*v/(D*D);doubles++;}
 for(int k=j+1;k<N;k++)orbs[orbit({i,j,k})]++;}
 for(auto [h,w]:orbs){
    holes+=w;
    Orb ijk=diff(o[h[0]],o[h[1]],{0,0,0,0});ijk=diff(ijk,o[h[2]],{0,0,0,0});
    for(int A=N;A<M;A++)for(int B=A+1;B<M;B++){
       auto v=diff(ijk,{0,0,0,0},o[A]);v=diff(v,{0,0,0,0},o[B]);if(v.s<0||v.s>1)continue;
       int C=tab[v.key()];if(C<=B)continue;
       triples+=w;int f[]={A,B,C};double P=0,H=0;
       for(int l=0;l<3;l++)for(int r=0;r<3;r++){
         int i=h[l],j=h[(l+1)%3],k=h[(l+2)%3],a=f[r],b=f[(r+1)%3],c=f[(r+2)%3];
         int e=via(i,j,a),m=via(a,b,i);
         if(e>=N&&e!=a)P-=V(b,c,e,k)*V(a,e,i,j)/den(a,e,i,j);
         if(m>=0&&m<N&&m!=i)H+=V(m,c,j,k)*V(a,b,i,m)/den(a,b,i,m);
       }
       double D=den(A,B,h[0],h[1])+eps*(o[C].sq()-o[h[2]].sq());
       ep+=w*P*P/D;eh+=w*H*H/D;et+=w*(P+H)*(P+H)/D;n3+=w*pow((P+H)/D,2);
    }
 }
 assert(holes==N*(N-1)*(N-2)/6);
 cout<<setprecision(14)<<dim<<" "<<N<<" "<<cut<<" "<<M<<" "<<doubles<<" "<<triples<<" "<<e2/N<<" "<<ep/N<<" "<<eh/N<<" "<<et/N<<" "<<et/e2<<" "<<n2/N<<" "<<n3/N<<" "<<clock()/1e6<<"\n";
}
