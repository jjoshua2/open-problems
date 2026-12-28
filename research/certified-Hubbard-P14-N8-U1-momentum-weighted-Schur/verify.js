function census(){
const F=10n**30n,T=10n**12n,poly=x=>x*x*x-F*x*x-2n*F*F*x+F**3n;let l=17n*F/10n,u=2n*F;while(u-l>1n){let m=(l+u)/2n;if(poly(m)<0n)l=m;else u=m}
const den=F*F,at=x=>[2n*den,x*F,x*x-2n*den,x*x-x*F-den],lo=at(l),hi=at(u),c0=[0,1,2,3,4,5,6,7,6,5,4,3,2,1],E0=-12580281579225n*den/T;
function levels(a,b){let v=[a[0],a[1],a[2],a[3],-b[3],-b[2],-b[1],-b[0]];return c0.map(i=>-v[i])}
let eL=levels(hi,lo),eU=levels(lo,hi),all={};for(let w=0;w<1<<14;w++){let k=0,n=0,a=0n,b=0n;for(let i=0;i<14;i++)if((w>>i)&1){n++;k+=i;a+=eL[i];b+=eU[i]}if(n>=3&&n<=5)(all[n]??=[]).push({w,k:k%14,a,b})}
let out={};for(let [nu,nd]of [[4,4],[5,3]]){let rows=Array.from({length:14},()=>({count:0,minL:null,minU:null,P:[],qL:null}));for(let a of all[nu])for(let b of all[nd]){let k=(a.k+b.k)%14,r=rows[k],x=a.a+b.a,y=a.b+b.b;r.count++;if(r.minL===null||x<r.minL)r.minL=x;if(r.minU===null||y<r.minU)r.minU=y;if(x<E0)r.P.push([a.w,b.w,x,y]);else if(r.qL===null||x<r.qL)r.qL=x}
out[nu+":"+nd]=rows}return {den,l,u,E0,eL,eU,out}
}
function reserve(c){
const den=BigInt(c.den),E=BigInt(c.E0),T=10n**12n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),pc=w=>{let n=0;for(;w;w&=w-1)n++;return n},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a||1n};
const rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),sgn=(x,i)=>pc(x&((1<<i)-1))%2?-1:1;
function hop(s,t){let a=s&~t,b=t&~s;if(pc(a)!==1||pc(b)!==1)return null;let i=31-Math.clz32(a),j=31-Math.clz32(b);return {i,j,sign:sgn(s,i)*sgn(s^a,j)}}
function d(A,B,nu,nd){if(A[0]===B[0]&&A[1]===B[1])return nu*nd;let a=hop(B[0],A[0]),b=hop(B[1],A[1]);if(!a||!b)return 0;if((a.j+b.j-a.i-b.i+28)%14)return 0;return a.sign*b.sign}
let out={};for(let [arm,rows]of Object.entries(c.out)){let [nu,nd]=arm.split(":").map(Number),Dmax=Math.min(nu,nd),r=[];for(let [k,x]of rows.entries()){let free=fl(BigInt(x.minL)*T,den),freeU=ce(BigInt(x.minU)*T,den),gap=BigInt(x.qL)-E,P=x.P,old=-11981328383718n+50000000000n,paired=-12558853007797n+50000000000n,rec={k,count:x.count,free:[free,freeU],freePass:BigInt(x.minL)>=E,oldPass:free>=old,pairedPass:free>=paired,P:P.length,Qfloor:fl(BigInt(x.qL)*T,den)};
if(P.length&&P.length<=128&&gap>0n){let alpha=rat(gap,gap+BigInt(Dmax)*den),A=P.map((a,i)=>P.map((b,j)=>{let q=mul(alpha,rat(BigInt(d(a,b,nu,nd)),14n));return i===j?add(q,rat(BigInt(a[2])-E,den)):q})),piv=[],pass=true;
for(let i=0;i<P.length;i++){let p=A[i][i];piv.push(p);if(p[0]<=0n){pass=false;break}for(let j=i+1;j<P.length;j++)for(let l=i+1;l<P.length;l++)A[j][l]=sub(A[j][l],div(mul(A[j][i],A[i][l]),p))}
rec={...rec,alpha,piv,D:P.map(a=>P.map(b=>d(a,b,nu,nd))),pass};}
r.push(rec)}out[arm]=r}return JSON.parse(JSON.stringify(out,(_,x)=>typeof x==="bigint"?String(x):x))}

function schur(c,old){
const den=BigInt(c.den),E=BigInt(c.E0),eL=c.eL.map(BigInt),pc=w=>{let n=0;for(;w;w&=w-1)n++;return n},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a||1n},rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),sgn=(x,i)=>pc(x&((1<<i)-1))%2?-1:1,idx=(a,b)=>a+b*16384,kin=w=>{let z=0n;for(let i=0;i<14;i++)if((w>>i)&1)z+=eL[i];return z};
function act(a,b){let m=new Map,vis=0;for(let i=0;i<14;i++)if((a>>i)&1)for(let j=0;j<14;j++)if((b>>j)&1)for(let k=0;k<14;k++){let l=(i+j-k+14)%14,aa=a^(1<<i),bb=b^(1<<j);if((aa>>k&1)||(bb>>l&1))continue;let t=idx(aa|(1<<k),bb|(1<<l)),s=sgn(a,i)*sgn(aa,k)*sgn(b,j)*sgn(bb,l);m.set(t,(m.get(t)||0)+s);vis++}return {m,vis}}
let out={};for(let [arm,rows]of Object.entries(c.out)){let r=[];for(let [k,x]of rows.entries()){let P=x.P,n=P.length;if(!n){r.push({k,P:n,pass:"free"});continue}
let ids=new Map(P.map((p,i)=>[idx(p[0],p[1]),i])),D=Array.from({length:n},()=>Array(n).fill(0)),children=new Map,vis=0,links=0;
for(let [i,p]of P.entries()){let a=act(p[0],p[1]);vis+=a.vis;for(let [w,x]of a.m)if(x){if(ids.has(w)){D[ids.get(w)][i]=x;continue}let v=children.get(w);if(!v){v=Array(n).fill(0);children.set(w,v)}v[i]=x;links++}}
if(JSON.stringify(D)!==JSON.stringify(old[arm][k].D))throw Error("D mismatch");let groups=new Map;for(let [w,v]of children){let d=kin(w%16384)+kin(Math.floor(w/16384))-E;if(d<=0n)throw Error("missing Q");let a=groups.get(String(d));if(!a){a=Array.from({length:n},()=>Array(n).fill(0n));groups.set(String(d),a)}for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[i][j]+=BigInt(v[i]*v[j])}
let A=P.map((a,i)=>P.map((b,j)=>{let q=rat(BigInt(D[i][j]),14n);return i===j?add(q,rat(BigInt(a[2])-E,den)):q}));
for(let [key,C]of groups){let d=BigInt(key);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(C[i][j])A[i][j]=sub(A[i][j],rat(C[i][j]*den,196n*d))}
let original=A.map(r=>r.slice()),piv=[],pass=true;
for(let i=0;i<n;i++){let p=A[i][i];piv.push(p);if(p[0]<=0n){pass=false;break}for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++)A[j][l]=sub(A[j][l],div(mul(A[j][i],A[i][l]),p))}
r.push({k,P:n,vis,links,childCount:children.size,groups:groups.size,D,mat:original,piv,pass});
}out[arm]=r}return JSON.parse(JSON.stringify(out,(_,x)=>typeof x==="bigint"?String(x):x))}

function run(){let c=JSON.parse(JSON.stringify(census(),(_,x)=>typeof x==="bigint"?String(x):x)),o=reserve(c),s=schur(c,o),a=s["4:4"][0].mat,b=s["5:3"][0].mat;
function det(x,y,z){let [xn,xd]=x.map(BigInt),[yn,yd]=y.map(BigInt),[zn,zd]=z.map(BigInt);return xn*yn*zd*zd-zn*zn*xd*yd}
if(BigInt(a[0][0][0])<=0n||det(a[0][0],a[3][3],a[0][3])<=0n||BigInt(b[0][0][0])<=0n)throw Error("count");
return {census:c,scalar:o,weighted:s,counts:{M0K0:2,M1K0:1,M0K4:1,M0K10:1}}}console.log(JSON.stringify(run(),null,2));