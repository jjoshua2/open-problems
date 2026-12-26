function alternate() {
const pi=Math.PI,n=3/(32*pi),h=[[.1125299,.3373678],[.6564283,.2964706]],Y=[[1.1243596,1.0978495],[1.82844305,-.5646996]],oldX=[[1.1443786,1],[2.29142545,-.6337586]],kernel=Y.map(([p,c])=>[1/(4*p),c/(4*pi*p)**1.5]),ny=kernel.reduce((z,e)=>z+e[1],0),nx=n-ny,xd=oldX.reduce((s,[p,c])=>s+c/(4*pi*p)**1.5,0),X=oldX.map(([p,c])=>[p,c*nx/xd]);
function chol(A){let L=A.map(r=>r.map(()=>0));for(let i=0;i<A.length;i++)for(let j=0;j<=i;j++){let v=A[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(!(v>0))throw Error('not PD');L[i][j]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}return L}
function lower(L,b){let y=[];for(let i=0;i<b.length;i++){let v=b[i];for(let j=0;j<i;j++)v-=L[i][j]*y[j];y.push(v/L[i][i])}return y}
function backward(L,y){let x=y.slice();for(let i=x.length-1;i>=0;i--){let v=x[i];for(let j=i+1;j<x.length;j++)v-=L[j][i]*x[j];x[i]=v/L[i][i]}return x}
function chain(m,end){let ret=[],len=m+(end?1:0);for(let i=0;i<2**m;i++)for(let j=0;j<2**len;j++){let A=Array.from({length:m},()=>Array(m).fill(0)),b=Array(m).fill(0),coef=1,c=0;for(let k=0;k<m;k++){let [p,w]=h[(i>>k)&1];A[k][k]+=p;coef*=w}
for(let k=0;k<len;k++){let[p,w]=kernel[(j>>k)&1];coef*=w;if(end&&(k===m-1||k===m)){let a=k===m-1?m-1:0;A[a][a]+=p;b[a]+=p;c+=p}else{let a=k,bb=(k+1)%m;A[a][a]+=p;A[bb][bb]+=p;A[a][bb]-=p;A[bb][a]-=p}}
let L=chol(A),y=lower(L,b),det=L.reduce((s,r,j)=>s*r[j]*r[j],1);c-=y.reduce((s,v)=>s+v*v,0);ret.push([Math.max(c,0),coef*(pi**m/det)**1.5])}return ret}
let ts=[0,ny*h.reduce((s,[p,c])=>s+c*(pi/p)**1.5,0)];for(let m=2;m<=6;m++)ts.push(chain(m,false).reduce((s,e)=>s+e[1],0));let lam=ts[6]**(1/6),base=ts.slice(1,6).reduce((s,x,i)=>s+x/(i+1),0);
function trtail(x){let s=0,p=1;for(let j=6;j<100;j++){s+=p/j;p*=x}return s}
let lo=Math.exp(base+ts[6]*trtail(ts[6]/ts[5])),hi=Math.exp(base+ts[6]*trtail(lam)),s=(lo+hi)/2;
let terms=[[0,1]];for(let j=1;j<=4;j++)for(let[p,c]of chain(j,true))terms.push([p,c/ny*(j===4?(2-lam)/(2*(1-lam)):1)]);
let rs=Array.from({length:112},(_,i)=>(i+1)/8),ks=Array.from({length:100},(_,i)=>(i+1)/20),Fk=ks.map(k=>s*X.reduce((a,[p,c])=>a+c*Math.exp(-p*k*k),0)),wk=ks.map((k,i)=>k*k*Fk[i]/20),gr=rs.map(r=>r**3/8*terms.reduce((sum,[p,c])=>sum+c*Math.exp(-p*r*r),0)*h.reduce((sum,[p,c])=>sum+2*p*c*Math.exp(-p*r*r),0));
function gl(a,b,N){let ret=[];for(let j=0;j<N;j++){let x=Math.cos(pi*(j+.75)/(N+.5));let d;for(let iter=0;iter<30;iter++){let p=1,q=x;for(let m=2;m<=N;m++){let r=((2*m-1)*x*q-(m-1)*p)/m;p=q;q=r}d=N*(p-x*q)/(1-x*x);let dx=q/d;x-=dx;if(Math.abs(dx)<2e-16)break}let P=1,Q=x;for(let m=2;m<=N;m++){let r=((2*m-1)*x*Q-(m-1)*P)/m;P=Q;Q=r}d=N*(P-x*Q)/(1-x*x);let t=a+(b-a)*(1+x)/2;ret.push([t,t*(b-a)/((1-x*x)*d*d)])}return ret}
let nodes=[...gl(0,1,6),...gl(1,6,8),...gl(6,40,10)],eq=nodes.map(([t,w])=>Fk.map(f=>Math.exp(-t*Math.sqrt(1-f))));
function j(l,x){if(x<1.5){let d=1;for(let k=3;k<=2*l+1;k+=2)d*=k;let a=x**l/d,s=a;for(let k=1;k<=20;k++){a*=-x*x/(2*k*(2*l+2*k+1));s+=a}return s}
let sn=Math.sin(x),cs=Math.cos(x),a=sn/x,b=(sn-x*cs)/x**2;if(l===0)return a;if(l===1)return b;let c=3*b/x-a;if(l===2)return c;return 5*c/x-b}
let J=Array.from({length:4},(_,l)=>rs.map(r=>ks.map(k=>j(l,r*k)))),cache=new Map;
function moment(l,p){let z=Math.sqrt(pi/p)/2;for(let k=1;k<=l+1;k++)z*=(2*k-1)/(2*p);return z}
function fun(l,typ,t){let key=[l,typ,t].join(':');if(cache.has(key))return cache.get(key);let data=typ===0?h.map(([p,c])=>[p+t,c]):[[t,1]],norm=typ===0?h.reduce((s,[p,c])=>s+c*moment(l,p+2*t),0):1,v=ks.map(k=>k**l*data.reduce((s,[p,c])=>s+c*Math.exp(-k*k/(4*p))/(2*p)**(l+1.5),0)/Math.sqrt(norm));let hank=eq.map(e=>J[l].map(row=>Math.sqrt(2/pi)*row.reduce((s,b,k)=>s+b*e[k]*wk[k]*v[k],0)));let obj={v,hank};cache.set(key,obj);return obj}
function gram(f,g,t=-1){return wk.reduce((s,w,k)=>s+w*f.v[k]*g.v[k]*(t<0?1:eq[t][k]),0)}
function cross(f,g){let sum=0;for(let t=0;t<nodes.length;t++)for(let r=0;r<rs.length;r++)sum+=nodes[t][1]*gr[r]*f.hank[t][r]*g.hank[t][r];return sum}
function solve(l,alpha,gs){let u=fun(l,0,alpha),v=fun(l+1,0,alpha),d=gs.length,slots=[...gs.map(z=>[u,fun(l+1,1,z)]),...gs.map(z=>[fun(l,1,z),v])],x=slots.map(([a,b])=>cross(a,b)),T=slots.map(([a,b],i)=>slots.map(([c,d2],j)=>{let z=i<d&&j<d?gram(b,d2):i>=d&&j>=d?gram(a,c):0;for(let t=0;t<nodes.length;t++)z+=nodes[t][1]*gram(a,c,t)*gram(b,d2,t);return z})),L=chol(T),y=lower(L,x),coeff=backward(L,y),raw=y.reduce((s,v)=>s+v*v,0),saving=raw*ny*(l+1)/(s*s*n);return {l,alpha,T,x,coeff:coeff.map(v=>v/Math.max(...coeff.map(Math.abs))),saving,pivots:L.map((r,i)=>r[i]**2)}}
let old=[0,1,2].map(l=>solve(l,.1,[[.15,.14,.18][l]])),rows=[.04,.07,.1,.13,.18,.25].map(a=>({alpha:a,parts:[0,1,2].map(l=>solve(l,a,[.06,.12,.2,.35]))}));return{constants:{n,nx,ny,s,lo,hi,ts,lam},old,rows,quadrature:{nodes:24,ks:100,rs:112}}}
console.log(JSON.stringify(alternate(),null,2));
