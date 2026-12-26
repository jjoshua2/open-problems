const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

function kinetic(){
let cos=[[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1],[0,0],[0,1]],dp=Array.from({length:33},()=>new Map());dp[0].set("0,0",1n);let eps=[];for(let x=0;x<8;x++)for(let y=0;y<8;y++)eps.push([-cos[x][0]-cos[y][0],-cos[x][1]-cos[y][1]]);
for(let [a,b]of eps)for(let r=32;r>=1;r--)for(let [key,n]of dp[r-1]){let [x,y]=key.split(",").map(Number),k=(x+a)+","+(y+b);dp[r].set(k,(dp[r].get(k)||0n)+n)}
let out={};for(let r of [28,32]){let z=[...dp[r]].map(([k,v])=>[...k.split(",").map(Number),v.toString()]);out[r]=z}return{eps,counts:out}}

function pressure(hist,anchors,temps){
const Scl=10n**50n,cc=(x,m)=>{if(!x)throw Error(m)},ceilDiv=(a,b)=>(a+b-1n)/b;
function expNeg(x,up){cc(x[0]>=0n,"exponent");let y=x,s=0;while(cmp(y,q(1))>0n){y=D(y,q(2));s++}let t=up?y[0]*Scl/y[1]:ceilDiv(y[0]*Scl,y[1]),term=Scl,sum=Scl;for(let j=1;j<=36;j++){term=up?term*t/(Scl*BigInt(j)):ceilDiv(term*t,Scl*BigInt(j));sum+=term}if(!up)sum+=2n*ceilDiv(term*t,37n*Scl);let z=up?ceilDiv(Scl*Scl,sum):Scl*Scl/sum;for(let j=0;j<s;j++)z=up?ceilDiv(z*z,Scl):z*z/Scl;return z}
function atanhI(z){let lo=z[0]*Scl/z[1],hi=ceilDiv(z[0]*Scl,z[1]),l2=lo*lo/Scl,h2=ceilDiv(hi*hi,Scl),l=lo,h=hi,sl=0n,sh=0n;for(let j=0;j<48;j++){let d=BigInt(2*j+1);sl+=l/d;sh+=ceilDiv(h,d);l=l*l2/Scl;h=ceilDiv(h*h2,Scl)}sh+=2n*ceilDiv(h,97n);return[q(2n*sl,Scl),q(2n*sh,Scl)]}
let l2=atanhI(q(1,3));function lnI(x){cc(x[0]>0n,"log");let n=0;while(cmp(x,q(2))>=0n){x=D(x,q(2));n++}while(cmp(x,q(1))<0n){x=M(x,q(2));n--}let v=atanhI(D(S(x,q(1)),A(x,q(1))));return[A(v[0],M(q(n),l2[n>=0?0:1])),A(v[1],M(q(n),l2[n>=0?1:0]))]}
function sqrtIv(n){let s=sqrtI(q(n));return s}let sq2=sqrtIv(2);
const fc={},dim={};for(let p of [28,32]){let h=hist.counts[p].map(([a,b,n])=>[A(q(a),M(q(b),sq2[b>=0?0:1])),BigInt(n)]),e0=h.map(x=>x[0]).reduce(min),dim1=h.reduce((a,b)=>a+b[1],0n);dim[p]=lnI(q(dim1))[1];fc[p]={h,e0,dim1};}
let free={};for(let T0 of temps){let T=P(T0);for(let p of [28,32]){let f=fc[p],v=M(q(2),f.e0);if(T[0]){let sum=0n;for(let [e,n] of f.h)sum+=n*expNeg(D(S(e,f.e0),T),true);let L=lnI(q(sum,Scl))[1];v=S(v,M(M(q(2),T),L))}free[p+":"+T0]=v}}
function freeDim(p,T){return S(M(q(2),fc[p].e0),M(M(q(2),T),dim[p]))}
function atomic(U,p,T){if(!T[0])return q(U<0?U*p:0);let E0=q(U<0?U*p:0),z=0n;for(let d=Math.max(0,2*p-64);d<=p;d++){let n=comb(64,p)*comb(p,d)*comb(64-p,p-d),w=expNeg(D(S(q(U*d),E0),T),false);z+=n*w}cc(z>0n,"atomic");return S(E0,M(T,lnI(q(z,Scl))[0]))}
function dimer(U,p,T){if(!T[0])return null;let sq=sqrtIv(U*U+16),spec=[[0,0,[q(0)]],[1,0,[q(-1),q(1)]],[0,1,[q(-1),q(1)]],[2,0,[q(0)]],[0,2,[q(0)]],[1,1,[q(0),q(U),D(S(q(U),sq[0]),q(2)),D(A(q(U),sq[1]),q(2))]],[2,1,[q(U-1),q(U+1)]],[1,2,[q(U-1),q(U+1)]],[2,2,[q(2*U)]]];
let center=spec.map(([u,d,e])=>[u,d,e.map(v=>S(v,q(U*(u+d),2)))]),emin=center.flatMap(x=>x[2]).reduce(min); // lower bound on the shifted *chosen upper eigenvalues* suffices for using these uppers
let w=center.map(([u,d,es])=>[u,d,es.reduce((a,e)=>a+expNeg(D(S(e,emin),T),false),0n)]);
let n=p+1,L=n*n,dp=Array(L).fill(0n);dp[0]=Scl;for(let j=0;j<32;j++){let z=Array(L).fill(0n);for(let u=0;u<=p;u++)for(let d=0;d<=p;d++){let f=dp[u*n+d];if(!f)continue;for(let [x,y,v]of w)if(u+x<=p&&d+y<=p)z[(u+x)*n+d+y]+=f*v/Scl}dp=z}let v=dp[p*n+p];if(!v)return null;return A(q(U*p),S(M(q(32),emin),M(T,lnI(q(v,Scl))[0])))}
let out=[];for(let a of anchors){let U=a.U,p=a.p,E=P(a.upper);for(let T0 of temps){let T=P(T0),fd=A(q(U*p*p,64),free[p+":"+T0]),fb=A(q(U*p*p,64),freeDim(p,T)),fa=atomic(U,p,T),fm=dimer(U,p,T),F=min(E,fa);if(fm)F=min(F,fm);let gap=max(q(0),S(fd,F)),pure=max(q(0),S(fd,E)),baseline=max(q(0),S(fb,E)),norm=q(Math.abs(U)*p),dist=D(gap,norm);out.push({id:a.id,U,p,T:T0,Fdiag:str(fd),Fdim:str(fb),Fp:str(E),Fatom:str(fa),Fdimer:fm?str(fm):null,Fupper:str(F),source:cmp(F,E)===0n?"pure":cmp(F,fa)===0n?"atomic":"dimer",gap:str(gap),pureGap:str(pure),baseline:str(baseline),anyDiagonalDistance:str(dist),doublonDeviationPerSite:str(D(gap,q(64*Math.abs(U)))),strict:cmp(gap,baseline)>0n,rescue:gap[0]>0n&&baseline[0]===0n,positive:gap[0]>0n})}}
return {rows:out,kineticRanks:[28,32].map(p=>({p,emin:str(fc[p].e0),dim1:fc[p].dim1.toString()}))};}

function compareRows(result,old){
let rows=result.rows,counts={rows:rows.length,positive:0,strict:0,dimensionRescue:0,sameFdimRescue:0,pureRescue:0,atomicRescue:0,Dmatched:0,Dwins:0,Dnonwins:0,dimerStrict:0};for(let r of rows){let g=P(r.gap),base=max(q(0),S(P(r.Fdim),P(r.Fupper))),atom=max(q(0),S(P(r.Fdiag),min(P(r.Fp),P(r.Fatom))));r.sameFdimGap=str(base);r.atomPureGap=str(atom);r.sameFdimRescue=g[0]>0n&&base[0]===0n;r.pureRescue=g[0]>0n&&P(r.pureGap)[0]===0n;r.atomicRescue=g[0]>0n&&atom[0]===0n;if(r.positive)counts.positive++;if(cmp(g,base)>0n)counts.strict++;if(r.rescue)counts.dimensionRescue++;if(r.sameFdimRescue)counts.sameFdimRescue++;if(r.pureRescue)counts.pureRescue++;if(r.atomicRescue)counts.atomicRescue++;if(cmp(g,atom)>0n)counts.dimerStrict++;
let d0=q(r.p*r.p,64*64),d=D(g,q(64*Math.abs(r.U)));r.Dbound=str(r.U>0?S(d0,d):A(d0,d));let a=old.find(x=>x.p===32&&x.u===Math.abs(r.U)&&x.T===r.T);if(a&&r.p===32){let l=P(a.selected[0]);r.priorD=str(r.U<0?l:S(q(1,2),l));let win=r.U<0?cmp(P(r.Dbound),P(r.priorD))>0n:cmp(P(r.Dbound),P(r.priorD))<0n;r.Dwin=win;counts.Dmatched++;if(win)counts.Dwins++;else counts.Dnonwins++}}
return{rows,counts}}

// Replay: let h=kinetic(); compareRows(pressure(h,anchors,temps),priorDrows).
