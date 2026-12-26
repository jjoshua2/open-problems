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


function groupExact(b100,bi100,rnum,rden,vectors,Pn=32){
let edges=[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6]],R=q(5*b100+bi100,100),tail=D(D(pow(R,Pn+1),q(fac[Pn+1])),S(q(1),D(R,q(Pn+2)))),common=100n**BigInt(Pn)*fac[Pn];
let r=q(rnum,rden),rows=[];
for(let lm=0;lm<32;lm++){
let leaves=[];for(let i=0;i<5;i++)if(lm>>i&1)leaves.push(i+2);let n=1<<leaves.length,v=vectors[lm].map(BigInt),vmax=v.reduce((a,b)=>a>b?a:b);if(v.length!==n||v.some(x=>x<=0n))throw Error('v');let B=Array.from({length:n},()=>q(0));
for(let rm=0;rm<4;rm++){
let roots=[];for(let i=0;i<2;i++)if(rm>>i&1)roots.push(i);let sites=[...roots,...leaves],k=roots.length,nr=1<<k,dim=1<<sites.length,ed=edges.filter(([i,j])=>sites.includes(i)&&sites.includes(j)).map(([i,j])=>[sites.indexOf(i),sites.indexOf(j),BigInt(i===0&&j===1?bi100:b100)]),adj=Array.from({length:dim},(_,s)=>ed.filter(([i,j])=>((s>>i)^(s>>j))&1).map(([i,j,w])=>[s^(1<<i)^(1<<j),w]));let z=Array(n).fill(0n);
for(let rb=0;rb<nr;rb++){let w=Array(dim).fill(0n);for(let j=0;j<n;j++)w[j*nr+rb]=v[j];for(let p=0;p<=Pn;p++){let factor=common/(100n**BigInt(p)*fac[p]);for(let i=0;i<n;i++)z[i]+=factor*w[i*nr+rb];if(p<Pn)w=adj.map(a=>a.reduce((s,[j,c])=>s+c*w[j],0n));}}
let wt=M(q(2**(2-k)),5*k>=2*leaves.length?pow(r,5*k-2*leaves.length):D(q(1),pow(r,2*leaves.length-5*k)));let er=M(q(BigInt(nr)*vmax),tail);
for(let i=0;i<n;i++)B[i]=A(B[i],M(wt,A(q(z[i],common),er)));
}
let ub=q(0);for(let i=0;i<n;i++)ub=max(ub,D(B[i],q(v[i])));rows.push({lm,ub:str(ub),ceil18:String((ub[0]*10n**18n+ub[1]-1n)/ub[1])})
}
return rows;
}
function logUpper(x){let k=0;while(cmp(x,q(2))>0n){x=D(x,q(2));k++}function u(x){let w=D(S(x,q(1)),A(x,q(1))),v=q(0);for(let j=0;j<30;j++)v=A(v,D(pow(w,2*j+1),q(2*j+1)));return M(q(2),A(v,D(pow(w,61),M(q(61),S(q(1),pow(w,2))))))}return A(u(x),M(q(k),u(q(2))))}
function endpoint(rows,n,d,b100,bi100,T,k){let max18=rows.reduce((a,b)=>BigInt(b.ceil18)>a?BigInt(b.ceil18):a,0n),a=D(logUpper(q(max18,10n**18n)),q(2)),C=q(5*b100+bi100,200),B=D(q(-BigInt(n),BigInt(d)),q(3)),Aupper=q((a[0]*10n**12n+a[1]-1n)/a[1],10n**12n);T=P(T);k=P(k);let den=S(q(1),D(M(T,C),q(3)));if(den[0]<=0n||cmp(M(C,B),Aupper)>=0n)throw Error('rectangle');let E=D(S(S(B,M(q(817,1000),k)),D(M(T,Aupper),q(3))),den);if(cmp(E,q(691n**2n,8n*1000n**2n))<=0n)throw Error('monotone');let p=D(S(S(E,M(q(691,1000),sqrtI(A(k,D(E,q(2))))[1])),M(q(108,1000),T)),q(2));return{max18:String(max18),Aupper:str(Aupper),C:str(C),B:str(B),E:str(E),p:str(low(p,10n**12n)),pApprox:Number(low(p,10n**12n)[0])/Number(low(p,10n**12n)[1])}}

function lowerLog(x){let k=0;while(cmp(x,q(2))>0n){x=D(x,q(2));k++}function l(x){let w=D(S(x,q(1)),A(x,q(1))),v=q(0);for(let j=0;j<30;j++)v=A(v,D(pow(w,2*j+1),q(2*j+1)));return M(q(2),v)}return A(l(x),M(q(k),l(q(2))))}
function coshUpper(x){let k=0;while(cmp(x,q(1,2))>0n){x=D(x,q(2));k++}let sum=q(1),term=q(1);for(let j=1;j<=24;j++){term=D(M(term,x),q(j));sum=A(sum,term)}let tail=D(D(M(term,x),q(25)),S(q(1),D(x,q(26))));let s=10n**30n,lo=sum[0]*s/sum[1],u=A(sum,tail),hi=(u[0]*s+u[1]-1n)/u[1];for(let i=0;i<k;i++){lo=lo*lo/s;hi=(hi*hi+s-1n)/s}return D(A(q(hi,s),q(s,lo)),q(2))}
function oldA(b,qq){b=P(b);qq=P(qq);let f=[q(2),A(q(1),coshUpper(b)),M(q(2),coshUpper(M(b,sqrtI(q(2))[1]))),A(coshUpper(M(b,sqrtI(q(3))[1])),coshUpper(M(q(2),b)))],a=q(0);for(let i=0;i<4;i++)a=max(a,S(logUpper(A(q(2),M(qq,f[i]))),M(q(i,3),lowerLog(qq))));return q((a[0]*10n**12n+a[1]-1n)/a[1],10n**12n)}
function endpointA(Au,C,B,T,k){T=P(T);k=P(k);let den=S(q(1),D(M(T,C),q(3)));if(den[0]<=0n||cmp(M(C,B),Au)>=0n)throw Error('rectangle');let E=D(S(S(B,M(q(817,1000),k)),D(M(T,Au),q(3))),den);if(cmp(E,q(691n**2n,8n*1000n**2n))<=0n)throw Error('monotone');let p=D(S(S(E,M(q(691,1000),sqrtI(A(k,D(E,q(2))))[1])),M(q(108,1000),T)),q(2));return{A:str(Au),C:str(C),B:str(B),E:str(E),p:str(low(p,10n**12n)),pApprox:Number(low(p,10n**12n)[0])/Number(low(p,10n**12n)[1])}}
function oldEndpoint(n,d,b,qq,T,k){return endpointA(oldA(b,qq),M(q(3),P(b)),D(q(-BigInt(n),BigInt(d)),q(3)),T,k)}
function groupEndpointForEnergy(Au,C,n,d,T,k){return endpointA(P(Au),P(C),D(q(-BigInt(n),BigInt(d)),q(3)),T,k)}
