const D=10n**85n;const fl=(n,d)=>{if(d<0n)return fl(-n,-d);return n>=0n?n/d:-((-n+d-1n)/d)},ce=(n,d)=>-fl(-n,d);const q=(n,d=1n)=>[fl(BigInt(n)*D,BigInt(d)),ce(BigInt(n)*D,BigInt(d))];const dec=s=>{s=String(s);let [a,b=""]=s.split(".");return q(BigInt(a+b),10n**BigInt(b.length))};const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));const mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y);const mul=(a,b)=>{let l=a.flatMap(x=>b.map(y=>x*y));return[fl(mn(l),D),ce(mx(l),D)]};const div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive denominator");let l=a.flatMap(x=>b.map(y=>fl(x*D,y))),h=a.flatMap(x=>b.map(y=>ce(x*D,y)));return[mn(l),mx(h)]};const isqrt=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}};const sqrt=a=>[isqrt(a[0]*D),isqrt(a[1]*D)+1n];const sum=a=>a.reduce(add,q(0));function atan(k){let t=q(1,k),s=t;for(let n=1;n<=100;n++){t=div(t,q(k*k));let u=div(t,q(2*n+1));s=n%2?sub(s,u):add(s,u)}return [s[0]-div(t,q(k*k*203))[1],s[1]]}const pi=sub(mul(q(16),atan(5)),mul(q(4),atan(239)));function ex(x){if(x[0]<0n)throw Error('exp');let m=0;while(x[1]>D/8n){x=div(x,q(2));m++}let t=q(1),s=t;for(let n=1;n<=90;n++){t=div(mul(t,x),q(n));s=add(s,t)}let tail=div(div(mul(t,x),q(91)),sub(q(1),div(x,q(92))));let v=div(q(1),[s[0],s[1]+tail[1]]);while(m--)v=mul(v,v);return v}
function boys(x){let t=q(1),s=t;for(let n=1;n<=350;n++){t=div(mul(t,x),q(n));let u=div(t,q(2*n+1));s=n%2?sub(s,u):add(s,u)}if(x[1]>=351n*D)throw Error('tail');let u=div(div(mul(t,x),q(351)),q(703));return [s[0]-u[1],s[1]]}


function calc(shift,old,verifyQ,author,bank){
const n=12,R=[[q(0),q(0)],[dec("2.646"),q(0)],[q(0),dec("2.4")],[dec("2.646"),dec("2.4")]],C=[dec("1.323"),dec("1.2")],es=[[[2.5,4],[.5,4],[.14,1.2]],[[.125,1]],[[.5,1]]];
const B=R.flatMap((r,i)=>es.flatMap((arr,k)=>arr.map(([a,v])=>({r:k===2&&shift?r.map((x,j)=>add(mul(q(3,4),x),mul(q(1,4),C[j]))):r,a:dec(a),w:dec(v),ao:i+4*k}))));
function dist(a,b){let z=sum(a.map((v,i)=>mul(sub(v,b[i]),sub(v,b[i]))));return [mx([0n,z[0]]),z[1]]}
const pairs=[];let S=Array.from({length:n*n},()=>q(0)),H=S.slice(),V=Array.from({length:n**4},()=>q(0));
for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++){const a=B[i],b=B[j],p=add(a.a,b.a),d=dist(a.r,b.r),u=div(mul(a.a,b.a),p),P=a.r.map((v,k)=>div(add(mul(a.a,v),mul(b.a,b.r[k])),p)),K=mul(ex(mul(u,d)),mul(a.w,b.w)),ss=div(K,mul(p,sqrt(p))),T=mul(mul(ss,u),sub(q(3),mul(q(2),mul(u,d)))),h=sub(T,sum(R.map(r=>div(mul(mul(q(2),K),boys(mul(p,dist(P,r)))),mul(p,sqrt(pi)))))),inds=i===j?[a.ao*n+b.ao]:[a.ao*n+b.ao,b.ao*n+a.ao];pairs.push({p,P,K,inds});for(let k of inds){S[k]=add(S[k],ss);H[k]=add(H[k],h)}}
for(let i=0;i<pairs.length;i++)for(let j=i;j<pairs.length;j++){let a=pairs[i],b=pairs[j],p=add(a.p,b.p),x=mul(div(mul(a.p,b.p),p),dist(a.P,b.P)),g=div(mul(q(2),mul(mul(a.K,b.K),boys(x))),mul(mul(a.p,b.p),sqrt(mul(pi,p))));for(let u of a.inds)for(let v of b.inds){V[u*n*n+v]=add(V[u*n*n+v],g);if(i!==j)V[v*n*n+u]=add(V[v*n*n+u],g)}}
const sg=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>q((i>>2)===(j>>2)?([1,2].includes((i&3)&(j&3))?-1:1):0)));
const dot=(u,v,M)=>sum(u.map((a,i)=>mul(a,sum(v.map((b,j)=>mul(b,M[i*n+j]))))));
let mix=[];for(let i=4;i<n;i++){for(let j=i-4;j>=0;j-=4){let a=sg[i],b=sg[j],c=div(dot(a,b,S),dot(b,b,S));mix.push(c);sg[i]=a.map((v,k)=>sub(v,mul(c,b[k])))}}
let N=sg.map(a=>dot(a,a,S));if(N.some(x=>x[0]<=0n))throw Error("Gram norm");
const h=Array.from({length:n*n},(_,k)=>dot(sg[Math.floor(k/n)],sg[k%n],H));let G=V;
for(let axis=0;axis<4;axis++){let stride=n**(3-axis);G=Array.from({length:n**4},(_,i)=>{let k=Math.floor(i/stride)%n,b=i-k*stride;return sum(sg[k].map((v,j)=>mul(v,G[b+j*stride])))})}
const pop=m=>{m-=((m>>>1)&0x55555555);m=(m&0x33333333)+((m>>>2)&0x33333333);return (((m+(m>>>4))&0x0f0f0f0f)*0x01010101)>>>24},par=m=>{let p=0;for(let i=0;i<2*n;i++)if(m&(1<<i))p^=(i%n)&3;return p},states=[];let masks=[];for(let i=0;i<(1<<n);i++)if(pop(i)===2)masks.push(i);for(let u of masks)for(let d of masks){let m=u+(d<<n);if(par(m)===0)states.push(m)}states.sort((a,b)=>a-b);
let idx=new Map(states.map((m,i)=>[m,i])),cache=new Map;function norm(m){if(!cache.has(m))cache.set(m,N.reduce((s,v,i)=>mul(s,mul(m&(1<<i)?v:q(1),m&(1<<(i+n))?v:q(1))),q(1)));return cache.get(m)}
function op(m,ls){let s=1;for(let[j,cre]of ls){if(!!(m&(1<<j))===cre)return null;if(pop(m&((1<<j)-1))%2)s=-s;m^=1<<j}return [m,s]}
function terms(col,fn){let m=states[col],occ=Array.from({length:2*n},(_,i)=>i).filter(i=>m&(1<<i));function emit(pos,vals,g,two){let a=occ.slice(),sp=m;for(let k=0;k<pos.length;k++){sp^=1<<occ[pos[k]];a[pos[k]]=vals[k]}if(new Set(a).size!==4)return;let sign=1;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(a[i]>a[j])sign=-sign;let target=a.reduce((s,i)=>s|(1<<i),0);if(idx.has(target))fn(idx.get(target),sign,g,sp,two)}
for(let j=0;j<4;j++){let J=occ[j];for(let i=0;i<n;i++)emit([j],[Math.floor(J/n)*n+i],h[i*n+J%n],false)}
for(let j=0;j<4;j++)for(let l=j+1;l<4;l++){let J=occ[j],L=occ[l];for(let i=0;i<2*n;i++)for(let k=i+1;k<2*n;k++){let g=q(0),valid=false;if(Math.floor(i/n)===Math.floor(J/n)&&Math.floor(k/n)===Math.floor(L/n)){g=add(g,G[((i%n*n+J%n)*n+k%n)*n+L%n]);valid=true}if(Math.floor(i/n)===Math.floor(L/n)&&Math.floor(k/n)===Math.floor(J/n)){g=sub(g,G[((i%n*n+L%n)*n+k%n)*n+J%n]);valid=true}if(valid)emit([j,l],[i,k],g,true)}}}

const mid=x=>Number(x[0]+x[1])/Number(2n*D),sN=states.map(m=>Math.sqrt(mid(norm(m))));let proposal=null,Q=verifyQ;
{let rows=[],maxRow=0;for(let col=0;col<states.length;col++){let v=new Map;terms(col,(row,sign,g,mask,two)=>{let a=sign*mid(g)*mid(norm(mask))/(sN[row]*sN[col]);v.set(row,(v.get(row)||0)+a)});rows.push([...v.entries()]);maxRow=Math.max(maxRow,[...v.values()].reduce((s,t)=>s+Math.abs(t),0))}
let x=new Float64Array(states.length);for(let i=0;i<old.q.length;i++){let m=old.states[i],k=(m&255)+((m>>8)<<n),j=idx.get(k);x[j]=old.q[i]*sN[j]}function normalize(x){let a=Math.sqrt(x.reduce((s,t)=>s+t*t,0));return x.map(t=>t/a)}x=normalize(x);let Sh=maxRow+.1;for(let it=0;it<500;it++){let y=x.map(t=>Sh*t);for(let c=0;c<x.length;c++)for(let [i,v] of rows[c])y[i]-=v*x[c];x=normalize(y)}
let Qp=Array.from(x,(v,i)=>Math.round(v/sN[i]*1e12));let delta=Qp.map((v,i)=>v-Q[i]);proposal={shift:Sh,iterations:500,maxTickDiff:Math.max(...delta.map(Math.abs)),different:delta.filter(x=>x!==0).length};if(proposal.maxTickDiff>1||Math.abs(Sh-author.proposal.shift)>1e-9)throw Error('proposal divergence');
}
if(Q.length!==states.length||!Q.every(Number.isSafeInteger)||!Q.some(Boolean))throw Error("invalid q");
let den=q(0),num=q(0),one=0,two=0;for(let col=0;col<states.length;col++){let c=BigInt(Q[col]);den=add(den,mul(q(c*c),norm(states[col])));terms(col,(row,sign,g,mask,t)=>{if(t)two++;else one++;num=add(num,mul(q(c*BigInt(Q[row])*BigInt(sign),1),mul(g,norm(mask))))})}
if(den[0]<=0n)throw Error("zero norm");let nuclear=add(add(div(q(2),dec("2.646")),div(q(2),dec("2.4"))),div(q(2),sqrt(add(mul(dec("2.646"),dec("2.646")),mul(dec("2.4"),dec("2.4"))))));
const ck=(x,m)=>{if(!x)throw Error(m)},contained=(inner,outer)=>{let [a,b]=outer.map(BigInt),[c,d]=inner.map(BigInt),scale=10n**25n;return a*scale<=c&&d<=b*scale};
ck(JSON.stringify(states)===JSON.stringify(author.states),'states');
for(let i=0;i<N.length;i++)ck(contained(N[i],author.N[i]),'norm');
for(let i=0;i<mix.length;i++)ck(contained(mix[i],author.mix[i]),'GS mix');
let E=add(div(num,den),nuclear);for(let [x,y] of [[den,author.den],[num,author.num],[E,author.E],[nuclear,bank.nuclear]])ck(contained(x,y),'ray/nuclear');
let pairsOrb=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)pairsOrb.push([i,j]);
let hcount=0,vcount=0,forbiddenH=0,forbiddenV=0;
for(let [i,j]of pairsOrb){let v=h[i*n+j];if(((i^j)&3)===0){let r=bank.h[hcount++];ck(r[0]===i&&r[1]===j&&contained(v,r.slice(2)),'h bank')}else {ck(v[0]<=0n&&v[1]>=0n,'parity h');forbiddenH++}}
for(let a=0;a<pairsOrb.length;a++)for(let b=a;b<pairsOrb.length;b++){let [i,j]=pairsOrb[a],[k,l]=pairsOrb[b],v=G[((i*n+j)*n+k)*n+l];if(((i^j^k^l)&3)===0){let r=bank.eri[vcount++];ck(r.slice(0,4).join()===[i,j,k,l].join()&&contained(v,r.slice(4)),'eri bank')}else{ck(v[0]<=0n&&v[1]>=0n,'parity eri');forbiddenV++}}
ck(hcount===24&&vcount===813,'bank count');
return {shift,proposal,den:den.map(String),num:num.map(String),E:E.map(String),N:N.map(a=>a.map(String)),mix:mix.map(a=>a.map(String)),one,two,primitives:B.length,pairs:pairs.length,hcount,vcount,forbiddenH,forbiddenV,rounded:[String(fl(E[0]*10n**12n,D)),String(ce(E[1]*10n**12n,D))]};
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x)),old=r('donor-seed.json'),rows=r('rows.json'),banks=[r('inward.json'),r('ordinary.json')];console.log(JSON.stringify(rows.map((v,i)=>calc(v.shift,old,v.Q,v,banks[i])),null,2))}
