// node audit.js ground_rows.json weighted_rows.json basic_thermal_rows.json entropy_rows.json combined_rows.json
const fs=require('fs'),a=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')));if(a.length!==5)throw Error('five frozen input files required');
const altTrace=(data)=>{
const need=(x,m)=>{if(!x)throw Error(m)},S=10n**36n;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a}
const F=(a,b=1n)=>{if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]},p=x=>{const [a,b='1']=String(x).split('/');return F(BigInt(a),BigInt(b))};
const add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],ceil=(a,b)=>(a+b-1n)/b,round=(x,s)=>ceil(x[0]*s,x[1]),I=x=>F(BigInt(x));
let fac=[1n];for(let j=1;j<1000;j++)fac.push(fac[j-1]*BigInt(j));
const pop=m=>m.toString(2).replace(/0/g,'').length;
let blocks=0,traces=0,logs=0;
for(const [Ustr,rows] of Object.entries(data.local)){
const U=BigInt(Ustr),M=Math.max(...rows.map(x=>x.M)),T=Array.from({length:9},()=>Array(M+1).fill(0n));
for(let a=0;a<=4;a++)for(let b=0;b<=4;b++){
const states=Array.from({length:256},(_,x)=>x).filter(x=>pop(x&85)===a&&pop(x&170)===b),n=states.length,ix=new Map(states.map((x,i)=>[x,i])),H=states.map(x=>{let l=[[ix.get(x),-U*BigInt(pop((x&(x>>1))&85))]];
for(const [s,t] of [[0,1],[0,2],[1,3],[2,3]])for(let k=0;k<2;k++){let i=2*s+k,j=2*t+k;if(((x>>i)&1)!==((x>>j)&1)){const between=((1<<j)-1)^((1<<(i+1))-1);l.push([ix.get(x^(1<<i)^(1<<j)),pop(x&between)%2?-2n:2n])}}return l});
let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
for(let m=0;m<=M;m++){T[a+b][m]+=A.reduce((s,x,i)=>s+x[i],0n);if(m===M)break;let B=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(const [j,h] of H[i])for(let k=0;k<n;k++)B[i][k]+=h*A[j][k];A=B}blocks++}
for(const row of rows){const beta=p(row.b),[a,b]=div(beta,I(4)),m=row.M,den=fac[m]*b**BigInt(m);const weights=Array.from({length:m+1},(_,j)=>a**BigInt(j)*b**BigInt(m-j)*fac[m]/fac[j]);let z=mul(beta,I(4+Math.abs(Number(U))));let R=F(3n**ceil(z[0],z[1])*z[0]**BigInt(m+1),z[1]**BigInt(m+1)*fac[m+1]);need(cmp(R,p(row.R))===0n&&cmp(R,F(1n,10n**24n))<0n,'tail');for(let n=0;n<9;n++){let tr=add(F(T[n].slice(0,m+1).reduce((s,t,j)=>s+t*weights[j],0n),den),mul(I(T[n][0]),R));need(round(tr,S)===BigInt(row.traces[n]),'trace');traces++}}
}
// Independent directed arithmetic using rational Taylor at x/2^k and exact rational log series (rather than author fixed recurrence).
const expHi=x=>{let y=x[0]<0n?neg(x):x,k=0;while(cmp(y,F(1n,2n))>0n){y=div(y,I(2));k++}let t=I(1),a=I(1);for(let j=1;j<=70;j++){t=div(mul(t,y),I(j));a=add(a,t)}const tail=div(div(mul(t,y),I(71)),sub(I(1),div(y,I(72))));const scale=10n**60n;let lo=a[0]*scale/a[1],hi=round(add(a,tail),scale);for(let j=0;j<k;j++){lo=lo*lo/scale;hi=ceil(hi*hi,scale)}return x[0]<0n?F(scale,lo):F(hi,scale)};
const lg=x=>{let k=0;while(cmp(x,I(2))>=0n){x=div(x,I(2));k++}const Q=10n**60n;const h=y=>{let z=round(div(sub(y,I(1)),add(y,I(1))),Q),z2=ceil(z*z,Q),term=z,s=0n;for(let j=0;j<60;j++){s+=ceil(term,BigInt(2*j+1));term=ceil(term*z2,Q)}return 2n*(s+ceil(term*Q,121n*(Q-z2)))};return F(BigInt(k)*h(I(2))+h(x),Q)};
for(const [u,ls] of Object.entries(data.logs))for(const l of ls){let row=data.local[u].find(x=>cmp(p(x.b),p(l.beta))===0n),z=I(0);for(let n=0;n<9;n++)z=add(z,mul(F(BigInt(row.traces[n]),S),expHi(mul(mul(p(l.beta),p(l.lambda)),I(n)))));need(cmp(lg(z),p(l.lnZ))<=0n,'directed log');logs++}
return{blocks,traces,logs}};
const altTransfer=(ground,weighted,basic,entropy,combined)=>{
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},F=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},p=x=>{let[a,b='1']=String(x).split('/');return F(BigInt(a),BigInt(b))},I=x=>F(BigInt(x)),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],min=(a,b)=>cmp(a,b)<0n?a:b,sq=x=>mul(x,x),one=I(1),zero=I(0),need=(x,msg)=>{if(!x)throw Error(msg)},ceil=(x,Q)=>F((x[0]*Q+x[1]-1n)/x[1],Q);
const root=x=>{let Q=10n**20n,N=x[0]*Q*Q/x[1],v=1n<<BigInt(Math.ceil(N.toString(2).length/2));while(true){const y=(v+N/v)>>1n;if(y>=v)break;v=y}return F(v+1n,Q)};
const support=(L,U,B)=>{let a=sub(L,U);if(cmp(a,zero)<=0n)return[one,zero];if(cmp(B,zero)===0n)return[zero,div(one,a)];let D=add(B,sq(a));return[div(B,D),cmp(B,mul(I(3),sq(a)))>=0n?div(mul(I(2),mul(B,a)),sq(D)):div(add(a,root(D)),mul(I(2),D))]};
let n=0,gain=0,strict=0,rescue=0,complement=0,meaning=0,oldWins=0,oldStrict=0,weightedStrict=0,bothStrict=0,fallback=0,modelGains=new Set;
for(let row of combined.rows){let g=ground.rows.find(x=>x.id===row.id&&x.event===row.event),w=weighted.find(x=>x.id===row.id&&x.event===row.event),e=entropy.rows.find(x=>x.id===row.id&&x.event===row.event&&x.T===row.T),b=basic.rows.find(x=>x.id===row.id&&x.event===row.event&&x.T===row.T);
let T=p(row.T),U=p(g.upper),dm=entropy.deltas[g.id][row.T],d0=mul(T,p(entropy.dims[g.f])),d1=d0,choice=null;for(let q of entropy.logs[g.U]){let beta=p(q.beta),lambda=p(q.lambda),den=sub(I(4),mul(beta,T));if(cmp(den,zero)<=0n)continue;let d=div(mul(T,add(mul(I(64),p(q.lnZ)),mul(beta,sub(U,mul(lambda,I(8*g.f)))))),den);if(cmp(d,d1)<0n){d1=d;choice=[q.beta,q.lambda]}}
need(cmp(d0,p(dm.base))===0n&&cmp(d1,p(dm.best))===0n&&JSON.stringify(choice)===JSON.stringify(dm.choice),'entropy budget');if(cmp(d1,d0)<0n)modelGains.add(g.id+' '+row.T);
const old=support(p(g.L),U,p(g.B)),nw=support(p(g.L),U,p(w.new_B)),line=(v,d)=>min(one,add(v[0],mul(v[1],d))),x=line(old,d0),y=min(x,line(nw,d0)),z=line(old,d1),raw=line(nw,d1),v=min(z,raw),best=min(y,z);
need(cmp(x,p(b.thermal))===0n&&cmp(ceil(z,10n**12n),p(e.thermal))===0n,'baseline/entropy');for(let [val,key] of [[x,'base'],[y,'weighted_only'],[z,'entropy_only'],[v,'combined'],[raw,'combined_raw']])need(cmp(val,p(row[key]))===0n,key);
need(cmp(v,best)<=0n,'min');gain+=cmp(z,x)<0n;strict+=cmp(z,one)<0n;oldStrict+=cmp(x,one)<0n;weightedStrict+=cmp(y,one)<0n;bothStrict+=cmp(v,one)<0n;rescue+=cmp(x,one)===0n&&cmp(z,one)<0n;oldWins+=cmp(v,x)<0n;complement+=cmp(v,best)<0n;meaning+=cmp(sub(best,v),F(1n,1000n))>=0n;fallback+=cmp(raw,z)>0n;n++}
return{n,gain,strict,rescue,modelGains:modelGains.size,oldStrict,weightedStrict,bothStrict,oldWins,complement,meaning,fallback}};
console.log(JSON.stringify({local:altTrace(a[3]),transfer:altTransfer(...a)}));
