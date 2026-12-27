function audit454(inputs,prior,auth){
const S=10n**65n,M=1000000n,T=10n**12n,fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),I=(n,d=1n)=>[fl(n*S,d),ce(n*S,d)],A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],sub=(x,y)=>A(x,N(y)),sc=(x,n)=>n>=0n?[x[0]*n,x[1]*n]:[x[1]*n,x[0]*n],mul=(x,y)=>{let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(v[0],S),ce(v[3],S)]},div=(x,y)=>{ck(y[0]>0n,'div');return mul(x,[fl(S*S,y[1]),ce(S*S,y[0])])};
function ck(x,m){if(!x)throw Error(m)}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function root(n,d){ck(n>=0n&&d>0n,'root');let r=isqrt(n*S*S/d);return[r,r*r*d===n*S*S?r:r+1n]}
function atan(q,k){let s=[0n,0n];for(let i=0;i<k;i++){let v=I(1n,BigInt(2*i+1)*q**BigInt(2*i+1));s=A(s,i%2?N(v):v)}let rem=I(1n,BigInt(2*k+1)*q**BigInt(2*k+1));return k%2?[s[0]-rem[1],s[1]]:[s[0],s[1]+rem[1]]}
let pi=sub(sc(atan(5n,112),16n),sc(atan(239n,32),4n)),piR=[isqrt(pi[0]*S),isqrt(pi[1]*S)+1n],C=div(I(2n),piR);
let un=a=>[a[0],a[1],a[2],a[1],a[3],a[4],a[2],a[4],a[5]].map(BigInt),P=[[0,1,2],[1,0,2]],perm=(a,p)=>Array.from({length:9},(_,i)=>a[3*p[Math.floor(i/3)]+p[i%3]]),key=a=>a.join(',');
function inverse(A){let W=Array.from({length:3},(_,i)=>Array.from({length:6},(_,j)=>j<3?A[i*3+j]:BigInt(j-3===i))),prev=1n;
 for(let k=0;k<3;k++){let p=W[k][k];ck(p>0n,'SPD');for(let i=0;i<3;i++)if(i!==k){let x=W[i][k];for(let j=0;j<6;j++)if(j!==k){let r=p*W[i][j]-x*W[k][j];ck(r%prev===0n,'fraction free');W[i][j]=r/prev}W[i][k]=0n}prev=p}
 let J=W.flatMap(r=>r.slice(3));for(let i=0;i<3;i++)for(let j=0;j<3;j++){ck(W[i][j]===(i===j?prev:0n),'reduction');let z=0n;for(let k=0;k<3;k++)z+=A[3*i+k]*J[3*k+j];ck(z===(i===j?prev:0n),'inverse')}return {det:prev,J}}
const cache=new Map;
function prim(a,b){let {det,J}=inverse(a.map((x,i)=>x+b[i])),N0=root(M**9n,det**3n),trB=0n,trB2=0n;
 for(let i=0;i<3;i++){trB+=b[4*i];for(let j=0;j<3;j++)for(let k=0;k<3;k++)trB2+=b[3*i+j]*b[3*j+k]*J[3*k+i]}
 let E=I(3n*(trB*det-trB2),M*det);for(let i=0;i<3;i++)E=sub(E,sc(mul(C,root(det,M*J[4*i])),3n));for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)E=A(E,mul(C,root(det,M*(J[4*i]+J[4*j]-2n*J[3*i+j]))));
 return {N:N0,H:mul(N0,E)}}
function cached(a,b,ka,kb){let ks=[];for(let h=0;h<2;h++){let u=ka[h],v=kb[h];ks.push(u<v?u+'|'+v:v+'|'+u)}let k=ks.sort()[0],x=cache.get(k);if(!x){x=prim(a,b);cache.set(k,x)}return x}
let seed=inputs.find(x=>x.label==='seed374'),pr=prior.find(x=>x.label==='curv374');ck(JSON.stringify(seed.basis)===JSON.stringify(pr.basis)&&JSON.stringify(seed.q)===JSON.stringify(pr.q),'prior seed');
let results=[],counts=[],seedG=null,seedH=null,prims=0;
for(let mode of ['base','curv']){let group=inputs.filter(x=>x.label.startsWith(mode));if(mode==='base')group=[seed,...group];let last=group.at(-1),basis=last.basis.map(un),n=basis.length,pm=basis.map(a=>P.map(p=>perm(a,p))),ks=pm.map(q=>q.map(key)),G=Array.from({length:n},()=>Array(n)),H=Array.from({length:n},()=>Array(n)),before=cache.size,terms=0;
 ck(JSON.stringify(last.basis.slice(0,374))===JSON.stringify(seed.basis),'prefix seed');for(let a of basis)inverse(a);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){if(seedG&&i<374){G[i][j]=seedG[i][j];H[i][j]=seedH[i][j];continue}cache.clear();let g=[0n,0n],h=[0n,0n];for(let u=0;u<2;u++)for(let v=0;v<2;v++){let a=pm[i][u],b=pm[j][v],x=cached(a,b,[ks[i][u],ks[i][1-u]],[ks[j][v],ks[j][1-v]]),s=(u===v?1n:-1n);g=A(g,sc(x.N,s));h=A(h,sc(x.H,s));terms++}G[i][j]=[fl(g[0],2n),ce(g[1],2n)];H[i][j]=[fl(h[0],2n),ce(h[1],2n)];prims+=cache.size}
 if(mode==='base'){seedG=G.slice(0,374);seedH=H.slice(0,374)}for(let x of group){let n=x.basis.length;ck(x.scale===1000000&&x.q.length===n&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,n)),'prefix');let q=x.q.map(BigInt),g=[0n,0n],h=[0n,0n];for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);g=A(g,sc(G[i][j],w));h=A(h,sc(H[i][j],w))}let E=div(h,g),ticks=[String(fl(E[0]*T,S)),String(ce(E[1]*T,S))];results.push({label:x.label,N:g.map(String),H:h.map(String),E:E.map(String),ticks,primary:BigInt(ticks[1])<=-7478010000000n,fallback:BigInt(ticks[1])<=-7477982437654n})}
 counts.push({mode,n,terms,newPrimitive:prims})}
let by=Object.fromEntries(results.map(x=>[x.label,x])),delta=(a,b)=>{let x=a.E.map(BigInt),y=b.E.map(BigInt);return[String(fl((x[0]-y[1])*T,S)),String(ce((x[1]-y[0])*T,S))]},diffs=[394,424,454].map(n=>[n,delta(by['base'+n],by['curv'+n])]),gainBase=delta(by.seed374,by.base454),gainCurv=delta(by.seed374,by.curv454);
let intersect=0;for(let i=0;i<results.length;i++){let a=results[i],b=auth.rows[i];ck(a.label===b.label&&JSON.stringify(a.ticks)===JSON.stringify(b.ticks)&&a.primary===b.primary&&a.fallback===b.fallback,'tick');for(let k of ['N','H','E']){let x=a[k].map(BigInt),y=b[k].map(z=>BigInt(z)*10n**5n);ck(x[0]<=y[1]&&y[0]<=x[1],'interval');intersect++}}
ck(JSON.stringify(gainBase)===JSON.stringify(auth.gainBase)&&JSON.stringify(gainCurv)===JSON.stringify(auth.gainCurv)&&JSON.stringify(diffs)===JSON.stringify(auth.diffs),'gains');return{precision:65,counts,results,gainBase,gainCurv,diffs,intersections:intersect}
}

if(typeof require!=='undefined'){let fs=require('fs'),r=f=>JSON.parse(fs.readFileSync(f,'utf8'));console.log(JSON.stringify(audit454(r(process.argv[2]),r(process.argv[3]),r(process.argv[4])),null,2))}