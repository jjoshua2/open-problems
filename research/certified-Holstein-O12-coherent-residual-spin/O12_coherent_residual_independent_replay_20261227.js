function audit(qs,configs){
const D=1000n,D2=D*D,L=12,sz=4356,assert=(x,m)=>{if(!x)throw Error(m)},pop=x=>{let c=0;while(x){x&=x-1;c++}return c},mask=[];for(let x=0;x<4096;x++)if(pop(x)===2)mask.push(x);
let words=mask.flatMap(a=>mask.map(b=>a|(b<<12))),map=new Map(words.map((x,i)=>[x,i])),ns=words.map(x=>Array.from({length:12},(_,i)=>(x>>i&1)+(x>>(12+i)&1))),neighbors=[],edges=0;
for(let x of words){let y=[];for(let spin of [0,12])for(let i=0;i<11;i++)for(let [a,b] of [[i+spin,i+1+spin],[i+1+spin,i+spin]])if((x>>a&1)&&!(x>>b&1)){let z=x^(1<<a),sign=(pop(x&((1<<a)-1))+pop(z&((1<<b)-1)))%2?-1:1;assert(sign===1,"CAR");y.push(map.get(z|(1<<b)))}neighbors.push(y);edges+=y.length}
assert(edges===29040,"edge count");
const profiles=[[537,169,49,13],[850,90,20,0]],A=profiles.map(p=>ns.map(n=>n.map((_,i)=>n.reduce((s,z,j)=>s+z*(p[Math.abs(i-j)]||0),0)))),B=A.map(a=>a.map((v,i)=>v.map((x,k)=>x-1000*ns[i][k]))),zero=Array(12).fill(0);
const tests=configs.map(coefs=>{
let components=ns.map((n,i)=>{let c=[];for(let t=0;t<coefs.length;t++){let [aa,bb]=coefs[t].map(BigInt),a=A[t][i],p=B[t][i],w=qs[t][i],energy=a.reduce((s,z,k)=>s+z*z-2000*z*n[k],0);c.push({a,p,b:bb,C:D2*aa+bb*BigInt(energy),w});if(bb)for(let j of neighbors[i])c.push({a:A[t][j],p:zero,b:0n,C:-D2*bb,w:qs[t][j]})}return c});
let ng=new Map(),hg=new Map(),pairs=0,add=(map,k,x)=>map.set(k,(map.get(k)||0n)+x);
function evalPair(u,v,n){
 let a=u.a,b=v.a,p=u.p,q=v.p,e=0,pdelta=0,qdelta=0,pq=0,ab=0,an=0,bn=0,pb=0,qa=0,pn=0,qn=0;
 for(let i=11;i>=0;i--){let d=b[i]-a[i];e+=d*d;pdelta+=p[i]*d;qdelta-=q[i]*d;pq+=p[i]*q[i];if(n){ab+=a[i]*b[i];an+=a[i]*n[i];bn+=b[i]*n[i];pb+=p[i]*b[i];qa+=q[i]*a[i];pn+=p[i]*n[i];qn+=q[i]*n[i]}}
 let U=u.C+u.b*BigInt(pdelta),V=v.C+v.b*BigInt(qdelta),G=u.b*v.b*BigInt(pq)*D2,W=U*V+G,w=u.w*v.w;
 if(!n)return[e,w*W];
 // displaced coherent-basis annihilator b_i acts as alpha_i times vector plus P_i coherent vacuum.
 let H=BigInt(ab-1000*(an+bn))*W+D2*u.b*BigInt(pb-1000*pn)*V+D2*v.b*BigInt(qa-1000*qn)*U+D2*G;
 return[e,w*W,w*H]
}
for(let i=sz-1;i>=0;i--){let t=components[i];for(let j=t.length-1;j>=0;j--)for(let k=j;k>=0;k--){let [e,n,h]=evalPair(t[j],t[k],ns[i]),m=j===k?1n:2n;add(ng,e,m*n);add(hg,e,m*h);pairs++}for(let j of neighbors[i])if(j<i){for(let u of t)for(let v of components[j]){let [e,n]=evalPair(u,v,null);add(hg,e,-2n*D2*n);pairs++}}}
const F=10n**50n, den=32n*D2, fact=[1n],power=[1n];for(let i=1;i<=33;i++){fact.push(fact[i-1]*BigInt(i));power.push(power[i-1]*den)}
const fl=(x,y)=>x/y-(x<0n&&x%y?1n:0n),ce=(x,y)=>-fl(-x,y),cache=new Map();
function expr(e,m){let t=0n,p=1n;for(let k=0;k<=m;k++){t+=(k%2?-1n:1n)*p*power[m-k]*(fact[m]/fact[k]);p*=BigInt(e)}return [fl(t*F,power[m]*fact[m]),ce(t*F,power[m]*fact[m])]}
function exponential(e){if(!cache.has(e)){let lo=expr(e,33)[0],hi=expr(e,32)[1];assert(lo>0n,"positive exponential");for(let i=0;i<4;i++){lo=fl(lo*lo,F);hi=ce(hi*hi,F)}cache.set(e,[lo,hi])}return cache.get(e)}
function sum(g){let lo=0n,hi=0n;for(let [e,x] of g){let [a,b]=exponential(e);if(x<0n)[a,b]=[b,a];lo+=x*a;hi+=x*b}return [lo,hi]}
let N=sum(ng),H=sum(hg);assert(N[0]>0n&&H[1]<0n,"sign ratio");let scale=10n**12n, interval=[fl(H[0]*scale,D2*N[0]),ce(H[1]*scale,D2*N[1])].map(String);
return {interval,groupCounts:[ng.size,hg.size],norm:N.map(String),ham:H.map(String),scale:String(F),pairs,maxE:Math.max(...cache.keys()),edges:edges/2,maxComponents:Math.max(...components.map(z=>z.length))}
});return tests
}
function auditSpin(k,Qprovided){
let combos=n=>{let a=[];function rec(s,w){if(w.length===n){a.push(w);return}for(let j=s;j<=12-(n-w.length);j++)rec(j+1,[...w,j])}rec(0,[]);return a.sort((a,b)=>a.reduce((s,x)=>s+(1<<x),0)-b.reduce((s,x)=>s+(1<<x),0))},u=combos(k),d=combos(4-k),states=u.flatMap(a=>d.map(b=>[a,b])),key=x=>x.map(p=>p.join(",")).join("|"),idx=new Map(states.map((s,i)=>[key(s),i])),N=states.length,diag=[],row=[];
let signs=0;for(let [a,b] of states){diag.push(-4-2*a.filter(x=>b.includes(x)).length);let r=[];for(let [s,p] of [a,b].entries())for(let i=0;i<p.length;i++)for(let shift of [-1,1]){let z=p[i]+shift;if(z<0||z>=12||p.includes(z))continue;let p2=p.filter((_,j)=>j!==i);let j=p2.filter(x=>x<z).length;p2.splice(j,0,z);if((i+j)%2)throw Error("CAR sign");let target=s===0?[p2,b]:[a,p2];r.push(idx.get(key(target)));signs++}row.push(r)}
let Q;if(Qprovided){Q=Qprovided.map(BigInt)}else{let q=new Float64Array(N).fill(1/Math.sqrt(N)),y=new Float64Array(N);for(let i=0;i<3500;i++){let s=0;for(let j=0;j<N;j++){let t=(14-diag[j])*q[j];for(let h of row[j])t+=q[h];y[j]=t;s+=t*t}let n=Math.sqrt(s);for(let j=0;j<N;j++)q[j]=y[j]/n}Q=Array.from(q,x=>BigInt(Math.round(x*1e13)))}
let lo=null,ld=1n,num=0n,den=0n;for(let i=0;i<N;i++){if(Q[i]<=0n)throw Error("positive witness");let v=BigInt(diag[i])*Q[i];for(let j of row[i])v-=Q[j];if(lo===null||v*ld<lo*Q[i]){lo=v;ld=Q[i]}num+=v*Q[i];den+=Q[i]**2n}let f=(a,b)=>a/b-(a<0n&&a%b?1n:0n);
return{k,N,edges:signs/2,lo:String(lo),ld:String(ld),floor:String(f(lo*10n**12n,ld)),rayleigh:[String(num),String(den)],q:Q.map(String)}
}
// Load two profiles from author q chunks, using BigInt strings. audit(qs, [[[1,0]],[[1797760,269280]],[[1583921,205664],[175157,66021]]]); auditSpin(3, q); auditSpin(4, q); independent proposal auditSpin(k,null).
