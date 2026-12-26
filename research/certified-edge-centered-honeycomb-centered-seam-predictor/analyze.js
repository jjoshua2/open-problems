function analyze(mom,old){
const A=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)),sc=(a,k)=>a.map(x=>x*k),M=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c},P=a=>a.length===1?a.map(BigInt):[BigInt(a[2]),-BigInt(a[1]),BigInt(a[0])],ev=(a,d)=>a.reduceRight((s,x)=>s*d+x,0n),shift=(a,k)=>a.reduceRight((s,x)=>A(M(s,[k,1n]),[x]),[0n]),sub=(a,b)=>A(a,sc(b,-1n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String),N=BigInt(mom.norm),rows=[];
for(const r of mom.rows.filter(r=>r.nseam)){
let {inner,single,outer,D}=r.mom; D=P(D);let I=P(inner),D2=M(D,D),Q=A(sc(M(I,D),N*N),sc(D2,BigInt(single)*N)),H=sc(I,N*N),constant=BigInt(single)*N; 
// Frozen-environment surrogate: outer pair-pair linearization zA(d)zB(infty)+zA(infty)zB(d)-zA(infty)zB(infty)
for(let [aa,bb] of outer){let a=P(aa),b=P(bb),p=aa.length===3,q=bb.length===3;
if(p&&q){Q=A(Q,sc(M(a,b),N*N));H=A(H,sc(A(sc(a,b[2]),sc(b,a[2])),1n));if(a[2]*b[2]%(N*N))throw Error('fraction');constant-=a[2]*b[2]/(N*N)}
else if(p||q){let v=p?a:b,w=p?b:a;Q=A(Q,sc(M(v,D),N*w[0]));H=A(H,sc(v,N*w[0]))}
else{Q=A(Q,sc(D2,a[0]*b[0]));constant+=a[0]*b[0]}}
H=A(H,sc(D,constant));let B=sc(D2,N*N),W=sc(D,N*N);
let E=d=>[ev(Q,BigInt(d)),ev(B,BigInt(d))],F=d=>[ev(H,BigInt(d)),ev(W,BigInt(d))];
let E0=[Q[4],B[4]],F0=[H[2],W[2]];if(cmp(E0,F0)!==0n)throw Error("baseline");
let oldRows=old.rows.filter(x=>x.axis===r.axis&&x.L===r.L&&(x.nseam===r.nseam||x.nseam===0));for(let x of oldRows){let w=x.E.map(BigInt);if(cmp(x.nseam?E(+x.den):E0,w)!==0n)throw Error("old grid")}
function minInt(a,b){let delta=sub(M(shift(a,1n),b),M(a,shift(b,1n)));let cut=1;while(cut<1000&&!shift(delta,BigInt(cut)).every(x=>x>=0n))cut++;if(cut===1000)throw Error("tail");let best=1;for(let d=2;d<=cut;d++)if(cmp([ev(a,BigInt(d)),ev(b,BigInt(d))],[ev(a,BigInt(best)),ev(b,BigInt(best))])<0n)best=d;return{best,cut,tail:str(shift(delta,BigInt(cut))),improves:cmp([ev(a,BigInt(best)),ev(b,BigInt(best))],[a[a.length-1],b[b.length-1]])<0n}}
let exact=minInt(Q,B),pred=minInt(H,W),mu=-Number(D[1])/2/Number(D[2]),V=Number(D[0])/Number(D[2])-mu*mu;
let e0=Number(H[2])/Number(W[2]),C=(Number(H[1])/Number(W[2])+2*mu*e0)/(-2), Z=Number(H[0])/Number(W[2])-e0*Number(D[0])/Number(D[2])+2*C*mu*-1; // W=constant delta - 2 C mu
let root=mu+(Z+Math.sqrt(Z*Z+4*C*C*V))/(2*C);
let site=d=>{let [a,b]=E(d);return Number(a)/Number(b)/(20*r.L*r.L)};
rows.push({L:r.L,axis:r.axis,n:r.nseam,mu,V,C,Z,root,exact,pred,siteBest:site(exact.best),sitePred:site(pred.best),site8:site(8),poly:{Q:str(Q),B:str(B),H:str(H),W:str(W)},atBest:str(E(exact.best)),atPred:str(E(pred.best))})
}
return rows;
}