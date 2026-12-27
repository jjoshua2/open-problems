function heliumAudit(input){
const S=10n**80n,F=(x,y)=>x/y-(x<0n&&x%y?1n:0n),C=(x,y)=>-F(-x,y),abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);while(b){let t=a%b;a=b;b=t}return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("0 denom");let g=gcd(a,b);return[a/g,b/g]},qa=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qs=(a,b)=>qa(a,[-b[0],b[1]]),qm=(a,b)=>q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>q(a[0]*b[1],a[1]*b[0]),qi=(a)=>q(a[1],a[0]),zn=q(0),on=q(1),sq=a=>qm(a,a),mulq=(a,b)=>qm(a,q(b)),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const i=x=>[F(x[0]*S,x[1]),C(x[0]*S,x[1])],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[F(min(p),S),C(max(p),S)]},scale=(a,z)=>z>=0n?[a[0]*z,a[1]*z]:[a[1]*z,a[0]*z],div=(a,b)=>{if(b[0]<=0n)throw Error("interval denom");let v=[F(a[0]*S,b[0]),F(a[0]*S,b[1]),F(a[1]*S,b[0]),F(a[1]*S,b[1])],w=[C(a[0]*S,b[0]),C(a[0]*S,b[1]),C(a[1]*S,b[0]),C(a[1]*S,b[1])];return[min(v),max(w)]};
function root(n){if(n<0n)throw Error("sqrt");let x=0n,y=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(y-x>1n){let m=(x+y)/2n;if(m*m<=n)x=m;else y=m}return x}
function ir(a){if(a[0]<0n)throw Error("lower sqrt");let x=root(a[0]*S),y=root(a[1]*S);return[x,y+(y*y===a[1]*S?0n:1n)]}
function at(n,N){let x=q(0);for(let j=0;j<N;j++)x=qa(x,q(j%2?-1n:1n,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1)));return x}
let pi=[i(qs(mulq(at(5,80),16),mulq(at(239,81),4)))[0],i(qs(mulq(at(5,81),16),mulq(at(239,80),4)))[1]];
let overlapCache=new Map,coulCache=new Map,zero=[0n,0n];
function S0(U,V){let key=U.join("/")+"|"+V.join("/");if(overlapCache.has(key))return overlapCache.get(key);let d=qm(U,V),a=ir(i(qi(qm(d,sq(d)))));overlapCache.set(key,a);return a}
function coulNorm(alpha){let key=alpha.join("/");if(coulCache.has(key))return coulCache.get(key);let result=scale(ir(div(i(qi(alpha)),pi)),2n);coulCache.set(key,result);return result}
const wv=[[1n,0n],[0n,1n],[1n,-1n]],cs=[-2n,-2n,1n];
function primitive(p,t,l,m){
 let U=qa(p[0],t[0]),V=qa(p[1],t[1]),a=[U,V],inv=a.map(qi),cv=inv.map(x=>qm(x,q(1,2))),s=S0(U,V),g=l<0?on:(l===m?cv[l]:zn);
 // Independent ket Laplacian, not gradient pairing. z_i z_j odd if i!=j.
 let k=zn,coef=mulq(qa(t[0],t[1]),3);
 if(l<0){k=coef;for(let b=0;b<2;b++)k=qs(k,mulq(qm(sq(t[b]),cv[b]),6));}
 else if(l===m){let c=cv[l];k=qm(c,qa(coef,mulq(t[m],2)));for(let b=0;b<2;b++){let moment=mulq(qm(c,cv[b]),b===l?5:3);k=qs(k,mulq(qm(sq(t[b]),moment),2));}}
 let h=i(k);
 // Direct Laplace identity: det(A+t²wwT)=det(A)(1+alpha*t²),
 // alpha=wT A^-1 w, ∫0∞ (1+y²)^(-3/2)dy=1, ∫0∞ y²(1+y²)^(-5/2)dy=1/3.
 for(let j=0;j<3;j++){let w=wv[j],alpha=qa(mulq(inv[0],w[0]*w[0]),mulq(inv[1],w[1]*w[1])),f=on;if(l>=0){let coef=qd(mulq(qm(inv[l],inv[m]),w[l]*w[m]),mulq(alpha,6));f=qs(g,coef);}let v=mul(i(f),coulNorm(alpha));h=add(h,scale(v,cs[j]));}
 return [mul(s,i(g)),mul(s,h)]
}
let B=input.basis.map(x=>{if(x[2]!==0||x[0]*128%1||x[1]*128%1||x[0]<=0||x[1]<=0)throw Error("dyadic");return [q(BigInt(x[0]*128),128n),q(BigInt(x[1]*128),128n)]}),sw=a=>[a[1],a[0]],n=B.length,d=input.vecs.length,p=input.ell===0?-1:0,p2=input.ell===0?-1:1,sgn=BigInt(input.s);
if(new Set(B.map(a=>a.map(x=>x.join("/")).join("|"))).size!==n)throw Error("duplicates");
let overlaps=(a,b)=>a[0]<=b[1]&&b[0]<=a[1],A=Array.from({length:n},()=>Array(n)),H=Array.from({length:n},()=>Array(n)),literalControls=0;
for(let a=0;a<n;a++)for(let b=0;b<=a;b++){
 let d0=primitive(B[a],B[b],p,p),d1=primitive(B[a],sw(B[b]),p,p2);
 let v=d0.map((x,k)=>add(x,scale(d1[k],sgn)));
 if((a===b||((a*97+b)%137===0))){
  let z2=primitive(sw(B[a]),B[b],p2,p),z3=primitive(sw(B[a]),sw(B[b]),p2,p2),other=primitive(B[b],B[a],p,p);
  for(let k=0;k<2;k++){
    let four=mul(add(add(d0[k],scale(d1[k],sgn)),add(scale(z2[k],sgn),z3[k])),i(q(1,2)));
    if(!overlaps(four,v[k])||!overlaps(other[k],d0[k]))throw Error("projection/Hermitian");
  }literalControls++;
 }
 A[a][b]=A[b][a]=v[0];H[a][b]=H[b][a]=v[1];
}
let V=input.vecs.map(v=>{if(v.q.length!==n||v.q.some(x=>!Number.isSafeInteger(x)))throw Error("trial integer");return v.q.map(BigInt)}),mat=source=>Array.from({length:d},(_,a)=>Array.from({length:d},(_,b)=>{
 let z=zero;for(let j=0;j<n;j++){let partial=zero;for(let k=0;k<n;k++)partial=add(partial,scale(source[j][k],V[b][k]));z=add(z,scale(partial,V[a][j]));}return z}));
let G=mat(A),K=mat(H);
for(let a=0;a<d;a++)for(let b=0;b<d;b++)if(G[a][b][0]!==G[b][a][0]||G[a][b][1]!==G[b][a][1]||K[a][b][0]!==K[b][a][0]||K[a][b][1]!==K[b][a][1])throw Error("contraction symmetry");
function determinant(M){let n=M.length,z=zero;function rec(a,used,term,sign){if(a===n){z=add(z,scale(term,BigInt(sign)));return}for(let j=0;j<n;j++)if(!(used>>j&1)){let count=0;for(let k=j+1;k<n;k++)if(used>>k&1)count++;rec(a+1,used|(1<<j),mul(term,M[a][j]),count%2?-sign:sign)}}rec(0,0,[S,S],1);return z}
function lead(M){let det=[];for(let k=1;k<=M.length;k++)det.push(determinant(M.slice(0,k).map(x=>x.slice(0,k))));return {pass:det.every(v=>v[0]>0n),det:det.map(x=>x.map(String)),negative:det.some((v,k)=>v[1]<0n&&det.slice(0,k).every(x=>x[0]>0n))}}
let gram=lead(G),rank=input.gates.map(({k,energy})=>{let [a,b=""]=energy.split("."),e=q(BigInt(a+b),10n**BigInt(b.length));let M=G.slice(0,k).map((r,j)=>r.slice(0,k).map((v,l)=>sub(mul(i(e),v),K[j][l])));return{k,energy,...lead(M)}});
let e0=div(K[0][0],G[0][0]);return {ell:input.ell,s:input.s,n,d,primitive:2*n*(n+1)/2,controls:literalControls,pi:pi.map(String),G:G.map(r=>r.map(x=>x.map(String))),H:K.map(r=>r.map(x=>x.map(String))),gram,rank,lower:String(F(e0[0]*10n**12n,S)),upper:String(C(e0[1]*10n**12n,S))};
}