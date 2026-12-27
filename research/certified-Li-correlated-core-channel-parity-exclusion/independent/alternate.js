
function coreAudit(inputs,old){

const ck=(a,m)=>{if(!a)throw Error(m)},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}ck(b>0n,'rational denom');let g=gcd(a,b);return[a/g,b/g]},parse=x=>Q(...String(x).split('/')),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),scale=(a,b,c=1n)=>mul(a,Q(b,c)),sq=a=>mul(a,a),pow=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k)),sum=a=>a.reduce(add,Q(0)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),fac=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},tick=x=>[String(F(x[0]*10n**12n,x[1])),String(C(x[0]*10n**12n,x[1]))],I=(n,a)=>div(Q(fac(n)),pow(a,n+1));

const target=Q(-7483307587325n,1000000000000n);
function angular(i,j,k){ck(k%2===0,'even t'); // direct integrate t^k(s²−t²) then u^{j+1} over 0<=t<=u<=s
let terms=[{coef:Q(1),sp:i+2,up:j+1,tp:k},{coef:Q(-1),sp:i,up:j+1,tp:k+2}];
let rad=terms.map(({coef,sp,up,tp})=>{let c=scale(scale(coef,1,tp+1),1,up+tp+2);return {n:sp+up+tp+2,c}});ck(rad[0].n===rad[1].n,'degree');return {n:rad[0].n,coef:add(rad[0].c,rad[1].c)}
}
function coeffs(p,q){let out=new Map;for(let i=0;i<p.basis.length;i++)for(let j=0;j<q.basis.length;j++){let z=p.basis[i].map((v,k)=>v+q.basis[j][k]),a=angular(...z),c=mul(a.coef,Q(BigInt(p.q[i])*BigInt(q.q[j])));out.set(a.n,add(out.get(a.n)??Q(0),c));}return out}
function integ(c){return sum([...c.entries()].map(([n,v])=>mul(v,I(n,Q(6)))))}
let bare={basis:[[0,0,0]],q:['1']},nb=integ(coeffs(bare,bare)),res=[];
for(let [i,p]of inputs.entries()){ck(p.a==='3','core exponent');let n=integ(coeffs(p,p)),ov=integ(coeffs(p,bare)),s2=div(sq(ov),mul(n,nb));ck(str(n)===old.rows[i].N&&cmp(s2,Q(1))<=0&&ov[0]>0n,'prior core norms and overlap phase');let weakFloor=sub(Q(-27,4),scale(sub(Q(1),s2),27,4)),floor=sub(Q(-27,4),scale(sub(Q(1),s2),27,8));res.push({norm:str(n),normBare:str(nb),cross:str(ov),overlap2:str(s2),overlap2Tick:tick(s2),weakQfloorTick:tick(weakFloor),QfloorTick:tick(floor),gapTick:tick(sub(floor,target)),pass:cmp(floor,target)>0n})}
function root(n){let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m}return l}
let W=10n**18n,sqrtlo=x=>Q(root(F(x[0]*W*W,x[1])),W),sqrthi=x=>add(sqrtlo(x),Q(1,W));
let p=inputs[0],c=coeffs(p,p),norm=integ(c),s2=parse(res[0].overlap2),compact=[];
for(let R=3;R<=7;R++){// incomplete gamma recurrence with exp factored
 let gamma=Q(1,6),G=[gamma];for(let n=1;n<=9;n++){gamma=add(scale(pow(Q(R),n),1,6),scale(gamma,n,6));G.push(gamma)}let pre=sum([...c.entries()].map(([n,v])=>mul(v,G[n])));ck(pre[0]>0n,'positive signed aggregate tail');let ex=Q(1),term=Q(1);for(let n=1;n<=180;n++){term=scale(term,6*R,n);ex=add(ex,term)}let tail=div(div(pre,ex),norm),d=sub(sqrtlo(s2),sqrthi(tail));ck(d[0]>0n,'positive overlap lower');let sl=sq(d),floor=sub(Q(-27,4),scale(sub(Q(1),sl),27,8));compact.push({R,coreBall:R+1,tailTick:tick(tail),coreOverlap2LowerTick:tick(sl),QfloorTick:tick(floor),gapTick:tick(sub(floor,target)),s2Lower:str(sl),Qfloor:str(floor),pass:cmp(floor,target)>0n})
}
return {coreComplement:{res,target:str(target),bareQfloor:'-27/4',bareDoubleFloor:'-81/8'},compactCore:compact}
}
function angularAudit(){

const ck=(a,m)=>{if(!a)throw Error(m)},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}ck(b>0n,'rational denom');let g=gcd(a,b);return[a/g,b/g]},parse=x=>Q(...String(x).split('/')),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),scale=(a,b,c=1n)=>mul(a,Q(b,c)),sq=a=>mul(a,a),pow=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k)),sum=a=>a.reduce(add,Q(0)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),fac=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},tick=x=>[String(F(x[0]*10n**12n,x[1])),String(C(x[0]*10n**12n,x[1]))],I=(n,a)=>div(Q(fac(n)),pow(a,n+1));

let target=Q(-7483307587325n,1000000000000n),B=Q(53,2),eps=Q(1,6),ml=Q(-7803,1000),rows=[];for(let J of [217,218,219]){let T=div(Q(J*(J+1)),scale(sq(B),6)),lo=add(div(ml,sub(Q(1),eps)),mul(eps,T));rows.push({J,lower:str(lo),lowerTick:tick(lo),marginTick:tick(sub(lo,target)),pass:cmp(lo,target)>0n})}
return{B:str(B),eps:str(eps),rows,naturalParityFloor:'-27/4',naturalParityGapVsPriorUTick:tick(sub(Q(-27,4),Q(-7455681657538n,1000000000000n)))}
}


function screen(weak=false){
const ck=(a,m)=>{if(!a)throw Error(m)},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}ck(b>0n,'rational denom');let g=gcd(a,b);return[a/g,b/g]},parse=x=>Q(...String(x).split('/')),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),scale=(a,b,c=1n)=>mul(a,Q(b,c)),sq=a=>mul(a,a),pow=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k)),sum=a=>a.reduce(add,Q(0)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),fac=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},tick=x=>[String(F(x[0]*10n**12n,x[1])),String(C(x[0]*10n**12n,x[1]))],I=(n,a)=>div(Q(fac(n)),pow(a,n+1));


let u=[{a:Q(3),p:[Q(1)]}],w=weak?[{a:Q(3,2),p:[Q(2),Q(-3)]}]:[{a:Q(3),p:[Q(-1,2),Q(1)]}];
const terms=f=>f.flatMap(o=>o.p.map((c,n)=>({a:o.a,c,n}))).filter(z=>z.c[0]!==0n),scaleF=(f,s)=>f.map(o=>({a:o.a,p:o.p.map(c=>mul(c,s))}));
function inn(f,g){return sum(terms(f).flatMap(a=>terms(g).map(b=>mul(mul(a.c,b.c),I(2+a.n+b.n,add(a.a,b.a))))))}
function h(f,g){return sum(terms(f).flatMap(a=>terms(g).map(b=>{let s=add(a.a,b.a),n=a.n+b.n;
 // direct ket radial Laplacian with explicit nuclear term, independent gradient integral
 let e=add(add(scale(I(n,s),-b.n*(b.n+1),2),mul(scale(b.a,b.n+1),I(n+1,s))),add(mul(scale(sq(b.a),-1,2),I(n+2,s)),scale(I(n+1,s),-3)));
 return mul(mul(a.c,b.c),e)})))}
function prod(f,g){return terms(f).flatMap(a=>terms(g).map(b=>({a:add(a.a,b.a),c:mul(a.c,b.c),n:a.n+b.n})))}
function radialOrdered(a,b){ // r>=s integrate inner s first via exact incomplete-gamma factorial difference
 let k=b.n+2,A=a.a,B=b.a,pre=div(Q(fac(k)),pow(B,k+1));
 let x=sum(Array.from({length:k+1},(_,j)=>mul(div(pow(B,j),Q(fac(j))),I(a.n+1+j,add(A,B)))));
 return mul(mul(a.c,b.c),mul(pre,sub(I(a.n+1,A),x)))}
function eri(f,g,h,k){let a=prod(f,h),b=prod(g,k);return sum(a.flatMap(x=>b.map(y=>add(radialOrdered(x,y),radialOrdered(y,x)))))}
let Nu=inn(u,u),Nw=inn(w,w);ck(inn(u,w)[0]===0n,'down orthogonality');ck(str(div(h(u,u),Nu))==='-9/2'&&str(div(eri(u,u,u,u),sq(Nu)))==='15/8','hydrogenic exact controls');
let E=Q(-7483307587325n,10n**12n),gap=sub(Q(-27,4),E),out=[];
for(let ex of ['1/2','3/4','1/1','5/4','3/2','2/1']){let v=[{a:parse(ex),p:[Q(1)]}],ov=div(inn(u,v),Nu);v=v.concat(scaleF(u,neg(ov)));let Nv=inn(v,v);ck(Nv[0]>0n&&inn(u,v)[0]===0n,'valence orthogonality');
 let eu=div(h(u,u),Nu),ev=div(h(v,v),Nv),Juu=div(eri(u,u,u,u),sq(Nu)),Juv=div(eri(u,v,u,v),mul(Nu,Nv)),Kuv=div(eri(u,v,v,u),mul(Nu,Nv));
 let EP=add(add(scale(eu,2),ev),add(Juu,sub(scale(Juv,2),Kuv)));
 let hwu=h(w,u);ck(hwu[0]===0n,'one-body offdiag eigen orthogonality');
 let B=add(hwu,add(div(eri(w,u,u,u),Nu),div(eri(w,v,u,v),Nv))),Bsq=div(sq(B),mul(Nu,Nw)),upper=sub(EP,div(Bsq,gap));
 out.push({ex,Nu:str(Nu),Nv:str(Nv),Nw:str(Nw),orthog:str(ov),E_P:str(EP),E_PTick:tick(EP),Bsq:str(Bsq),BsqTick:tick(Bsq),scalarSchurWitnessUpper:str(upper),upperTick:tick(upper),target:str(E),obstruction:cmp(upper,E)<0n})
}
return out
}

const fs=require('fs'),input=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),r=coreAudit(input,old);console.log(JSON.stringify({...r,angularCut:angularAudit(),bareCoreScreen:screen(false),weakBareCoreScreen:screen(true)},null,2));
