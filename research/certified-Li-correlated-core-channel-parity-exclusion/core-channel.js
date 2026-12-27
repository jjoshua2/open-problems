function coreComplement(input,old){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},sum=v=>v.reduce(A,q(0)),scale=(a,n,d=1n)=>M(a,q(n,d));
function assert(v,m){if(!v)throw Error(m)}
function moment([a,b,c]){assert(c%2===0,'even t');return M(q(fact(5+a+b+c),6n**BigInt(6+a+b+c)),S(q(1,(3+b+c)*(1+c)),q(1,(5+b+c)*(3+c))))}
function dot(x,y){return sum(x.map(({p,c})=>sum(y.map(({p:s,c:d})=>M(M(c,d),moment(p.map((v,i)=>v+s[i])))))))}
let bare=[{p:[0,0,0],c:q(1)}],normBare=dot(bare,bare),target=P('-7483307587325/1000000000000');
let res=input.map((r,i)=>{assert(r.a==='3','nuclear exponential');let trial=r.basis.map((p,i)=>({p,c:q(BigInt(r.q[i]))})),norm=dot(trial,trial),cross=dot(trial,bare);assert(str(norm)===old.rows[i].N,'prior exact ion norm');assert(cross[0]>0n,'positive phase');let overlap2=D(M(cross,cross),M(norm,normBare));assert(C(overlap2,q(1))<=0n,'overlap norm');let d2=S(q(1),overlap2); // improved channel estimate: choose unnormalized projection-rescaled core? derive below.
let weakD2=scale(S(q(1),overlap2),2),Qfloor=S(q(-27,4),scale(weakD2,27,8)); // d^2=2(1-s)<=2(1-s^2)
let improvedFloor=S(q(-27,4),scale(d2,27,8)); // optimize comparison by rescaling core (valid proof separate)
return{norm:str(norm),normBare:str(normBare),cross:str(cross),overlap2:str(overlap2),overlap2Tick:tick(overlap2),weakQfloorTick:tick(Qfloor),QfloorTick:tick(improvedFloor),gapTick:tick(S(improvedFloor,target)),pass:C(improvedFloor,target)>0n}
});return {res,target:str(target),bareQfloor:'-27/4',bareDoubleFloor:'-81/8'}
}
function compactCore(input,old){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},sum=v=>v.reduce(A,q(0)),pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n));
function assert(v,m){if(!v)throw Error(m)}
function root(x){if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
let scale=10n**18n,sqrtLo=x=>q(root(x[0]*scale*scale/x[1]),scale),sqrtHi=x=>A(sqrtLo(x),q(1,scale)),trial=input[0].basis.map((p,i)=>({p,c:q(BigInt(input[0].q[i]))}));
let coef=Array(10).fill(q(0));for(let a of trial)for(let b of trial){let [i,j,k]=a.p.map((v,t)=>v+b.p[t]),n=5+i+j+k;coef[n]=A(coef[n],M(M(a.c,b.c),S(q(1,(3+j+k)*(1+k)),q(1,(5+j+k)*(3+k)))));}
let norm=sum(coef.map((v,n)=>M(v,q(fact(n),6n**BigInt(n+1)))));assert(str(norm)===old.rows[0].N,'norm source');
let s2=P('1780217582703615816049/1838822608690101902592'),target=P('-7483307587325/1000000000000');
return [3,4,5,6,7].map(R=>{let r=q(R),tailPoly=sum(coef.map((v,n)=>M(v,sum(Array.from({length:n+1},(_,k)=>M(q(fact(n),fact(k)*6n**BigInt(n-k+1)),pow(r,k)))))));assert(tailPoly[0]>0n,'tail positive');let ep=q(1),term=q(1);for(let k=1;k<=180;k++){term=M(term,q(6*R,k));ep=A(ep,term)}let ptail=D(D(tailPoly,ep),norm);let lower=S(sqrtLo(s2),sqrtHi(ptail));assert(lower[0]>0n,'core overlap');let s2lo=M(lower,lower),floor=S(q(-27,4),M(q(27,8),S(q(1),s2lo)));
return{R,coreBall:R+1,tailTick:tick(ptail),coreOverlap2LowerTick:tick(s2lo),QfloorTick:tick(floor),gapTick:tick(S(floor,target)),s2Lower:str(s2lo),Qfloor:str(floor),pass:C(floor,target)>0n}
})
}
function angularCut(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]};
let ML=q(-7803,1000),E=q(-7483307587325n,1000000000000n),B=q(53,2),eps=q(1,6),Tden=M(q(6),M(B,B));let rows=[217,218,219].map(J=>{let lower=A(D(ML,S(q(1),eps)),M(eps,D(q(J*(J+1)),Tden)));return{J,lower:str(lower),lowerTick:tick(lower),marginTick:tick(S(lower,E)),pass:C(lower,E)>0n}});
return {B:str(B),eps:str(eps),rows,naturalParityFloor:'-27/4',naturalParityGapVsPriorUTick:tick(S(q(-27,4),q(-7455681657538n,1000000000000n)))}
}
function weakBareCoreScreen(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),scale=(x,n,d=1n)=>M(x,q(n,d)),sum=xs=>xs.reduce(A,q(0)),choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,e)=>D(q(fact(n)),pow(e,n+1));
const prim=(a)=>[{a:q(a),p:[q(1)]}],u=prim(3),w=[{a:q(3,2),p:[q(2),q(-3)]}];
const scaleF=(f,c)=>f.map(({a,p})=>({a,p:p.map(x=>M(x,c))})),mulP=(P,Q)=>{let r=Array(P.length+Q.length-1).fill(q(0));for(let i=0;i<P.length;i++)for(let j=0;j<Q.length;j++)r[i+j]=A(r[i+j],M(P[i],Q[j]));return r},prod=(f,g)=>f.flatMap(({a,p})=>g.map(({a:b,p:t})=>({a:A(a,b),p:mulP(p,t)}))),integ=(f,n)=>sum(f.flatMap(({a,p})=>p.map((v,i)=>M(v,I(n+i,a))))),inner=(f,g)=>integ(prod(f,g),2),der=f=>f.map(({a,p})=>({a,p:p.map((v,i)=>S(i+1<p.length?scale(p[i+1],i+1):q(0),M(a,v)))}));
function h(f,g){return S(scale(inner(der(f),der(g)),1,2),scale(integ(prod(f,g),1),3))}
function ordered(f,g){let out=q(0);for(let {a,p} of f)for(let {a:b,p:t}of g)for(let i=0;i<p.length;i++)for(let j=0;j<t.length;j++)for(let k=0;k<=j+1;k++)out=A(out,M(M(p[i],t[j]),M(q(choose(j+1,k)),M(I(i+2+k,A(a,b)),I(j+1-k,b)))));return out}
const V=(a,b,c,d)=>{let f=prod(a,c),g=prod(b,d);return A(ordered(f,g),ordered(g,f))};
const Nu=inner(u,u),Nw=inner(w,w);if(inner(u,w)[0])throw Error('nonorthogonal');if(str(D(h(u,u),Nu))!=='-9/2'||str(D(V(u,u,u,u),M(Nu,Nu)))!=='15/8')throw Error('analytic controls');
let out=[];let E=P('-7483307587325/1000000000000'),gap=S(q(-27,4),E);
for(let ex of ['1/2','3/4','1/1','5/4','3/2','2/1']){let v=[{a:P(ex),p:[q(1)]}],ov=D(inner(u,v),Nu);v=v.concat(scaleF(u,M(q(-1),ov)));let Nv=inner(v,v);if(inner(u,v)[0])throw Error('v orth');
let eP=sum([scale(D(h(u,u),Nu),2),D(h(v,v),Nv),D(V(u,u,u,u),M(Nu,Nu)),scale(D(V(u,v,u,v),M(Nu,Nv)),2),M(q(-1),D(V(u,v,v,u),M(Nu,Nv)))]);
let Bnum=sum([h(w,u),D(V(w,u,u,u),Nu),D(V(w,v,u,v),Nv)]),Bsq=D(M(Bnum,Bnum),M(Nu,Nw)),upper=S(eP,D(Bsq,gap));
out.push({ex,Nu:str(Nu),Nv:str(Nv),Nw:str(Nw),orthog:str(ov),E_P:str(eP),E_PTick:tick(eP),Bsq:str(Bsq),BsqTick:tick(Bsq),scalarSchurWitnessUpper:str(upper),upperTick:tick(upper),target:str(E),obstruction:C(upper,E)<0n})
}
return out
}
function bareCoreScreen(){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),scale=(x,n,d=1n)=>M(x,q(n,d)),sum=xs=>xs.reduce(A,q(0)),choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,e)=>D(q(fact(n)),pow(e,n+1));
const prim=(a)=>[{a:q(a),p:[q(1)]}],u=prim(3),w=[{a:q(3),p:[q(-1,2),q(1)]}];
const scaleF=(f,c)=>f.map(({a,p})=>({a,p:p.map(x=>M(x,c))})),mulP=(P,Q)=>{let r=Array(P.length+Q.length-1).fill(q(0));for(let i=0;i<P.length;i++)for(let j=0;j<Q.length;j++)r[i+j]=A(r[i+j],M(P[i],Q[j]));return r},prod=(f,g)=>f.flatMap(({a,p})=>g.map(({a:b,p:t})=>({a:A(a,b),p:mulP(p,t)}))),integ=(f,n)=>sum(f.flatMap(({a,p})=>p.map((v,i)=>M(v,I(n+i,a))))),inner=(f,g)=>integ(prod(f,g),2),der=f=>f.map(({a,p})=>({a,p:p.map((v,i)=>S(i+1<p.length?scale(p[i+1],i+1):q(0),M(a,v)))}));
function h(f,g){return S(scale(inner(der(f),der(g)),1,2),scale(integ(prod(f,g),1),3))}
function ordered(f,g){let out=q(0);for(let {a,p} of f)for(let {a:b,p:t}of g)for(let i=0;i<p.length;i++)for(let j=0;j<t.length;j++)for(let k=0;k<=j+1;k++)out=A(out,M(M(p[i],t[j]),M(q(choose(j+1,k)),M(I(i+2+k,A(a,b)),I(j+1-k,b)))));return out}
const V=(a,b,c,d)=>{let f=prod(a,c),g=prod(b,d);return A(ordered(f,g),ordered(g,f))};
const Nu=inner(u,u),Nw=inner(w,w);if(inner(u,w)[0])throw Error('nonorthogonal');if(str(D(h(u,u),Nu))!=='-9/2'||str(D(V(u,u,u,u),M(Nu,Nu)))!=='15/8')throw Error('analytic controls');
let out=[];let E=P('-7483307587325/1000000000000'),gap=S(q(-27,4),E);
for(let ex of ['1/2','3/4','1/1','5/4','3/2','2/1']){let v=[{a:P(ex),p:[q(1)]}],ov=D(inner(u,v),Nu);v=v.concat(scaleF(u,M(q(-1),ov)));let Nv=inner(v,v);if(inner(u,v)[0])throw Error('v orth');
let eP=sum([scale(D(h(u,u),Nu),2),D(h(v,v),Nv),D(V(u,u,u,u),M(Nu,Nu)),scale(D(V(u,v,u,v),M(Nu,Nv)),2),M(q(-1),D(V(u,v,v,u),M(Nu,Nv)))]);
let Bnum=sum([h(w,u),D(V(w,u,u,u),Nu),D(V(w,v,u,v),Nv)]),Bsq=D(M(Bnum,Bnum),M(Nu,Nw)),upper=S(eP,D(Bsq,gap));
out.push({ex,Nu:str(Nu),Nv:str(Nv),Nw:str(Nw),orthog:str(ov),E_P:str(eP),E_PTick:tick(eP),Bsq:str(Bsq),BsqTick:tick(Bsq),scalarSchurWitnessUpper:str(upper),upperTick:tick(upper),target:str(E),obstruction:C(upper,E)<0n})
}
return out
}
const fs=require('fs');const input=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),rows=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));console.log(JSON.stringify({coreComplement:coreComplement(input,rows),compactCore:compactCore(input,rows),angularCut:angularCut(),bareCoreScreen:bareCoreScreen(),weakBareCoreScreen:weakBareCoreScreen()},null,2));
