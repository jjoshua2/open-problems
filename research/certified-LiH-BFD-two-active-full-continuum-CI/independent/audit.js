function peer(ref) {
const F=10n**60n,fl=(a,b)=>{if(b<0n)return fl(-a,-b);if(!b)throw Error("zero denom");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),rat=(n,d=1n)=>[fl(BigInt(n)*F,BigInt(d)),ce(BigInt(n)*F,BigInt(d))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[fl(p[0],F),ce(p[3],F)]},div=(a,b)=>{if(b[0]<=0n)throw Error("div");let p=a.flatMap(x=>b.map(y=>[fl(x*F,y),ce(x*F,y)]));return[p.reduce((a,b)=>a<b[0]?a:b[0],p[0][0]),p.reduce((a,b)=>a>b[1]?a:b[1],p[0][1])]},sc=(a,n,d=1n)=>{n=BigInt(n);d=BigInt(d);return n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)]},sum=a=>a.reduce(add,rat(0)),sq=a=>{let p=a.map(x=>x*x),l=a[0]<=0n&&a[1]>=0n?0n:p[0]<p[1]?p[0]:p[1],u=p[0]>p[1]?p[0]:p[1];return[fl(l,F),ce(u,F)]};
const Z=rat(0),O=rat(1),read=s=>{let a=s.split("."),x=a[0]||"0",n=a[1]||"";if(x[0]==="-")return rat(-BigInt(x.slice(1)+n),10n**BigInt(n.length));return rat(BigInt(x+n),10n**BigInt(n.length))},pow=(x,k)=>{let a=O;while(k--)a=mul(a,x);return a};
function isqrt(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l}
function root(x){if(x[0]<0n)throw Error("sqrt");let l=isqrt(x[0]*F),u=isqrt(x[1]*F);return[l,u*u===x[1]*F?u:u+1n]}
function atan(d){let a=Z;for(let k=0;k<=160;k++){let t=rat(1n,BigInt(2*k+1)*BigInt(d)**BigInt(2*k+1));a=k%2?sub(a,t):add(a,t);}let next=rat(1,323n*BigInt(d)**323n);return[a[0]-next[1],a[1]]}
const pi=add(sc(atan(3),8),sc(atan(7),4)),sqrtpi=root(pi);
function expneg(x){if(x[0]<0n){if(x[1]<0n)throw Error("negative exp");x=[0n,x[1]]}if(x[0]>=180n*F)return[0n,1n];let k=0;while(x[1]>F/8n){x=[fl(x[0],2n),ce(x[1],2n)];k++}let a=O,t=O,l,h;for(let i=1;i<=80;i++){t=sc(mul(t,x),-1,i);a=add(a,t);if(i===79)l=a[0];if(i===80)h=a[1]}let v=[l,h];while(k--)v=sq(v);return v}
let bc=new Map;
function boys(x){if(x[0]<0n)throw Error("Boys x");if(!x[1])return[O,rat(1,3)];let key=x.join();if(bc.has(key))return bc.get(key);let f0,f1;
if(x[0]>=30n*F){let e=expneg(x),base=div(sqrtpi,sc(root(x),2)),t=div(e,sc(x,2)),ratio=div(O,sc(x,2)); // tail = t[1 - 1/(2x)+ ...], use rigorous alternating integration by parts
let ss=O,term=O,lower=Z,upper=O;for(let i=1;i<=16;i++){term=mul(term,sc(ratio,2*i-1));ss=i%2?sub(ss,term):add(ss,term);if(i===15)lower=[ss[0],ss[0]];if(i===16)upper=[ss[1],ss[1]];}
let tail=[mul(t,lower)[0],mul(t,upper)[1]];f0=sub(base,tail);f1=div(sub(f0,e),sc(x,2));
}else{let t=O,s0=O,s1=rat(1,3);for(let i=1;i<=280;i++){t=sc(mul(t,x),1,i);let a=sc(t,1,2*i+1),b=sc(t,1,2*i+3);s0=i%2?sub(s0,a):add(s0,a);s1=i%2?sub(s1,b):add(s1,b);if(t[1]<=2n&&BigInt(i)*F>x[1]){let next=sc(mul(t,x),1,i+1),a=sc(next,1,2*i+3),b=sc(next,1,2*i+5);f0=i%2?[s0[0],s0[1]+a[1]]:[s0[0]-a[1],s0[1]];f1=i%2?[s1[0],s1[1]+b[1]]:[s1[0]-b[1],s1[1]];break;}if(i===280)throw Error("Boys no tail")}}
if(f0[0]<=0n||f1[0]<=0n)throw Error("Boys sign");let r=[f0,f1];bc.set(key,r);return r}
const r=read("3.013924196068817"),origin=[Z,Z,Z],hc=[Z,Z,r],basis=[];
for(let x of [".02",".04",".08",".16",".32",".64","1.28","2.56"])basis.push([read(x),origin]);for(let x of [".04",".12",".36","1.08","3.24","9.72","29.16"])basis.push([read(x),hc]);basis.push([read(".16"),[Z,Z,read(".6")]],[read(".6"),[Z,Z,sub(r,read(".5"))]]);
for(let [ctr,a]of [[origin,read(".32")],[hc,read(".75")]])for(let [x,y]of [[".7","0"],["-.7","0"],["0",".7"],["0","-.7"]])basis.push([a,[read(x),read(y),ctr[2]]]);
for(let [i,[a,c]]of basis.entries()){if(a[0]!==BigInt(ref.orb[i].a[0])*10n**15n||c.some((x,k)=>x[0]!==BigInt(ref.orb[i].r[k][0])*10n**15n))throw Error("basis")}
const A=read("5.410406090"),B=read("2.705201380"),C=read("2.070054880"),D=read("-4.601519750"),G=read("1.343198290"),Gc=read("7.091721720"),dot=(x,y)=>sum(x.map((v,i)=>mul(v,y[i]))),norm=x=>sum(x.map(sq)),dist=(x,y)=>norm(x.map((v,i)=>sub(v,y[i]))),invsqrt3=x=>div(O,mul(x,root(x)));
function primitive(i,j){
let [a,X]=basis[i],[b,Y]=basis[j],p=add(a,b),mu=div(mul(a,b),p),P=X.map((v,k)=>div(add(mul(a,v),mul(b,Y[k])),p)),d2=dist(X,Y),k=expneg(mul(mu,d2)),overlap=mul(k,invsqrt3(p)),T=mul(mul(mu,sub(rat(3),sc(mul(mu,d2),2))),overlap);
function local(beta,Q,radial=false){let z=add(p,beta),pp=P.map(x=>div(mul(p,x),z)),fac=mul(k,expneg(mul(div(mul(p,beta),z),norm(P)))),t=mul(z,dist(pp,Q)),[f0,f1]=boys(t),pref=div(sc(fac,2),mul(sqrtpi,z));return radial?mul(div(pref,z),add(f0,mul(t,sub(f0,f1)))):mul(pref,f0);}
let nh=neg(local(Z,hc)),l0=neg(local(Z,origin)),l1=local(A,origin),lr=mul(A,local(B,origin,true)),zC=add(p,C),gC=mul(D,mul(k,mul(expneg(mul(div(mul(p,C),zC),norm(P))),invsqrt3(zC))));
let z=add(p,G),X2=norm(X),Y2=norm(Y),u=sc(mul(a,root(X2)),2),v=sc(mul(b,root(Y2)),2),w=add(mul(a,X2),mul(b,Y2)),t1=sub(w,div(sq(add(u,v)),sc(z,4))),t2=sub(w,div(sq(sub(u,v)),sc(z,4))),proj;
if(X2[1]===0n||Y2[1]===0n)proj=mul(Gc,mul(expneg(t1),invsqrt3(z)));else proj=mul(Gc,div(sub(expneg(t1),expneg(t2)),mul(mul(u,v),root(z))));
if(proj[0]<0n)throw Error("projector");return {i,j,p,P,k,S:overlap,h:sum([T,nh,l0,l1,lr,gC,proj]),proj};
}
let pair=[];for(let i=0;i<25;i++)for(let j=0;j<=i;j++)pair.push(primitive(i,j));
const tuples=p=>p.i===p.j?[[p.i,p.j]]:[[p.i,p.j],[p.j,p.i]],coefficient=q=>{let m=Array.from({length:25},()=>Array(25).fill(0n));for(let [l,p]of pair.entries())m[p.i][p.j]=m[p.j][p.i]=BigInt(q[l])*(p.i===p.j?2n:1n);return m},prodq=pair.map(p=>(BigInt(ref.hc[p.i])*BigInt(ref.hc[p.j])*(p.i===p.j?1n:2n)).toString());if(prodq.join()!==ref.hq.join())throw Error("product");
let ci=coefficient(ref.cq),hf=coefficient(prodq),ac=[hf,ci].map(()=>({N:Z,H1:Z,Vee:Z,P0:Z})),count=0;
for(let a=0;a<pair.length;a++){let p=pair[a];for(let b=0;b<=a;b++){let q=pair[b],z=add(p.p,q.p),t=mul(div(mul(p.p,q.p),z),dist(p.P,q.P)),eri=div(sc(mul(mul(p.k,q.k),boys(t)[0]),2),mul(mul(sqrtpi,mul(p.p,q.p)),root(z))),ov=mul(p.S,q.S),h1=add(mul(p.h,q.S),mul(p.S,q.h)),pj=add(mul(p.proj,q.S),mul(p.S,q.proj));count++;
for(let [idx,M]of [hf,ci].entries()){let weight=0n;for(let [i,k]of tuples(p))for(let [j,l]of tuples(q))weight+=M[i][j]*M[k][l];if(a!==b)weight*=2n;if(!weight)continue;let v=ac[idx];v.N=add(v.N,sc(ov,weight));v.H1=add(v.H1,sc(h1,weight));v.Vee=add(v.Vee,sc(eri,weight));v.P0=add(v.P0,sc(pj,weight))}}}
let tick=10n**48n,outputs=ac.map((v,idx)=>{let H=sum([v.H1,v.Vee,div(v.N,r)]),E=div(H,v.N),ticks=[fl(E[0],tick),ce(E[1],tick)],a=idx===0?ref.hf:ref.ci;if(ticks.map(String).join()!==a.ticks.join())throw Error("energy ticks "+ticks);
for(let [k,x]of [["norm",v.N],["num",H],["E",E]]){let refv=a[k].map(BigInt);if(x[0]<refv[0]*10n**15n||x[1]>refv[1]*10n**15n)throw Error("nest "+k+" "+idx)}
return {...v,num:H,E,ticks}});
let gain=outputs[0].ticks[0]-outputs[1].ticks[1],U=outputs[1].ticks[1],binding=-696326851752386n-U*1000n,deficit=U+788190000000n;if(gain<2000000000n||binding<30000000000000n||U<=-778190000000n)throw Error("gates");
return JSON.parse(JSON.stringify({scale:F,orbitals:basis.length,pairs:pair.length,ERI:count,boysCache:bc.size,pi,sqrtpi,projectorMin:pair.map(x=>x.proj[0]).reduce((a,b)=>a<b?a:b),productMatch:true,hf:outputs[0],ci:outputs[1],gain,binding,deficit,primary:false,correlation:true,neutralBinding:true},(_,x)=>typeof x==="bigint"?String(x):x))
}