function prepareAudit(s0,p0,author){
const S=10n**50n,U=4000n,Q=10n**12n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(mn(t),S),C(mx(t),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[F(x*S,y),C(x*S,y)]));return[mn(t.map(x=>x[0])),mx(t.map(x=>x[1]))]},sc=(a,n,d=1n)=>mul(a,I(n,d)),zero=I(0),one=I(1),ck=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce(add,zero),sq=a=>mul(a,a),cube=a=>mul(a,sq(a));
function exp(x){if(x[0]>=130n*S){ck(5n**130n>2n**130n*S,'tail');return [0n,1n]}let k=0;while(x[1]>S/8n){x=sc(x,1,2);k++}let t=one,s=one;for(let j=1;j<=48;j++){t=sc(mul(t,x),1,j);s=add(s,t)}let tail=div(sc(mul(t,x),1,49),sub(one,sc(x,1,50))),v=div(one,[s[0],s[1]+tail[1]]);while(k--)v=mul(v,v);return v}
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}ck(nodes.length===6201&&nodes.at(-1)===160000n&&nodes.includes(48000n),'grid');
const A=I(4586860010n,1000000000n),B=I(2293717780n,1000000000n),D=I(2104019640n,1000000000n),L=I(2717239880n,1000000000n),b=I(9173720030n,1000000000n),d=I(-8125991460n,1000000000n),l=I(14904998100n,1000000000n);
let values=nodes.map(i=>{let r=I(i,U),r2=sq(r),ea=exp(mul(A,r2)),eb=exp(mul(B,r2)),ec=exp(mul(D,r2)),el=exp(mul(L,r2)),v=sum([i?sc(div(sub(ea,one),r),2):zero,mul(b,mul(r,eb)),mul(d,ec)]);return {r,ea,eb,ec,el,v,vs:add(v,mul(l,el))}});
let pot=nodes.slice(0,-1).map((x,i)=>{let y=nodes[i+1],dx=I(y-x,U),u=values[i],v=values[i+1],r=v.r,r2=sq(r);
let f1=add(sc(mul(sq(A),r),3),sc(mul(cube(A),cube(r)),4,3)),f=f1;
if(x){let f2=add(mul(add(sc(mul(sq(A),r),4),div(sc(A,2),u.r)),u.ea),div(sc(sub(one,v.ea),2),cube(u.r)));if(f2[1]<f1[1])f=f2}
let local=sum([sc(f,2),mul(b,mul(add(sc(mul(sq(B),cube(r)),4),sc(mul(B,r),6)),u.eb)),mul(neg(d),mul(add(sc(mul(sq(D),r2),4),sc(D,2)),u.ec))]),ss=add(local,mul(l,mul(add(sc(mul(sq(L),r2),4),sc(L,2)),u.el)));
return [ss,local].map((curv,j)=>{let err=sc(mul(curv,sq(dx)),1,8)[1],a=j?u.v:u.vs,b=j?v.v:v.vs;return {lo:[[a[0]-err,a[0]-err],[b[0]-err,b[0]-err]],hi:[[a[1]+err,a[1]+err],[b[1]+err,b[1]+err]]}})
});
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a},prod=(a,b)=>{let m=a.length-1,n=b.length-1,r=Array.from({length:m+n+1},()=>zero);for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)r[i+j]=add(r[i+j],sc(mul(a[i],b[j]),choose(m,i)*choose(n,j),choose(m+n,i+j)));return r},integ=a=>sc(sum(a),1,a.length),bint=(a,h)=>mul(integ(a),h),primitive=(a,h,c)=>{let r=[c];for(let i=0;i<a.length;i++)r.push(add(r[i],sc(mul(a[i],h),1,a.length)));return r};
function rec(x,y,k){let L=I(U**BigInt(k),x**BigInt(k)),R=I(U**BigInt(k),y**BigInt(k)),m=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(m,BigInt(k)*(y-x),x+y);return {lo:[add(m,d),sub(m,d)],hi:[L,R]}}
function covered(d,r,h){return [bint(prod(d,r.lo),h)[0],bint(prod(d,r.hi),h)[1]]}
let reserve=i=>i>=48000n?I(-1,6):sub(I(1,6),I(i,36n*U));
function inertia(E,l,affine){
 let lambda=I(E,1000000),diag=Array.from({length:6200},()=>zero),off=[],minK=null;
 for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=I(y-x,U),p=pot[i][l?1:0].lo.map((v,j)=>add(sub(v,lambda),reserve(j?y:x)));
 if(l){let r=I(BigInt(l*(l+1))*U*U,2n*y*y),t=affine?I(BigInt(l*(l+1))*U*U*(3n*y-2n*x),2n*y**3n):r;p=[add(p[0],t),add(p[1],r)]}
 p=p.map(a=>[a[0],a[0]]);
 let K=add(div(I(9,2),sq(h)),[mn(p.map(a=>a[0])),mn(p.map(a=>a[0]))])[0];ck(K>0n,'K');if(minK===null||K<minK)minK=K;
 // p-p²/K in Bernstein degree2: elevate linear p by multiplying constant degree1.
 let m=prod(p,[one,one]).map((v,j)=>sub(v,div(prod(p,p)[j],[K,K]))),L=[one,zero],R=[zero,one],kin=div(I(1,2),h);
 let entry=(u,v,s)=>add(bint(prod(prod(u,v),m),h),sc(kin,s));
 let LL=entry(L,L,1),LR=entry(L,R,-1),RR=entry(R,R,1);
 if(i){diag[i-1]=add(diag[i-1],LL);off.push(LR)}diag[i]=add(diag[i],RR)
 }
 let piv=diag.at(-1),negative=0,minAbs=null;for(let i=6199;i>=0;i--){ck(piv[0]>0n||piv[1]<0n,'LDL zero');if(piv[1]<0n)negative++;let a=piv[1]<0n?-piv[1]:piv[0];if(minAbs===null||a<minAbs)minAbs=a;if(i){let [a,b]=off[i-1],s=[a<=0n&&b>=0n?0n:F(mn([a*a,b*b]),S),C(mx([a*a,b*b]),S)],d=piv[0]>0n?div(s,piv):neg(div(s,neg(piv)));piv=sub(diag[i-1],d)}}
 return {E,l,affine,pivots:6200,negative,minAbs:String(minAbs),minK:String(minK)};
}
let counts=[];for(let e of [-424000,-422000,-320000,-310000,-300000,-299496]){let r=inertia(e,1,true);ck(r.negative===(e<=-422000?0:1),'count');counts.push(r)}
function propose(q,l,shift){let n=6199,D=new Float64Array(n),E=new Float64Array(n-1),M=new Float64Array(n),N=new Float64Array(n-1),mid=x=>Number(x[0]+x[1])/Number(2n*S);
for(let i=0;i<6200;i++){let x=Number(nodes[i])/4000,y=Number(nodes[i+1])/4000,h=y-x,cell=pot[i][l],u=mid([cell.lo[0][0],cell.hi[0][1]])+Math.max(-1/6,1/6-x/36),v=mid([cell.lo[1][0],cell.hi[1][1]])+Math.max(-1/6,1/6-y/36);if(l&&x){u+=(1/(x*x)+1/(y*y)-2*(x-y)/(y*y*y))/2;v+=1/(y*y)}
let ll=1/(2*h)+h*(3*u+v)/12,rr=1/(2*h)+h*(u+3*v)/12,lr=-1/(2*h)+h*(u+v)/12;if(l&&!x)rr+=1/h;
if(i){D[i-1]+=ll;M[i-1]+=h/3}if(i<n){D[i]+=rr;M[i]+=h/3}if(i&&i<n){E[i-1]+=lr;N[i-1]+=h/6}}
for(let i=0;i<n;i++)D[i]-=shift*M[i];for(let i=0;i<n-1;i++)E[i]-=shift*N[i];
let p=D.slice(),L=new Float64Array(n-1);
for(let i=0;i<n;i++){if(i){L[i-1]=E[i-1]/p[i-1];p[i]-=L[i-1]*E[i-1]}ck(p[i]>0,'proposal pivot')}
let v=Float64Array.from(q.slice(1,-1),Number);
for(let k=0;k<8;k++){let rhs=v.map((x,i)=>M[i]*x+(i?N[i-1]*v[i-1]:0)+(i+1<n?N[i]*v[i+1]:0));for(let i=1;i<n;i++)rhs[i]-=L[i-1]*rhs[i-1];for(let i=0;i<n;i++)rhs[i]/=p[i];for(let i=n-2;i>=0;i--)rhs[i]-=L[i]*rhs[i+1];let norm=Math.max(...rhs.map(Math.abs));ck(norm>0&&!rhs.some(x=>x<0),'positive');v=rhs.map(x=>x/norm)}
return {q:[0,...Array.from(v,x=>Math.round(x*1e12)),0],minPivot:Math.min(...p),shift,iterations:8}}
let pr=[propose(s0,0,-.565),propose(p0,1,-.424)],proposals=pr.map((v,i)=>{let reference=i?author.newP.q:author.newS.q,delta=v.q.map((x,j)=>x-reference[j]);return {...v,maxDiff:Math.max(...delta.map(Math.abs)),differences:delta.filter(x=>x).length}});
function aux(s,p,auth){
 let out={};
 for(let [key,input,l]of [['s',s,0],['p',p,1]]){
 let q=input.map(BigInt),N=0n,kin=zero,potential=zero,cent=zero,f=zero;
 ck(q[0]===0n&&q.at(-1)===0n&&q.every(x=>x>=0n),'hats');
 for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),u=[I(q[i],Q),I(q[i+1],Q)],d=prod(u,u);
 N+=2n*h*(q[i]**2n+q[i]*q[i+1]+q[i+1]**2n);kin=add(kin,I((q[i+1]-q[i])**2n*U,2n*h*Q*Q));potential=add(potential,covered(d,pot[i][l],len));f=add(f,bint(prod(d,[reserve(x),reserve(y)]),len));if(l){if(!x)cent=add(cent,I(q[i+1]**2n*U,h*Q*Q));else cent=add(cent,covered(d,rec(x,y,2),len))}
 }
 let norm=I(N,6n*U*Q*Q),H=sum([kin,potential,cent]),k=add(H,f),u=div(k,norm),up=C(u[1]*T,S);
 let a=auth[key],row={N:norm,numerator:N,H,kin,pot:potential,cent,f,k,aux:u,up};ck(String(N)===a.numerator&&String(up)===a.up,'aux old/new');
 for(let z of ['N','H','kin','pot','cent','f','k','aux']){let d=10n**20n;ck(BigInt(a[z][0])*d<=row[z][0]&&row[z][1]<=BigInt(a[z][1])*d,'nested '+key+z);}
 out[key]=row
 }
 return out
}
let oldU=aux(s0,p0,author.oldU),newU=aux(author.newS.q,author.newP.q,author.newU);
function anch(u,ref){let P=10n**30n,a=-564422n,c=-422000n,d=-299496n,base=a+c,rem=mn([a+d,2n*c]),delta=rem-base,epss=C((u.s.up-a*1000000n)*P,(c-a)*1000000n),epsp=C((u.p.up-c*1000000n)*P,(d-c)*1000000n),ell=P-F((P-epss)*(P-epsp),P);ck(String(ell)===ref.ell&&String(epss)===ref.epss&&String(epsp)===ref.epsp,'anchor');return{a,c,d,base,rem,delta,epss,epsp,ell}}
return JSON.parse(JSON.stringify({scale:S,counts,proposals,oldU,newU,oldAnch:anch(oldU,author.oldAnch),newAnch:anch(newU,author.newAnch)},(_,x)=>typeof x==='bigint'?String(x):x))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(prepareAudit(r('donor-s.json'),r('donor-p.json').q,r('prep.json')),null,2))}
