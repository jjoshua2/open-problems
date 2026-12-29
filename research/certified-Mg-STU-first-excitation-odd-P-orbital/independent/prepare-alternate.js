function audit(q0,q2,author){
const S=10n**50n,U=4000n,Q=10n**12n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(mn(t),S),C(mx(t),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[F(x*S,y),C(x*S,y)]));return[mn(t.map(x=>x[0])),mx(t.map(x=>x[1]))]},sc=(a,n,d=1n)=>mul(a,I(n,d)),zero=I(0),one=I(1),ck=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce(add,zero),sq=a=>mul(a,a),cube=a=>mul(a,sq(a));
function exp(x){if(x[0]>=130n*S){ck(5n**130n>2n**130n*S,'tail');return [0n,1n]}let k=0;while(x[1]>S/8n){x=sc(x,1,2);k++}let t=one,s=one;for(let j=1;j<=48;j++){t=sc(mul(t,x),1,j);s=add(s,t)}let tail=div(sc(mul(t,x),1,49),sub(one,sc(x,1,50))),v=div(one,[s[0],s[1]+tail[1]]);while(k--)v=mul(v,v);return v}
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}ck(nodes.length===6201&&nodes.at(-1)===160000n&&nodes.includes(56000n),'grid');
const exponents=[I(1732,1000),I(1115,1000),I(1203,1000)],coeff=[I(14676,1000),I(51757,10000),I(-1816,1000)];
let ev=nodes.map(i=>exponents.map(a=>exp(mul(a,I(i*i,U*U)))));
let pot=nodes.slice(0,-1).map((x,i)=>{let y=nodes[i+1],h=I(y-x,U);return exponents.map((a,l)=>{let c=coeff[l],ab=c[0]<0n?neg(c):c,err=sc(mul(mul(ab,mul(add(sc(mul(sq(a),I(y*y,U*U)),4),sc(a,2)),ev[i][l])),sq(h)),1,8)[1],u=mul(c,ev[i][l]),v=mul(c,ev[i+1][l]),lo=[[u[0]-err,u[0]-err],[v[0]-err,v[0]-err]],hi=[[u[1]+err,u[1]+err],[v[1]+err,v[1]+err]];if(x){for(let j=0;j<2;j++){let r=j?y:x;lo[j]=add(lo[j],I(-2n*U,r));hi[j]=add(hi[j],I(8n*r*U-8n*U*(x+y),(x+y)**2n))}}return {lo,hi}})});
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a},prod=(a,b)=>{let m=a.length-1,n=b.length-1,r=Array.from({length:m+n+1},()=>zero);for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)r[i+j]=add(r[i+j],sc(mul(a[i],b[j]),choose(m,i)*choose(n,j),choose(m+n,i+j)));return r},integ=a=>sc(sum(a),1,a.length),bint=(a,h)=>mul(integ(a),h),primitive=(a,h,c)=>{let r=[c];for(let i=0;i<a.length;i++)r.push(add(r[i],sc(mul(a[i],h),1,a.length)));return r};
function rec(x,y,k){let L=I(U**BigInt(k),x**BigInt(k)),R=I(U**BigInt(k),y**BigInt(k)),m=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(m,BigInt(k)*(y-x),x+y);return {lo:[add(m,d),sub(m,d)],hi:[L,R]}}
function covered(d,r,h){return [bint(prod(d,r.lo),h)[0],bint(prod(d,r.hi),h)[1]]}
let reserve=i=>i>=56000n?I(-1,7):sub(I(1,7),I(i,49n*U));
function inertia(E,l,affine){
 let lambda=I(E,1000000),diag=Array.from({length:6200},()=>zero),off=[],minK=null;
 for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=I(y-x,U),p=pot[i][l?1:0].lo.map((v,j)=>add(sub(v,lambda),reserve(j?y:x)));
 if(l){let r=I(BigInt(l*(l+1))*U*U,2n*y*y),t=affine?I(BigInt(l*(l+1))*U*U*(3n*y-2n*x),2n*y**3n):r;p=[add(p[0],t),add(p[1],r)]}
 p=p.map(a=>[a[0],a[0]]);
 let alpha=i===0?sub(I(1,2),sc(h,2)):I(1,2),K=add(div(sc(alpha,9),sq(h)),[mn(p.map(a=>a[0])),mn(p.map(a=>a[0]))])[0];ck(K>0n,'K');if(minK===null||K<minK)minK=K;
 // p-p²/K in Bernstein degree2: elevate linear p by multiplying constant degree1.
 let m=prod(p,[one,one]).map((v,j)=>sub(v,div(prod(p,p)[j],[K,K]))),L=[one,zero],R=[zero,one],kin=div(alpha,h);
 let entry=(u,v,s)=>add(bint(prod(prod(u,v),m),h),sc(kin,s));
 let LL=entry(L,L,1),LR=entry(L,R,-1),RR=entry(R,R,1);
 if(i){diag[i-1]=add(diag[i-1],LL);off.push(LR)}diag[i]=add(diag[i],RR)
 }
 let piv=diag.at(-1),negative=0,minAbs=null;for(let i=6199;i>=0;i--){ck(piv[0]>0n||piv[1]<0n,'LDL zero');if(piv[1]<0n)negative++;let a=piv[1]<0n?-piv[1]:piv[0];if(minAbs===null||a<minAbs)minAbs=a;if(i){let [a,b]=off[i-1],s=[a<=0n&&b>=0n?0n:F(mn([a*a,b*b]),S),C(mx([a*a,b*b]),S)],d=piv[0]>0n?div(s,piv):neg(div(s,neg(piv)));piv=sub(diag[i-1],d)}}
 return {E,l,affine,pivots:6200,negative,minAbs:String(minAbs),minK:String(minK)};
}
let counts=[];for(let e of [-250000,-245000,-240000,-235000]){let r=inertia(e,0,false);ck(r.negative===2,'s3 count');counts.push(r)}
function proposal(seed,ref=null){
 let n=6199,D=new Float64Array(n),E=new Float64Array(n-1),M=new Float64Array(n),N=new Float64Array(n-1),mid=x=>Number(x[0]+x[1])/Number(2n*S),shift=ref?-.257978:-.460,steps=ref?40:8;
 for(let i=0;i<6200;i++){let h=Number(nodes[i+1]-nodes[i])/4000,cell=pot[i][0],u=mid([cell.lo[0][0]+reserve(nodes[i])[0],cell.hi[0][1]+reserve(nodes[i])[1]]),v=mid([cell.lo[1][0]+reserve(nodes[i+1])[0],cell.hi[1][1]+reserve(nodes[i+1])[1]]),ll=1/(2*h)+h*(u/4+v/12),rr=1/(2*h)+h*(u/12+v/4),lr=-1/(2*h)+h*(u+v)/12;if(!i)rr-=1;if(i){D[i-1]+=ll;M[i-1]+=h/3}if(i<n){D[i]+=rr;M[i]+=h/3}if(i&&i<n){E[i-1]+=lr;N[i-1]+=h/6}}
 const mass=v=>v.map((x,i)=>M[i]*x+(i?N[i-1]*v[i-1]:0)+(i<n-1?N[i]*v[i+1]:0)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),Mr=ref?mass(ref.slice(1,-1).map(x=>x/1e12)):null,nref=ref?dot(ref.slice(1,-1).map(x=>x/1e12),Mr):null,orth=v=>{if(!ref)return v;let t=dot(v,Mr)/nref;return v.map((x,i)=>x-t*ref[i+1]/1e12)};
 for(let i=0;i<n;i++)D[i]-=shift*M[i];for(let i=0;i<n-1;i++)E[i]-=shift*N[i];let p=D.slice(),L=new Float64Array(n-1);
 for(let i=0;i<n;i++){if(i){L[i-1]=E[i-1]/p[i-1];p[i]-=L[i-1]*E[i-1]}ck(Number.isFinite(p[i])&&p[i]!==0&&(ref||p[i]>0),'proposal pivot')}
 let v=ref?orth(nodes.slice(1,-1).map(x=>(Number(x)/4000)**2*(Number(x)/4000-5)*Math.exp(-Number(x)/10000))):seed.slice(1,-1).map(x=>x/1e12);
 for(let k=0;k<steps;k++){let rhs=mass(v);for(let i=1;i<n;i++)rhs[i]-=L[i-1]*rhs[i-1];for(let i=0;i<n;i++)rhs[i]/=p[i];for(let i=n-2;i>=0;i--)rhs[i]-=L[i]*rhs[i+1];rhs=orth(rhs);let norm=Math.max(...rhs.map(Math.abs));ck(norm>0&& (ref||!rhs.some(x=>x<0)),'proposal');v=rhs.map(x=>x/norm)}
 let q=[0,...v.map(x=>Math.round(x*1e12)),0];if(ref&&q[1000]<0)q=q.map(x=>-x);return{q,shift,steps,minAbsPivot:Math.min(...p.map(Math.abs)),negativePivots:p.filter(x=>x<0).length}
}
let new0=proposal(q0),new2=proposal(new0.q,new0.q),props=[new0,new2].map((x,i)=>{let r=i?author.newS2:author.newS0,delta=x.q.map((q,j)=>q-r.q[j]);return {...x,maxDiff:Math.max(...delta.map(Math.abs)),differences:delta.filter(x=>x).length}});
function trial(q,r){q=q.map(BigInt);r=r.map(BigInt);let N=0n,mix=0n,kin=zero,potential=zero,ff=zero;
for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),a=q[i],b=q[i+1],d=prod([I(a,Q),I(b,Q)],[I(a,Q),I(b,Q)]);N+=h*(a*a+a*b+b*b);mix+=h*(2n*a*r[i]+a*r[i+1]+b*r[i]+2n*b*r[i+1]);kin=add(kin,I((b-a)**2n*U,2n*h*Q*Q));potential=add(potential,covered(d,pot[i][0],len));ff=add(ff,bint(prod(d,[reserve(x),reserve(y)]),len));if(!x)potential=add(potential,I(-(b*b),Q*Q))}
let norm=I(N,3n*U*Q*Q),H=sum([kin,potential,ff]),E=div(H,norm);return {N,mix,kin,potential,f:ff,norm,H,E,u:C(E[1]*T,S),l:F(E[0]*T,S)}}
function pair(q,r,a){let p1=trial(q,r),p2=trial(r,q);for(let [v,z]of [[p1,a.p1],[p2,a.p2]]){ck(String(v.N)===z.N&&String(v.u)===z.u&&String(v.l)===z.l,'exact N/ray');ck(v.H[0]*10000n>=BigInt(z.H[0])&&v.H[1]*10000n<=BigInt(z.H[1]),'H nested')}ck(String(p1.mix)===a.mix2&&p1.mix===p2.mix,'signed overlap');return{p1,p2,mix2:p1.mix}}
let literal=pair(q0,q2,author.literal),adapted=pair(author.newS0.q,author.newS2.q,author.adapted);
function root(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function fidelity(q,r){let P=10n**30n,a=-458969000000n,b=-257978000000n,c=-235000000000n,up=x=>root(x)+1n,over=C(q.mix2*q.mix2*P,4n*q.p1.N*q.p2.N),e1=C((q.p1.u-a)*P,b-a),e0=C((up(e1*P)+up(over*P))**2n,P),existence=(c-q.p2.u)*P-(c-a)*e0,eh=C((q.p2.u-b)*P+(b-a)*e0,c-b),e2=e0+eh,ov=root((P-e1)*(P-e2))-up(e1*e0),F0=F(ov*ov,P+over),o={e1,over,e0,eh,e2,F:F0,ell:P-F0,existenceMarginTicks:existence/P,existence:existence>0n};ck(existence>0n&&ov>0n&&e2<P,'existence');for(let k in o)ck(String(o[k])===String(r[k]),'fidelity '+k);return o}
let oldF=fidelity(literal,author.oldF),newF=fidelity(adapted,author.newF);
return JSON.parse(JSON.stringify({scale:S,counts,props,literal,adapted,oldF,newF},(_,v)=>typeof v==='bigint'?String(v):v))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('literal-donor.json').s.q,r('literal-s2.json'),r('prep.json')),null,2))}
