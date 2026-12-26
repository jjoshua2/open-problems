// Independent exact fractions and separated ordered radial Coulomb integrals.
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];}
const P=s=>q(...String(s).split('/')),A=(a,b)=>q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],f=a=>a.join('/'),sum=a=>a.reduce(A,q(0));
function ck(v,m){if(!v)throw Error(m);}
function I(a,b){return D(q(2),pow(A(a,b),3));}
function h(a,b){let s=A(a,b);return S(M(M(a,b),D(I(a,b),q(2))),D(q(3),pow(s,2)));}
function direct(p,r){let t=A(p,r);return sum([D(q(6),M(pow(t,4),p)),D(q(6),M(pow(t,4),r)),D(q(2),M(pow(t,3),pow(p,2))),D(q(2),M(pow(t,3),pow(r,2)))]);}
function radial(a,b){
 let na=I(a,a),nb=I(b,b),cross=I(a,b),k=D(cross,na),nv=S(nb,M(M(k,k),na));
 ck(eq(S(cross,M(k,na)),q(0))&&cmp(nv,q(0))>0n,'orthogonality');
 let u=[[a,q(1)]],v=[[b,q(1)],[a,N(k)]];
 function e1(x,y){return sum(x.flatMap(([p,c])=>y.map(([r,d])=>M(M(c,d),h(p,r)))));}
 function c4(w,x,y,z){return sum(w.flatMap(([a,c])=>x.flatMap(([b,d])=>y.flatMap(([p,e])=>z.map(([r,g])=>M(M(M(c,d),M(e,g)),direct(A(a,b),A(p,r))))))));}
 let hu=D(e1(u,u),na),hv=D(e1(v,v),nv),Juu=D(c4(u,u,u,u),pow(na,2)),Juv=D(c4(u,u,v,v),M(na,nv)),Kuv=D(c4(u,v,u,v),M(na,nv));
 let trial=sum([M(q(2),hu),hv,Juu,M(q(2),Juv),N(Kuv)]);
 ck(eq(Juu,M(q(5,8),a)),'same-orbital J');
 return {na:f(na),nb:f(nb),k:f(k),nv:f(nv),hu:f(hu),hv:f(hv),Juu:f(Juu),Juv:f(Juv),Kuv:f(Kuv),trial:f(trial)};
}
function verify(inputs,rows){
 let a=q(53,20),b=q(7,20),r=radial(a,b),U=P(r.trial);
 ck(eq(U,P(inputs.trial))&&eq(U,P(rows.U)),'trial mean');
 let lam=M(q(2),a);
 // Independent log bracket with 32 atanh(1/3) terms; lower/upper via first omitted and ratio 1/9.
 let lo=sum(Array.from({length:32},(_,j)=>q(2n,BigInt(2*j+1)*3n**BigInt(2*j+1))));
 let hi=A(lo,q(9n,4n*65n*3n**65n));
 let vL=M(pow(lam,2),S(q(67,24),M(q(4),hi))),vH=M(pow(lam,2),S(q(67,24),M(q(4),lo)));
 // Author direction and exact rational recomputation at 24 terms.
 let alo=sum(Array.from({length:24},(_,j)=>q(2n,BigInt(2*j+1)*3n**BigInt(2*j+1))));
 let ahi=A(alo,q(9n,4n*49n*3n**49n));let av=M(pow(lam,2),S(q(67,24),M(q(4),ahi)));
 ck(eq(ahi,P(rows.ln2Upper))&&eq(av,P(rows.varianceLower))&&cmp(av,vL)<0n&&cmp(vL,vH)<0n&&cmp(vL,q(0))>0n,'log direction');
 let iona=q(43,16),pole=sum([pow(iona,2),M(q(-6),iona),M(q(5,8),iona)]);ck(eq(pole,P(rows.poleHi)),'ion trial');
 let He=P(inputs.lines.find(s=>s.startsWith('Atom/He_q0_s0_none,')).split(',')[2]),essential=A(q(-3),M(q(3,2),He));
 ck(eq(essential,P(rows.essentialLower))&&cmp(U,essential)<0n&&cmp(essential,q(-9,2))<0n,'HVZ');
 let active=P(inputs.lines.find(s=>s.startsWith('Atom/Li_q0_s1_none,')).split(',')[2]);ck(eq(active,P(rows.active)),'active');
 let mt=S(U,D(av,S(pole,U)));ck(eq(mt,P(rows.maxTemple)),'max temple');
 let ts=[active,q(-799,100),q(-1871838856423n,250000000000n),q(-3739045173,500000000)];
 let comparisons=ts.map((t,i)=>{let budget=M(S(pole,U),S(U,t)),required=A(U,D(av,S(U,t)));ck(cmp(pole,U)>0n&&cmp(U,t)>0n&&cmp(av,budget)>0n&&cmp(required,pole)>0n,'Temple nonwin');
 let rr=rows.targets[i];ck(eq(t,P(rr.target))&&eq(budget,P(rr.gapBudget))&&eq(required,P(rr.requiredPole))&&rr.strictNonwin===true,'author target reproduction');
 return {target:f(t),budget:f(budget),requiredPole:f(required),ratio:f(D(av,budget))};});
 // Independent analytic one-or-none core threshold and C=2 bound-state list.
 // For normalized 1s Z=3, lambda=6. Angular mean distance at r<=s is s+r^2/(3s).
 // t=r/s, then z=t/(1+t), gives exact polynomial t integral over z=0..1/2:
 // z^2(1-z)^3+(1/3)z^4(1-z).
 let poly=[[2,q(1)],[3,q(-3)],[4,q(10,3)],[5,q(-4,3)]];
 let iDistance=sum(poly.map(([n,c])=>D(M(c,pow(q(1,2),n+1)),q(n+1))));
 let meanDistance=M(q(60),iDistance);ck(eq(meanDistance,q(35,48)),'rank-one weighted distance');
 let cap=A(q(-9),D(q(1),meanDistance));let rank=Array.from({length:14},(_,i)=>{let m=i+3,cut=S(cap,q(9,2*m*m));ck(cmp(cut,q(-27,4))<0n,'min branch');
 let rr=rows.rank[i];ck(eq(cut,P(rr.threshold))&&rr.m===m&&rr.rankBelowAtMost===m-2&&rr.lambdaIndex===m-1&&(cmp(cut,active)>0n)===rr.strictAboveActive&&(cmp(cut,U)>0n)===rr.validPoleAboveTrial,'rank');
 return {m,cut:f(cut),index:m-1};});
 ck(eq(cap,P(rows.rankSaturation))&&cmp(cap,U)<0n,'rank saturation');
 // Independently undo identical up-particle antisym core marginal: 2 * half mixture * down-u.
 // Angular integral E(cos^2)=1/3; radial t transform gives J=3 lambda^2 * integral.
 // Integral t^4/(1+t)^4: rational antiderivative contributions 1+3-3/2+7/24.
 let rationalPart=sum([q(1),q(3),q(-3,2),q(7,24)]);ck(eq(rationalPart,q(67,24)),'integral rational part');
 return {radial:r,meanDistance:f(meanDistance),ion:f(pole),essential:f(essential),independentVariance:{lower:f(vL),upper:f(vH)},authorVariance:f(av),maxTemple:f(mt),comparisons,rank,saturation:f(cap)};
}
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(process.argv[2]||'inputs.json')),JSON.parse(fs.readFileSync(process.argv[3]||'rows.json'))),null,2));}
