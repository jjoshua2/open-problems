// Exact continuum exchange class and finite literal reciprocal-shell controls; no numerical optimization.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero denominator');if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return[a/d,b/d];}
const P=s=>Q(...String(s).split('/')),A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),val=a=>Number(a[0])/Number(a[1]),min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,Q(0));
function ck(c,m){if(!c)throw Error(m);}
function atanBounds(m,n){let t=sum(Array.from({length:n},(_,j)=>Q(j%2?-1:1,BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1))));let s=A(t,Q(n%2?-1:1,BigInt(2*n+1)*BigInt(m)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
let a=atanBounds(5,24),b=atanBounds(239,10),piRaw=[S(M(Q(16),a[0]),M(Q(4),b[1])),S(M(Q(16),a[1]),M(Q(4),b[0]))];
const pi=[Q(3141592653589793n,10n**15n),Q(3141592653589794n,10n**15n)];ck(cmp(pi[0],piRaw[0])<0n&&cmp(piRaw[1],pi[1])<0n,'pi guard');
function cube(q){ck(cmp(q,Q(0))>0n,'cube positive');let scale=10n**12n,lo=0n,hi=scale;
 while(hi**3n*q[1]<=q[0]*scale**3n)hi*=2n;
 while(hi-lo>1n){let mid=(lo+hi)/2n;if(mid**3n*q[1]<=q[0]*scale**3n)lo=mid;else hi=mid;}
 return [Q(lo,scale),Q(hi,scale)];
}
const C=Q(898334428208n,10n**12n);
// BCC primitive direct doubled columns and reciprocal even-sum columns: B^T R=2 I.
const B=[[-1,1,1],[1,-1,1],[1,1,-1]],R=[[0,1,1],[1,0,1],[1,1,0]];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)ck(B[i].reduce((s,x,k)=>s+x*R[j][k],0)===(i===j?2:0),'BCC reciprocal');
const det=M=>M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
ck(Math.abs(det(B))===4&&Math.abs(det(R))===2&&R.every(x=>x.reduce((a,b)=>a+b,0)%2===0),'BCC exact coset index');
// r^-2 ball overlap self average: integrand overlap polynomial (4/3 - q + q^3/12)π at radius1,
// integral q over [0,2] is π; times 4π divided by (4π/3)^2 = 9/4.
let overlapI=sum([Q(8,3),Q(-2),Q(1,3)]);ck(cmp(overlapI,Q(1))===0n&&cmp(D(Q(4),pow(Q(4,3),2)),Q(9,4))===0n,'ball self integral');

function shells(lattice,N){
 const B=12,arr=[];for(let x=-B;x<=B;x++)for(let y=-B;y<=B;y++)for(let z=-B;z<=B;z++){
 if(lattice==='bcc'&&(x+y+z)%2!==0)continue;arr.push({x,y,z,r:x*x+y*y+z*z});}
 arr.sort((a,b)=>a.r-b.r||a.x-b.x||a.y-b.y||a.z-b.z);
 ck(arr[0].r===0&&arr[N].r<(B+1)**2,'complete shell radius');
 return arr;
}
function kineticSum(arr,n){return arr.slice(0,n).reduce((s,x)=>s+x.r,0);}
function nearestSum(arr,n){return sum(arr.slice(1,1+n).map(x=>Q(1,x.r)));}
function diagExchangeSum(arr,n){
 let O=arr.slice(0,n),s=Q(0);for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 let a=O[i],b=O[j],r=(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;s=A(s,Q(2,r));}
 return s;
}
function shapeData(s){
 let N0=s.n,U=s.params.N_up,D0=s.params.N_dn;ck(Number.isInteger(N0)&&U+D0===N0&&s.params.twist==='Gamma'&&s.boundary==='P'&&['bcc','sc'].includes(s.lattice),'shape');
 const g=s.lattice==='bcc'?2:1;
 const L=[cube(M(Q(4*g*N0,3),pi[0]))[0],cube(M(Q(4*g*N0,3),pi[1]))[1]];
 const self=D(C,cube(Q(N0))[0]),arr=shells(s.lattice,Math.max(U,D0));
 const Ksum=kineticSum(arr,U)+kineticSum(arr,D0),K=D(M(Q(2*Ksum,N0),pow(pi[0],2)),pow(L[1],2));
 const EdiagRaw=sum([U,D0].map(n=>M(Q(n),nearestSum(arr,Math.max(0,n-1))))),
 EwickRaw=sum([U,D0].map(n=>M(Q(n),nearestSum(arr,n))));
 const coeff=D(Q(g,2*N0),M(pi[0],L[0]));
 const ballFactor=Q(9,g); // reciprocal shortest squared is g; b^2=g/4
 const BallDiag=sum([U,D0].map(n=>n?M(ballFactor,S(M(Q(n),cube(Q(n))[1]),Q(n))):Q(0)));
 const BallWick0=sum([U,D0].map(n=>n?M(ballFactor,M(Q(n),cube(Q(n))[1])):Q(0)));
 const diagTight=min(EdiagRaw,BallDiag),CD=A(self,M(coeff,diagTight)),CW=A(self,M(coeff,EwickRaw));
 const fill=sum([diagExchangeSum(arr,U),diagExchangeSum(arr,D0)]);
 ck(cmp(fill,EdiagRaw)<=0n&&cmp(fill,BallDiag)<=0n&&cmp(CD,CW)<=0n,'ordered exchange control');
 return {N:N0,U,D:D0,L:L.map(str),self:str(self),Ksum,K,CD,CW,diagFill:str(fill),EdiagRaw:str(EdiagRaw),EwickRaw:str(EwickRaw),lastNorm:arr[Math.max(U,D0)].r,ballFactor, BallDiag, BallWick0, coeff, shellCounts:Array.from({length:145},(_,m)=>arr.filter(x=>x.r<=m).length),g};
}
function rows(I){
 let source=Object.fromEntries(I.source.map(s=>[s.id,s])),Lrows=Object.fromEntries(I.lower.lines.map(l=>[l.split(',')[0],P(l.split(',')[1])])),cache={};
 let finite=I.finite.map(r=>{let s=source[r.id],key=s.lattice+s.n+':'+s.params.N_up;
 let d=cache[key]||(cache[key]=shapeData(s)),rs=Q(s.params.rs),U0=min(P(r.U),P(r.prior_U)),U=M(rs,U0),use="localized/previous";
 // Same exact sector rs1 (SC54) or rs10 (polarized BCC27), linear dilation with Pauli lower.
 if(s.lattice==='sc'){
 let transfer=S(P(I.sc54_rs1_U),M(S(Q(1),D(Q(1),rs)),d.K));if(cmp(transfer,U)<0n){U=transfer;use="SC54 rs1 transfer";}
 }else if(s.n===27&&d.U===27){
 let transfer=S(M(Q(10),P(I.bcc27_rs10_U)),M(S(Q(1,10),D(Q(1),rs)),d.K));if(cmp(transfer,U)<0n){U=transfer;use="BCC27 rs10 transfer";}
 }
 // K upper via global pointwise potential lower, same E<=U.
 let KL=M(rs,A(U,C)),sumKhi=D(M(M(KL,pow(P(d.L[1]),2)),Q(d.N)),M(Q(2),pow(pi[0],2)));
 let bound=Q(0),which=0,sp=[d.U,d.D].filter(n=>n);
 for(let m=1;m<145;m++){let count=d.shellCounts[m-1],pen=D(sumKhi,Q(m));
   let joint=D(pow(max(Q(0),S(Q(d.N),pen)),2),Q(sp.length*count));
   let single=sum(sp.map(n=>D(pow(max(Q(0),S(Q(n),pen)),2),Q(count))));
   let candidate=max(joint,single);
   if(cmp(candidate,bound)>0n){bound=candidate;which=m;}
 }
 ck(cmp(bound,Q(d.N))<=0n,'occupation self lower');
 let CW=min(d.CW,A(P(d.self),M(d.coeff,S(d.BallWick0,M(d.ballFactor,bound)))));
 ck(cmp(CW,Q(0))>0n,'positive Wick envelope');
 let LK=S(D(d.K,rs),d.CD),Lg=max(M(rs,Lrows[r.id]),S(D(d.K,rs),C));
 ck(cmp(U,Lg)>=0n,'global upper/lower contradiction');
 let dc=S(D(d.K,rs),U),c=max(P(r.c),dc),cs="prior or direct";
 for(let y of I.finite){let a=source[y.id],t=Q(a.params.rs);if(a.lattice!==s.lattice||a.n!==s.n||a.params.N_up!==s.params.N_up||a.params.N_dn!==s.params.N_dn||cmp(t,rs)>=0n)continue;
 let cc=D(S(M(pow(t,2),Lrows[y.id]),M(rs,U)),S(rs,t));if(cmp(cc,c)>0n){c=cc;cs=y.id;}}
 ck(cmp(c,C)<=0n,'potential budget');
 let delta=S(c,d.CD),wdelta=S(c,CW),gap=S(LK,U);
 let mixture=cmp(gap,Q(0))>0n&&cmp(LK,Lg)>0n?min(Q(1),D(S(U,Lg),S(LK,Lg))):Q(1),mixtureV=cmp(delta,Q(0))>0n?min(Q(1),D(S(C,c),S(C,d.CD))):Q(1);
 return {id:r.id,rs:str(rs),shape:s.lattice,source:s.sha,kineticScaled:str(d.K),CD:str(d.CD),CW:str(CW),rowCW:str(d.CW),selfOccLower:str(bound),selfOccCut:which,ballDiagUsed:cmp(d.BallDiag,P(d.EdiagRaw))<0n,U_scaled:str(U),upperSource:use,
 classFloor_scaled:str(LK),globalFloor_scaled:str(Lg),energyGap_scaled:str(gap),dephasedCost_scaled:str(delta),wickDeficit_scaled:str(wdelta),groundPotential_c:str(c),cSource:cs,classEnergyStrict:cmp(gap,Q(0))>0n,dephaseStrict:cmp(delta,Q(0))>0n,wickStrict:cmp(wdelta,Q(0))>0n,mixtureMax:str(mixture),groundPotentialMixtureMax:str(mixtureV)};
 });
 let tdl=[];
 for(let pol of [false,true]){
 let factor=pol?Q(9,2):Q(9,4),kf=[cube(M(factor,pi[0]))[0],cube(M(factor,pi[1]))[1]],K=M(Q(3,10),pow(kf[0],2)),X=D(M(Q(3,4),kf[1]),pi[0]),Xlo=D(M(Q(3,4),kf[0]),pi[1]);
 for(let row of I.tdl){let rs=Q(row.rs),U=min(P(row.U_scaled),P(row.prior_U_scaled)),use="localized cluster";
 if(!pol){let tr=S(P(I.tdl_rs1_U),M(S(Q(1),D(Q(1),rs)),K));if(cmp(tr,U)<0n){U=tr;use="balanced rs1 transfer";}}
 // Exact filled-Fermi sphere TDL comparator, with K_hi and X_lo; optionally tighter upper.
 let HF=S(D(M(Q(3,10),pow(kf[1],2)),rs),Xlo);
 if(cmp(HF,U)<0n){U=HF;use="filled sphere";}
 let lk=S(D(K,rs),X),lg=S(D(K,rs),C),dc=S(D(K,rs),U),c=pol?dc:max(P(row.c),dc);
 let gap=S(lk,U),delta=S(c,X);ck(cmp(U,lg)>=0n&&cmp(c,C)<=0n,'TDL bracket');
 let mixture=cmp(gap,Q(0))>0n?min(Q(1),D(S(U,lg),S(lk,lg))):Q(1),mixtureV=cmp(delta,Q(0))>0n?min(Q(1),D(S(C,c),S(C,X))):Q(1);
 tdl.push({rs:str(rs),polarized:pol,kf:kf.map(str),Kmin:str(K),Xmax:str(X),U_scaled:str(U),upperSource:use,classFloor_scaled:str(lk),globalFloor_scaled:str(lg),energyGap_scaled:str(gap),dephasedCost_scaled:str(delta),wickDeficit_scaled:str(delta),groundPotential_c:str(c),classEnergyStrict:cmp(gap,Q(0))>0n,dephaseStrict:cmp(delta,Q(0))>0n,wickStrict:cmp(delta,Q(0))>0n,mixtureMax:str(mixture),groundPotentialMixtureMax:str(mixtureV)});
 }
 }
 // Negative control: for N_sigma=1, pure determinant exchange sum zero, yet fractional two half occupations have ordered product sum 1/2.
 ck(cmp(M(Q(2),pow(Q(1,2),2)),Q(0))>0n&&nearestSum(shells('sc',1),0)[0]===0n,'fractional row negative control');
 const dilute=[false,true].map(pol=>{let k=cube(M(pol?Q(9,2):Q(9,4),pi[1]))[1],X=D(M(Q(3,4),k),pi[0]),bcc=Q(895929255149n,10n**12n);ck(cmp(bcc,X)>0n&&cmp(C,bcc)>0n,'dilute');return {polarized:pol,Xmax:str(X),costLower:str(S(bcc,X)),mixtureMax:str(D(S(C,bcc),S(C,X)))};});
 return {pi:pi.map(str),classicalC:str(C),finite,tdl,dilute,shapeControls:Object.fromEntries(Object.entries(cache).map(([key,d])=>[key,{...d,K:str(d.K),CD:str(d.CD),CW:str(d.CW),ballFactor:str(d.ballFactor),BallDiag:str(d.BallDiag),BallWick0:str(d.BallWick0),coeff:str(d.coeff)}]))};
}
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs'),out=rows(JSON.parse(fs.readFileSync(process.argv[2]||'inputs.json')));if(process.argv[3])ck(JSON.stringify(out)===JSON.stringify(JSON.parse(fs.readFileSync(process.argv[3]))),'exact row mismatch');console.log(JSON.stringify(out,null,2));}
