console.log(JSON.stringify((()=>{const assert=(x,m)=>{if(!x)throw Error(m)};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};function Q(a,b=1n){a=BigInt(a);b=BigInt(b);assert(b!==0n,"den");if(b<0n)[a,b]=[-a,-b];let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=x=>x.reduce(add,Q(0)),mn=x=>x.reduce((a,b)=>cmp(a,b)<=0n?a:b),mx=x=>x.reduce((a,b)=>cmp(a,b)>=0n?a:b),fmt=x=>x.join("/"),P=x=>Q(...String(x).split("/")),eq=(a,b)=>cmp(a,typeof b==="string"?P(b):b)===0n;
function fact(n){assert(n>=0,"factorial");let r=1n;for(let i=2;i<=n;i++)r*=BigInt(i);return r}
const I=(n,z)=>div(Q(fact(n)),pow(z,n+1));
function pmul(a,b){let r=Array.from({length:a.length+b.length-1},()=>Q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=add(r[i+j],mul(a[i],b[j]));return r}
const deriv=(p,a)=>p.map((x,i)=>sub(i+1<p.length?mul(Q(i+1),p[i+1]):Q(0),mul(a,x)));
const obj=(p,z)=>({p,z});
function product(a,b){return obj(pmul(a.p,b.p),add(a.z,b.z))}
function integ(a,n){return sum(a.p.map((x,i)=>x[0]===0n?Q(0):mul(x,I(i+n,a.z))))}
// incomplete gamma primitive inner lower limit 0; subtract upper tail exact polynomial
function tri(A,B,l){let ans=Q(0);for(let i=0;i<A.p.length;i++)for(let j=0;j<B.p.length;j++){if(!A.p[i][0]||!B.p[j][0])continue;
 let n=i+2+l,m=j+1-l;assert(m>=0,"radial allowed power");
 let tail=Q(0);for(let k=0;k<=n;k++)tail=add(tail,mul(div(pow(A.z,k),Q(fact(k))),I(m+k,add(A.z,B.z))));
 let z=mul(I(n,A.z),sub(I(m,B.z),tail));ans=add(ans,mul(mul(A.p[i],B.p[j]),z))
 }return ans}
const radial=(a,b,l)=>add(tri(a,b,l),tri(b,a,l));
function angular(){
 const moment=(a)=>{if(a.some(x=>x%2))return Q(0); // independent sphere via gamma recurrence: E[x^{2a} y^{2b} z^{2c}]
 let s=a.reduce((p,x)=>p+x/2,0),v=Q(1);for(let z of a)for(let j=0;j<z/2;j++)v=mul(v,Q(2*j+1));for(let j=0;j<s;j++)v=div(v,Q(2*j+3));return v};
 const dots=(x,y,d)=>{let s=Q(0);for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++){let k=d-i-j,m=[i,j,k],mult=fact(d)/(fact(i)*fact(j)*fact(k));s=add(s,mul(Q(mult),mul(moment(x.map((a,l)=>a+m[l])),moment(y.map((a,l)=>a+m[l])))))}return s};
 let leg=[[Q(1)],[Q(0),Q(1)],[Q(-1,2),Q(0),Q(3,2)],[Q(0),Q(-3,2),Q(0),Q(5,2)],[Q(3,8),Q(0),Q(-30,8),Q(0),Q(35,8)]];
 function coeff(a,b,c,d,l){let orbit=[-1,0,1],x=[0,0,0],y=[0,0,0],np=0;for(let t of [a,b])if(orbit[t]>=0){x[orbit[t]]++;np++}for(let t of [c,d])if(orbit[t]>=0){y[orbit[t]]++;np++}assert(np%2===0,"scale");return mul(Q(3**(np/2)),sum(leg[l].map((q,k)=>mul(q,dots(x,y,k)))))}
 let rows={};for(let [name,a,b,c,d] of [["ss",0,0,0,0],["spDirect",0,0,1,1],["spExchange",0,1,1,0],["pxpyDirect",1,1,2,2],["pxpyExchange",1,2,2,1],["pxpxDirect",1,1,1,1]])rows[name]=leg.map((_,l)=>fmt(coeff(a,b,c,d,l)));
 assert(rows.spExchange[1]==="1/3"&&rows.pxpyDirect[2]==="-2/25"&&rows.pxpyExchange[2]==="3/25","angular signs");
 for(let r of Object.values(rows))assert(r[3]==="0/1"&&r[4]==="0/1","higher angular zero");
 return rows
}
function trial(a,b,c,N,Zn){
 let R=[obj([Q(1)],a),obj([Q(1),div(add(a,b),Q(-3))],b),obj([Q(0),Q(1)],c)];
 let norm=R.map(x=>integ(product(x,x),2));assert(eq(integ(product(R[0],R[1]),2),Q(0)),"s orthog");
 // independent one-body via Laplacian form (integration by parts)
 let e=R.map((v,i)=>{let d=obj(deriv(v.p,v.z),v.z),dd=obj(deriv(d.p,v.z),v.z),l=i===2?1:0;
 let kin=mul(Q(-1,2),sub(add(integ(product(v,dd),2),mul(Q(2),integ(product(v,d),1))),mul(Q(l*(l+1)),integ(product(v,v),0))));
 return div(sub(kin,mul(Q(Zn),integ(product(v,v),1))),norm[i])});
 let direct=(i,j,l)=>div(radial(product(R[i],R[i]),product(R[j],R[j]),l),mul(norm[i],norm[j]));
 let exch=(i,j,l)=>div(radial(product(R[i],R[j]),product(R[i],R[j]),l),mul(norm[i],norm[j]));
 let J11=direct(0,0,0),J22=direct(1,1,0),J12=direct(0,1,0),J1p=direct(0,2,0),J2p=direct(1,2,0),K12=exch(0,1,0),K1p=mul(Q(1,3),exch(0,2,1)),K2p=mul(Q(1,3),exch(1,2,1)),F0=direct(2,2,0),F2=direct(2,2,2);
 let occ=[[0,0,0],[0,1,0],[1,0,0],[1,1,0],[2,0,1]];if(N>=6)occ.push([2,0,2]);if(N>=7)occ.push([2,0,3]);if(N>=8)occ.push([2,1,1]); // radial index, spin, angular label (0 s,1 px,2 py)
 let pairs=[],energy=sum(occ.map(([i])=>e[i]));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let [p,s,x]=occ[i],[q,t,y]=occ[j],J=p===0?(q===0?J11:q===1?J12:J1p):p===1?(q===1?J22:J2p):(x===y?add(F0,mul(Q(4,25),F2)):sub(F0,mul(Q(2,25),F2)));
 let K=s!==t?Q(0):p===0?(q===1?K12:K1p):p===1?K2p:mul(Q(3,25),F2);
 energy=add(energy,sub(J,K));pairs.push({i,j,J:fmt(J),K:fmt(K)})}
 assert(pairs.length===N*(N-1)/2,"pairs");
 return {a:fmt(a),b:fmt(b),c:fmt(c),nf:fmt(norm[0]),ng:fmt(norm[1]),nh:fmt(norm[2]),e1:fmt(e[0]),e2:fmt(e[1]),ep:fmt(e[2]),J11:fmt(J11),J22:fmt(J22),J12:fmt(J12),K12:fmt(K12),J1p:fmt(J1p),J2p:fmt(J2p),K1p:fmt(K1p),K2p:fmt(K2p),F0:fmt(F0),F2:fmt(F2),E:fmt(energy),pairs}
}
function counts(up,dn,split){
 function masks(n){let out=[];for(let m=0;m<32;m++){let bits=Array.from({length:5},(_,i)=>(m>>i)&1),s=bits.reduce((a,b)=>a+b,0);if(s>n)continue;out.push(split?[bits[0],bits[1],bits[2]+bits[3]+bits[4],n-s]:[bits[0],s-bits[0],n-s])}return out}
 let map=new Map;for(let a of masks(up))for(let b of masks(dn)){let q=a.map((x,i)=>x+b[i]);map.set(q.join(","),q)}return [...map.values()]
}
function reserve(Zn,N,u,d,U,L){
 let trials=[];
 for(let i=1;i<=64;i++)for(let split of [true,false]){
 let t=Q(i,32),r1=add(Q(3,2),t),r2=add(Q(6),div(Q(2048,6561),t)),R=split?[r1,r2,Q(5)]:[r1,r2];
 assert(eq(mul(sub(r1,Q(3,2)),sub(r2,Q(6))),Q(2048,6561)),"PSD determinant exact");
 const w=(a,b)=>div(Q(Zn),add(R[a],R[b]));
 function bare(c){return sum(c.map((n,j)=>mul(Q(n),j===0?Q(-Zn*Zn,2):j===c.length-1?Q(-Zn*Zn,18):Q(-Zn*Zn,8))))}
 // independent literal list of occupied shell labels, unordered pair census
 function energy(c){let list=c.slice(0,-1).flatMap((n,i)=>Array(n).fill(i)),a=bare(c);for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++)a=add(a,w(list[i],list[j]));return a}
 const all=(a,b)=>counts(a,b,split).map(c=>({c,E:energy(c)}));
 let actual=all(u,d),f=[0,1,2].map(k=>mn(actual.filter(x=>x.c[0]===k).map(x=>x.E))),B=f[2],M=mn(f.slice(0,2));assert(cmp(B,M)<0n&&cmp(U,B)>=0n,"core envelope");
 let D=mx([Q(0),div(sub(M,U),sub(M,B))]),C=mx([Q(0),div(sub(f[0],U),mx([sub(f[0],f[1]),div(sub(f[0],B),Q(2))]))]),V=mn([Q(1),div(sub(U,B),sub(f[0],B))]);
 let spin=[];for(let dn=0;dn<=Math.floor(N/2);dn++){let a=all(N-dn,dn),minE=mn(a.map(x=>x.E));spin.push({Nup:N-dn,Ndn:dn,twoS:N-2*dn,E:fmt(minE),bare:fmt(mn(a.map(x=>bare(x.c)))),excluded:cmp(minE,U)>0n})}
 let sat=P(spin[0].E),satGap=sub(sat,U),satWeight=mn([Q(1),div(sub(U,L),sub(sat,L))]),noP=split?mn(actual.filter(x=>x.c[2]===0).map(x=>x.E)):null,noVal=mn(actual.filter(x=>x.c.slice(1,-1).every(y=>!y)).map(x=>x.E));
 trials.push({i,split,r1:fmt(r1),r2:fmt(r2),actual:actual.map(x=>({...x,E:fmt(x.E)})),f:f.map(fmt),B:fmt(B),M:fmt(M),D:fmt(D),C:fmt(C),empty:fmt(V),spin,satGap:fmt(satGap),satWeight:fmt(satWeight),coreSpin2Upper:fmt(mul(Q(3,4),sub(Q(1),D))),noP:noP===null?null:fmt(noP),noVal:fmt(noVal),global:fmt(mn(f)),win:cmp(B,L)>0n})
 }
 let best=split=>trials.filter(x=>x.split===split).reduce((a,b)=>cmp(P(a.D),P(b.D))>=0n?a:b),bareNo=Q(-Zn*Zn*(N+3),8),bareBoth=Q(-Zn*Zn*(N+6),8);
 return {best:best(true),unsplit:best(false),allGlobal:fmt(mx(trials.map(x=>P(x.B)))),energyWins:trials.filter(x=>x.win).length,bare:fmt(mx([Q(0),div(sub(bareNo,U),sub(bareNo,bareBoth))])),priorCore:fmt(mx([Q(0),div(sub(bareNo,U),sub(bareNo,add(bareBoth,Q(16*Zn,35))))])),screens:trials.map(({actual,...x})=>x)}
}
function radius(){
 // Z-scaled hydrogenic radial factors normalization constants tracked as squares.
 let f=obj([Q(1)],Q(1)),g=obj([Q(2),Q(-1)],Q(1,2)),h=obj([Q(0),Q(1)],Q(1,2));
 // R1=2 f, R2s=g/(2sqrt2), R2p=h/(2sqrt6)
 let diag=[mul(Q(4),integ(product(f,f),3)),mul(Q(1,8),integ(product(g,g),3)),mul(Q(1,24),integ(product(h,h),3))];
 let off=integ(product(f,g),3),off2=mul(Q(1,2),mul(off,off));assert(eq(integ(product(f,g),2),Q(0))&&eq(off2,Q(2048,6561)),"radial norm");
 return {diag:diag.map(fmt),offFactor:fmt(off),offSquared:fmt(off2),naiveDiagonalPSD:false}
}

function literal(d,m){
 let E=sum(Array.from({length:81},(_,j)=>Q(BigInt(2*m)**BigInt(j),fact(j))));
 let s=sub(Q(1),div(Q(1+2*m+2*m*m),E)),p=P(d),B=10n**18n;
 // alternate Newton integer sqrt, exact floor of rational times B²
 function sqrt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 function lo(x){assert(x[0]>=0n,"sqrt domain");return Q(sqrt(x[0]*B*B/x[1]),B)}
 let v=mx([Q(0),sub(mul(s,lo(p)),add(lo(mul(sub(Q(1),mul(s,s)),sub(Q(1),p))),Q(1,B)))]),lower=mul(v,v);
 return {Rscaled:m,s:fmt(s),p:d,lower:fmt(lower),decimalDown:(lower[0]*10n**12n/lower[1]).toString()}
}
function spinWedge(N){
 // ten spin orbitals in orbital-major and spin-major order, explicit CAR spin lowering
 const results=[];
 for(let order of [Array.from({length:5},(_,i)=>[2*i,2*i+1]),Array.from({length:5},(_,i)=>[i,5+i])]){
  const pop=x=>x.toString(2).replaceAll("0","").length;
  function op(V,i,j){let out=new Map;for(let [x,a] of V){if(!((x>>j)&1))continue;let p=pop(x&((1<<j)-1)),y=x^(1<<j);if((y>>i)&1)continue;p+=pop(y&((1<<i)-1));y|=1<<i;out.set(y,(out.get(y)||0n)+(p%2?-a:a))}return out}
  function S(V,plus){let out=new Map;for(let [u,d] of order){for(let [x,a] of op(V,plus?u:d,plus?d:u))out.set(x,(out.get(x)||0n)+a)}return new Map([...out].filter(([,v])=>v))}
  let mask=0;for(let i=0;i<5;i++)mask|=1<<order[i][0];for(let i=0;i<(N-5);i++)mask|=1<<order[i][1];
  let hi=new Map([[mask,1n]]),lower=S(hi,false),raise=S(hi,true),back=S(lower,true),s2=N===7?3:2;assert(raise.size===0&&lower.size===s2,"highest weight");let norm=[...lower.values()].reduce((a,b)=>a+b*b,0n);assert(norm===BigInt(s2)&&back.size===1&&back.get(mask)===norm,"lower norm");
  // S_- S_+ on lowered state = 2S times lowered. Verify S² using Mz lowered identity.
  let A=S(S(lower,true),false);assert(A.size===lower.size&&[...lower].every(([k,v])=>A.get(k)===norm*v),"same spin irrep");
  results.push({N,order,highestMask:mask,lower:[...lower].map(([x,a])=>[x,String(a)]),normSquared:String(norm),twoS:s2,twoMzLower:s2-2})
 }
 return results
}

function wedgeAngleControls(){
 const basis=Array.from({length:16},(_,x)=>x),n=16,zm=()=>Array.from({length:n},()=>Array(n).fill(0n)),ma=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),sc=(a,k)=>a.map(r=>r.map(x=>x*k)),mm=(a,b)=>{let c=zm();for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a[i][j])for(let k=0;k<n;k++)c[i][k]+=a[i][j]*b[j][k];return c},adj=a=>a[0].map((_,i)=>a.map(r=>r[i])),meq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])),diag=f=>basis.map((x,i)=>basis.map((_,j)=>i===j?BigInt(f(x)):0n));
 const pop=x=>x.toString(2).replaceAll("0","").length;
 function create(j){let A=zm();for(let x=0;x<n;x++)if(!((x>>j)&1)){let p=pop(x&((1<<j)-1));A[x|(1<<j)][x]=p%2?-1n:1n}return A}
 let c0=create(0),c2=create(2),u5=ma(sc(c0,3n),sc(c2,4n)),Qout=diag(x=>(x&3)===0?1:0),P25=mm(u5,adj(u5));
 assert(meq(mm(Qout,u5),mm(sc(c2,4n),Qout)),"outside projection intertwiner");
 assert(meq(mm(P25,P25),sc(P25,25n)),"occupation projection");
 let diff=ma(sc(P25,16n),sc(mm(mm(P25,Qout),P25),-1n)),checks=[];
 for(let k=0;k<=4;k++){let idx=basis.filter(x=>pop(x)===k),A=idx.map(i=>idx.map(j=>Q(diff[i][j]))),piv=[];
 for(let i=0;i<A.length;i++){let p=A[i][i];assert(cmp(p,Q(0))>=0n,"projected presence PSD");if(!p[0]){for(let j=i+1;j<A.length;j++)assert(!A[i][j][0],"zero pivot column")}else{for(let j=i+1;j<A.length;j++)for(let l=i+1;l<A.length;l++)A[j][l]=sub(A[j][l],div(mul(A[j][i],A[i][l]),p))}
 piv.push(fmt(p))}
 checks.push({rank:k,dimension:idx.length,pivots:piv})}
 const s=Q(3,5),d=Q(12,13),b=Q(5,13),c=Q(4,5),amp=sub(mul(s,d),mul(c,b));assert(eq(amp,Q(16,65)),"angle equality");let q2=mul(amp,amp);
 return {oneSpeciesP25:true,outsideIntertwiner:true,allFixedRankPSD:checks,angleEquality:{s:"3/5",namedProbability:fmt(mul(d,d)),literalProbability:fmt(q2)},independenceCounterexample:{upPresence:"1/2",downPresence:"1/2",joint:"0/1",falseProduct:"1/4"}}
}
return wedgeAngleControls();})()));
