function certificate(groups,prior,ref){
const D=5120000000000000000000000n,G=114891252931n,R=10n**140n,F=10n**40n,T=10n**12n,shift=3147000000000n;
function fl(n,d){if(d<=0n)throw Error("den");return n>=0n?n/d:-((-n+d-1n)/d)}
const ce=(n,d)=>-fl(-n,d),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],scale=(a,c)=>c>=0n?[a[0]*c,a[1]*c]:[a[1]*c,a[0]*c],prod=(a,b)=>{let r=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[r[0],r[3]]},sub=(a,b)=>add(a,scale(b,-1n));
let e=new Map,refexp=new Map(ref.exp.map(([d,l,u])=>[d,[BigInt(l)*F,BigInt(u)*F]]));
function exp(d){if(e.has(d))return e.get(d);let n=G*G*BigInt(d),den=D*128n,lo=R,hi=R,tl=R,tu=R;
for(let j=1n;j<=220n;j++){tl=fl(tl*n,den*j);tu=ce(tu*n,den*j);lo+=tl;hi+=tu}
if(2n*n>=222n*den)throw Error("tail");hi+=ce(2n*tu*n,221n*den);let a=fl(R*R,hi),b=ce(R*R,lo);for(let i=0;i<7;i++){a=fl(a*a,R);b=ce(b*b,R)}let r=refexp.get(d);if(!r||a<r[0]||b>r[1])throw Error("exp nesting");e.set(d,[a,b]);return[a,b]}
const S0=[prior.N0,prior.N1,prior.N2,prior.N3].map(x=>x.map(BigInt)),M=S0.map(x=>scale(x,F));
for(let row of groups){let g=[0n,0n];for(let [d,c]of row.groups)g=add(g,scale(exp(d),BigInt(c)));M.push(g)}
const a=D*BigInt(prior.q[0]),b=BigInt(prior.q[1]),moment=(m,k)=>add(add(scale(m[k],a*a),scale(m[k+1],2n*a*b)),scale(m[k+2],b*b)),oldSame=[moment(S0,0),moment(S0,1)];
for(let [i,v]of [prior.N,prior.J].entries())if(oldSame[i].map(String).join()!==v.join())throw Error("prior start matching");
const m=Array.from({length:4},(_,i)=>moment(M,i)),S=[scale(m[0],D*D),scale(m[1],D),m[2]],J=[scale(m[1],D*D),scale(m[2],D),m[3]];
for(let [key,vals]of Object.entries({M,Mnew:m,S,H:J}))for(let [i,x]of vals.entries()){let r=scale(ref[key][i].map(BigInt),F);if(x[0]<r[0]||x[1]>r[1])throw Error("nested"+key+i)}
function minors(x){let dt=sub(prod(x[0],x[2]),prod(x[1],x[1]));if(x[0][0]<=0n||x[2][0]<=0n||dt[0]<=0n)throw Error("PD");return[x[0][0],x[2][0],dt[0]]}
let gram=minors(S),q=ref.q.map(BigInt),quad=m=>add(add(scale(m[0],q[0]**2n),scale(m[1],2n*q[0]*q[1])),scale(m[2],q[1]**2n)),N=quad(S),H=quad(J);
if(N[0]<=0n||H[1]>=0n)throw Error("ray sign");
let E=[fl(H[0]*T,D*N[0])-shift,ce(H[1]*T,D*N[1])-shift];if(E.map(String).join()!==ref.E.join())throw Error("energy");
let gate=t=>minors(J.map((h,i)=>sub(scale(h,T),scale(S[i],D*(t+shift))))),lower=gate(E[0]),lowerMinus=gate(E[0]-1n);
const oldL=-3151644479075n,oldU=-3151644479074n,ED=-3151794355565601n,deficit=1000n*oldU-ED,newDeficit=1000n*E[1]-ED,gain=oldL-E[1],maxFiniteGain=oldU-E[0],stretchImpossible=4n*1000n*maxFiniteGain<deficit;
if(gain<5000000n||!stretchImpossible)throw Error("gate");
return JSON.parse(JSON.stringify({scale:R,D,a,b,exp:[...e].sort((a,b)=>a[0]-b[0]),M,m,S,J,N,H,gram,q,E,lower,lowerMinus,priorStartMatch:true,gain,deficit,newDeficit,closurePercentFloorTicks:fl(100n*10n**12n*1000n*gain,deficit),closurePercentCeilTicks:ce(100n*10n**12n*1000n*maxFiniteGain,deficit),materialPass:true,stretchImpossible},(_,x)=>typeof x==='bigint'?String(x):x))
}