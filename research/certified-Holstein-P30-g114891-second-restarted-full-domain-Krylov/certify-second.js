function certifySecond(rows,prior){
const R=10n**100n,G=114891252931n,K=16n*10n**11n,D=2n*K*K,T=10n**12n,shift=3147n*T/1000n;
const fd=(a,b)=>{if(b<=0n)throw Error("bad denom");return a/b-(a<0n&&a%b?1n:0n)},cd=(a,b)=>-fd(-a,b),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],scale=(a,c)=>c>=0n?[a[0]*c,a[1]*c]:[a[1]*c,a[0]*c],maxAbs=a=>a.reduce((s,x)=>{x=x<0n?-x:x;return x>s?x:s},0n),ex=new Map;
function exp(d){if(ex.has(d))return ex.get(d);let n=G*G*BigInt(d),a=R,b=R,p=1n,q=1n;for(let k=1;k<=200;k++){p*=n;q*=D*BigInt(k);a+=fd(R*p,q);b+=cd(R*p,q)}if(2n*n>=202n*D)throw Error("tail");b+=cd(2n*R*p*n,q*D*201n);let e=[fd(R*R,b),cd(R*R,a)];ex.set(d,e);return e}
let sum=g=>g.reduce((s,[d,c])=>add(s,scale(exp(d),BigInt(c))),[0n,0n]);
let M=[prior.N0,prior.N1,prior.N2,prior.N3].map(x=>x.map(BigInt));M.push(sum(rows[0].groups),sum(rows[1].groups));
let a0=D*BigInt(prior.q[0]),b0=BigInt(prior.q[1]);
let Mnew=Array.from({length:4},(_,k)=>add(add(scale(M[k],a0*a0),scale(M[k+1],2n*a0*b0)),scale(M[k+2],b0*b0)));
let [N0,N1,N2,N3]=Mnew;
if(!N0.every((v,i)=>v===BigInt(prior.N[i]))||!N1.every((v,i)=>v===BigInt(prior.J[i])))throw Error("prior ray moments mismatch");
let S=[scale(N0,D*D),scale(N1,D),N2],H=[scale(N1,D*D),scale(N2,D),N3];
let det=M=>M[0][0]*M[2][0]-maxAbs(M[1])**2n,PD=M=>M[0][0]>0n&&M[2][0]>0n&&det(M)>0n;
if(!PD(S))throw Error("Gram");
let mid=(x,Y=1n)=>Number((x[0]+x[1])*10n**30n/Y)/2e30,den=S[0][0],a=mid(S[0],den),b=mid(S[1],den),c=mid(S[2],den),h=mid(H[0],den*D),j=mid(H[1],den*D),k=mid(H[2],den*D),v=c-b*b/a;
if(!(v>0))throw Error("gram numerical");
let e=h/a,f=(j-b*h/a)/Math.sqrt(a*v),g=(k-2*b*j/a+b*b*h/(a*a))/v,l=(e+g)/2-Math.hypot((e-g)/2,f),y=-f/(g-l),qf=[1/Math.sqrt(a)-y*b/a/Math.sqrt(v),y/Math.sqrt(v)],mx=Math.max(...qf.map(Math.abs)),q=qf.map(x=>BigInt(Math.round(x/mx*1e12))),ev=M=>add(add(scale(M[0],q[0]**2n),scale(M[1],2n*q[0]*q[1])),scale(M[2],q[1]**2n)),N=ev(S),J=ev(H);
if(N[0]<=0n||J[1]>=0n)throw Error("bad ray");let E=[fd(J[0]*T,D*N[0])-shift,cd(J[1]*T,D*N[1])-shift];
function gate(t){let M=H.map((h,i)=>add(scale(h,T),scale(S[i],-D*(t+shift))));return {tick:t,positive:PD(M),diag:[M[0][0],M[2][0]],det:det(M)}}
return {D,q,S,H,N0,N1,N2,N3,N,J,E,M,Mnew,a0,b0,priorReuseMatch:true,stretchPass:4n*(-3151644479074n-E[1])*1000n>=149876491601n,gramPD:PD(S),gramDet:det(S),proposal:l-3.147,crossEnergy:f,orthogonalNorm:v,gainMicro:Number(-3151644479075n-E[1])/1e6,remainingMicro:Number(E[1])/1e6+3151794.355565601,gate5:gate(-3151649479075n),finiteLower:gate(E[0]),finiteLowerMinus1:gate(E[0]-1n),exp:[...ex].map(([d,e])=>[d,...e])}
}