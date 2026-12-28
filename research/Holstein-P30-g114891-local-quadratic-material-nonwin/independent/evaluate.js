function altEval(ords,oldFit,author){
let D=5120000000000000000000000n,G=114891252931n,R=10n**130n,T=10n**12n;
let floor=(n,d)=>{if(d<=0n)throw Error("d");let q=n/d;return n<0n&&n%d?q-1n:q},ceil=(n,d)=>-floor(-n,d),add=(u,v)=>[u[0]+v[0],u[1]+v[1]],sc=(u,x)=>x>=0n?u.map(y=>y*x):[u[1]*x,u[0]*x],mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mul=(u,v)=>{let w=u.flatMap(x=>v.map(y=>x*y));return[mn(w),mx(w)]};
let cache=new Map,AE=new Map(author.exp.map(([d,l,h])=>[d,[BigInt(l)*10n**30n,BigInt(h)*10n**30n]]));
function exp(d){if(cache.has(d))return cache.get(d);let n=G*G*BigInt(d),den=64n*D,lo=R,hi=R,tl=R,th=R;for(let j=1n;j<=180n;j++){tl=floor(tl*n,den*j);th=ceil(th*n,den*j);lo+=tl;hi+=th}if(n*2n>=den*182n)throw Error("tail");hi+=ceil(2n*th*n,181n*den);let e=[floor(R*R,hi),ceil(R*R,lo)];for(let i=0;i<6;i++)e=[floor(e[0]*e[0],R),ceil(e[1]*e[1],R)];let a=AE.get(d);if(e[0]<a[0]||e[1]>a[1])throw Error("exp "+d);cache.set(d,e);return e}
const sum=r=>r.groups.reduce((a,[d,c])=>add(a,sc(exp(d),BigInt(c))),[0n,0n]);
const oldN=oldFit.N.map(x=>BigInt(x)*10n**50n),oldH=oldFit.J.map(x=>BigInt(x)*10n**50n);
let out=[];for(let i=0;i<2;i++){let r=ords[i],a=author.out[i],m=D*(i===1?1000000n:1n),q=a.q.map(BigInt),S=[sc(oldN,m*m),sc(sum(r.s),m),sum(r.ss)],H=[sc(oldH,m*m),sc(sum(r.h),m),sum(r.hh)];
for(let [name,M]of [["S",S],["H",H]])for(let j=0;j<3;j++){let u=a[name][j].map(x=>BigInt(x)*10n**30n);if(M[j][0]<u[0]||M[j][1]>u[1])throw Error(name)}
let ev=M=>add(add(sc(M[0],q[0]**2n),sc(M[1],2n*q[0]*q[1])),sc(M[2],q[1]**2n)),N=ev(S),J=ev(H);if(N[0]<=0n||J[1]>=0n)throw Error("guard");
let E=[floor(J[0]*T,D*N[0])-3147n*T/1000n,ceil(J[1]*T,D*N[1])-3147n*T/1000n];if(E.map(String).join()!=a.E.join())throw Error("E");
function pos(M){let z=add(mul(M[0],M[2]),sc(mul(M[1],M[1]),-1n));if(M[0][0]<=0n||z[0]<=0n)throw Error("PSD");return [M[0][0],z[0]].map(String)}
let gram=pos(S),gates=[];for(let E0 of [-3151581101253n,E[0]]){let P=H.map((h,j)=>add(sc(h,T),sc(S[j],-D*(E0+3147n*T/1000n))));gates.push({E:String(E0),minors:pos(P)})}
out.push({q:a.q,E:E.map(String),gain:String(-3151576101253n-E[1]),gram,gates})}return{out,expCount:cache.size}
}