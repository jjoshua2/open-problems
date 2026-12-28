function panel(){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,root=(n,d)=>{let l=0n,h=S+1n;while(h-l>1n){let m=(l+h)/2n;if(m**3n*d<=n)l=m;else h=m}return l},dec=s=>{let neg=s[0]=='-';if(neg)s=s.slice(1);let[u,v=""]=s.split(".");return (neg?-1n:1n)*BigInt(u+v)*10n**BigInt(24-v.length)};
let out=[];
for(let [N,F,K0,r2,U,L1,L2] of [[38,2,60,1,"122.348651205874","17.279892","-2.710958"],[54,3,108,1,"174.855666764754","24.806628","-3.779244"],[38,2,60,2,"20.501338150486","17.279892","-2.710958"],[54,3,108,2,"29.628122410674","24.806628","-3.779244"]]){
let n=BigInt(N),d=BigInt(r2),f=BigInt(F),K=BigInt(K0),u=dec(U),ratio=root(14n**2n*S**3n,n*n),k=fl(326932919761n*T*16n*ratio,S*d*d);
let data=[["LW",k,fl(-2n*n*898334805074170n*10n**9n,d)],["R2",fl(k*(4n-d),4n),fl(4n*dec(L2),d)]];
if(d===1n)data.push(["R1",fl(k,2n),2n*dec(L1)]);
let rows=data.map(([label,a,b])=>{let D=max(0n,ce((u-b)*S,a)-K*S),h=min(14n*S,ce(D,f)),m=fl(h,S),frac=h-m*S;
let choose=(v)=>v*(v-1n)/2n,allPair=max(0n,fl((choose(14n-m)*(S-frac)+(m<14n?choose(13n-m)*frac:0n)),91n));
return {label,a,b,D,h,coreMeanLower:14n*S-h,sameKPairLower:max(0n,S-ce(h,7n)),allPairLower:allPair,NoutUpper:min(n*S,D),high9Upper:min(n*S,ce(D,9n-f)),high16Upper:min(n*S,ce(D,16n-f))}});
out.push({N,F,K0,r2,k,U:u,rows});
}return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?v.toString():v))
}

console.log(JSON.stringify(panel(),null,2));