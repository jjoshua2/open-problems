function heldout(){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,root=(n,d)=>{let l=0n,h=S+1n;while(h-l>1n){let m=(l+h)/2n;if(m**3n*d<=n)l=m;else h=m}return l},dec=s=>{let neg=s[0]=='-';if(neg)s=s.slice(1);let[u,v=""]=s.split(".");return (neg?-1n:1n)*BigInt(u+v)*10n**BigInt(24-v.length)};
let shell=[];for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++)shell.push(x*x+y*y+z*z);shell.sort((a,b)=>a-b);
let out=[];
for(let [N,F,K0,r2,U,L1,L2] of [[66,4,156,2,"39.375587523690","32.077254","-4.219974"],[114,5,396,1,"401.877705836556","58.814196","-6.792804"],[114,5,396,2,"72.663294022404","58.814196","-6.792804"]]){
let n=BigInt(N),d=BigInt(r2),f=BigInt(F),K=BigInt(K0),u=dec(U),ratio=root(14n**2n*S**3n,n*n),k=fl(326932919761n*T*16n*ratio,S*d*d);
if(shell[N/2-1]!==F||shell[N/2]<=F||2*shell.slice(0,N/2).reduce((a,b)=>a+b,0)!==K0)throw Error("closed shell");
let data=[["LW",k,fl(-2n*n*898334805074170n*10n**9n,d)],["R2",fl(k*(4n-d),4n),fl(4n*dec(L2),d)]];
if(d===1n)data.push(["R1",fl(k,2n),2n*dec(L1)]);
let rows=data.map(([label,a,b])=>{let D=max(0n,ce((u-b)*S,a)-K*S),cores=[1,F-2].map(c=>{let C=2n*BigInt(shell.filter(x=>x<=c).length),h=min(C*S,ce(D,f+1n-BigInt(c))),m=fl(h,S),frac=h-m*S,choose=v=>v*(v-1n)/2n,allPair=max(0n,fl(choose(C-m)*(S-frac)+(m<C?choose(C-1n-m)*frac:0n),choose(C)));return{c,C,h,coreMeanLower:C*S-h,sameKPairLower:max(0n,S-ce(2n*h,C)),allPairLower:allPair}});let tails=[25,121].map(t=>{let mean=min(n*S,ce(D,BigInt(t)-f));return{t,mean,event:min(S,mean)}});return {label,a,b,D,cores,tails,NoutUpper:min(n*S,D)}});
out.push({N,F,K0,r2,k,U:u,rows});
}return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?v.toString():v))
}
console.log(JSON.stringify(heldout(),null,2));