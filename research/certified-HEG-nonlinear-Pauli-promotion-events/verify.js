function promotion(){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,root=(n,d)=>{let l=0n,h=S+1n;while(h-l>1n){let m=(l+h)/2n;if(m**3n*d<=n)l=m;else h=m}return l},dec=s=>{let neg=s[0]=='-';if(neg)s=s.slice(1);let[u,v=""]=s.split(".");return (neg?-1n:1n)*BigInt(u+v)*10n**BigInt(24-v.length)};
let shell=[];for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++)shell.push(x*x+y*y+z*z);shell.sort((a,b)=>a-b);let out=[];
for(let [N,r2,U,L1,L2]of [[38,1,"122.348651205874","17.279892","-2.710958"],[38,2,"20.501338150486","17.279892","-2.710958"],[54,1,"174.855666764754","24.806628","-3.779244"],[54,2,"29.628122410674","24.806628","-3.779244"],[66,2,"39.375587523690","32.077254","-4.219974"],[114,1,"401.877705836556","58.814196","-6.792804"],[114,2,"72.663294022404","58.814196","-6.792804"]]){
let n=N/2,nn=BigInt(N),d=BigInt(r2),u=dec(U),ratio=root(14n**2n*S**3n,nn**2n),k=fl(326932919761n*T*16n*ratio,S*d*d),K0=2*shell.slice(0,n).reduce((a,b)=>a+b,0);if(shell[N-1]>=36||shell[n]===shell[n-1])throw Error("shell incomplete");
let c=[0];for(let j=1;j<=n;j++)c.push(c.at(-1)+shell[n+j-1]-shell[n-j]);let profile=[];for(let m=0;m<=N;m++){let cost=Infinity,split=[];for(let j=Math.max(0,m-n);j<=Math.min(n,m);j++){let x=c[j]+c[m-j];if(x<cost){cost=x;split=[j]}else if(x===cost)split.push(j)}if(m&&cost<=profile.at(-1).cost)throw Error("monotone");profile.push({m,cost,split})}
let data=[["LW",k,fl(-2n*nn*898334805074170n*10n**9n,d)],["R2",fl(k*(4n-d),4n),fl(4n*dec(L2),d)]];
if(d===1n)data.push(["R1",fl(k,2n),2n*dec(L1)]);
let rows=data.map(([label,a,b])=>{let D=ce((u-b)*S,a)-BigInt(K0)*S;if(D<0)throw Error("D");let events=profile.slice(1).map(({m,cost})=>{let linear=min(S,ce(D,BigInt(m))),exact=min(S,ce(D,BigInt(cost))),gain=linear?fl((linear-exact)*S,linear):0n;return{m,linear,exact,gain}});return{label,a,b,D,events}});
out.push({N,r2,k,K0,F:shell[n-1],outerUsed:shell[N-1],single:c,profile,rows});
}
return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v))}

console.log(JSON.stringify(promotion(),null,2));