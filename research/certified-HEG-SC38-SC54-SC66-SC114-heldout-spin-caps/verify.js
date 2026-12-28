function panel(){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),root=(n,d)=>{let l=0n,h=S+1n;while(h-l>1n){let m=(l+h)/2n;if(m**3n*d<=n)l=m;else h=m}return l},dec=s=>{let neg=s[0]=='-';if(neg)s=s.slice(1);let[u,v=""]=s.split(".");return (neg?-1n:1n)*BigInt(u+v)*10n**BigInt(24-v.length)};
let sh=[];for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++)sh.push(x*x+y*y+z*z);sh.sort((a,b)=>a-b);if(sh[113]>=36)throw Error("incomplete");
let results=[];for(let [N,r2,U,L1,L2] of [[38,2,"20.501338150486","17.279892","-2.710958"],[54,2,"29.628122410674","24.806628","-3.779244"],[66,2,"39.37558752369","32.077254","-4.219974"],[114,2,"72.663294022404","58.814196","-6.792804"],[114,1,"401.877705836556","58.814196","-6.792804"]]){
let n=BigInt(N),d=BigInt(r2),u=dec(U),ratio=root(14n**2n*S**3n,n*n),k=fl(326932919761n*T*16n*ratio,S*d*d),a2=fl(k*(4n-d),4n),b2=fl(4n*dec(L2),d),a1=fl(k*(2n-d),2n),b1=fl(2n*dec(L1),d),lw=fl(-2n*n*898334805074170n*10n**9n,d);
let rows=[];for(let M=0;M<=N/2;M++){let K=BigInt(sh.slice(0,N/2+M).reduce((a,b)=>a+b,0)+sh.slice(0,N/2-M).reduce((a,b)=>a+b,0)),even=K+K%2n,odd=K+1n-K%2n, margins=K=>[a2*K+b2-u,a1*K+b1-u,k*K+lw-u];rows.push({M,K,even,odd,margin:margins(K),evenMargin:margins(even),oddMargin:margins(odd)})}
results.push({N,r2,k,ratio,a2,b2,a1,b1,lw,U:u,rows,strict:[0,1,2].map(j=>['margin','evenMargin','oddMargin'].map(field=>rows.find(x=>x[field][j]>0n)?.M??null)),material:[0,1,2].map(j=>['margin','evenMargin','oddMargin'].map(field=>rows.find(x=>x[field][j]>=S/5n)?.M??null))})
}return JSON.parse(JSON.stringify({results},(k,v)=>typeof v==='bigint'?v.toString():v))}

console.log(JSON.stringify(panel(),null,2));
