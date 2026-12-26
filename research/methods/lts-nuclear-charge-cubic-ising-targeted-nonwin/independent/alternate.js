function alternate(){
const p=1549299n,q=1000000n,kn=2189014165258233n,kd=10000000000000000n;
function factorial(n){let x=1n;for(let i=2n;i<=BigInt(n);i++)x*=i;return x;}
let n=12,D=factorial(n)*kd**BigInt(n),S=0n;
for(let j=0;j<=n;j++)S+=factorial(n)/factorial(j)*(2n*kn)**BigInt(j)*kd**BigInt(n-j);
if(S*q<=p*D)throw Error("positive exp Taylor");
const sh=[];
for(let [name,rad,shape] of [["star",1,"l1"],["diamond2",2,"l1"],["cube3",1,"linf"]]){
let V=[],idx=new Map();for(let a=-rad;a<=rad;a++)for(let b=-rad;b<=rad;b++)for(let c=-rad;c<=rad;c++)if(shape==="linf"||Math.abs(a)+Math.abs(b)+Math.abs(c)<=rad){idx.set([a,b,c].join(","),V.length);V.push([a,b,c])}
let E=[],adj=V.map(()=>[]);for(let i=0;i<V.length;i++)for(let k=0;k<3;k++){let w=V[i].slice();w[k]++;let j=idx.get(w.join(","));if(j!==undefined){E.push([i,j]);adj[i].push(j);adj[j].push(i)}}
let parts=[[],[]];for(let i=0;i<V.length;i++)parts[((V[i][0]+V[i][1]+V[i][2])%2+2)%2].push(i);let A=parts[0].length<=parts[1].length?parts[0]:parts[1],B=A===parts[0]?parts[1]:parts[0],ai=new Map(A.map((v,i)=>[v,i])),bi=new Map(B.map((v,i)=>[v,i])),o=idx.get("0,0,0"),oA=ai.has(o);let z=0n,h=0n;
for(let m=0;m<2**A.length;m++){
let spin=v=>BigInt((m>>ai.get(v)&1)*2-1),fs=[],gs=[];
for(let v of B){let d=adj[v].length,s=adj[v].reduce((s,w)=>s+Number(spin(w)),0);let a=(d+s)/2,b=d-a,plus=p**BigInt(a)*q**BigInt(b),minus=p**BigInt(b)*q**BigInt(a);fs.push(plus+minus);gs.push(plus-minus)}
let w=fs.reduce((s,v)=>s*v,1n);z+=w;
let coreF=oA?1n:fs[bi.get(o)],coreG=oA?spin(o):gs[bi.get(o)];
for(let v=0;v<V.length;v++){let c=6-adj[v].length;if(!c)continue;if(v===o)h+=BigInt(c)*w;else if(ai.has(v))h+=BigInt(c)*(w/coreF)*coreG*spin(v);else h+=BigInt(c)*(w/coreF/fs[bi.get(v)])*coreG*gs[bi.get(v)]}
}
let num=(p-q)*h,den=(p+q)*z;if(num<=den)throw Error("nonwin missing");
if(name==="star"&&num*(p+q)**2n!==den*30n*(p-q)**2n)throw Error("star closed form");
sh.push({name,sites:V.length,edges:E.length,even:parts[0].length,odd:parts[1].length,enumerated:A.length,boundary:6*V.length-2*E.length,partition:String(z),weightedCorrelation:String(h),criterionNum:String(num),criterionDen:String(den),floor:Number(num*1000000n/den)/1000000});
}
return {expPartialOrder:n,expPartialStrict:true,sh};
}