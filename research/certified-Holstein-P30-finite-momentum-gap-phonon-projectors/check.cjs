function norm(q){
const N=30,B=5n,shift=B*BigInt(N-1),mask=(1n<<BigInt(N)*B)-1n,L=x=>(x>>B)|((x&31n)<<shift),R=x=>((x<<B)&mask)|(x>>shift),ops=x=>[L(x),R(x),x+1n,...(x&31n?[x-1n]:[])];
let states=[0n],seen=new Set(states),first=0,levels=[1];for(let k=1;k<=17;k++){let stop=states.length;for(let i=first;i<stop;i++)for(let y of ops(states[i]))if(!seen.has(y)){seen.add(y);states.push(y)}first=stop;levels.push(states.length)}
if(states.length!==q.length||q.length!==361639)throw Error("shape");let fac=[1n];for(let i=1;i<=18;i++)fac.push(fac.at(-1)*BigInt(i));let Z=0n;
for(let i=0;i<states.length;i++){let x=states[i],w=1n,n=0;while(x){let d=Number(x&31n);n+=d;w*=fac[d];x>>=B}if(n>17||fac[18]%w!==0n)throw Error("weight");let c=BigInt(q[i]);if(c<=0n)throw Error("positive");Z+=fac[18]/w*c*c}
let positions=states.slice(0,4).map(x=>{let a=[];for(let j=0;j<N;j++){if((x&31n)>0n)a.push([j,Number(x&31n)]);x>>=B}return a});return {Z:String(Z),levels,positions,coeff:q.slice(0,4),fac18:String(fac[18])}
}
function check(n,m){
function need(x,msg){if(!x)throw Error(msg)}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],fmt=x=>x.join("/");
const floor=(x,b=1000000n)=>{let a=x[0]*b,d=x[1];return a>=0n?a/d:-((-a+d-1n)/d)},ceil=(x,b)=>-floor(neg(x),b);
let Z=BigInt(n.Z),B=2n*10n**12n,H=BigInt(m.H),R2=BigInt(m.R),VN=R2*Z-H*H,VD=B*B*Z*Z;need(VN===BigInt(m.VN)&&VD===BigInt(m.VD),"moment denominator");
let mu=R(H,B*Z),U=R(m.U,10n**12n),pole=R(-262,100),v=R(VN,VD),delta=sub(pole,U),rho=R(1426,1000000);need(cmp(mu,U)<=0n&&cmp(delta,R(0))>0n,"mean");let missing=div(v,mul(delta,delta));need(cmp(missing,mul(rho,rho))<0n,"weight trace distance");
let vals=n.coeff.map(c=>R(BigInt(n.fac18)*BigInt(c)**2n,Z)),events=[["vac",vals[0]],["one_at_electron",vals[1]],["one_at_either_neighbor",add(vals[2],vals[3])],["union",vals.reduce(add,R(0))]];
let intervals=events.map(([name,q])=>({name,trialExact:fmt(q),trial12:String(floor(q,10n**12n)),lower6:String(floor(sub(q,rho))),upper6:String(ceil(add(q,rho)))}));
need(cmp(sub(vals[0],rho),R(32,100))>=0n,"vac lower");
let piL=(function(){let ar=(d,n)=>{let s=R(0);for(let j=0;j<n;j++)s=add(s,R(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1)));return s};return sub(mul(R(16),ar(5,10)),mul(R(4),ar(239,11)))})();
let x=R(314159,1500000),x2=mul(x,x),bound=sub(x2,div(mul(x2,x2),R(12))),c=R(437,10000),D=R(15727,100000),p=R(32,100);
need(cmp(piL,R(314159,100000))>0n&&cmp(bound,c)>0n,"angle");
need(cmp(delta,D)>=0n,"delta");
let trace=add(D,c),det=mul(mul(D,c),p),detShift=s=>add(sub(det,mul(trace,s)),mul(s,s)),s=R(1161,100000),sbad=R(1162,100000);
need(cmp(D,s)>0n&&cmp(sub(trace,mul(R(2),s)),R(0))>0n&&cmp(detShift(s),R(0))>0n,"PSD");need(cmp(detShift(sbad),R(0))<0n,"negative control");
return {mu:fmt(mu),U:fmt(U),variance:fmt(v),k0Delta:fmt(delta),missing:fmt(missing),traceDistanceBound:fmt(rho),intervals,piL:fmt(piL),angleLower:fmt(bound),c:fmt(c),D:fmt(D),p:fmt(p),shift:fmt(s),traceShift:fmt(sub(trace,mul(R(2),s))),detShift:fmt(detShift(s)),negativeShift:fmt(sbad),negativeDetShift:fmt(detShift(sbad))}
}
if(typeof module!=="undefined"&&require.main===module){const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto"),root=process.argv[2];function get(name,sha){const b=fs.readFileSync(path.join(root,name));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==sha)throw Error(name);return JSON.parse(b)}const idx=get("author/index.txt","da593d78189dfa2a4aebfb725056cb2b158d4221"),m=get("peer-results.json","46f4b7379697e1635639e86b21c815396f9a6c09").moments.at(-1);let q=[];for(let x of idx.filter(r=>r.name==="gen17P30")){let z=get("witness/"+x.sha+".json",x.sha);if(x.start!==q.length||x.count!==z.length||z.some(x=>typeof x!=="string"||!/^[1-9][0-9]*$/.test(x)))throw Error("chunk");q.push(...z)}let n=norm(q);if(n.Z!==m.Z||JSON.stringify(n.levels)!==JSON.stringify(m.levels))throw Error("normalization");console.log(JSON.stringify({norm:n,scalar:check(n,m)},null,2));}
