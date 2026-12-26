function verify(inputs,prior,rows) {
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("0 den");let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]};
const sy=x=>x.split("/").length===2?R(...x.split("/")):R(x);
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join("/");
const abs=a=>a<0n?-a:a;
function need(a,m){if(!a)throw Error(m)}
const isqrt=n=>{if(n<0n)throw Error("negative root");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
const D=10n**15n;
const ceilroot=n=>{let z=isqrt(n*D*D);if(z*z<n*D*D)z++;need(z*z>=n*D*D&&(z===0n||(z-1n)**2n<n*D*D),"root direction");return R(z,D)};
function atanInv(q,terms){let t=R(0);for(let j=0;j<terms;j++)t=add(t,R(j%2?-1:1,BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1)));return t}
const piL=sub(mul(R(16),atanInv(5,40)),mul(R(4),atanInv(239,41))),piU=sub(mul(R(16),atanInv(5,41)),mul(R(4),atanInv(239,40)));
need(cmp(piL,piU)<0n&&cmp(piL,R(3))>0n&&cmp(piU,R(22,7))<0n,"pi");
function sineLower(x){let t=x,s=x;for(let j=1;j<=7;j++){t=neg(div(mul(t,mul(x,x)),R((2*j)*(2*j+1))));s=add(s,t)}return s}
const outcomes=[];let all=0,strict=0,non=0;
for(let [path,sha,n,bc,params] of inputs.official){
 let N=BigInt(n),id=n+"_"+bc,label=path.replace("data/","").replace(".json","");
 need(params.t===1&&params.U===1&&params.w===5&&params.g===4&&params.N_up===n/2&&params.N_dn===n/2,"actual params");
 let anchor=prior.rows.find(x=>x.id===label),U=sy(anchor.upper),K=sy(anchor.freeKineticLower);
 let sin=sineLower(div(piL,R(bc==="A"?N:2n*(N+1n))));
 let independentK=bc==="A"?div(R(-4),mul(R(N),sin)):div(mul(R(-2),sub(div(R(1),sin),R(1))),R(N));
 need(cmp(K,independentK)<=0n,"K lower not certified");
 let result=[],count=0;
 for(let k=0n;k<=16n*N/25n;k++){
  let root=ceilroot(N*k);
  // Min over x=sqrt(d), d from [0,N/2]; complete the square and clamp x.
  // s<=k≤16N/25 => optimal at largest s. For 32k≤N/2 use exact quadratic minimum.
  let residual=32n*k<=N/2n?R(-27n*k):sub(R(5n*k+N/2n),mul(R(8),root));
  let a=add(sub(mul(R(N),K),R(16n*N,5)),residual);
  let delta=sub(a,mul(R(N),U));let B=R(16n*N*(k+1n)),positive=delta[0]>0n;
  let probability=positive?div(B,add(B,mul(delta,delta))):R(1);
  let simple=sub(add(sub(mul(R(N),K),R(16n*N,5)),R(5n*k)),mul(R(8),root));
  let gain=sub(a,simple);need(gain[0]>=0n,"onsite reserve");
  let scaled=(probability[0]*10n**12n+probability[1]-1n)/probability[1],p12=String(scaled).padStart(13,"0");
  let row={k:String(k),lowerTotal:fmt(a),gapTotal:fmt(delta),capExact:fmt(probability),capUp12:p12.slice(0,-12)+"."+p12.slice(-12),strict:positive,retainedOnsiteGain:fmt(gain)};
  let ar=rows[id][Number(k)]; for(let [key,v] of Object.entries(row))if(key==="strict"||key==="k"||key==="capUp12")need(v===ar[key],"row "+id+" "+k+" "+key);else need(cmp(sy(v),sy(ar[key]))===0n,"row "+id+" "+k+" "+key);
  result.push(row);count+=positive?1:0;all++;strict+=positive?1:0;non+=positive?0:1;
 }
 need(result.length===rows[id].length,"row count");need(result.slice(0,count).every(x=>x.strict)&&result.slice(count).every(x=>!x.strict),"nonprefix");
 // Independently safe decimal directed display of free kinetic check.
 let kk=independentK[0]*10n**19n/independentK[1];if(kk*independentK[1]>independentK[0]*10n**19n)kk--;
 outcomes.push({id,N:n,U:fmt(U),K:fmt(K),independentKLower19:String(kk),count,firstNonwin:count,rows:result});
}
need(all===365&&strict===65&&non===300,"counts");
return {all,strict,non,outcomes};
}
if(typeof module!=="undefined"&&require.main===module){const fs=require("node:fs");const [inputs,prior,...parts]=process.argv.slice(2);let rows={};for(let p of parts){let id=require("node:path").basename(p).split("-rows-")[0];(rows[id]??=[]).push([p,JSON.parse(fs.readFileSync(p,"utf8"))]);}for(let id in rows)rows[id]=rows[id].sort((a,b)=>a[0].localeCompare(b[0])).flatMap(x=>x[1]);console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(inputs,"utf8")),JSON.parse(fs.readFileSync(prior,"utf8")),rows)));}
