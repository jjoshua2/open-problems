function calc(rows){
const F=10n**12n,gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;},R=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),parse=s=>R(...s.split('/').map(BigInt)),fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),str=a=>a.join('/'),int=a=>[String(fd(a[0]*F,a[1])),String(cd(a[0]*F,a[1]))],zero=R(0n);
function ball(a,b){
let w=add(sub(div(R(6n,5n),a),div(pow(b,2),mul(R(2n),pow(a,3)))),sub(div(mul(R(3n),pow(b,3)),mul(R(16n),pow(a,4))),div(pow(b,5),mul(R(160n),pow(a,6)))));
let cap=sub(div(R(1n),b),w),C=add(div(R(3n,5n),a),mul(R(3n,10n),pow(a,2)));
function ant(r){return add(add(sub(mul(R(1n,2n),pow(r,2)),div(mul(R(2n,5n),pow(r,3)),a)),div(pow(r,5),mul(R(10n),pow(a,3)))),sub(div(pow(r,8),mul(R(1280n),pow(a,6))),div(pow(r,6),mul(R(32n),pow(a,4)))));}
let integ=add(mul(cap,mul(R(1n,3n),pow(b,3))),sub(ant(mul(R(2n),a)),ant(b)));
if(str(ant(mul(R(2n),a)))!==str(mul(R(1n,5n),pow(a,2))))throw Error("integral");
return {a,b,C,cap,integ};
}
let results=[];
for(let [id,N,geom]of [["HEG3D/bcc_64_P_32_32_125",64n,"bcc"],["HEG3D/sc_54_P_27_27_100",54n,"sc"]]){
let v=rows.finite.find(x=>x.id===id),c=parse(v.groundPotential_c),U=parse(v.U_scaled),k=parse(v.kineticScaled),rs=parse(v.rs),direct=sub(div(k,rs),U);
for(let a of [R(1n),R(5n,4n)]){let z=ball(a,R(1n,2n)),mean=mul(R(3n,4n),z.integ),M=mul(R(N,4n),z.cap),slack=sub(z.C,c),slackD=sub(z.C,direct),gap=sub(mean,slack),gapD=sub(mean,slackD),td=gap[0]>0n?div(gap,M):zero,tdD=gapD[0]>0n?div(gapD,M):zero;
let piL=R(3141592653589793n,1000000000000000n),periodCube=mul(R(4n*N*(geom==="bcc"?2n:1n),3n),piL);
// SC shortest L, BCC sqrt3 L/2 > (5/6)L since sqrt3/2>.833. injectivity 2a < shortest/2 -> L>4a for SC and L>24a/5 for BCC.
let threshold=mul(a,geom==="bcc"?R(24n,5n):R(4n)),perOK=periodCube[0]*pow(threshold,3)[1]>periodCube[1]*pow(threshold,3)[0];
results.push({id,shape:geom,source:v.source,c:str(c),direct:str(direct),U:str(U),k:str(k),a:str(a),b:str(z.b),C:str(z.C),cap:str(z.cap),integ:str(z.integ),classMean:str(mean),operatorMax:str(M),actualUpper:str(slack),directUpper:str(slackD),gap:int(gap),gapDirect:int(gapD),trace:int(td),traceDirect:int(tdD),traceExact:str(td),periodOK:perOK,primary:td[0]*(id.includes("bcc")?1000n:2000n)>=td[1]});
}}
return results;
}
const fs=require('fs');console.log(JSON.stringify(calc(JSON.parse(fs.readFileSync(process.argv[2]))),null,2));