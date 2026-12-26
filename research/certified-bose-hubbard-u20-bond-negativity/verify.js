function boundPPT(U,d,e,nu,max=200000){
 const S=10n**30n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),sqrt=n=>{if(n<0n)throw Error("sqrt");if(!n)return 0n;let y=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let z=(y+n/y)/2n;if(z>=y)return y*y===n?y:y+1n;y=z}},mlo=(a,b)=>F(a*b,S),mhi=(a,b)=>C(a*b,S),min=(a,b)=>a<b?a:b;
 let boxes=[[0n,d,0n,S,0]],count=0,skip=0,pass=0,deep=0,best=null;
 while(boxes.length){let [p0,p1,x0,x1,dep]=boxes.pop();count++;deep=Math.max(deep,dep);if(count>max)return{pass:false,limit:true,count,skip,deep};if(p0*(2n*S+x0)>2n*d*S){skip++;continue}p1=min(p1,C(2n*d*S,2n*S+x0));if(p1<p0){skip++;continue}
 let y=sqrt(C(3n*x1*(2n*S-x1),4n)),a0=U-12n*S+mlo(U/2n+2n*S,x0)-8n*y;
 let A=p1+nu,B=mhi(p1,S-x0)+nu,AB=A*B,den=S*S+S*(A+B)-AB;if(den<=0n||A>=S||B>=S)throw Error("PPT domain");let s=C(AB*S,den);if(s*9n>=2n*S)throw Error("monotonic domain");
 let l=mlo(a0>=0n?p0:p1,a0)+12n*s-8n*sqrt(2n*s*S);
 if(l>e){pass++;if(best===null||l<best)best=l;continue}
 if(dep>=36)return{pass:false,limit:false,count,skip,deep,l:String(l),at:[p0,p1,x0,x1].map(String)};
 // normalized width p/d vs x.
 if((p1-p0)*S>(x1-x0)*d){let m=(p0+p1)/2n;if(m===p0||m===p1)throw Error("split");boxes.push([p0,m,x0,x1,dep+1],[m,p1,x0,x1,dep+1])}else{let m=(x0+x1)/2n;if(m===x0||m===x1)throw Error("split");boxes.push([p0,p1,x0,m,dep+1],[p0,p1,m,x1,dep+1])}
 }
 return{pass:true,count,skip,passBoxes:pass,deep,minMargin:String(best-e),lower:String(best),scale:String(S)}
}
function entropyPPT(times,anchor){
const B=10n**48n,O=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),ml=(a,b)=>F(a*b,B),mu=(a,b)=>C(a*b,B),dl=(a,b)=>F(a*B,b),du=(a,b)=>C(a*B,b),mx=(a,b)=>a>b?a:b,mn=(a,b)=>a<b?a:b;
function fx(x,up=false){let [a,b='1']=String(x).split('/');return (up?C:F)(BigInt(a)*B,BigInt(b))}
function ex(x){if(x<0n){let [l,u]=ex(-x);return[dl(B,u),du(B,l)]}let j=0,a=x,b=x;while(b>B){a=F(a,2n);b=C(b,2n);j++}let l=B,u=B,tl=B,tu=B;for(let k=1n;k<=60n;k++){tl=F(tl*a,B*k);tu=C(tu*b,B*k);l+=tl;u+=tu}u+=2n*C(tu*b,B*61n);while(j--){l=ml(l,l);u=mu(u,u)}return[l,u]}
function log1(x){A(x>=B&&x<=2n*B,'log domain');let a=dl(x-B,x+B),b=du(x-B,x+B),aa=ml(a,a),bb=mu(b,b),l=0n,u=0n,tl=a,tu=b;for(let k=1n;k<=111n;k+=2n){l+=F(tl,k);u+=C(tu,k);tl=ml(tl,aa);tu=mu(tu,bb)}return[2n*l,2n*(u+du(tu,113n*(B-bb)))]}const L2=log1(2n*B);
function log(x){A(x>=B,'positive log');let l=x,u=x,k=0n;while(u>2n*B){l=F(l,2n);u=C(u,2n);k++}return[log1(l)[0]+k*L2[0],log1(u)[1]+k*L2[1]]}

const U=fx(anchor.upper,true),L=fx(anchor.L),delta=fx(anchor.delta),N=anchor.N,A0=5n*B/2n,eu=x=>x>=120n*B?1n:ex(-x)[1];if(ex(120n*B)[0]<B*B)throw Error("tail");let Z=B+2n*eu(A0);for(let m=2;m<N;m++)Z+=eu(A0*BigInt(m*m));let lnZ=log(Z)[1],scale=10n**30n;
return times.map(t=>{let T=fx(t),d=du(U-L+mu(T,lnZ),delta-5n*T),e=U+mu(T,lnZ+5n*d);return{T:t,d:String(C(d*scale,B)),e:String(C(e*scale,B)),lnZ:String(lnZ),Z:String(Z),scale:String(scale)}})}

function pptControls(){
 let n=0;for(let a=0;a<=400;a++){let p0=Number(a===0),p2=Number(a===2),q=a>=3?a-1:0,pHigh=Number(a>=2),nh=a>=2?a:0,r=a>=2?(a-1)*(a-2)/2:0,ex=a>=2?a-1:0;if(ex!==p2+q||r<q/2||pHigh>ex-q/2||nh>2*ex-q/2||a>=3&&a>3*q/2)throw Error("allocation");n++}
 let moves=0,sameA=0,sameC=0,c2=0,hi=0;for(let i=0;i<=20;i++)for(let j=0;j<=20-i;j++){if(!j)continue;let a=i,b=j,c=i+1,d=j-1;if(a===0&&b===1)sameA++;else if(a>=1&&b>=2){sameC++;if(c<2||d<1)throw Error("project");}else if(a===0&&b===2||a===1&&b===1)c2++;else if(a===0&&b>=3||a>=2&&b===1)hi++;else throw Error("partition");moves++}
 // explicit phase-twirled product with p=(1,18,1)/20; total-charge blocks;
 // equal r=18/400=9/200, p02=1/400, p11=324/400. Original positivity saturated, PPT minor p01 p12=r².
 return{occupation:n,moves,sameA,sameC,c2,hi,phaseTwirl:{p:["1/20","9/10","1/20"],mean:"1",d:"1/20",r:"9/200",p02:"1/400",p11:"81/100",p01:"9/200",p12:"9/200",energyNumericalScope:"not full energy-compatible, only local charge/coherence marginals"}}
}
function verifyPPT(inputs,expected){const S=10n**30n;
let e=entropyPPT(inputs.times,inputs.primary);if(JSON.stringify(e)!==JSON.stringify(expected.entropy))throw Error("entropy");
let M=[];for(let t of e){let certs=Array.from({length:11},(_,k)=>({nu:k,...boundPPT(20n*S,BigInt(t.d),BigInt(t.e),BigInt(k)*S/1000n)}));M.push({T:t.T,certs,selected:certs.filter(x=>x.pass).at(-1)?.nu??null})}if(JSON.stringify(M)!==JSON.stringify(expected.main))throw Error("primary");
let H=[];for(let a of inputs.heldout){let thermal=entropyPPT(["0","1/20","1/10"],a),u=a.U.split("/").map(BigInt),U=u[0]*S/(u[1]||1n),certs=thermal.map(x=>({T:x.T,...boundPPT(U,BigInt(x.d),BigInt(x.e),0n)}));H.push({anchor:a,thermal,certs})}if(JSON.stringify(H)!==JSON.stringify(expected.heldout))throw Error("heldout");let C=pptControls();if(JSON.stringify(C)!==JSON.stringify(expected.controls))throw Error("controls");return{primary:M.length,primaryStrict:M.filter(x=>x.selected!==null).length,heldout:H.reduce((s,x)=>s+x.certs.length,0),heldoutStrict:H.reduce((s,x)=>s+x.certs.filter(y=>y.pass).length,0),boxCount:M.reduce((s,x)=>s+x.certs.reduce((t,y)=>t+y.count,0),0),positiveNegativity:M.map(x=>[x.T,x.selected])};}
if(typeof require==="function"&&typeof module==="object"&&require.main===module){if(process.argv.length!==4)throw Error("usage node verify.js input.json expected.json");let fs=require("fs");console.log(JSON.stringify(verifyPPT(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8"))))));}
if(typeof module==="object")module.exports={verifyPPT};