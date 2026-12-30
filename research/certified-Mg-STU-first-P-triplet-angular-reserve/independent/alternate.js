function audit(){
let S=10n**40n,U=4000n,fl=(a,b)=>{if(b<=0n)throw Error('den');return a/b-(a%b<0n?1n:0n)},ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,abs=x=>x<0n?-x:x;
function expNeg(n,d){ // positive Taylor for e^x, reciprocal, repeated outward square
 if(n>=120n*d){if(2n**120n<=S) { // e> 8/3 stronger
 if(8n**120n<=3n**120n*S)throw Error('tail')
 }return[0n,1n]}
 let s=0;while(n*8n>d){d*=2n;s++}
 let l=S,u=S,a=1n,b=1n;
 for(let j=1;j<=48;j++){a*=n;b*=d*BigInt(j);l+=fl(a*S,b);u+=ce(a*S,b)}
 // geometric series tail ratio <=1/(8*49), use 2× next term
 u+=ce(2n*a*n*S,b*d*49n);
 let L=fl(S*S,u),H=ce(S*S,l);
 while(s--){L=fl(L*L,S);H=ce(H*H,S)}return[L,H]
}
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1),h=x<16000n?5n:x<32000n?10n:x<64000n?40n:160n;nodes.push(x+h)}
let n=nodes.length-1;if(n!==6200)throw Error('mesh');
let A=1115n,B=1000n,C=51757n,D=10000n,exp=nodes.map(x=>expNeg(A*x*x,B*U*U)),diag=Array.from({length:n},()=>[0n,0n]),off=[],minK=null;
const reserve=x=>fl(max(-7n*U,7n*U-x)*S,49n*U),E=-235n*S/1000n;
for(let i=0;i<n;i++){let x=nodes[i],y=nodes[i+1],h=y-x;
 // lower linear chord: Gaussian error sup |g''| h²/8, concave -2/r chord; centrifugal tangent right.
 let err=ce(C*(4n*A*A*y*y+2n*A*B*U*U)*h*h*exp[i][1],D*B*B*U**4n*8n);
 let a=fl(C*exp[i][0],D)-err+(x?fl(-2n*U*S,x):0n)+reserve(x)-E+fl(U*U*S*(y+2n*h),y**3n),b=fl(C*exp[i+1][0],D)-err+(x?fl(-2n*U*S,y):0n)+reserve(y)-E+fl(U*U*S,y*y);
 let kineticNumerator=i?U:U-4n*h,denK=2n*h*h,K=9n*U*kineticNumerator*S+denK*min(a,b);if(K<=0n)throw Error('cell K');
 if(minK===null||K*minK[1]<minK[0]*denK)minK=[K,denK];
 // independent weighted integral using Bernstein linear basis and square: for a(1-z)+bz and v linear nodes,
 // integrate (V−V²/K) times shape products by direct Bernstein factorial identity.
 function fac(j){let q=1n;for(let k=2;k<=j;k++)q*=BigInt(k);return q}
 function cell(j,k){let z=j+k,lo=0n,hi=0n;
 // common denominator 5! for all degree 3 and 4 integrated Bernstein moments; exact numerator for potential
 let pot=a*fac(3-z)*fac(z)+b*fac(2-z)*fac(z+1); // /4!
 let pot2=a*a*fac(4-z)*fac(z)+2n*a*b*fac(3-z)*fac(z+1)+b*b*fac(2-z)*fac(z+2); // /5!
 let v=h*(5n*K*pot-denK*pot2),d=120n*U*K;
 lo=fl(v,d);hi=ce(v,d);
 let kin=(j===k?1n:-1n)*kineticNumerator*S;lo+=fl(kin,2n*h);hi+=ce(kin,2n*h);return[lo,hi]
 }
 let ll=cell(0,0),lr=cell(0,1),rr=cell(1,1);
 if(i){diag[i-1][0]+=ll[0];diag[i-1][1]+=ll[1];off.push(lr)}diag[i][0]+=rr[0];diag[i][1]+=rr[1]
}
let p=diag[n-1],negative=0,least=null,negativeRows=[];
for(let i=n-1;i>=0;i--){if(p[0]<=0n&&p[1]>=0n)throw Error('ambiguous '+i);if(p[1]<0n){negative++;negativeRows.push(i)}let m=p[1]<0n?-p[1]:p[0];least=least===null?m:min(least,m);if(i===0)break;
let [a,b]=off[i-1],small=a<=0n&&b>=0n?0n:min(a*a,b*b),big=max(a*a,b*b),lo=null,hi=null;
for(let x of [small,big])for(let q of p){let v=q>0n?x:-x,d=abs(q),l=fl(v,d),h=ce(v,d);lo=lo===null?l:min(lo,l);hi=hi===null?h:max(hi,h)}
p=[diag[i-1][0]-hi,diag[i-1][1]-lo]
}
return {scale:String(S),mesh:n,negative,negativeRows,allPivots:n,least:String(least),minK:minK.map(String),diagEndpoint:[diag[0].map(String),diag[n-1].map(String)],reverse:true,tail:{lower:'-27/140',threshold:'-47/200'},decision:negative>1?'NONWIN':'unexpected'};
}
if(typeof module!=='undefined')module.exports=audit;
