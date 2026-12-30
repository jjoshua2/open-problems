function peer(expected,hist){
const S=10n**30n,fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),ck=(x,m)=>{if(!x)throw Error(m)},U=84n*S/5n,L=-390527n*S/250000n,delta=83n*S/10n;
function rootCe(a){ck(a>=0n,"sqrt");let lo=0n,hi=1n;while(hi*hi<a)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m>=a)hi=m;else lo=m}return a===0n?0n:hi}
function run(e,nu){let d=ce((e-L)*S,delta),count=0,skip=0,deep=0,passBoxes=0,terminal=null;
ck((d-1n)*delta<(e-L)*S&&d*delta>=(e-L)*S,"density");
function visit(lo,hi,x,y,k){count++;deep=Math.max(deep,k);ck(count<=200000,"budget");if(lo*(2n*S+x)>2n*d*S){skip++;return true}let cap=ce(2n*d*S,2n*S+x);if(hi>cap)hi=cap;if(hi<lo){skip++;return true}
let root=rootCe(ce(3n*y*(2n*S-y),4n)),coefficient=U-12n*S+fl((U/2n+2n*S)*x,S)-8n*root;
let A=hi+nu,B=ce(hi*(S-x),S)+nu,prod=A*B,den=S*(S+A+B)-prod;ck(A<S&&B<S&&den>0n,"PPT denominator");let s=ce(prod*S,den);ck(9n*s<2n*S,"monotone");
let lb=fl(coefficient*(coefficient<0n?hi:lo),S)+12n*s-8n*rootCe(2n*s*S);
if(lb>e){passBoxes++;return true}
if(k===36){terminal={pass:false,limit:false,count,skip,deep,l:String(lb),at:[lo,hi,x,y].map(String)};return false}
if((hi-lo)*S>(y-x)*d){let m=fl(lo+hi,2n);ck(m>lo&&m<hi,"split");return visit(m,hi,x,y,k+1)&&visit(lo,m,x,y,k+1)}let m=fl(x+y,2n);ck(m>x&&m<y,"split");return visit(lo,hi,m,y,k+1)&&visit(lo,hi,x,m,k+1)}
let pass=visit(0n,d,0n,S,0);ck(!pass&&terminal!==null,"fixed nonwin");return{U:String(U),e:String(e),d:String(d),nu:String(nu),result:terminal,passBoxes}}
let es=[-397412357082n*S/1000000000000n,-424401400727n*S/1000000000000n],rows={historic:run(es[0],0n),matched:run(es[0],S/1000n),newAnchor:run(es[1],S/1000n)};
for(let [k,a] of Object.entries(rows)){let {passBoxes,...r}=a;ck(JSON.stringify(r)===JSON.stringify(expected[k]),"directed "+k)}let h=hist.heldout.find(x=>x.anchor.id==="BoseHubbard/square_64_P_b64_U16.8");ck(h.thermal[0].d===rows.historic.d&&h.thermal[0].e===rows.historic.e&&JSON.stringify(h.certs[0])===JSON.stringify({T:"0",...rows.historic.result}),"prior historic");return rows}
if(typeof module!=='undefined')module.exports={peer};
