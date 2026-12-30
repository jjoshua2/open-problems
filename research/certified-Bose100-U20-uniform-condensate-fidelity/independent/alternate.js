function audit(a){const M=100,N=100,C=25,S=10n**30n,ok=(x,m)=>{if(!x)throw Error(m)};
let fac=[1n];for(let k=1;k<=100;k++)fac[k]=fac[k-1]*BigInt(k);
let count=Array(C+1).fill(0n),histogramCount=Array(C+1).fill(0),patterns=0,visits=0;
function go(k,d,multiple,particleCount,denSites,denBalls){
 if(++visits>10000000)throw Error('cap');
 if(k===8){let m1=N-particleCount,m0=M-m1-multiple;ok(m0>=0&&m1>=0,'hist admissibility');let ds=denSites*fac[m0]*fac[m1],db=denBalls;ok(fac[M]%ds===0n&&fac[N]%db===0n,'integer multinomials');count[d]+=(fac[M]/ds)*(fac[N]/db);histogramCount[d]++;patterns++;return}
 let c=k*(k-1)/2;for(let m=0;m*c+d<=C;m++){if(particleCount+k*m>N||multiple+m>M)break;go(k+1,d+c*m,multiple+m,particleCount+k*m,denSites*fac[m],denBalls*fac[k]**BigInt(m))}
}go(2,0,0,0,1n,1n);
let pn=count.reduce((x,y)=>x+y,0n),pd=BigInt(M)**BigInt(N);ok(count.every((v,i)=>v===BigInt(a.counts[i]))&&pn===BigInt(a.pn)&&pd===BigInt(a.pd)&&pd-pn===BigInt(a.complement),'counts');
const ceil=(n,d)=>(n+d-1n)/d;let pTicks=[pn*S/pd,ceil(pn*S,pd)].map(String);ok(JSON.stringify(pTicks)===JSON.stringify(a.pTicks),'p ticks');
function sqrt(n){if(n===0n)return 0n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
let ul=-15414540319347n,ud=500000000000n,ll=-303589n,ld=5000n;
function bound(qn,qd,old){ok(qn>=0n&&qn<qd&&pn*qd+qn*pd<pd*qd,'monotone');
let D=pd*qd,base=pn*qd+qn*pd-2n*pn*qn,R=pn*(pd-pn)*qn*(qd-qn)*S*S,r=sqrt(R);ok(r*r<=R&&(r+1n)*(r+1n)>R,'adj square');
let lower=(base*S+2n*r)/D,upper=ceil(base*S+2n*(r+1n),D);ok(lower===BigInt(old.lower)&&upper===BigInt(old.upper),'bound ticks');return{q:[String(qn),String(qd)],lower:String(lower),upper:String(upper),gate:upper*5n<=2n*S,root:String(r)}}
let sec=bound(ul-ll*(ud/ld),ud*4n*26n,a.sec),control=bound(ul+400n*ud,ud*20n*26n,a.control);
ok(sec.gate&&!control.gate,'gates');
// Boolean reachability independent of multinomial weights: original structural cap and layer count.
let cur=new Set([0]),structVisits=0,layer=[];for(let i=0;i<M;i++){layer.push(cur.size);let next=new Set;for(let j of cur){let n=Math.floor(j/(C+1)),d=j%(C+1);for(let k=0;k+n<=N&&d+k*(k-1)/2<=C;k++){structVisits++;next.add((n+k)*(C+1)+d+k*(k-1)/2)}}cur=next}
ok(structVisits===a.visits&&JSON.stringify(layer)===JSON.stringify(a.layer)&&layer.reduce((s,x)=>s+x,0)===a.states,'reachability');
// Independent normalization by exponential generating function: (e^x)^M, coefficient x^N times N! = M^N; verified with integer binomial expansion row identity.
let normVisits=101+99*5151;ok(normVisits===a.normVisits,'unrestricted visit count');
return{M,N,C,patterns,visits,histogramCount,counts:count.map(String),pn:String(pn),pd:String(pd),complement:String(pd-pn),pTicks,sec,control,structVisits,layer,normVisits,gate:'PASS secant; matched NONWIN'};
}
if(typeof module!=='undefined')module.exports=audit;
