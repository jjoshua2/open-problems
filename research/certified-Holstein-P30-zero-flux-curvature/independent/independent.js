const fs=require('fs');const [specs,q0,q1,expected,vacuum]=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));const run=(specs,qs,expected,vacuum)=>{
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>R(x[0]*y[0],x[1]*y[1]),V=(x,y)=>R(x[0]*y[1],x[1]*y[0]),N=x=>[-x[0],x[1]],B=(x,y)=>A(x,N(y)),C=(x,y)=>x[0]*y[1]-y[0]*x[1],str=x=>x.join('/'),sq=x=>M(x,x),min=(x,y)=>C(x,y)<0n?x:y,max=(x,y)=>C(x,y)>0n?x:y;
const T=10n**12n,S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cl=(a,b)=>-fl(-a,b),lo=(x,F)=>fl(x[0]*F,x[1]),hi=(x,F)=>cl(x[0]*F,x[1]),tick=(a,b)=>[String(lo(a,T)),String(hi(b,T))];
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function su(a){if(a[0]<0n)throw Error('sqrt');return R(sqrt(cl(a[0]*S*S,a[1]))+1n,S)}
const Z0=R(0),add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v),parse=s=>{let[a,b='']=s.split('.');return R(a+b,10n**BigInt(b.length))};
const n=30,G=15,base='0'.repeat(n),left=x=>x.slice(1)+x[0],right=x=>x[n-1]+x.slice(0,n-1),raise=x=>String.fromCharCode(x.charCodeAt(0)+1)+x.slice(1),lower=x=>String.fromCharCode(x.charCodeAt(0)-1)+x.slice(1),o=x=>x.charCodeAt(0)-48;
let words=[base],seen=new Set(words),levels=[1],start=0;for(let g=1;g<=G;g++){let end=words.length;for(let i=start;i<end;i++){let x=words[i];for(let y of [left(x),right(x),raise(x),...(o(x)?[lower(x)]:[])])if(!seen.has(y)){seen.add(y);words.push(y)}}start=end;levels.push(words.length)}
let fac=[1n];for(let i=1;i<=G+1;i++)fac.push(fac.at(-1)*BigInt(i));let cache=new Map;function nf(x){if(!cache.has(x)){let r=0,f=1n;for(let i=0;i<n;i++){let j=x.charCodeAt(i)-48;r+=j;f*=fac[j]}cache.set(x,[BigInt(r),fac[G+1]/f])}return cache.get(x)}
function pushH(q,ww,gg,sc){let h=new Map;for(let[x,v]of q){if(!v)continue;let[k,w]=nf(x);add(h,x,ww*k*v);add(h,left(x),-sc*v);add(h,right(x),-sc*v);add(h,raise(x),-gg*BigInt(o(x)+1)*v);if(o(x))add(h,lower(x),-gg*v)}return h}
let results=[],residual=[];
for(let i=0;i<2;i++){let sp=specs[i],row=sp.row,qv=qs[i].map(BigInt);if(qv.length!==words.length||JSON.stringify(levels)!==JSON.stringify(row.levels))throw Error('census');let q=new Map(words.map((x,j)=>[x,qv[j]])),J=new Map,sc=BigInt(sp.scale),g=parse(sp.g),om=R(1,2),ww=V(M(om,R(sc)),R(1))[0],gg=M(g,R(sc))[0];let Z=0n,over=0n,j0=0n,jh=0n,jcount=0;
for(let[x,v]of q){let[k,w]=nf(x);Z+=w*v*v;over+=w*v*(q.get(right(x))||0n);add(J,left(x),v);add(J,right(x),-v)}
let Hq=pushH(q,ww,gg,sc),H=0n,Rv=0n,leak=0n,leakN=0;for(let[x,h]of Hq){let[k,w]=nf(x);H+=w*(q.get(x)||0n)*h;Rv+=w*h*h;if(!q.has(x)){leak+=w*h*h;leakN++}}
if(Z!==BigInt(row.Z)||H!==BigInt(row.H)||Rv!==BigInt(row.R)||leak!==BigInt(row.leak)||leakN!==row.leakN)throw Error('full residual mismatch');
let JH=pushH(J,ww,gg,sc);for(let[x,v]of J){if(!v)continue;let[k,w]=nf(x);jcount++;j0+=w*v*v;jh+=w*v*(JH.get(x)||0n)}
residual.push({tag:sp.tag,H:String(H),Rv:String(Rv),leak:String(leak),leakN,all:Hq.size,Junion:J.size,Jcount:jcount});
let U=R(row.U,T),L=R(row.L,T),beta=R(sp.pole,T),mu=R(H,sc*Z),v=R(Rv*Z-H*H,sc*sc*Z*Z),delta=B(beta,U),d2=V(v,sq(delta)),dd=su(d2),dq2=M(R(2),d2),eerr=B(mu,L),Kc=A(R(2),V(M(R(2),sq(g)),om)),Nerr=M(V(R(2),om),A(eerr,M(A(U,Kc),dq2))),Verror=M(R(2),su(A(M(M(R(3,2),om),Nerr),M(B(Kc,L),dq2)))),j0q=R(j0,Z),j1q=B(R(jh,sc*Z),M(L,j0q)),j1max=sq(A(su(j1q),Verror)),j0L=max(Z0,B(j0q,M(R(4),dd))),j0U=min(R(4),A(j0q,M(R(4),dd))),Tq=R(2n*over,Z),TL=max(Z0,B(Tq,M(R(4),dd))),TU=min(R(2),A(Tq,M(R(4),dd))),paramL=V(M(R(2),sq(j0L)),j1max),paramU=V(M(R(2),j0U),delta),curvL=max(Z0,B(TL,paramU)),curvU=B(TU,paramL),ratio=V(paramL,TU),vac=max(Z0,B(R(fac[G+1]*qv[0]*qv[0],Z),dd)),repairFloor=M(R(2),vac);
let ans={tag:sp.tag,Z:String(Z),Jcount:jcount,Junion:J.size,over:String(over),j0:String(j0),jh:String(jh),d2:str(d2),d:str(dd),Nerr:str(Nerr),Verror:str(Verror),qJ0:str(j0q),qJ1Upper:str(j1q),J1Upper:str(j1max),J0:tick(j0L,j0U),T:tick(TL,TU),param:tick(paramL,paramU),curvature:tick(curvL,curvU),reductionLower:String(lo(ratio,T)),positiveLower:C(curvL,Z0)>0n,primary:C(ratio,R(1,20))>=0n,repairCurvature:tick(repairFloor,curvU),repairPass:C(repairFloor,Z0)>0n&&C(B(curvU,repairFloor),R(1,4))<=0n};
if(JSON.stringify(ans)!==JSON.stringify(expected[i]))throw Error('curvature mismatch');
let vacPrior=R(...vacuum.find(r=>r.tag===sp.tag).vacuumForGap.split('/').map(BigInt));if(C(vac,vacPrior)<0n)throw Error('prior vacuum stronger');let priorFloor=M(R(2),vacPrior),flux=tick(V(priorFloor,R(900)),V(curvU,R(900))),priorWidth=B(curvU,priorFloor);
results.push({original:ans,selectedCurvature:tick(priorFloor,curvU),totalFlux:flux,width:tick(priorWidth,priorWidth),poleNonwin:str(B(TL,paramU))}); 
}
return {levels,residual,results};
};console.log(JSON.stringify(run(specs,[q0,q1],expected,vacuum),null,2));
