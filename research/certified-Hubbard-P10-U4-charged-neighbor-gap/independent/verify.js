function audit(weights){
const L=10,full=(1<<20)-1,pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;},U=[],D=[];
function masks(n,k){let a=[];function rec(i,left,m){if(!left){a.push(m);return}for(let j=i;j<=n-left;j++)rec(j+1,left-1,m|(1<<j));}rec(0,k,0);return a.sort((x,y)=>x-y);}
let ups=masks(10,5),downs=masks(10,4),words=[];for(let d of downs)for(let u of ups)words.push(u|d<<10);
let N=words.length,idx=new Int32Array(1<<20).fill(-1);words.forEach((w,i)=>idx[w]=i);
let ys=weights.map(()=>new Float64Array(N)),as=weights.map(()=>new Float64Array(N)),diag=new Int32Array(N),edges=0,seam=0,plus=0,phCheck=0,rev=0,diagPH=0;
function hop(w,a,b){if(!(w>>a&1)||(w>>b&1))throw Error('hop');let s=pc(w&((1<<a)-1)),v=w^(1<<a);s+=pc(v&((1<<b)-1));return [v|(1<<b),s%2?1:-1];}
function phase(w){let e=0;for(let k=0;k<20;k++)if(w>>k&1)e+=k+k%10;return e%2?-1:1;}
for(let i=0;i<N;i++){
let w=words[i],comp=full^w,di=4*pc((w&1023)&(w>>10));diag[i]=di;if(4*pc((comp&1023)&(comp>>10))!==di+4||pc(comp&1023)!==5||pc(comp>>10)!==6)throw Error('PH diag');diagPH++;
for(let t=0;t<weights.length;t++){let z=di*weights[t][i];ys[t][i]+=z;as[t][i]+=z;}
for(let s=0;s<2;s++)for(let k=0;k<L;k++){
let a=s*L+k,b=s*L+((k+1)%L),oa=w>>a&1,ob=w>>b&1;if(oa===ob)continue;let src=oa?a:b,dst=oa?b:a,[v,h]=hop(w,src,dst),j=idx[v];if(j<0||j>=N)throw Error('edge');
let [back,sg]=hop(v,dst,src);if(back!==w||sg!==h)throw Error('Hermitian');rev++;
let [cv,ch]=hop(comp,dst,src);if(cv!==(full^v)||h*phase(v)!==ch*phase(w))throw Error('PH');phCheck++;edges++;if(k===9)seam++;if(h===1)plus++;
for(let t=0;t<weights.length;t++){let q=weights[t][i];ys[t][j]+=h*q;as[t][j]-=q;}
}}
let rows=[];for(let t=0;t<weights.length;t++){let q=weights[t],Z=0n,H=0n,Ha=0n,mi=null,max=0;for(let i=0;i<N;i++){let v=q[i],h=ys[t][i],ha=as[t][i];if(!Number.isSafeInteger(v)||!Number.isSafeInteger(h)||!Number.isSafeInteger(ha))throw Error("int");max=Math.max(max,Math.abs(h),Math.abs(ha));let a=BigInt(v),b=BigInt(ha);Z+=a*a;H+=a*BigInt(h);Ha+=a*b;if(t<2){if(a<=0n)throw Error('positive');if(mi===null||b*mi[1]<mi[0]*a)mi=[b,a];}}
rows.push({kind:["uniform","abs","signedA","signedB"][t],Z:String(Z),H:String(H),Ha:String(Ha),L:mi?.map(String),max});}
return {N,edges,seam,plus,phCheck,diagPH,rev,rows};
}
function arith(rows){
const F=10n**12n,G=10n**15n,fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),interval=a=>[String(fd(a[0]*F,a[1])),String(cd(a[0]*F,a[1]))],bounds=(a,b)=>[interval(a)[0],interval(b)[1]];
let N=318656886519106643432332492972n,H=-1859147086063226894079281255900n,K=10846863927449251677640578563240n,B=-5831999436816n,T=10n**12n,varNum=N*K-H*H,d=B*N-H*T;
if(d<=0n||varNum!==466228002022059246377816889872739280n)throw Error('Temple');let TL=[H*d-varNum*T,N*d],TU=[H,N],L10=[fd(TL[0]*G,TL[1]),G],U10=[cd(TU[0]*G,TU[1]),G];
if(String(L10[0])!=="-5834322635772545"||String(U10[0])!=="-5834322635772544")throw Error('neutral');
let L9=rows[1].L.map(BigInt),U9=[BigInt(rows[2].H),BigInt(rows[2].Z)],U9B=[BigInt(rows[3].H),BigInt(rows[3].Z)];if(U9[0]*U9B[1]>=U9B[0]*U9[1])throw Error('select A');
let minusL=sub(L10,U9),minusU=sub(U10,L9),plusL=sub([4n,1n],minusU),plusU=sub([4n,1n],minusL),gapL=sub(plusL,minusU),gapU=sub(plusU,minusL),w=sub(gapU,gapL),freeGain=sub(gapL,[1487n,1000n]);
return {neutral:[String(L10[0]),String(U10[0])],Temple:{varNum:String(varNum),d:String(d)},L:interval(L9),U:interval(U9),charge:bounds(gapL,gapU),width:interval(w),muMinus:bounds(minusL,minusU),muPlus:bounds(plusL,plusU),freePlus25Conservative:interval(freeGain),centerMargin:interval(sub([2n,1n],minusU))};
}
const fs=require('fs'),read=x=>JSON.parse(fs.readFileSync(x));const r=audit([Array(52920).fill(1e9),...process.argv.slice(2).map(read)]);console.log(JSON.stringify({raw:r,scalar:arith(r.rows)},null,2));