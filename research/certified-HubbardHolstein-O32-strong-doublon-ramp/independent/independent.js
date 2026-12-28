const fs=require('fs'); const [tiltRows,tiltFinal,rampRows]=process.argv.slice(2).map(p=>fs.readFileSync(p,'utf8')); const run=(tiltRows,tiltFinal,rampRows)=>{
const T=10n**12n,F=10n**18n,U=-194921700806017n,K=-40032775800971n, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b), min=(a,b)=>a<b?a:b;
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};let sectors=0,states=0,links=0,groups=0,coverCount=0;
const windows=JSON.parse(tiltRows),final=JSON.parse(tiltFinal),expected=JSON.parse(rampRows);
const get=(kap,k,ell)=>BigInt(windows.find(z=>z.kap===kap&&z.k===k&&z.ell===ell).L);
for(let block of windows){let {kap,k,ell}=block, loAll=null, groupSet=new Set,full=0;
for(let r of block.rr){let key=r.p+','+r.q;if(groupSet.has(key))throw Error('sector duplicate');groupSet.add(key);
let W=[];for(let a=0;a<1<<ell;a++)for(let b=0;b<1<<ell;b++)if(pc(a)===r.p&&pc(b)===r.q)W.push(a+(b<<ell));
let idx=new Map(W.map((w,i)=>[w,i])),Q=r.qv.map(BigInt),hop=40n*BigInt(k===1?1:k),u=BigInt(kap-54)*BigInt(k===1?1:k-1),den=40n*BigInt(k===1?1:k*(k-1));if(W.length!==r.n||Q.length!==W.length||Q.some(x=>x<=0n))throw Error('census');
let vals=W.map((w,i)=>u*BigInt(4*pc((w&((1<<ell)-1))&(w>>ell))-2*(r.p+r.q)+ell)*Q[i]),adj=0;
// Literal CAR on undirected physical bonds; apply both ordered creation/annihilation maps.
for(let i=0;i<W.length;i++)for(let s=0;s<2;s++)for(let x=0;x<ell-1;x++)for(let dir of [0,1]){let a=s*ell+x+dir,b=s*ell+x+1-dir,w=W[i];if(!(w>>a&1)||(w>>b&1))continue;let wa=w^(1<<a),sign=(-1)**(pc(w&((1<<a)-1))+pc(wa&((1<<b)-1)));if(sign!==1)throw Error('CAR');let j=idx.get(wa^(1<<b));if(j===undefined)throw Error('link');vals[i]-=hop*Q[j];adj++}
let j=0;for(let i=1;i<W.length;i++)if(vals[i]*Q[j]<vals[j]*Q[i])j=i;let L=floor(vals[j]*T,Q[j]*den);if(L!==BigInt(r.L)||adj!==r.links||vals[j]*BigInt(r.lo[1])!==BigInt(r.lo[0])*Q[j])throw Error('row');
loAll=loAll===null?L:min(loAll,L);sectors++;states+=W.length;links+=adj;full+=W.length;
}if(groupSet.size!==(ell+1)**2||full!==4**ell||loAll!==BigInt(block.L))throw Error('group');groups++;
}
let final2=[];for(let f of final){let {kap,k}=f, counts=new Map,site=Array(32).fill(0),bond=Array(31).fill(0);
for(let s=1-k;s<=31;s++){let a=Math.max(0,s),b=Math.min(31,s+k-1),ell=b-a+1;counts.set(ell,(counts.get(ell)||0)+1);for(let i=a;i<=b;i++)site[i]++;for(let i=a;i<b;i++)bond[i]++}
if(site.some(x=>x!==k)||bond.some(x=>x!==k-1))throw Error('coverage');coverCount+=site.length+bond.length;
let const0=BigInt(kap-54)*8n*T/10n-1024n*T/10n,L=const0;for(let [ell,n]of counts)L+=BigInt(n)*get(kap,k,ell);
let n=Math.floor(32/k),rem=32%k,disL=const0+BigInt(n)*get(kap,1,k)+(rem?get(kap,1,rem):0n)-2n*T*BigInt(n+(rem?1:0)-1),D=floor((L-U)*10n,BigInt(kap)),disD=floor((disL-U)*10n,BigInt(kap));
for(let [name,v]of Object.entries({L,D,disL,disD,gain:D-9766395328160n}))if(v!==BigInt(f[name]))throw Error('final '+name);
final2.push({...f,gainVsStronger:String(D-9824968359808n)});
}
// Rational Machin with directed 10^60 grid, enough for exact floor of open kinetic.
const S=10n**60n;function atanInv(q){let l=0n,h=0n;for(let j=0;j<100;j++){let d=BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1),a=floor(S,d),b=ceil(S,d);if(j%2){l-=b;h-=a}else{l+=a;h+=b}}return [l,h+ceil(S,201n*BigInt(q)**201n)]}
let a=atanInv(5),b=atanInv(239),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]], x=[floor(pi[0],66n),ceil(pi[1],66n)];let fact=[1n];for(let i=1;i<50;i++)fact[i]=fact[i-1]*BigInt(i);
let sl=0n,sh=0n;for(let j=0;j<10;j++){let m=BigInt(2*j+1),d=S**(m-1n)*fact[2*j+1],lo=floor(x[0]**m,d),hi=ceil(x[1]**m,d);if(j%2){sl-=hi;sh-=lo}else{sl+=lo;sh+=hi}}sh+=ceil(x[1]**21n,S**20n*fact[21]);
let kineticLo=2n*T-ceil(2n*S*T,sl),kineticHi=2n*T-floor(2n*S*T,sh);if(kineticLo!==K||kineticHi!==K+1n)throw Error('K');
function ramp(D0){let rows=Array(16),p=F,pg=F;
for(let k=15;k>=0;k--){let A=K-1024n*T/10n-54n*T*BigInt(k)/10n,d=A-U,B=4n*BigInt(31-2*k)*BigInt(2*k+1),Bg=4n*BigInt(32-2*k)*BigInt(2*k+2),mean=min(F,ceil((16n*T-D0)*F,BigInt(16-k)*T)),direct=F,generic=F;
if(d>0n){let B0=B*T*T,B1=Bg*T*T;direct=F-floor(F*d*d,B0+d*d);generic=F-floor(F*d*d,B1+d*d);p=min(mean,p-floor(p*d*d,B0+d*d));pg=min(mean,pg-floor(pg*d*d,B1+d*d))}else{p=min(p,mean);pg=min(pg,mean)}
rows[k]={k,A:String(A),delta:String(d),B:String(B),Bg:String(Bg),mean:String(mean),direct:String(direct),generic:String(generic),rec:String(p),recGeneric:String(pg),bestDirect:String(min(mean,direct))}}
let meanL=rows.reduce((s,r)=>s+F-BigInt(r.rec),0n),meanG=rows.reduce((s,r)=>s+F-BigInt(r.recGeneric),0n),meanDirect=rows.reduce((s,r)=>s+F-BigInt(r.bestDirect),0n);return {F:String(F),rows,meanL:String(meanL),meanG:String(meanG),meanDirect:String(meanDirect)}}
let original=ramp(9766395328160n),stronger=ramp(9824968359808n);if(JSON.stringify(original)!==JSON.stringify(expected))throw Error('ramp rows');
let r=stronger.rows[3],p=BigInt(r.rec),d=BigInt(r.bestDirect),g=BigInt(r.recGeneric);if(d*(F-p)<2n*p*(F-d)||p<=F/100n||g*(F-p)>=2n*p*(F-g))throw Error('gate');
let toy=[];for(let L of [2,4,6,8]){let mask=(1<<L)-1,words=[];for(let a=0;a<=mask;a++)if(pc(a)===L/2)for(let b=0;b<=mask;b++)if(pc(b)===L/2)words.push(a+(b<<L));let r=Array(L/2).fill(0),c=Array(L/2).fill(0),n=0;
for(let w of words){let a=w&mask,b=w>>L,k=pc(a&b),up=0,dn=0;for(let s=0;s<2;s++)for(let i=0;i<L-1;i++)for(let dir of [0,1]){let x=s*L+i+dir,y=s*L+i+1-dir;if(!(w>>x&1)||(w>>y&1))continue;let wa=w^(1<<x),sg=(-1)**(pc(w&((1<<x)-1))+pc(wa&((1<<y)-1)));if(sg!==1)throw Error('toy CAR');let z=wa^(1<<y),dk=pc((z&mask)&(z>>L))-k;if(Math.abs(dk)>1)throw Error('rank');if(dk===1)up++;if(dk===-1)dn++;n++}
if(k<L/2)r[k]=Math.max(r[k],up);if(k>0)c[k-1]=Math.max(c[k-1],dn);
}for(let k=0;k<L/2;k++)if(r[k]>2*(L-2*k-1)||c[k]>2*(2*k+1))throw Error('toy bound');toy.push({L,words:words.length,links:n,maxUp:r,maxDown:c})}
return {toy,sectors,states,links,groups,coverCount,kinetic:[String(kineticLo),String(kineticHi)],final2,original,stronger,oddsDirect:Number(d*(F-p))/Number(p*(F-d)),oddsGeneric:Number(g*(F-p))/Number(p*(F-g))};
}; console.log(JSON.stringify(run(tiltRows,tiltFinal,rampRows),null,2));
