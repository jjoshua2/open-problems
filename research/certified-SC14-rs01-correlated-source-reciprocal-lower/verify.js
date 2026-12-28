function lower(p,rows,upperRows){
const S=10n**30n,T=10n**12n,F=10n**18n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},ru=(a,b)=>{let x=sqrt(a/b);return x*x*b===a?x:x+1n},key=(v)=>v.join(","),ix=new Map(p.orb.map((v,i)=>[key(v),i])),O=p.orb.length,mask=new Map(p.states.map((x,i)=>[x,BigInt(p.q[i])])),N=p.q.reduce((s,x)=>s+BigInt(x)**2n,0n),Uq=1496620532959661n,L=1496530000000000n,B=1615000000000000n,pFloor=fl((B-Uq)*S,B-L);
 if(N!==BigInt(p.N)||Uq!==BigInt(p.interval12[1])||pFloor<=0n||pFloor>=S)throw Error("prior");
 function map(a){let v=a.map(o=>{let j=ix.get(key(o.v));if(j===undefined)throw Error("orb");return j+o.s*O}),inv=0;for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(v[i]>v[j])inv++;return [String(v.reduce((s,x)=>s|1n<<BigInt(x),0n)),inv%2?-1n:1n]}
 let out=[];for(let x of rows.fixed){let ref=rows.rows.find(y=>y.r10===1&&y.spin===x.spin&&y.q.join()===x.q.join()),h=x.w.find(([a,v])=>a.every(o=>o.k<=1)),[hf,hsg]=map(h[0]);if(hf!==p.states[0]||BigInt(h[1])!==BigInt(x.hfOverlap))throw Error("HF order");let sum=0n,nw=0n,found=0;for(let[a,v]of x.w){let [m,sg]=map(a),c=BigInt(v)*sg*hsg;if(mask.has(m)){sum+=c*mask.get(m);found++}nw+=c*c}if(nw!==BigInt(x.nw)||sum<=0n)throw Error("w");let ort=nw*N-sum*sum;if(ort<0n)throw Error("orth");let signal= sum*sqrt(pFloor*S)-ru(ort*(S-pFloor)*S,1n);if(signal<=0n)throw Error("signal");
 // signal = lower numerator*scale; overlap²≥signal²/(N*scale²), H−L form denominator updated from prior exact L1496.51.
 let [a,b]=ref.den.split("/").map(BigInt),nf=BigInt(x.nf),denN=50n*a-nf*b,denD=50n*b;if(denN<=0n)throw Error("den");
 let chi=fl(2n*signal*signal*denD,14n*N*S*denN),Wlo=fl(signal*signal,N*nf*S),q2=BigInt(x.q.reduce((z,v)=>z+v*v,0)),kU=130773167904674000000000000000000n,J=fl(2n*Wlo*Wlo,14n*14n*kU*q2); // Wlo raw ||Og||², /N for S, fsum denominator Nκ
 let old=BigInt(ref.chi)*10n**12n,prevU=BigInt(upperRows.find(y=>y.h.q.join()===x.q.join()&&y.h.spin===x.spin).result.upper),gain=fl((chi-old)*1000000n,old),width=fl((chi-old)*1000000n,prevU-old),oldU=BigInt(ref.sectorUpper)*10n**12n,widthAudited=fl((chi-old)*1000000n,oldU-old),freeU=BigInt(ref.free[1])*10n**12n,ratio=fl(chi*S,freeU);
 let triangle=sum*S-ru(2n*nw*N*(S-pFloor)*S,1n),tri=triangle>0n?fl(2n*triangle*triangle*denD,14n*N*S*denN):0n;
 out.push({q:x.q,spin:x.spin,found,sum,nw,ort,signal,denN,denD,chi,Wlo,J,old,oldU,prevU,gain,width,widthAudited,ratio,tri});}
return JSON.parse(JSON.stringify({N,Uq,L,B,pFloor,out},(_,v)=>typeof v==="bigint"?String(v):v))
}
const fs=require("fs");console.log(JSON.stringify(lower(...process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")))),null,2));
