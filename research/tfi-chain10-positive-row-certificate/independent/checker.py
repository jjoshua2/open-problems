function independent(source,qraw,words){
 let src=typeof source==="string"?JSON.parse(source):source;
 if(src.model!=="TFIsing"||src.lattice!=="chain"||src.n_sites!==10||src.boundary!=="O"||src.params.h!==1||src.instance_id!=="TFIsing/chain_10_O_1")throw Error('literal source');
 const L=10,N=1024,q=qraw.map(BigInt),B=Array.from({length:9},(_,i)=>[i,i+1]),spin=Array.from({length:N},(_,w)=>Array.from({length:L},(_,i)=>w>>i&1?-1:1));
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t}return a||1n},rat=(a,b)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],sub=(x,y)=>rat(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),add=(x,y)=>rat(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),str=x=>x.join('/');
 const positive=v=>{if(v.length!==N||v.some(a=>a<=0n))throw Error('nonpositive q')},geometry=b=>{if(b.length!==9||b.some((x,i)=>x[0]!==i||x[1]!==i+1))throw Error('wrong geometry')};
 positive(q);geometry(B);
 let z=0;let bad=q.slice();bad[17]=0n;try{positive(bad)}catch(e){if(e.message==='nonpositive q')z++}try{geometry([...B,[9,0]])}catch(e){if(e.message==='wrong geometry')z++}if(z!==2)throw Error('malformed guard');
 // Frozen native binary64 exact rounding: all positive finite, maximum, ties away
 function bin64(w){let a=BigInt('0x'+w),sign=a>>63n,e=Number(a>>52n&2047n),mant=a&((1n<<52n)-1n);if(sign||e===2047)throw Error('native');if(!e){if(!mant)throw Error('zero');e=1}else mant+=1n<<52n;let shift=e-1023-52;return shift>=0?[mant<<BigInt(shift),1n]:[mant,1n<<BigInt(-shift)]}
 let v=words.map(bin64),m=v.reduce((a,b)=>cmp(a,b)>=0n?a:b);for(let i=0;i<N;i++){let a=10n**14n*v[i][0]*m[1],b=v[i][1]*m[0],rounded=(2n*a+b)/(2n*b);if(q[i]!==rounded)throw Error('native quantization')}
 // Literal explicit spin products on each bond; all undirected flips visited once via spin labels.
 let diag=spin.map(s=>-B.reduce((sum,[a,b])=>sum+s[a]*s[b],0)),r=diag.map((d,i)=>BigInt(d)*q[i]);let edges=0,h=diag.reduce((t,d,i)=>t+BigInt(d)*q[i]*q[i],0n);
 for(let s=0;s<N;s++)for(let i=0;i<L;i++)if(spin[s][i]===1){let t=s+(1<<i);if(spin[t][i]!==-1||spin[s].some((x,k)=>k!==i&&x!==spin[t][k]))throw Error('flip');r[s]-=q[t];r[t]-=q[s];h-=2n*q[s]*q[t];edges++}
 let n=q.reduce((a,b)=>a+b*b,0n),h2=q.reduce((a,b,i)=>a+b*r[i],0n);if(h!==h2||edges!==5120)throw Error('moment');
 let mi=0;for(let i=1;i<N;i++)if(r[i]*q[mi]<r[mi]*q[i])mi=i;let lower=rat(r[mi],q[mi]),upper=rat(h,n),width=sub(upper,lower);if(r.some((ri,i)=>ri*lower[1]<q[i]*lower[0])||cmp(width,[0n,1n])<0n)throw Error('row all');
 // binary32 rational neighbors and strict midpoint bins: no floating comparisons in proof
 function bin32(bits){let sign=bits>>>31?-1n:1n,e=(bits>>>23)&255,v=BigInt(bits&0x7fffff);if(e===255)throw Error('not finite');if(!e)e=1;else v+=1n<<23n;let shift=e-127-23;return shift>=0?rat(sign*(v<<BigInt(shift)),1n):rat(sign*v,1n<<BigInt(-shift))}
 function bin(bits,lo,hi){let a=add(bin32(bits+1),bin32(bits)),b=add(bin32(bits-1),bin32(bits)),l=rat(a[0],2n*a[1]),u=rat(b[0],2n*b[1]);if(cmp(lo,l)<=0n||cmp(hi,u)>=0n)throw Error('midpoint');return{bits:'0x'+bits.toString(16),bounds:[str(l),str(u)]}}
 let total=bin(0xc1461a95,lower,upper),site=bin(0xbf9e7bab,rat(lower[0],10n*lower[1]),rat(upper[0],10n*upper[1])),old=rat(-3485079609296081n,281474976710656n);
 return{rows:N,bonds:B.length,undirected:edges,directed:2*edges,N:String(n),H:String(h),min_row:mi,lower:str(lower),upper:str(upper),width:str(width),q_min:String(q.reduce((a,b)=>a<b?a:b)),q_max:String(q.reduce((a,b)=>a>b?a:b)),nativeScaling:true,malformedRejected:z,primary:cmp(width,[1n,10n**8n])<=0n,stretch:cmp(width,[1n,10n**12n])<=0n,total,site,oldLower:str(old),oldStronger:cmp(old,lower)>0n};
}
