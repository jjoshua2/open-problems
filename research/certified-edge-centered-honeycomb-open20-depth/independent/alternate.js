function audit(F){
 const assert=(p,s)=>{if(!p)throw Error(s)}, pop=x=>{let n=0;while(x){x&=x-1;n++}return n},ce=(x,y)=>x<0n?x/y:(x+y-1n)/y;
 function geometry(L){const e=[],N=5*L*L,site=(i,j,a)=>5*(((i+L)%L)*L+(j+L)%L)+a;
 // Construct by incident original hub, not inserted vertex.
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){
 for(let k=2;k<5;k++)e.push([site(i,j,0),site(i,j,k)]);
 e.push([site(i,j,1),site(i,j,2)],[site(i,j,1),site(i+1,j,3)],[site(i,j,1),site(i,j+1,4)]);
 }
 let d=Array(N).fill(0);for(let [a,b] of e){d[a]++;d[b]++;assert((a%5<2)!==(b%5<2),'bipartite')}
 assert(e.length===6*L*L&&new Set(e.map(a=>a.sort((x,y)=>x-y).join(','))).size===e.length&&d.every((v,i)=>v===(i%5<2?3:2)),'metric');return {N,e,d}
 }
 const q=F.q.flatMap(JSON.parse);assert(q.length===125970&&q.every(x=>Number.isSafeInteger(x)&&x>0),'q');
 // Generate fixed rank by Gosper successor; explicit sign of down hubs.
 let words=[],m=(1<<8)-1;while(m<1<<20){words.push(m);const c=m&-m,r=m+c;m=(((r^m)>>>2)/c|0)|r}
 assert(words.length===q.length,'rank');
 const ix=new Int32Array(1<<20).fill(-1),Q=q.map(BigInt);words.forEach((m,i)=>ix[m]=i);
 let hubmask=0;for(let i=0;i<20;i++)if(i%5<2)hubmask|=1<<i;
 let W=Q.map((q,i)=>pop(words[i]&hubmask)%2?-q:q),norm=W.reduce((s,v)=>s+v*v,0n),z=Array(20).fill(0n);
 const R=JSON.parse(F['rows.json']),d20=R.local,localMap=new Map(d20.map(([a,b],i)=>[[Math.min(a,b),Math.max(a,b)].join(','),i]));
 let Es=Array(d20.length).fill(0n);
 for(let i=0;i<W.length;i++){let p=W[i]*W[i],m=words[i];for(let j=0;j<20;j++)z[j]+=(m&1<<j)?-p:p;
 for(let j=0;j<d20.length;j++){let [a,b]=d20[j],s=!!(m&1<<a),t=!!(m&1<<b);Es[j]+=s===t?p:-p;if(s!==t){let jx=ix[m^(1<<a)^(1<<b)];assert(jx>=0,'flip');if(i<jx)Es[j]+=4n*W[i]*W[jx]}}}
 assert(String(norm)===R.norm&&z.map(String).join()===R.z.join()&&Es.map(String).join()===R.Es.join(),'local exact');
 let rows=[];for(let L of [4,6,8]){let {N,e}=geometry(L),tile=i=>{let c=Math.floor(i/5),x=Math.floor(c/L),y=c%L;return [Math.floor(x/2),Math.floor(y/2),5*(2*(x%2)+y%2)+i%5]},E=0n,int=0,out=0,census=Array(20).fill(0);for(let [a,b] of e){let [x,y,i]=tile(a),[u,v,j]=tile(b);if(x===u&&y===v){const k=localMap.get([Math.min(i,j),Math.max(i,j)].join(','));assert(k!==undefined,'inner');census[k]++;E+=norm*Es[k];int++}else{E+=z[i]*z[j];out++}}
 let den=4n*BigInt(N)*norm*norm,r=R.rows.find(x=>x.L===L),siteUpper=ce(E*10n**12n,den);assert(census.every(x=>x===L*L/4)&&int===r.int&&out===r.out&&String(E)===r.energy&&String(den)===r.den&&String(siteUpper)===r.siteUpper&&String(ce(E*10n**12n,norm*norm))===r.rawTotalUpper,'tile endpoints');
 assert(siteUpper<-405633564523n,'gain');
 rows.push({L,N,int,out,num:String(E),den:String(den),siteUpper:String(siteUpper),coldMargin:String(-423000000000n*400n-siteUpper*400n-9n*693148000000n),nextMargin:String(-423000000000n*5000n-siteUpper*5000n-113n*693148000000n)});
 }
 // Explicit signed rotated row via copy-bipartition, weighted diagonal dominance.
 let depths=[];for(let c of JSON.parse(F['depth.json'])){let n=c.types.length,rank=[],q=c.q.map(BigInt),edges=[];
 for(let i=0;i<n-1;i++){edges.push([i,i+1,1],[i+n,i+1+n,1])}
 for(let i=0;i<n;i++){let deg=c.types[i]-(i>0?1:0)-(i<n-1?1:0);assert(deg===c.ds[i],'outdegree');if(deg)edges.push([i,i+n,-deg])}
 for(let i=0;i<2**(2*n);i++)if(pop(i)===n)rank.push(i);let ridx=new Map(rank.map((s,i)=>[s,i])),lo=null;
 assert(q.length===rank.length&&q.every(x=>x>0n),'depth q');
 let phase=m=>{let b=0;for(let i=0;i<2*n;i++)if(i%n%2===0&&m&1<<i)b++;return b%2?-1n:1n};
 for(let i=0;i<rank.length;i++){let m=rank[i],d=0n;for(let [a,b,w] of edges){let v=BigInt(w);if(((m>>a)^(m>>b))&1){let t=m^(1<<a)^(1<<b),j=ridx.get(t),off=2n*v*phase(t)*phase(m);assert(off<0n,'sign');d-=v*q[i];d+=off*q[j]}else d+=v*q[i]}if(!lo||d*lo[1]<lo[0]*q[i])lo=[d,q[i]]}
 assert(lo.map(String).join()===c.lo.join(),'depth minimum');depths.push({types:c.types,states:rank.length,lo:lo.map(String)})
 }
 assert(BigInt(depths[3].lo[0])*1000n>=-10952n*BigInt(depths[3].lo[1])&&BigInt(depths[4].lo[0])*1000n>=-9952n*BigInt(depths[4].lo[1]),'3 class');
 // Independent lower and upper rational log2 from 24 atanh terms.
 let a=0n,b=1n;for(let j=0;j<24;j++){let d=BigInt(2*j+1)*3n**BigInt(2*j+1);a=a*d+2n*b;b*=d}let tail=4n*49n*3n**48n,hiA=a*tail+3n*b,hiB=b*tail;assert(hiA*1000000n<693148n*hiB&&a*1000000n>693147n*b,'ln2');let cold20=(-423000000000n+466557670852n)*2500n-157n*693148000000n,next20=(-423000000000n+466557670852n)*10000n-629n*693147000000n;assert(cold20>0n&&next20<0n&&rows.every(x=>BigInt(x.coldMargin)>0n&&BigInt(x.nextMargin)<0n),'T bounds');
 return {norm:String(norm),rank:q.length,rows,depths,cold20:String(cold20),next20:String(next20),z:z.map(String),Es:Es.map(String)}
}