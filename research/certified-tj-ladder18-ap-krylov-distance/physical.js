function physical(L,oldOb,exactRows,cert,extended,high,oldCert){
const S=10n**12n,D=48000000000n,U=BigInt(exactRows.at(-1).upper12),diag=L.diag.map(BigInt),d=L.d,fl=(a,b)=>a>=0n?a/b:(a-b+1n)/b;
let r=[];for(let z of [...extended,high]){let q=z.weights.map(BigInt),lam=BigInt(z.lambda),low=null,ld=1n;for(let i=0;i<q.length;i++){if(q[i]<=0n)throw Error('weight');let n=(-diag[i]-D*lam*BigInt(d[i]>=3))*q[i]-D*L.hops[i].reduce((s,j)=>s+q[j],0n),den=D*q[i];if(low===null||n*ld<low*den){low=n;ld=den}}let f=fl(low*S,ld),gap=f-U;let lower=gap>0n?gap/(-lam):0n;if(String(f)!==z.floor12||String(lower)!==z.lower12)throw Error('tilt replay');r.push({lambda:z.lambda,floor12:String(f),lower12:String(lower),Tmax12:String(gap>0n?gap/15n:0n)})}
let sel=d.map(x=>x<=2),B=0;for(let i=0;i<sel.length;i++)if(sel[i]){let n=0;for(let j of L.hops[i])if(!sel[j])n+=L.hops[j].filter(k=>sel[k]).length;B=Math.max(B,n)}
let near=BigInt(oldOb.lower12),schur=exactRows.map(x=>{let g=near-BigInt(x.upper12);return{sub:x.sub,positive:g>0n,lower12:String(g>0n?g*g*S/(BigInt(B)*S*S+g*g):0n)}}),best=r.reduce((s,x)=>BigInt(x.lower12)>BigInt(s.lower12)?x:s,r[0]),tail=cert.tails.map(x=>({...x}));tail.find(x=>x.k===3).lower12=String([BigInt(best.lower12),BigInt(schur.at(-1).lower12)].reduce((a,b)=>a>b?a:b));
let p=1n,q=1n;for(let k=1n;k<=70n;k++){p=p*k+15n**k;q*=k}if(p<=1969110n*q)throw Error('entropy');
let thermal=[];for(let [tn,td]of [[0n,1n],[1n,200n],[1n,100n],[14n,1000n],[15n,1000n],[151n,10000n],[152n,10000n]]){let best=0n,lam=0;for(let x of r){let g=(BigInt(x.floor12)-U)*td-15n*tn*S,z=g>0n?g/(BigInt(-x.lambda)*td):0n;if(z>best){best=z;lam=x.lambda}}thermal.push({T:tn+'/'+td,lower12:String(best),lambda:lam})}
let old=oldCert.rows.find(x=>x.name==='d>=2'&&x.type==='lower'),T2=[];for(let [tn,td]of [[0n,1n],[125n,1000n],[14n,100n],[149n,1000n],[15n,100n]]){let g=(BigInt(old.floor12)-U)*td-15n*tn*S;T2.push({T:tn+'/'+td,lower12:String(g>0n?g/(8n*td):0n)})}
return {extendedRows:r,schur,B,tail,mean:cert.mean,thermal,T2};
}
module.exports=physical;
