
function audit(raw) {
 const assert=(x,msg)=>{if(!x)throw Error(msg)}, S=10n**12n, P=10n**8n;
 const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const occ=Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===4);
 const states=occ.flatMap(up=>occ.map(dn=>up|(dn<<8))), index=new Map(states.map((x,i)=>[x,i]));
 assert(states.length===4900,"size"); let edges=[], d=[], c=[], deg=Array(4900).fill(0),Q=[raw.q6,raw.q8,raw.ph1].map(x=>x.map(BigInt));
 assert(Q[0].length===4900&&Q[1].length===4900&&Q[2].length===44100,"witness length");
 for(let j=0;j<states.length;j++){let x=states[j];d.push(pop((x&255)&(x>>8)));c.push(Array.from({length:8},(_,i)=>BigInt(((x>>i)&1)+((x>>(i+8))&1)-1)));assert(c[j].reduce((a,b)=>a+b,0n)===0n&&c[j].reduce((a,b)=>a+b*b,0n)===2n*BigInt(d[j]),"charge");
 for(let block=0;block<2;block++)for(let site=0;site<7;site++)for(let flip=0;flip<2;flip++){
 let from=8*block+site+flip,to=8*block+site+(1-flip);if(!(x&(1<<from))||(x&(1<<to)))continue;
 let y=x^(1<<from),p=pop(x&((1<<from)-1))+pop(y&((1<<to)-1));assert(p%2===0,"CAR");y|=1<<to;let k=index.get(y);assert(k!==undefined,"target");deg[j]++;if(j<k)edges.push([j,k]);
 }}
 assert(edges.length===19600&&deg.reduce((a,b)=>a+b,0)===39200,"edges");
 let electronic=[];
 for(let i=0;i<2;i++){let u=i?8n:6n,L=i?-2420831400038n:-3103863037102n,q=Q[i];assert(q.every(x=>x>0n),"positive");let h=q.map((v,j)=>u*BigInt(d[j])*v);
 for(let [j,k] of edges){h[j]-=q[k];h[k]-=q[j]}let Z=q.reduce((a,b)=>a+b*b,0n),H=0n,min=null;for(let j=0;j<q.length;j++){let r=S*h[j]-L*q[j]; assert(r>=0n,"negative PSD row");if(min===null||min>r)min=r;H+=h[j]*q[j]}electronic.push({Z,H,min,L,Uceil:H*S/Z});}
 function one(q){let Z=0n,H=0n,dark=0n;for(let j=0;j<4900;j++){let b=9*j,ss=0n;for(let m=0;m<9;m++){let x=q[b+m];Z+=x*x;H+=(32n*BigInt(d[j])+BigInt(m!==0))*x*x;if(m){ss+=x;dark+=x*x;H+=4n*c[j][m-1]*x*q[b]}}assert(ss===0n,"one uniform");}for(let [j,k] of edges)for(let m=0;m<9;m++)H-=8n*q[9*j+m]*q[9*k+m];return {Z,H,dark,U:(H-32n*Z)*S/(4n*Z)}}
 let q=Q[2],oneR=one(q),simple=one(Q[1].flatMap((v,j)=>[1000000n*v,...c[j].map(t=>-57216n*t*v)]));
 // Distinct representation: symmetric full ordered tensor of two photon amplitudes x_ab. 
 // Factorial weighted 2! normalization equals sum over all ordered a,b.
 let X=[],K=0n,Z2=0n,H2=0n;
 for(let j=0;j<4900;j++){let b=9*j,scale=592515n/(8n*BigInt(d[j])+3n);assert(scale*(8n*BigInt(d[j])+3n)===592515n,"denom");let t=Array(64);for(let a=0;a<8;a++){let sum=0n;for(let m=0;m<8;m++){let k=8*a+m,cross=c[j][a]*q[b+m+1]+c[j][m]*q[b+a+1],v=-scale*cross;t[k]=v;sum+=v;Z2+=v*v;H2+=(32n*BigInt(d[j])+2n)*v*v;K+=2n*v*cross}assert(sum===0n,"two uniform annihilation");}X.push(t)}
 for(let [j,k] of edges)for(let m=0;m<64;m++)H2-=8n*X[j][m]*X[k][m];
 let Z0=2n*oneR.Z,H0=2n*oneR.H,b=1030318n,Z=Z0*S*S+Z2*b*b,H=H0*S*S+2n*K*S*b+H2*b*b,L=electronic[0].L-8n*S,A=electronic[1].L-8n*S,U=(H-32n*Z)*S/(4n*Z);
 assert(L<=U&&U<oneR.U&&oneR.U<simple.U&&simple.U<A,"comparison");
 // Instead of explicit square roots, compare exact squares of positive margin at p:
 // e=(A*(1-p)+L*p-U), cross^2=2*d*p*(1-p). d=4 or (A-L)/(2*S).
 let rows=[];for(let strong of [false,true])for(let k of strong?[36245n,36246n]:[3183n,3184n]){
 let margin=(P-k)*A+k*L-P*U, cross2=(strong?(A-L)*S:8n*S*S)*k*(P-k), sq=margin*margin-cross2, derivative=!strong||4n*(A-L)*(P-k)>=S*k;
 assert(derivative,"derivative");rows.push({strong,k,margin,cross2,sq,pass:margin>0n&&sq>0n});}
 return {electronic,one:oneR,simple,Z0,H0,Z2,H2,K,Z,H,L,A,U,width:U-L,rows,edges:edges.length,directed:deg.reduce((a,b)=>a+b,0),darkTensorRows:4900*8};
}

const fs=require('fs');const inputs=Object.fromEntries(['q6','q8','ph1'].map((n,i)=>[n,JSON.parse(fs.readFileSync(process.argv[i+2],'utf8'))]));console.log(JSON.stringify(audit(inputs),(_,v)=>typeof v==='bigint'?String(v):v,2));
