function verifyWitness(t,ell){
const k=t.k,M=t.M,R=BigInt(t.R),P=M+1,Q=t.Q.map(BigInt),nph=P**k,str=Array.from({length:k},(_,i)=>P**i),N=1<<k,pc=m=>{let c=0;while(m){m&=m-1;c++}return c},es=[],ix=new Map;
for(let x=0;x<N;x++)for(let y=0;y<N;y++)if(pc(x)===t.u&&pc(y)===t.d){ix.set(x+y*N,es.length);es.push([x,y])}
if(Q.length!==es.length*nph||Q.some(q=>q<=0n)||R!==2n||M!==6)throw Error("witness shape");
if(t.Q.some(x=>typeof x!=="string"||!/^[1-9][0-9]*$/.test(x)))throw Error("positive integer strings");const W=k===3?[80n,40n,80n]:[80n,40n],U=k===3?[458n,-716n,458n]:[458n,-716n],mu=k===3?[-283n,-614n,-283n]:[-283n,-614n],S=200n;
for(let i=0;i<k;i++)if(W[i]<=0n||W[i]*(5n*R-8n)<0n||5n*U[i]-64n*W[i]!==10n*mu[i])throw Error("parameters");
const q=(e,m)=>Q[e*nph+m],modes=(M+2)**k;let count=0,min=null,bad=0,worst=null,loN=null,loD=1n,detail=null;
for(let e=0;e<es.length;e++){let[x,y]=es[e],n=Array.from({length:k},(_,i)=>BigInt((x>>i&1)+(y>>i&1))),D=Array.from({length:k},(_,i)=>BigInt((x>>i&1)*(y>>i&1))),hops=[];for(let i=0;i<k-1;i++){if(((x>>i)^(x>>(i+1)))&1)hops.push(ix.get((x^(3<<i))+y*N));if(((y>>i)^(y>>(i+1)))&1)hops.push(ix.get(x+(y^(3<<i))*N))}
for(let m=0;m<modes;m++){let a=Array.from({length:k},(_,i)=>Math.floor(m/(M+2)**i)%(M+2)),z=a.map(v=>Math.min(v,M)),j=z.reduce((s,t,i)=>s+t*str[i],0),v=q(e,j),margin=R*(-BigInt(ell)+W.reduce((s,w,i)=>s+w*5n*BigInt(a[i])+U[i]*D[i]-mu[i]*n[i],0n))*v;for(let h of hops)margin-=R*100n*q(h,j);for(let i=0;i<k;i++){let coupling=4n*W[i]*n[i],m1=a[i],up=m1<M?q(e,j+str[i]):v*R,down=m1===0?0n:m1<=M?R*BigInt(m1)*q(e,j-str[i]):BigInt(m1)*v;margin-=coupling*(R*up+down)}let down=R*v,rr=margin+BigInt(ell)*down;if(loN===null||rr*loD<loN*down){loN=rr;loD=down;detail={e,a}}count++;if(margin<0n){bad++;if(!worst)worst={a,e,margin:String(margin),v:String(v)}}if(min===null||margin<min)min=margin}}
return{k,u:t.u,d:t.d,ell:String(ell)+"/200",count,min:String(min),bad,worst,lo:[String(loN),String(loD*200n)],detail}
}