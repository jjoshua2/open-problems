function observe(sp,qs){
 const N=sp.N,G=sp.G,row=sp.row,b=23n,last=b**BigInt(N-1),whole=b*last,left=x=>x/b+x%b*last,right=x=>(x*b)%whole+x/last,all=[0n],seen=new Set(all);let front=[0n],levels=[1];
 for(let i=1;i<=G;i++){let next=[];for(let x of front)for(let y of [left(x),right(x),x+1n,...(x%b?[x-1n]:[])])if(!seen.has(y)){seen.add(y);next.push(y)}all.push(...next);front=next;levels.push(all.length)}if(all.length!==qs.length||JSON.stringify(levels)!==JSON.stringify(row.levels))throw Error("BFS");
 let F=[1n];for(let i=1;i<=G+1;i++)F.push(F.at(-1)*BigInt(i));let Z=0n,A=0n,B=0n,C=0n,local=0n,by=Array(4).fill(0n),counts=Array(4).fill(0);
 for(let [i,x]of all.entries()){let y=x,f=1n,s=[],n=0;for(let j=0;j<N;j++){let k=Number(y%b);y/=b;f*=F[k];n+=k;if(k)s.push(j)}let q=BigInt(qs[i]),w=F[G+1]/f*q*q;Z+=w;if(!s.length)continue;C+=w;let nc=0;for(let j=0;j<N;j++)if(s.every(k=>{let d=Math.abs(k-j);return Math.min(d,N-d)<=1}))nc++;
 if(nc>3)throw Error("window");B+=BigInt(nc)*w;by[nc]+=w;counts[nc]++;if(s.every(k=>k===0||k===1||k===N-1)){A+=w;if(!nc)throw Error("window origin");}if(s.includes(0))local+=w;
 }
 if(Z!==BigInt(row.Z)||by.reduce((a,b)=>a+b)!==C)throw Error("norm");
 const T=10n**15n,R=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},ru=(a,b)=>{let x=sqrt(a/b);return x*x*b===a?x:x+1n};
 let h=BigInt(row.H),K=BigInt(row.R),sc=BigInt(sp.scale),V=Z*K-h*h,dist=BigInt(sp.pole)*sc*Z-h*R,delta=ru(V*R*R*T*T,dist*dist);if(V<0n||dist<=0n)throw Error("pole");
 // use 1e30 for sharp angle to avoid inflation when delta² below 1e-15; compute actual directly.
 const S=10n**30n;delta=ru(V*R*R*S*S,dist*dist);
 function effect(x,den,rangeNum,rangeDen=1n){let e=ce(delta*rangeNum,rangeDen);return[fl(x*S,den)-e,ce(x*S,den)+e]}
 function event(x){let old=effect(x,Z,1n),pr=[fl(x*S,Z),ce(x*S,Z)],d2=ce(delta*delta,S),f=S-d2;if(d2>pr[0]||d2>S-pr[1])return {old,sharp:[old[0]<0n?0n:old[0],old[1]>S?S:old[1]]};let l=sqrt(pr[0]*f)-ru((S-pr[0])*d2,1n),u=ru(pr[1]*f,1n)+ru((S-pr[1])*d2,1n),a=[l<0n?0n:fl(l*l,S),u>S?S:ce(u*u,S)];return {old,sharp:[a[0]>old[0]?a[0]:old[0],a[1]<old[1]?a[1]:old[1]]}}
 let aa=event(A),cc=event(C),bb=effect(B,BigInt(N)*Z,3n,BigInt(N)),cond=(a,c)=>[fl(a[0]*S,c[1]),ce(a[1]*S,c[0])],ac=cond(aa.sharp,cc.sharp),bc=cond(bb,cc.sharp);
 let signed=effect(BigInt(N)*A-2n*B,BigInt(N)*Z,BigInt(N+4),BigInt(N)),standard=[aa.old[0]-2n*bb[1],aa.old[1]-2n*bb[0]],sharpDiff=[aa.sharp[0]-2n*bb[1],aa.sharp[1]-2n*bb[0]],ratio=[fl(aa.sharp[0]*S,bb[1]),ce(aa.sharp[1]*S,bb[0])];
 return JSON.parse(JSON.stringify({tag:sp.tag,Z,A,B,C,local,by,counts,V,dist,delta,aa,bb,cc,ac,bc,signed,standard,sharpDiff,ratio},(_,v)=>typeof v==="bigint"?String(v):v))}

const fs=require("fs"),[sp,w,s]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")));console.log(JSON.stringify(sp.filter(x=>x.N===32).map(x=>observe(x,x.group===0?w:s)),null,2));
