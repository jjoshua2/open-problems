function poly(row,cert){
 const F=10n**30n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=x=>{if(!x)return 0n;let z=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(z+x/z)/2n;if(y>=z)return z;z=y}},ru=(a,b)=>{let z=sqrt(a/b);return z*z*b===a?z:z+1n},pop=x=>{let k=0;for(;x;x&=x-1)k++;return k},words=Array.from({length:65536},(_,x)=>x).filter(x=>pop(x)===5),idx=new Map(words.map((x,i)=>[x,i])),edges=[];let mask=0;
 for(let i=0;i<16;i++){let a=i%4,b=i>>2;edges.push([i,(a+1)%4+4*b],[i,a+4*((b+1)%4)]);if((a+b)%2===0)mask|=1<<i}
 let q=row.q0.map(x=>x.map(BigInt)),DD=words.map(x=>2*pop(x&mask)-5),N=0n,H=0n,HH=0n,W=0n,K=0n,m2=0n,links=0;
 for(let i=0;i<words.length;i++){let x=words[i],a=q[i],n=a[0]**2n+a[1]**2n;N+=n;W+=n*BigInt(DD[i]**2);let k=[0n,0n],v=[0n,0n],w=0;for(let [u,z]of edges){w+=(x>>u&1)*(x>>z&1);if((x>>u^x>>z)&1){let j=idx.get(x^(1<<u)^(1<<z)),lo=Math.min(u,z),hi=Math.max(u,z),sg=pop(x&((1<<hi)-(1<<(lo+1))))%2?1n:-1n,d=BigInt(DD[j]-DD[i]);if(d*d!==4n)throw Error("D hop");for(let c=0;c<2;c++){k[c]+=sg*q[j][c];v[c]+=sg*d*q[j][c]}links++}}
 K+=a[0]*k[0]+a[1]*k[1];m2+=v[0]**2n+v[1]**2n;let h=k.map((z,c)=>160n*z+BigInt(row.v===10?1600:16)*BigInt(w)*a[c]);H+=a[0]*h[0]+a[1]*h[1];HH+=h[0]**2n+h[1]**2n}
 if(N!==BigInt(row.NN[0])||H!==BigInt(row.HH[0])||HH!==BigInt(row.KK[0])||W!==BigInt(row.D2))throw Error("anchor");
 let [L0,U0,L1,,gate]=cert.bounds.map(BigInt),V=N*HH-H*H,dist=L1*160n*N-H*T,delta=ru(V*T*T*F*F,dist*dist);if(dist<=0n||V<0n)throw Error("pole");
 let d=(row.v===10?L1:gate)-U0,U=(row.v===10?62n*T:125n*T/10n)-L0;
 let it=(x,cap)=>[fl(x*F,N)-BigInt(cap)*delta,ce(x*F,N)+BigInt(cap)*delta],W0=it(W,25),M1=it(-2n*K,48),M2=it(m2,576),mid=a=>(a[0]+a[1])/2n,w=mid(W0),a=mid(M1),b=mid(M2);
 let b0=fl((b*T-d*a)*T,a*T-d*w);
 let a0=fl((U*a-b*T)*T,U*w-a*T);if(a0<=0n||b0<=0n||d>=b0||b0>=U||a0<=d||a0>=U)throw Error("proposal supports");
 function evalP(e,z,upper){let aa=upper?W0[1]:W0[0],bb=upper?M1[0]:M1[1],cc=upper?M2[1]:M2[0],num=cc*T*T-(2n*z+e)*bb*T+(z*z+2n*e*z)*aa,den=e*z*z;return (upper?ce:fl)(num*T,8n*den);}
 let qhi=evalP(d,b0,true),plo=evalP(U,a0,false),jensen=fl(W0[0]**2n,8n*M1[1]),cold=ce(W0[1]*T,8n*d),oldU=(row.v===10?3189455927768371n:321413454367018n)*10n**15n,oldL=(row.v===10?3072145469083389n:135046672482700n)*10n**15n,bestL=[oldL,plo,jensen].reduce((a,b)=>a>b?a:b),bestU=[oldU,qhi,cold].reduce((a,b)=>a<b?a:b),uGain=fl((oldU-bestU)*1000000n,oldU),widthGain=fl(((oldU-oldL)-(bestU-bestL))*1000000n,oldU-oldL);
 return JSON.parse(JSON.stringify({v:row.v,N,H,HH,W,K,m2,links,delta,d,U,W0,M1,M2,a0,b0,qhi,plo,jensen,cold,oldL,oldU,bestL,bestU,uGain,widthGain},(_,v)=>typeof v==="bigint"?String(v):v))
}
const fs=require("fs"),a=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8"))),c=a.pop().out;console.log(JSON.stringify(a.map(x=>poly(x,c.find(y=>y.v===x.v))),null,2));
