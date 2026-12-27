function alternate(trial){
 const assert=(x,m)=>{if(!x)throw Error(m)},bits=Array.from({length:36},(_,i)=>1n<<BigInt(i)),pop=m=>{let c=0;for(;m;m&=m-1n)c++;return c},plus=(a,b)=>((a%6+b%6)%6)+6*(((a/6|0)+(b/6|0))%6),minus=(a,b)=>((a%6-b%6+6)%6)+6*(((a/6|0)-(b/6|0)+6)%6),co=[2,1,-1,-2,-1,1],w=a=>co[a%6]+co[a/6|0],E=Array.from({length:36},(_,i)=>-w(i));
 let edges=new Set,wrap=0;for(let j=0;j<36;j++)for(let r of [1,6]){let a=plus(j,r);edges.add([j,a].sort((x,y)=>x-y).join(','));if((r===1&&j%6===5)||(r===6&&(j/6|0)===5))wrap++}assert(edges.size===72,'edges');
 let neg=E.map((e,i)=>[e,i]).filter(x=>x[0]<0),hist=E.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{});assert(neg.length===13&&neg.reduce((s,x)=>s+x[0],0)===-28&&neg.reduce((s,x)=>plus(s,x[1]),0)===0,'free');
 const D=BigInt(trial.V.split('/')[1]),S=36n*D,qq=new Map(trial.basis.map((m,i)=>[BigInt(m),BigInt(trial.q[i])])),out=new Map,add=(map,m,c)=>map.set(m,(map.get(m)||0n)+c);assert(qq.size===543&&trial.q.length===543&&trial.q.every(Number.isSafeInteger),'inputs');
 let N=0n,links=0,raw=0,diagK=0n,diagW=0n;
 function car(m,x,create){let bit=bits[x],occupied=!!(m&bit);if(occupied===create)return null;return [m^bit,pop(m&(bit-1n))%2?-1n:1n]}
 for(let [m,q]of qq){
 let occ=Array.from({length:36},(_,i)=>i).filter(i=>m&bits[i]);assert(occ.length===13&&occ.reduce(plus,0)===0,'momentum/rank');
 let K=occ.reduce((s,i)=>s+E[i],0),local=new Map;N+=q*q;diagK+=q*q*BigInt(K);
 for(let u=0;u<13;u++)for(let v=u+1;v<13;v++){let i=occ[u],j=occ[v],x=car(m,i,false),y=car(x[0],j,false),m0=y[0],sg=x[1]*y[1];
 for(let r=0;r<36;r++){let a=plus(i,r),b=minus(j,r),p=car(m0,b,true);if(!p)continue;let h=car(p[0],a,true);if(!h)continue;let amp=BigInt(w(r))*sg*p[1]*h[1];if(!amp)continue;add(local,h[0],amp);raw++}}
 let I=local.get(m)||0n;assert(I>=0n,'Wdiag');diagW+=q*q*I;
 for(let [u,a]of local)if(u!==m&&a){links++;add(out,u,q*a)}add(out,m,q*(S*BigInt(K)+I));
 }
 let H=0n,H2=0n,H2in=0n,exterior=0,zero=0;for(let [m,c]of out){H2+=c*c;if(qq.has(m)){H+=qq.get(m)*c;H2in+=c*c}else if(c)exterior++;else zero++}
 let V=H2*N-H*H,Vi=H2in*N-H*H,D0=S*N,gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a},fr=(a,b)=>{let g=gcd(a,b);return[String(a/g),String(b/g)]},floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),pole=(b,v)=>{let gap=BigInt(b)*D0-H;assert(gap>0n,'pole');let p=H*gap-v,d=D0*gap*36n;return {fraction:fr(p,d),floor13:String(floor(p*10n**13n,d))}};
 let prev=trial.V==='1/10'?-759505034430n:-775927961546n,L=pole(-26,V),U=fr(H,D0*36n),f=BigInt(L.floor13),newWidth=fr(H*10n**13n-f*D0*36n,D0*36n*10n**13n),oldWidth=fr(H*10n**12n-prev*D0*36n,D0*36n*10n**12n);assert(U.join('/')===trial.U&&V>=Vi&&Vi>=0n&&BigInt(L.floor13)>10n*prev,'guards');
 return {V:trial.V,N:String(N),S:String(S),H:String(H),H2:String(H2),H2in:String(H2in),varianceNumerator:String(V),variance:fr(V,D0*D0),links,raw,outer:out.size,exterior,zero,L,U,fullSectorPole:pole(-27,V),omittedExteriorInvalid:pole(-26,Vi),poleGuard:String(-26n*D0-H),groundUniqueGuard:String(-27n*D0-H),newWidth,oldWidth,freeHist:hist,edges:edges.size}
}
const fs=require('fs'),crypto=require('crypto');const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='84ccc91f19a3443c05872ad18f8847335befeb3d')throw Error('trial SHA');const t=JSON.parse(b);console.log(JSON.stringify([alternate(t[1]),alternate(t[0])],null,2));