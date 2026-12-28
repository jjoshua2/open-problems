function spinPanel(){
 const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=(n,d,p)=>{let l=0n,h=1n;while(h**p*d<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m**p*d<=n)l=m;else h=m}return l},dec=s=>{let[u,v=""]=s.split(".");return BigInt(u+v)*10n**BigInt(24-v.length)};
 let shell=[];for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)for(let z=-3;z<=3;z++)shell.push(x*x+y*y+z*z);shell.sort((a,b)=>a-b);if(shell[53]>=16)throw Error('cube incomplete');let out=[];
 for(let [N,U,L1,L2]of [[38,"122.348651205874","17.279892","-2.710958"],[54,"174.855666764754","24.806628","-3.779244"]]){let nn=BigInt(N),ratio=root(14n**2n*S**3n,nn**2n,3n),k=fl(326932919761n*T*16n*ratio,S),a1=fl(k,2n),a2=fl(k*3n,4n),b1=2n*dec(L1),b2=4n*dec(L2),upper=dec(U),rows=[];
 for(let M=0;M<=N/2;M++){let K=BigInt(shell.slice(0,N/2+M).reduce((a,b)=>a+b,0)+shell.slice(0,N/2-M).reduce((a,b)=>a+b,0)),even=K+(K%2n),odd=K+(K%2n===0n?1n:0n),v=k=>[a1*k+b1,a2*k+b2],v0=v(K),ve=v(even),vo=v(odd);rows.push({M,K,even,odd,v0,ve,vo,margin0:v0.map(x=>x-upper),marginEven:ve.map(x=>x-upper),marginOdd:vo.map(x=>x-upper),donorFree:k*K-2n*nn*898334805074170n*10n**9n-upper})}
 out.push({N,U:upper,ratio,k,a1,a2,b1,b2,rows})}
 return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v))
}
function sc38M5(){
 let shell2=[],shell3=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++){let k=x*x+y*y+z*z;if(k===2)shell2.push([x,y,z]);if(k===3)shell3.push([x,y,z])}
 function sums(a,k){let out=[];function walk(i,list,n,p){if(n===0){out.push(p);return}for(let j=i;j<=a.length-n;j++)walk(j+1,list.concat(j),n-1,p.map((x,z)=>x+a[j][z]))}walk(0,[],k,[0,0,0]);return out}
 let a=sums(shell3,5),b=sums(shell2,5),mom=new Map;for(let x of a)for(let y of b){let p=x.map((z,i)=>z-y[i]),key=p.join(",");mom.set(key,(mom.get(key)||0)+1)}
 let stars=new Map,max=0;for(let[k,c]of mom){let p=k.split(",").map(Number),shape=p.map(Math.abs).sort((x,y)=>y-x).join(","),n=p.reduce((s,x)=>s+x*x,0);max=Math.max(max,n);let z=stars.get(shape)||{shape,n,momenta:0,determinants:0};z.momenta++;z.determinants+=c;stars.set(shape,z)}
 return{shell2,shell3,upChoices:a.length,downHoleChoices:b.length,total:a.length*b.length,momenta:mom.size,maxNorm2:max,stars:Array.from(stars.values()).sort((a,b)=>a.n-b.n||a.shape.localeCompare(b.shape))}
}