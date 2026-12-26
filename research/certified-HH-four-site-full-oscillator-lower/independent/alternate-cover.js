function covers(){const W=[1200,1800,1800,1200],U=[7080,-4080,-4080,7080],mu=[-4140,-13560,-13560,-4140],pen=[0,0,232,257,289];let out=[];
for(let [N,open] of [[32,false],[32,true],[504,false]]){let blocks=[],counts=[0,0,0,0,0];for(let s=-3;s<N;s++){if(!open&&s<0)continue;let b=[];for(let i=0;i<4;i++){let x=s+i;if(open&&(x<0||x>=N))continue;b.push({site:(x+N)%N,k:i});}blocks.push(b);counts[b.length]++;}
for(let i=0;i<N;i++){let a=blocks.flatMap(b=>b.filter(x=>x.site===i)),weights=a.map(x=>x.k).sort();if(String(weights)!=="0,1,2,3")throw Error('site');if(a.reduce((z,x)=>z+W[x.k],0)!==6000||a.reduce((z,x)=>z+U[x.k],0)!==6000||a.reduce((z,x)=>z+mu[x.k],0)!==-35400)throw Error('weight');}
for(let i=0;i<N-(open?1:0);i++){let j=(i+1)%N,c=blocks.filter(b=>b.some((x,h)=>h+1<b.length&&x.site===i&&b[h+1].site===j)).length;if(c!==3)throw Error('bond');}
let raw=-5900n*BigInt(N)-counts.reduce((s,c,k)=>s+BigInt(c*pen[k]),0n),old=open?-6203125n:-6210000n;let G=raw*1000n-old*BigInt(N);out.push({N,open,counts,raw:String(raw),site:[String(raw),String(1000*N)],gain:[String(G),String(1000000*N)]});
}return out;
}