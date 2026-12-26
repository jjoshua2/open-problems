function alternateCover(L,a,b){
 const n=a*b,sz=2**n,scale=10n**12n,edges=[];
 for(let y=0;y<b;y++)for(let x=0;x<a;x++){let i=a*y+x;if(x+1<a)edges.push([i,i+1]);if(y+1<b)edges.push([i,i+a]);}
 // Match local edges by coordinates, not author edge enumeration order.
 const bit=(m,i)=>Math.floor(m/2**i)%2,q=[];
 for(let m=0;m<sz;m++){let k=edges.reduce((s,[i,j])=>s+(bit(m,i)===bit(m,j)?1:0),0);q.push(5n**BigInt(k)*4n**BigInt(edges.length-k))}
 const G=q.reduce((s,v)=>s+v*v,0n),X=Array(n).fill(0n),Z=Array(edges.length).fill(0n);
 for(let m=0;m<sz;m++){let sq=q[m]*q[m];for(let i=0;i<n;i++)if(bit(m,i)===0)X[i]+=2n*q[m]*q[m+2**i];for(let e=0;e<edges.length;e++){let [i,j]=edges[e];Z[e]+=bit(m,i)===bit(m,j)?sq:-sq}}
 const gcd=(x,y)=>{while(y)[x,y]=[y,x%y];return x},lcm=(a,b)=>a/gcd(a,b)*b;
 // Count starts independently via interval intersection for coordinate requirements.
 const axis=(p,q,w)=>Math.max(0,Math.min(p,q,L-w)-Math.max(0,Math.max(p,q)-w+1)+1);
 const count=(x,y,u,v)=>axis(x,u,a)*axis(y,v,b);
 const point=(i,x,y)=>[x+i%a,y+Math.floor(i/a)],idx=(x,y)=>x+y*L;
 const census=new Map(),patches=[],add=(k,c)=>{let a=census.get(k)||[0,c];if(a[1]!==c)throw Error('incidence denominator');a[0]++;census.set(k,a)};
 let S=0n,classes=new Set;
 for(let y=0;y<=L-b;y++)for(let x=0;x<=L-a;x++){
 const fs=Array.from({length:n},(_,i)=>{let [u,v]=point(i,x,y),c=count(u,v,u,v);if(c<=0)throw Error('field incidence');add('v'+idx(u,v),c);return c});
 const es=edges.map(([i,j])=>{let [u,v]=point(i,x,y),[p,q]=point(j,x,y),c=count(u,v,p,q);if(c<=0)throw Error('bond incidence');let A=idx(u,v),B=idx(p,q);add('e'+Math.min(A,B)+','+Math.max(A,B),c);return c});
 let D=[...fs,...es].reduce((d,c)=>lcm(d,BigInt(c)),1n),H=0n;
 for(let i=0;i<n;i++)H-=3n*X[i]*(D/BigInt(fs[i]));for(let i=0;i<edges.length;i++)H-=Z[i]*(D/BigInt(es[i]));
 let d=G*D,up=H<0n?H*scale/d:(H*scale+d-1n)/d;S+=up;classes.add(JSON.stringify([fs,es]));patches.push({x,y,H:String(H),D:String(d),rounded:String(up)});
 }
 if(census.size!==L*L+2*L*(L-1)||[...census.values()].some(([p,d])=>p!==d))throw Error('field/bond coverage');
 // Explicit actual open lattice edge count and no spurious wrap.
 for(let [key,[c,d]]of census)if(key[0]==='e'){let [i,j]=key.slice(1).split(',').map(Number);if(Math.abs(i%L-j%L)+Math.abs(Math.floor(i/L)-Math.floor(j/L))!==1)throw Error('not open nearest')}
 return {L,a,b,patchCount:patches.length,classes:classes.size,cover:census.size,G:String(G),upperTotalScaled:String(S),patches};
}