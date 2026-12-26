function h2literal(L,p,h=3){const N=L*L,B=2*L*(L-1),edges=[];const deg=(r,c)=>4-(r===0)-(c===0)-(r===L-1)-(c===L-1);
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let r=Math.floor(i/L),c=i%L,s=Math.floor(j/L),d=j%L,dr=s-r,dc=Math.abs(c-d),k=-1;if(dr+dc===1)k=Math.min(2,8-deg(r,c)-deg(s,d));else if(dr===1&&dc===1)k=3;else if(dr+dc===2&&(!dr||!dc))k=4;if(k>=0)edges.push([i,j,k]);}
let psi=[],av=[],Z=0n,A1=0n,A2=0n;for(let s=0;s<(1<<N);s++){let v=1n,a=B;for(let[i,j,k]of edges){let b=((s>>i)^(s>>j))&1;v*=BigInt(p[k][b]);if(k<3)a-=2*b}psi.push(v);av.push(BigInt(a));Z+=v*v;A1+=v*v*BigInt(a);A2+=v*v*BigInt(a*a)}
let B1=0n,AB=0n,H2=0n;for(let s=0;s<psi.length;s++){let b=0n;for(let i=0;i<N;i++){let t=s^(1<<i);b+=psi[t];AB+=(av[s]+av[t])*psi[s]*psi[t]}B1+=psi[s]*b;let v=-av[s]*psi[s]-BigInt(h)*b;H2+=v*v}
let pair=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let x=0n;for(let s=0;s<psi.length;s++)x+=psi[s]*psi[s^(1<<i)^(1<<j)];pair.push({i,j,x:String(x)})}
let B2=BigInt(N)*Z+2n*pair.reduce((a,b)=>a+BigInt(b.x),0n);if(H2!==A2+BigInt(h)*AB+BigInt(h*h)*B2)throw Error("H²");
let H1=-A1-BigInt(h)*B1,variance=H2*Z-H1*H1;return {Z:String(Z),A1:String(A1),A2:String(A2),B1:String(B1),AB:String(AB),B2:String(B2),H1:String(H1),H2:String(H2),variance:[String(variance),String(Z*Z)],pair};}
function pairOrbits(L){let N=L*L,images=[];for(let s=0;s<N;s++){let r=Math.floor(s/L),c=s%L;images.push([[r,c],[r,L-1-c],[L-1-r,c],[L-1-r,L-1-c],[c,r],[c,L-1-r],[L-1-c,r],[L-1-c,L-1-r]].map(([a,b])=>a*L+b))}
let map=new Map;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let k=Infinity,S=new Set;for(let g=0;g<8;g++){let a=images[i][g],b=images[j][g],v=Math.min(a,b)*N+Math.max(a,b);k=Math.min(k,v);S.add(v)}if(!map.has(k))map.set(k,{i:Math.floor(k/N),j:k%N,m:S.size,count:0});map.get(k).count++}
let out=[...map.values()];if(out.some(x=>x.m!==x.count)||out.reduce((a,b)=>a+b.m,0)!==N*(N-1)/2)throw Error("orbit");return out;}

if(typeof module!=="undefined")module.exports={h2literal,pairOrbits};
