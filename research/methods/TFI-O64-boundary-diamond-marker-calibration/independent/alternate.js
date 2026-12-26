function alt(L,params,marked=false){
let S=2**L,mask=S-1,V=L*L,B=2*L*(L-1),nrep=0;
let pairs=[],pl=[],arms=[],deg=i=>{let x=i%L,y=Math.floor(i/L);return 4-Number(x===0||x===L-1)-Number(y===0||y===L-1)};
for(let i=0;i<V;i++)for(let j=i+1;j<V;j++){let dy=Math.floor(j/L)-Math.floor(i/L),dx=Math.abs(j%L-i%L),k=dy+dx===1?Math.min(2,8-deg(i)-deg(j)):dy===1&&dx===1?3:dy+dx===2&&(!dx||!dy)?4:-1;if(k>=0)pairs.push([i,j,k]);}
for(let r=0;r<L-1;r++)for(let c=0;c<L-1;c++)pl.push([r*L+c,r*L+c+1,(r+1)*L+c,(r+1)*L+c+1]);
for(let r=1;r<L-1;r++)for(let c=1;c<L-1;c++){let i=r*L+c;arms.push([i-L,i+L,i-1,i+1]);}
let W=params.map(([p,q])=>[BigInt(p)**2n,BigInt(q)**2n,BigInt(p)*BigInt(q)]),P=Array.from({length:S},(_,x)=>{let a=0;while(x){a+=x&1;x>>=1}return a}),align=(x,y)=>L-P[x^y],hor=x=>L-1-P[(x^(x>>1))&(S/2-1)];
function part(hole){
let norm=hole===-1,d=marked?(norm?6:4):(norm?2:1);
let one=Array.from({length:L},()=>[]),near=Array.from({length:L},()=>[]),far=Array.from({length:L},()=>Array.from({length:L},()=>[1n,1n])),hf=1n;
for(let [i,j,k]of pairs){if(i===hole||j===hole){hf*=W[k][2];continue}let a=Math.floor(i/L),b=Math.floor(j/L);if(a===b)one[b].push([i%L,j%L,k]);else if(b===a+1)near[b].push([i%L,j%L,k]);else {if(b!==a+2||i%L!==j%L)throw Error("far");far[b][i%L]=W[k]}}
let pla=Array.from({length:L},()=>[]);if(params.length===6)for(let v of pl){if(v.includes(hole)){hf*=W[5][2];continue}pla[Math.floor(v[3]/L)].push(v[0]%L)}
let R=one.map(a=>Array.from({length:S},(_,s)=>a.reduce((v,[i,j,k])=>v*W[k][((s>>i)^(s>>j))&1],1n)));
let N=(r,x,y)=>{let v=1n;for(let [i,j,k]of near[r])v*=W[k][((x>>i)^(y>>j))&1];for(let i of pla[r])v*=W[5][((x>>i)^(x>>(i+1))^(y>>i)^(y>>(i+1)))&1];return v}
let data=Array.from({length:d},()=>Array(S*S).fill(0n));for(let x=0;x<S;x++)for(let y=0;y<S;y++){let k=x*S+y,f=R[0][x]*R[1][y]*N(1,x,y);data[0][k]=f;if(norm)data[marked?3:1][k]=f*BigInt(hor(x)+hor(y)+align(x,y))}
for(let r=2;r<L;r++){
let next=Array.from({length:d},()=>Array(S*S));
for(let y=0;y<S/2;y++){let a=Array.from({length:d},(_,k)=>Array.from({length:S},(_,x)=>data[k][x*S+y]));
for(let j=L-1;j>=0;j--){let bit=2**j,[u,v]=far[r][j],mark=marked&&j>0&&j<L-1?BigInt(1-2*(((y>>(j-1))^(y>>(j+1)))&1)):0n,flip=marked&&arms.some(z=>z[0]===(r-2)*L+j&&z.includes(hole))?-1n:1n;
for(let x=0;x<S;x++)if(!(x&bit)){let t=x+bit;
if(!marked){for(let k=0;k<d;k++){let A=a[k][x],C=a[k][t];a[k][x]=u*A+v*C;a[k][t]=v*A+u*C}}
else if(norm){for(let k of [0,3]){let z=a[k][x],w=a[k][t],b=a[k+1][x],c=a[k+1][t],d0=a[k+2][x],e=a[k+2][t];a[k][x]=u*z+v*w;a[k][t]=v*z+u*w;a[k+1][x]=u*(b+mark*z)+v*(c-mark*w);a[k+1][t]=v*(b-mark*z)+u*(c+mark*w);a[k+2][x]=u*(d0+2n*mark*b+mark*mark*z)+v*(e-2n*mark*c+mark*mark*w);a[k+2][t]=v*(d0-2n*mark*b+mark*mark*z)+u*(e+2n*mark*c+mark*mark*w)}}
else{let m=mark*flip,A=a.map(z=>z[x]),C=a.map(z=>z[t]);let step=(z,s)=>[z[0],z[1]+s*mark*z[0],z[2]+s*m*z[0],z[3]+s*mark*z[2]+s*m*z[1]+mark*m*z[0]];let a0=step(A,1n),a1=step(A,-1n),c0=step(C,1n),c1=step(C,-1n);for(let k=0;k<4;k++){a[k][x]=u*a0[k]+v*c1[k];a[k][t]=v*a1[k]+u*c0[k]}}
}}
for(let x=0;x<S;x++){let w=R[r][x]*N(r,y,x),D=BigInt(hor(x)+align(y,x));for(let k=0;k<d;k++){let v=a[k][x];if(norm&&k>=(marked?3:1))v+=D*a[k-(marked?3:1)][x];v*=w;next[k][y*S+x]=v;next[k][(mask^y)*S+(mask^x)]=v}}
}
data=next;
}
return {sum:data.map(a=>a.reduce((x,y)=>x+y,0n)),hf}
}
let f=part(-1).sum,X=Array(marked?4:1).fill(0n),holes=[];
let seen=new Set;for(let i=0;i<V;i++)if(!seen.has(i)){let r=Math.floor(i/L),c=i%L,A=new Set;for(let x of [c,L-1-c])for(let y of [r,L-1-r]){A.add(x+L*y);A.add(y+L*x)}for(let a of A)seen.add(a);let h=part(i);for(let k=0;k<X.length;k++)X[k]+=BigInt(A.size)*h.hf*h.sum[k];holes.push([r,c,A.size,h.sum.map(String),String(h.hf)]);}
if(seen.size!==V)throw Error("orbit");
return {f:f.map(String),X:X.map(String),holes,edges:pairs.length,arms:arms.length,physical:pairs.filter(x=>x[2]<3).length};
}