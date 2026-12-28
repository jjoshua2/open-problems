function buildGeom(p,mat,ng){
const norm=x=>x.reduce((s,v)=>s+v*v,0),key=x=>x.join(","),diff=(a,b)=>a.map((v,i)=>v-b[i]),sum=(a,b)=>a.map((v,i)=>v+b[i]),O=[];for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++)if(x*x+y*y+z*z<=25)O.push([x,y,z]);O.sort((a,b)=>norm(a)-norm(b)||a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);let N=O.length,ix=new Map(O.map((a,i)=>[key(a),i])),orb=[...O,...O],sp=i=>+(i>=N),bits=orb.map((_,i)=>1n<<BigInt(i)),bitIx=new Map(bits.map((b,i)=>[b,i])),mask=a=>a.reduce((s,k)=>s|bits[k],0n),occ=w=>{let a=[];while(w){let b=w&-w;a.push(bitIx.get(b));w-=b}return a},hf=orb.flatMap((x,i)=>norm(x)<=1?[i]:[]),H=mask(hf);
let maps=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){let k=3-i-j;for(let l=0;l<8;l++)for(let f=0;f<2;f++)maps.push(orb.map((a,t)=>ix.get(key([i,j,k].map((r,s)=>a[r]*(l>>s&1?-1:1))))+N*(sp(t)^f)))}
function image(a,m){let z=a.map(i=>m[i]),n=0;for(let i=0;i<z.length;i++)for(let j=i+1;j<z.length;j++)if(z[i]>z[j])n++;return[mask(z),n%2?-1:1]}
let chars=maps.map(m=>{let [w,s]=image(hf,m);if(w!==H)throw Error("HF");return s});
function orbit(w){let a=occ(w),out=new Map,bad=false;for(let [i,m] of maps.entries()){let [v,s]=image(a,m);s*=chars[i];if(out.has(v)&&out.get(v)!==s)bad=true;out.set(v,s)}return [out,bad]}
let g=[],lookup=new Map,oldO=p.orb.length,oldMap=p.orb.map(x=>ix.get(key(x))),stateOld=s=>{let w=BigInt(s),a=[];while(w){let b=w&-w,i=b.toString(2).length-1;a.push(oldMap[i%oldO]+N*+(i>=oldO));w-=b}return mask(a)};
function append(w,sz,K){let [o,bad]=orbit(w);if(bad||o.size!==sz||o.get(w)!==1)throw Error("orbit");let i=g.length;for(let [v,s]of o){if(lookup.has(v))throw Error("duplicate");let a=occ(v);if(a.length!==14||a.filter(i=>sp(i)===0).length!==7||a.reduce((s,i)=>s+norm(orb[i]),0)!==K||a.reduce((s,i)=>sum(s,orb[i]),[0,0,0]).some(x=>x))throw Error("word");lookup.set(v,[i,s])}g.push({w,sz,K})}
for(let [i,r]of [...p.groups,...mat.groups].entries())append(stateOld(r.rep),mat.sz[i],mat.K[i]);if(lookup.size!==17213)throw Error("old");
let all=new Set;for(let i=0;i<hf.length;i++)for(let j=i+1;j<hf.length;j++){let a=hf[i],b=hf[j],v=sum(orb[a],orb[b]);for(let c=sp(a)*N;c<(sp(a)+1)*N;c++){let k=ix.get(key(diff(v,orb[c])));if(k===undefined)continue;let d=k+sp(b)*N;if(c>=d||H&bits[c]||H&bits[d]||Math.max(norm(orb[c]),norm(orb[d]))<=12)continue;let w=H^bits[a]^bits[b]^bits[c]^bits[d];if(all.has(w))throw Error("dup");all.add(w)}}
let seen=new Set,nullWords=0,nullOrbits=0,nonNull=new Set;for(let w of all){if(seen.has(w))continue;let[o,bad]=orbit(w),rep=null;for(let z of o.keys()){if(!all.has(z)||seen.has(z)||lookup.has(z))throw Error("selector");seen.add(z);if(rep===null||z<rep)rep=z}if(bad){nullWords+=o.size;nullOrbits++}else nonNull.add(rep)}
for(let x of ng){let w=BigInt(x.rep);if(!nonNull.delete(w))throw Error("rep");append(w,x.size,x.K)}
if(nonNull.size||seen.size!==all.size)throw Error("cover");
return {O,N,orb,g,lookup,bits,ix,stats:{old:17213,oldG:304,raw:all.size,nullWords,nullOrbits,words:lookup.size,groups:g.length}}
}
function contractions(st,q,start=0,end=st.g.length-304){
const {g,lookup,bits,ix,N,orb}=st,sp=i=>+(i>=N),norm=x=>x.reduce((s,v)=>s+v*v,0),d2=(i,j)=>norm(orb[i].map((v,k)=>v-orb[j][k])),key=x=>x.join(","),bitIx=new Map(bits.map((b,i)=>[b,i])),occ=w=>{let a=[];while(w){let b=w&-w;a.push(bitIx.get(b));w-=b}return a},D=69720375229712477164533808935312303556800n, div=Array.from({length:101},(_,i)=>i?D/BigInt(i):0n);
let rows=[],links=0,candidates=0,cancels=0;
for(let t=start;t<end;t++){let i=t+304,w=g[i].w,A=occ(w),C=Array(643).fill(0n),diag=0n;let live=new Set(A);
for(let a=0;a<14;a++)for(let b=a+1;b<14;b++){let u=A[a],v=A[b],same=sp(u)===sp(v);if(same)diag-=div[d2(u,v)];let M=orb[u].map((x,k)=>x+orb[v][k]),rem=w^bits[u]^bits[v],rest=A.filter((_,i)=>i!==a&&i!==b);
for(let c=sp(u)*N;c<(sp(u)+1)*N;c++){if(live.has(c))continue;let idx=ix.get(key(M.map((x,k)=>x-orb[c][k])));if(idx===undefined)continue;let d=idx+sp(v)*N;if(d<=c||live.has(d))continue;let dest=rem|bits[c]|bits[d],o=lookup.get(dest);if(!o)continue;candidates++;
let value=div[d2(u,c)]-(same?div[d2(u,d)]:0n);if(!value){cancels++;continue}
let parity=(a+b-1+rest.filter(x=>x<d).length+rest.filter(x=>x<c).length)%2; // insert d then c, c<d
C[o[0]]+=value*BigInt((parity?-1:1)*o[1]);links++}}
C[i]+=diag;let r=C.slice(0,304).reduce((s,x,j)=>s+x*BigInt(q[j]),0n),rh=C[0]*BigInt(q[0]);rows.push({r:String(r),rh:String(rh),diag:String(diag),n:C.slice(304).map(String)});
}return {rows,links,candidates,cancels}
}