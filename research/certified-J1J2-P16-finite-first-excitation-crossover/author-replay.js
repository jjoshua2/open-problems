function crossBlocks(){
 const words=[];for(let x=0;x<65536;x++){let y=x,c=0;while(y){y&=y-1;c++}if(c===8)words.push(x)}
 const pos=(x,y)=>(x&3)+4*(y&3),maps={};for(let op of ["tx","ty","x","y","s","f"]){let arr=new Int32Array(65536);for(let w of words){let v=0;for(let i=0;i<16;i++)if(w>>i&1){let x=i%4,y=i>>2;if(op==="tx")x++;else if(op==="ty")y++;else if(op==="x")x=-x;else if(op==="y")y=-y;else if(op==="s")[x,y]=[y,x];v|=1<<pos(x,y)}arr[w]=op==="f"?w^65535:v}maps[op]=arr}
 const bond=[[],[]];for(let i=0;i<16;i++){let x=i%4,y=i>>2;for(let [t,ds]of [[0,[[1,0],[0,1]]],[1,[[1,1],[1,-1]]]])for(let [dx,dy]of ds)bond[t].push([i,pos(x+dx,y+dy)])}
 let blocks=[];for(let [label,k,f,swap]of [["A1",0,1,1],["triplet",10,-1,1],["B1",0,1,-1]]){let gens=["tx","ty","x","y","s","f"],signs=[k===0?1:-1,k===0?1:-1,1,1,swap,f],seen=new Uint8Array(65536),ix=new Int16Array(65536).fill(-1),sg=new Int8Array(65536),rep=[],g=[];
 for(let w of words){if(seen[w])continue;let orbit=[w],ph=new Map([[w,1]]),bad=false;for(let p=0;p<orbit.length;p++){let x=orbit[p];for(let h=0;h<gens.length;h++){let y=maps[gens[h]][x],v=ph.get(x)*signs[h];if(ph.has(y)){if(ph.get(y)!==v)bad=true}else{ph.set(y,v);orbit.push(y)}}}for(let x of orbit)seen[x]=1;if(bad)continue;let j=rep.length;rep.push(w);g.push(orbit.length);for(let [x,z]of ph){ix[x]=j;sg[x]=z}}
 let n=rep.length,B=[new Int16Array(n*n),new Int16Array(n*n)],count=0;for(let t=0;t<2;t++)for(let i=0;i<n;i++){let x=rep[i],d=0;for(let [a,b]of bond[t]){let z=(x>>a&1)===(x>>b&1);d+=z?1:-1;if(!z){let y=x^(1<<a)^(1<<b),j=ix[y];if(j>=0)B[t][i*n+j]+=2*g[i]*sg[y]}}B[t][i*n+i]+=g[i]*d}
 for(let t=0;t<2;t++)for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(B[t][i*n+j]!==B[t][j*n+i])throw Error("sym");count++}blocks.push({label,k,f,swap,n,rep,g,B:B.map(x=>Array.from(x)),count})}return{blocks,words,bond}
}
function inertiaExact(d,jnum,jden,e,eden){
 const n=d.n,den=4n*jden*eden,mat=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(jden*BigInt(d.B[0][i*n+j])+jnum*BigInt(d.B[1][i*n+j]))*eden-(i===j?4n*e*jden*BigInt(d.g[i]):0n)));
 let last=1n,neg=0,piv=[];for(let i=0;i<n;i++){let p=mat[i][i];if(!p)throw Error("zero leading pivot "+i);if(p*last<0n)neg++;for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){let z=mat[j][k]*p-mat[i][j]*mat[i][k];if(z%last!==0n)throw Error("Bareiss division");mat[j][k]=z/last}last=p;piv.push(String(p))}
 let h=14695981039346656037n,st=JSON.stringify(piv);for(let i=0;i<st.length;i++)h=((h^BigInt(st.charCodeAt(i)))*1099511628211n)&((1n<<64n)-1n);
 return{label:d.label,n,jnum:String(jnum),jden:String(jden),e:String(e),eden:String(eden),neg,pivots:piv.length,pivFNV:h.toString(16),last:String(last)}
}

function build(){
const L=4,N=16,pop=x=>{let z=0;while(x){x&=x-1;z++}return z},words=[];for(let x=0;x<65536;x++)if(pop(x)===8)words.push(x);
const K=[0,1,2,5,6,10],star=[1,4,2,4,4,1],ops=[["x","y"],["y"],["x","y"],["s"],["x"],["x","y"]],bond=[[],[]];
const pos=(x,y)=>(x&3)+4*(y&3);for(let i=0;i<16;i++){let x=i%4,y=i>>2;for(let [kind,ds] of [[0,[[1,0],[0,1]]],[1,[[1,1],[1,-1]]]])for(let [dx,dy] of ds)bond[kind].push([i,pos(x+dx,y+dy)])}
const nset=new Set();for(let p of bond)for(let [a,b] of p){let v=Math.min(a,b)+16*Math.max(a,b);if(nset.has(v))throw Error("duplicate bond");nset.add(v)}
let data=[],dim=0,entryChecks=0;let J1=1,J2=1;
for(let kk=0;kk<K.length;kk++){let k=K[kk],op=ops[kk],R=1<<op.length,P=[];
for(let r=0;r<R;r++)for(let f=0;f<2;f++)for(let ty=0;ty<4;ty++)for(let tx=0;tx<4;tx++){
let perm=Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;for(let a=0;a<op.length;a++)if(r>>a&1){if(op[a]==="x")x=-x;else if(op[a]==="y")y=-y;else [x,y]=[y,x]}return pos(x+tx,y+ty)});
let lookup=Array.from({length:16},(_,i)=>1<<perm[i]);P.push({r,f,tx,ty,lookup})}
let orbitSeen=new Uint8Array(65536),orbits=[];
for(let x of words)if(!orbitSeen[x]){let imgs=P.map(p=>{let y=0;for(let i=0;i<16;i++)if(x>>i&1)y|=p.lookup[i];if(p.f)y^=65535;return y});let u=[...new Set(imgs)];for(let y of u)orbitSeen[y]=1;orbits.push({x,imgs,size:u.length})}
for(let fpar=0;fpar<2;fpar++)for(let rpar=0;rpar<R;rpar++){
let ix=new Int16Array(65536).fill(-1),ph=new Int8Array(65536).fill(-1),rep=[],norm=[];
for(let o of orbits){let m=new Map(),ok=true;for(let i=0;i<P.length;i++){let p=P[i],y=o.imgs[i],c=((k%4)*p.tx+(k>>2)*p.ty+2*fpar*p.f+2*pop(rpar&p.r))&3;if(m.has(y)&&m.get(y)!==c){ok=false;break}m.set(y,c)}if(!ok)continue;let j=rep.length;rep.push(o.x);norm.push(o.size);for(let [y,c] of m){ix[y]=j;ph[y]=c}}
let n=rep.length;dim+=n*star[kk];if(!n)continue;let re=[new Int16Array(n*n),new Int16Array(n*n)],im=[new Int16Array(n*n),new Int16Array(n*n)],imag=false;
for(let i=0;i<n;i++){let x=rep[i];for(let t=0;t<2;t++){let d=0;for(let [a,b] of bond[t]){let diff=((x>>a)^(x>>b))&1;d+=diff?-1:1;if(diff){let y=x^(1<<a)^(1<<b),j=ix[y];if(j<0)continue;let c=ph[y],z=2*norm[i];if(c&1)im[t][i*n+j]+=c===1?z:-z;else re[t][i*n+j]+=c===0?z:-z}}re[t][i*n+i]+=norm[i]*d}}
for(let t=0;t<2;t++)for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(re[t][i*n+j]!==re[t][j*n+i]||im[t][i*n+j]!==-im[t][j*n+i])throw Error("Hermiticity");if(im[t][i*n+j])imag=true;entryChecks++}
data.push({k,fpar,rpar,n,star:star[kk],ops:op,norm,rep,imag,re:re.map(x=>Array.from(x)),im:im.map(x=>Array.from(x))})
}}
if(dim!==words.length)throw Error("incomplete dimension "+dim);return{data,dim,entryChecks,bond,words}
}

function screen(d,v){
let n=d.n,m=d.imag?2*n:n,R=Array.from({length:m},()=>[]);for(let i=0;i<n;i++)for(let j=0;j<n;j++){let den=4*Math.sqrt(d.norm[i]*d.norm[j]),a=(d.re[0][i*n+j]+v*d.re[1][i*n+j])/den,b=(d.im[0][i*n+j]+v*d.im[1][i*n+j])/den;if(a){R[i].push([j,a]);if(d.imag)R[i+n].push([j+n,a])}if(b){R[i].push([j+n,-b]);R[i+n].push([j,b])}}
let dot=(a,b)=>{let z=0;for(let i=0;i<m;i++)z+=a[i]*b[i];return z},norm=x=>Math.sqrt(dot(x,x)),mv=x=>R.map(r=>{let z=0;for(let [j,a] of r)z+=a*x[j];return z});
let q=Array.from({length:m},(_,i)=>Math.sin((i+1)*.81239)+Math.cos((i+1)*1.3719)),l=norm(q);q=q.map(x=>x/l);let Q=[],alpha=[],beta=[],M=Math.min(m,72);
for(let k=0;k<M;k++){Q.push(q);let y=mv(q);alpha.push(dot(q,y));for(let t=0;t<2;t++)for(let u of Q){let a=dot(u,y);for(let i=0;i<m;i++)y[i]-=a*u[i]}let z=norm(y);if(k===M-1||z<1e-13)break;beta.push(z);q=y.map(x=>x/z)}
// Tridiagonal implicit QL iteration (numerical proposal only).
let t=alpha.slice(),e=beta.concat([0]),a=t.length,V=Array.from({length:a},(_,i)=>Array.from({length:a},(_,j)=>+(i===j)));
for(let l=0;l<a;l++){let it=0;for(;;){let h=l;for(;h<a-1;h++)if(Math.abs(e[h])<=1e-14*(Math.abs(t[h])+Math.abs(t[h+1])+1))break;if(h===l)break;if(++it>100)throw Error("QL");let g=(t[l+1]-t[l])/(2*e[l]),r=Math.hypot(g,1);g=t[h]-t[l]+e[l]/(g+(g>=0?r:-r));let s=1,c=1,p=0,i;
for(i=h-1;i>=l;i--){let f=s*e[i],b=c*e[i];r=Math.hypot(f,g);e[i+1]=r;if(r===0){t[i+1]-=p;e[h]=0;break}s=f/r;c=g/r;g=t[i+1]-p;r=(t[i]-g)*s+2*c*b;p=s*r;t[i+1]=g+p;g=c*r-b;for(let k=0;k<a;k++){let x=V[k][i+1];V[k][i+1]=s*V[k][i]+c*x;V[k][i]=c*V[k][i]-s*x}}
if(r===0&&i>=l)continue;t[l]-=p;e[l]=g;e[h]=0}}
let ids=Array.from({length:a},(_,i)=>i).sort((i,j)=>t[i]-t[j]).slice(0,3);return ids.map(j=>{let u=Array.from({length:m},(_,i)=>Q.reduce((z,q,k)=>z+q[i]*V[k][j],0)),res=norm(mv(u).map((x,i)=>x-t[j]*u[i])),q=u.map((x,i)=>Math.round(x/Math.sqrt(d.norm[i%n])*1e10));return{e:t[j],res,q}})
}

function spinProject(d,q,S){
let map=new Map(),f=d.fpar,rpar=d.rpar,k=d.k,ops=d.ops;function pos(x,y){return (x&3)+4*(y&3)};let pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let i=0;i<d.rep.length;i++){let x=d.rep[i];for(let r=0;r<(1<<ops.length);r++)for(let ff=0;ff<2;ff++)for(let ty=0;ty<4;ty++)for(let tx=0;tx<4;tx++){let y=0;for(let h=0;h<16;h++)if(x>>h&1){let a=h%4,b=h>>2;for(let j=0;j<ops.length;j++)if(r>>j&1){if(ops[j]==="x")a=-a;else if(ops[j]==="y")b=-b;else [a,b]=[b,a]}y|=1<<pos(a+tx,b+ty)}if(ff)y^=65535;let p=((k%4)*tx+(k>>2)*ty+2*f*ff+2*pop(rpar&r))&3;if(p&1)throw Error("nonreal spin project");let v=[i,p===0?1n:-1n];if(map.has(y)&&(map.get(y)[0]!==v[0]||map.get(y)[1]!==v[1]))throw Error("spin project orbit");map.set(y,v)}}
let row=d.rep.map(x=>{let r=[];for(let a=0;a<16;a++)if(x>>a&1)for(let b=0;b<16;b++)if(!(x>>b&1)){let y=x^(1<<a)^(1<<b),v=map.get(y);if(v)r.push(v)}return r});
let mv=q=>q.map((z,i)=>row[i].reduce((a,[j,s])=>a+s*q[j],8n*z)),gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};q=q.map(BigInt);for(let s=0;s<=8;s++)if(s!==S){let Q=mv(q);q=q.map((z,i)=>Q[i]-BigInt(s*(s+1))*z);let g=q.reduce(gcd,0n);if(!g)throw Error("zero projected spin");q=q.map(z=>z/g)}
let Q=mv(q);if(!Q.every((x,i)=>x===BigInt(S*(S+1))*q[i]))throw Error("casimir failure");let full=0;for(let [x,[i,sg]] of map){let z=q[i]*sg,a=8n*z;for(let p=0;p<16;p++)if(x>>p&1)for(let h=0;h<16;h++)if(!(x>>h&1)){let y=map.get(x^(1<<p)^(1<<h));if(y)a+=q[y[0]]*y[1]}if(a!==BigInt(S*(S+1))*z)throw Error("full spin fail");full++}return {q:q.map(String),S,full}
}


function countMidpoint(b,spin){
const D=1000000n,base=4000000n,S=2**32,B=65536,BB=BigInt(B),SS=BigInt(S)**2n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},fmt=(a,b)=>{let g=gcd(a,b);return String(a/g)+"/"+String(b/g)},tick=(a,b)=>[String(F(a*10n**12n,b)),String(C(a*10n**12n,b))],ck=(x,m)=>{if(!x)throw Error(m)};
let j=407805n,certs=[],gq=spin.g.q.map(BigInt),wq=spin.w.q.map(BigInt),tq=spin.t.q.map(BigInt);
function psd(i,l,qs,label){
let d=b.data[i],n=d.n,m=d.imag?2*n:n, norms=qs.map(q=>q.reduce((s,z,i)=>s+BigInt(d.norm[i])*z*z,0n)),N=norms.reduce((a,b)=>a*b,1n),den=base*D*N;ck(!d.imag||qs.length===0,"complex lift unsupported");
function num(a,b){let x=a%n,y=b%n,re=(1000000n*BigInt(d.re[0][x*n+y])+j*BigInt(d.re[1][x*n+y]))*D*N,im=(1000000n*BigInt(d.im[0][x*n+y])+j*BigInt(d.im[1][x*n+y]))*D*N;let z=(a<n)===(b<n)?re:a<n?-im:im;if(a===b)z-=base*N*l*BigInt(d.norm[x]);for(let h=0;h<qs.length;h++)z+=32n*base*D*(N/norms[h])*BigInt(d.norm[x])*BigInt(d.norm[y])*qs[h][x]*qs[h][y];return z}
let L=Array.from({length:m},()=>new Float64Array(m)),maxH=0,maxL=0;for(let a=0;a<m;a++)for(let c=0;c<=a;c++){let z=Number(num(a,c))/Number(den)-(a===c?0.000001:0);for(let h=0;h<c;h++)z-=L[a][h]*L[c][h];if(a===c){ck(z>0,"Chol "+label+" "+i+" "+a+" "+z);L[a][c]=Math.sqrt(z)}else L[a][c]=z/L[c][c]}
let hi=Array.from({length:m},()=>new Float64Array(m)),lo=Array.from({length:m},()=>new Float64Array(m));for(let a=0;a<m;a++)for(let c=0;c<=a;c++){let z=Math.round(S*L[a][c]),h=Math.floor(z/B),ll=z-h*B;ck(Number.isSafeInteger(z),"integer");hi[a][c]=h;lo[a][c]=ll;maxH=Math.max(maxH,Math.abs(h));maxL=Math.max(maxL,ll)}
ck(m*maxH*maxH<2**52&&2*m*maxH*maxL<2**52&&m*maxL*maxL<2**52,"limb bound "+i+" "+maxH);let dg=Array(m).fill(0n),off=Array(m).fill(0n);
for(let a=0;a<m;a++)for(let c=0;c<=a;c++){let hh=0,hl=0,ll=0;for(let h=0;h<=c;h++){hh+=hi[a][h]*hi[c][h];hl+=hi[a][h]*lo[c][h]+lo[a][h]*hi[c][h];ll+=lo[a][h]*lo[c][h]}ck([hh,hl,ll].every(Number.isSafeInteger),"accumulator");let rr=num(a,c)*SS-den*(BigInt(hh)*BB*BB+BigInt(hl)*BB+BigInt(ll));if(a===c)dg[a]=rr;else{off[a]+=abs(rr);off[c]+=abs(rr)}}
let rr=dg.reduce((z,x,i)=>z<x-off[i]?z:x-off[i],dg[0]-off[0]);ck(rr>0n,"PSD residual "+label+" "+i+" "+rr);certs.push({i,k:d.k,f:d.fpar,r:d.rpar,dim:n,realDim:m,rank:qs.length,l:String(l),label,margin:fmt(rr,den*SS),marginTicks:tick(rr,den*SS),maxH,maxL})
}
for(let i=0;i<b.data.length;i++)psd(i,-7800000n,i===0?[gq,wq]:i===32?[tq]:[],"count3 upper");
psd(0,-8400000n,[gq],"count1 upper");psd(32,-8400000n,[],"count1 triplet lower");
function inner(d,q,r){let z=0n,h=0n,n=d.n;for(let i=0;i<n;i++){z+=BigInt(d.norm[i])*q[i]*r[i];for(let k=0;k<n;k++)h+=(1000000n*BigInt(d.re[0][i*n+k])+j*BigInt(d.re[1][i*n+k]))*q[i]*r[k]}return[z,h]}
let [Ng,Hg]=inner(b.data[0],gq,gq),[Nw,Hw]=inner(b.data[0],wq,wq),[N12,H12]=inner(b.data[0],gq,wq),[Nt,Ht]=inner(b.data[32],tq,tq);
ck(N12===0n&&H12===0n,"exact A1/B1 orthogonality");ck(5n*Hg<-42n*base*Ng,"ground below -8.4");ck(5n*Hw<-39n*base*Nw&&5n*Ht<-39n*base*Nt,"two excited trial below -7.8");
return{certs,spin,upperTrials:[fmt(Hg,base*Ng),fmt(Hw,base*Nw),fmt(Ht,base*Nt)],norms:[String(Ng),String(Nw),String(Nt)],overlap:String(N12),cross:String(H12)}
}
function midSpinAudit(b,spin){
const pos=(x,y)=>(x&3)+4*(y&3),maps={};for(let op of ["tx","ty","x","y","s","f"]){let a=new Int32Array(65536);for(let w of b.words){let z=0;for(let i=0;i<16;i++)if(w>>i&1){let x=i%4,y=i>>2;if(op==="tx")x++;else if(op==="ty")y++;else if(op==="x")x=-x;else if(op==="y")y=-y;else if(op==="s")[x,y]=[y,x];z|=1<<pos(x,y)}a[w]=op==="f"?w^65535:z}maps[op]=a}
let out=[];for(let [name,i,sp,sw]of [["g",0,spin.g,1],["w",0,spin.w,-1],["t",32,spin.t,1]]){let d=b.data[i],q=sp.q.map(BigInt),gens=["tx","ty","x","y","f"],signs=[d.k===0?1:-1,d.k===0?1:-1,1,1,d.fpar? -1:1],values=new Map;for(let i=0;i<d.rep.length;i++){let x=d.rep[i],stack=[x],ph=new Map([[x,1]]);for(let z=0;z<stack.length;z++){let w=stack[z];for(let j=0;j<gens.length;j++){let t=maps[gens[j]][w],s=ph.get(w)*signs[j];if(ph.has(t)){if(ph.get(t)!==s)throw Error('orbit conflict')}else{ph.set(t,s);stack.push(t)}}}if(stack.length!==d.norm[i])throw Error('orbit size');for(let [w,z]of ph){if(values.has(w))throw Error('orbit overlap');values.set(w,q[i]*BigInt(z))}}
 let val=w=>values.get(w)||0n,checks=0;for(let x of b.words){let z=val(x),a=8n*z;for(let i=0;i<16;i++)if(x>>i&1)for(let j=0;j<16;j++)if(!(x>>j&1))a+=val(x^(1<<i)^(1<<j));if(a!==BigInt(sp.S*(sp.S+1))*z)throw Error('Casimir');if(val(maps.s[x])!==BigInt(sw)*z)throw Error('swap parity');for(let j=0;j<gens.length;j++)if(val(maps[gens[j]][x])!==BigInt(signs[j])*z)throw Error('character');checks++}out.push({name,S:sp.S,swap:sw,checks,nonzero:[...values.values()].filter(x=>x!==0n).length})}return out
}
// fixed replay: countMidpoint(build(), mid.spin); midSpinAudit(build(),mid.spin). Endpoint: for each row receipt, inertiaExact(blocks[i], BigInt(L.jnum),BigInt(L.jden),BigInt(L.e),BigInt(L.eden)), similarly U; verify neg, pivFNV, exact last.
