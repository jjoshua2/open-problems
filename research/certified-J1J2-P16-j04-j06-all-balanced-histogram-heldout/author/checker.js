function run(row,prior){
let S=10n**18n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=n=>{if(n===0n)return 0n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},up=(a,b)=>{let r=root(a/b);return r*r*b===a?r:r+1n},cl=x=>x<0n?0n:x>S?S:x,pc=w=>{let c=0;for(;w;w&=w-1)c++;return c},words=Array.from({length:65536},(_,w)=>w).filter(w=>pc(w)===8),ix=new Int32Array(65536).fill(-1);words.forEach((w,i)=>ix[w]=i);
let pos=(x,y)=>(x&3)+4*(y&3),bonds=[],diag=[];for(let i=0;i<16;i++){bonds.push((1<<i)|(1<<pos(i%4+1,i>>2)),(1<<i)|(1<<pos(i%4,(i>>2)+1)));diag.push((1<<i)|(1<<pos(i%4+1,(i>>2)+1)),(1<<i)|(1<<pos(i%4+1,(i>>2)-1)))}if(new Set([...bonds,...diag]).size!==64)throw Error("bonds");
let qid=new Int32Array(65536).fill(-1),reps=[];for(let w of words){if(qid[w]>=0)continue;let orb=new Set;for(let sx of [1,-1])for(let sy of [1,-1])for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++){let z=0;for(let i=0;i<16;i++)if(w>>i&1)z|=1<<pos(sx*(i%4)+dx,sy*(i>>2)+dy);orb.add(z);orb.add(z^65535)}if(Math.min(...orb)!==w)throw Error("q orbit");for(let z of orb)qid[z]=reps.length;reps.push(w)}
if(reps.length!==row.spin.g.q.length)throw Error("q count");let q=words.map(w=>BigInt(row.spin.g.q[qid[w]])),Z=q.reduce((s,v)=>s+v*v,0n),J=BigInt(Math.round(row.v*5));
let h=words.map((w,i)=>{let a=0n;for(let b of bonds)if(pc(w&b)===1)a+=5n*(-q[i]+2n*q[ix[w^b]]);else a+=5n*q[i];for(let b of diag)if(pc(w&b)===1)a+=J*(-q[i]+2n*q[ix[w^b]]);else a+=J*q[i];return a}),H=q.reduce((s,v,i)=>s+v*h[i],0n),K=h.reduce((s,v)=>s+v*v,0n),err=BigInt(prior.err0);
if([Z,H,K].some((x,i)=>x!==BigInt([prior.Z,prior.H,prior.K][i])))throw Error("prior moments");
let maps=[];for(let sw of [0,1])for(let sx of [1,-1])for(let sy of [1,-1])for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++){let a=Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(sw)[x,y]=[y,x];return 1<<pos(sx*x+dx,sy*y+dy)});maps.push(a)}
if(new Set(maps.map(a=>a.join(','))).size!==128)throw Error("auto count");for(let family of [bonds,diag]){let es=new Set(family);for(let a of maps)for(let b of family){let x=0;for(let i=0;i<16;i++)if(b>>i&1)x|=a[i];if(!es.has(x))throw Error("auto")}}
let id=new Int32Array(65536).fill(-1),classes=[];for(let w of words){if(id[w]>=0)continue;let v=new Set;for(let a of maps){let y=0;for(let i=0;i<16;i++)if(w>>i&1)y|=a[i];v.add(y);v.add(y^65535)}if(Math.min(...v)!==w)throw Error("representative");for(let y of v)id[y]=classes.length;classes.push({mask:w,size:v.size,cross:bonds.filter(b=>pc(b&w)===1).length,cross2:diag.filter(b=>pc(b&w)===1).length})}
if(classes.reduce((s,r)=>s+r.size,0)!==12870)throw Error("coverage");
let weights=q.map(v=>v*v);
function hist(mask){let bins=Array(9).fill(0n);for(let i=0;i<words.length;i++)bins[pc(words[i]&mask)]+=weights[i];if(bins.reduce((s,v)=>s+v,0n)!==Z)throw Error("hist");return bins}
function interval(bins){let p=[],a=bins.map((v,i)=>v+bins[8-i]),pur=0n;for(let s=0;s<=4;s++){let num=BigInt(2*s+1)*(a[4+s]-(s===4?0n:a[5+s])),errP=2n*BigInt(2*s+1)*err,l=cl(fl(num*S,2n*Z)-errP),u=cl(ce(num*S,2n*Z)+errP);p.push([l,u]);pur+=ce(u*u,S*BigInt(2*s+1))}
let m=bins.reduce((s,v,i)=>s+BigInt(3*(i-4)**2)*v,0n),ml=fl(m*S,Z)-48n*err,mu=ce(m*S,Z)+48n*err,ev=[0n,2n,6n,12n,20n],max=0n,verts=0;
for(let i=0;i<5;i++){let e=ev[i]*S;if(e>=ml&&e<=mu){let z=ce(S,BigInt(2*i+1));if(z>max)max=z;verts++}
for(let j=i+1;j<5;j++)for(let x of [ml,mu])if(x>=ev[i]*S&&x<=ev[j]*S){let den=(ev[j]-ev[i])*S,a=ev[j]*S-x,b=x-ev[i]*S;let z=ce(S*(a*a*BigInt(2*j+1)+b*b*BigInt(2*i+1)),den*den*BigInt(2*i+1)*BigInt(2*j+1));if(z>max)max=z;verts++}}
if(!verts)throw Error("moment vertices");return{p,purityCap:cl(pur),entropyLower:S-cl(pur),moment:[ml,mu],momentCap:max,momentEntropyLower:S-max,verts}}
let rows=classes.map(c=>({...c,bins:hist(c.mask)}));rows=rows.map(r=>({...r,...interval(r.bins)}));let held=[];
for(let mask of [21845,23205,1525,1935]){let k=mask;let r=rows[id[mask]],A=[],B=[];
for(let i=0;i<16;i++){if(mask>>i&1)A.push(i);else B.push(i)}
function bits(w,a){let z=0;for(let j=0;j<a.length;j++)if(w>>a[j]&1)z|=1<<j;return z}
let Q=Array.from({length:256},()=>Array(256).fill(0n));
for(let i=0;i<words.length;i++){let x=bits(words[i],A),y=bits(words[i],B);Q[x][y]=q[i]}
let groups=Array.from({length:9},()=>[]);for(let i=0;i<256;i++)groups[pc(i)].push(i);
let pur=0n;
for(let m=0;m<=8;m++)for(let i of groups[m])for(let j of groups[m])if(j<=i){let d=0n;for(let t of groups[8-m])d+=Q[i][t]*Q[j][t];pur+=BigInt(i===j?1:2)*d*d}
let swaps=Array.from({length:256},(_,w)=>{let z=[];for(let i=0;i<8;i++)if(w>>i&1)for(let j=0;j<8;j++)if(!(w>>j&1))z.push(w^(1<<i)^(1<<j));return z});let cas=M=>M.map((v,w)=>{let z=Array(256).fill(0n);for(let j of groups[8-pc(w)]){let a=BigInt((pc(w)-4)**2+4)*v[j];for(let t of swaps[w])a+=M[t][j];z[j]=a}return z});let casRows=[];for(let s=0;s<=4;s++){let e=BigInt(s*(s+1)),D=1n,P=Q.map(v=>v.slice());for(let t=0;t<=4;t++)if(t!==s){let x=BigInt(t*(t+1));D*=e-x;let C=cas(P);P=P.map((v,i)=>v.map((a,j)=>C[i][j]-x*a))}let C=cas(P);if(C.some((v,i)=>v.some((a,j)=>a!==e*P[i][j])))throw Error('local eigen');let n=P.reduce((z,v,i)=>z+groups[8-pc(i)].reduce((a,j)=>a+v[j]*v[j],0n),0n),l=cl(fl(n*S,D*D*Z)-err),u=cl(ce(n*S,D*D*Z)+err);if(l>r.p[s][1]||u<r.p[s][0])throw Error('hist validation');casRows.push({s,D,n,interval:[l,u]})}let pL=cl(fl(pur*S,Z*Z)-4n*err),pU=cl(ce(pur*S,Z*Z)+4n*err);held.push({k,mask,rep:r.mask,cross:r.cross,cross2:r.cross2,rawPur:pur,actualEntropy:[S-pU,S-pL],pred:r.entropyLower,moment:r.momentEntropyLower,gain:r.entropyLower-r.momentEntropyLower,predGapUpper:S-pL-r.entropyLower,casRows})}
return JSON.parse(JSON.stringify({j:row.v,Z,H,K,err,automorphisms:maps.length,classes:rows.length,rows,held},(k,v)=>typeof v==='bigint'?String(v):v))
}return run;