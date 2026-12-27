// Exact certificate verifier. No optimizer or network required. Node.js.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const read=n=>fs.readFileSync(path.join(__dirname,n)),json=n=>JSON.parse(read(n));
const manifest=json('witness-manifest.json'),expected=json('receipts.json'),sources=json('sources.json');
function blobSha(b){return crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')}
function arraySha(a){return crypto.createHash('sha256').update(JSON.stringify(a),'ascii').digest('hex')}
function group(k){let g=manifest.groups[k],a=[],pos=0;for(let c of g.chunks){let b=read(c.name);assert.equal(b.length,c.bytes);assert.equal(blobSha(b),c.sha);assert.equal(c.start,pos);let arr=JSON.parse(b);assert.equal(arr.length,c.end-c.start);for(let x of arr)a.push(x);pos=c.end}assert.equal(pos,g.count);assert.equal(arraySha(a),g.sha256);return a}
const raw=read(sources.rawCopy);assert.equal(blobSha(raw),sources.pinnedBlob);assert.equal(sources.pinnedBlob,sources.mainBlob);
const input=JSON.parse(raw);assert.equal(input.model,'Holstein');assert.equal(input.lattice,'chain');assert.equal(input.n_sites,30);assert.equal(input.boundary,'P');assert.deepEqual(input.params,{t:1,w:0.5,g:1.28452325787,spinless:true,N:1});

const D=10n**12n,G=1284523257870n,B=32n,top=B**29n,rot=x=>x/B+(x%B)*top,back=x=>(x%top)*B+x/top,canon=(x,y)=>x<=y?[x,y]:[y,x];
function reflect(x){let y=x%B,z=x/B,r=0n;for(let i=1;i<30;i++){r=r*B+z%B;z/=B}if(z)throw Error('overflow');return y+B*r}
function next(x,y){return [[...canon(rot(x),back(y)),-2n*D],[...canon(back(x),rot(y)),-2n*D],[...canon(x+1n,y+1n),-2n*G*(x%B+1n)],...(x%B?[[...canon(x-1n,y-1n),-2n*G]]:[])]}
function support(sel){let X=[0n],Y=[0n],I=new Map([[0n,0]]),lo=0,hi=1,levels=[1];for(let j=1;j<=17;j++){for(let k=lo;k<hi;k++)for(let [x,y]of next(X[k],Y[k]))if(!I.has(x)){I.set(x,X.length);X.push(x);Y.push(y)}lo=hi;hi=X.length;levels.push(hi)}
 let pos=0;for(let cap of [40000,70000,100000,140000]){let arr=[],seen=new Set;for(let j=pos;j<pos+cap;j++){let x=BigInt(sel[j][0]),y=BigInt(sel[j][1]);if(x>y||reflect(x)!==y||I.has(x)||seen.has(x)||!next(x,y).some(([u])=>I.has(u)))throw Error('selection '+j);seen.add(x);arr.push([x,y])}for(let [x,y]of arr){I.set(x,X.length);X.push(x);Y.push(y)}pos+=cap}if(pos!==sel.length)throw Error('selection length');return {X,Y,I,levels}}
function prepare(sel,q){let A=support(sel),{X,Y}=A,V=q.map(BigInt),maxRank=0,rank=new Uint8Array(X.length),zero=0;if(V.length!==X.length)throw Error('q size');
const F=[1n];for(let i=1;i<=30;i++)F.push(F[i-1]*BigInt(i));
function meta(x){let n=0,f=1n;for(let z=x;z;z/=B){let m=Number(z%B);n+=m;f*=F[m]}return[n,f]}
for(let i=0;i<X.length;i++){if(X[i]>Y[i]||reflect(X[i])!==Y[i])throw Error('reflection');let [n]=meta(X[i]);rank[i]=n;if(n>maxRank)maxRank=n;if(!V[i])zero++}
return {...A,V,rank,maxRank,zero,F,meta}
}
function bucket(A,idx,nb){let {X,Y,I,V,rank,maxRank,F,meta}=A,Hout=new Map;function emit(x,y,v){if(Number(x%104729n)%nb!==idx)return;let w=x===y?1n:2n,r=Hout.get(x);if(r){if(r[1]!==w)throw Error('orbit weight');r[0]+=v}else Hout.set(x,[v,w])}
for(let i=0;i<X.length;i++){let x=X[i],y=Y[i],W=x===y?1n:2n,v=V[i]*W;emit(x,y,D*BigInt(rank[i])*v);for(let [u,w,h]of next(x,y))emit(u,w,h*v)}
let scale=F[maxRank+1],Z=0n,H=0n,R=0n,leak=0n,expanded=0n,expandedLeak=0n,outside=0n,rows=0n;
for(let [x,[s,W]]of Hout){if(s%W)throw Error('outgoing orbit division');let h=s/W,[n,f]=meta(x);if(scale%f||n>maxRank+1)throw Error('factorial');let z=W*(scale/f),v=I.get(x),m=z*h*h;R+=m;if(v!==undefined){Z+=z*V[v]**2n;H+=z*V[v]*h;expanded+=W;rows++}else{outside++;leak+=m;expandedLeak+=W}}
return Object.fromEntries(Object.entries({Z,H,R,leak,expanded,expandedLeak,exterior:outside,rows}).map(([k,v])=>[k,String(v)]))}


const floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b),S=2n*D;
function independentPole(q,ell,M=18){let b=23,enc=A=>A.reduceRight((s,n)=>s*b+n,0),rows=[],map=new Map;
function dfs(A,r){if(A.length===5){if(A.some(Boolean)){map.set(enc(A),rows.length);rows.push(A)}return}for(let i=0;i<=r;i++)dfs([...A,i],r-i)}
dfs([],M);if(rows.length!==q.length)throw Error('q length');
let V=q.map(BigInt);if(V.some(x=>x<=0n))throw Error('not positive');
let tailCheck=(65n*D-4n*D-18n*D);if(tailCheck<0n||tailCheck**2n<16n*G*G*65n||65n*D*D<4n*G*G)throw Error('large n');
if(((BigInt(M+1)*D/2n-2n*D-ell)*D)<=2n*G*G)throw Error('large r');
let pen=[],pmin=null;for(let r=0;r<=M;r++){let p=(18n+BigInt(r))*D/2n-ell;for(let n=64;n>=M+1-r;n--){let numerator=G*G*BigInt(n+1),d=numerator/p+(numerator%p?1n:0n);p=BigInt(n+r)*D/2n-2n*D-ell-d;if(p<=0n)throw Error('pivot');if(pmin===null||p<pmin)pmin=p}pen.push(p)}
const get=A=>V[map.get(enc(A))]??0n;let min=null,bad=0,boundary=0;
for(let i=0;i<rows.length;i++){let A=rows[i],n=A.reduce((s,x)=>s+x,0),v=V[i],r=A.slice(1),l=r.concat(A[0]),rr=[A[4],...A.slice(0,4)],up=[A[0]+1,...r],dn=[A[0]-1,...r];
let z=(BigInt(n)*D-2n*ell)*v-S*(get(l)+get(rr))-2n*G*((n<M?get(up):0n)+(A[0]&&n>1?BigInt(A[0])*get(dn):0n));
if(n===M){z=z*pen[n-A[0]]-2n*G*G*BigInt(A[0]+1)*v;boundary++}else z*=D;
if(min===null||z<min)min=z;if(z<0n)bad++;}
return {M,ell:String(ell),dim:rows.length,boundary,bad,min:String(min),pmin:String(pmin)}
}

const coarse=independentPole(group('pole-coarse'),-3637000000000n),fine=independentPole(group('pole-fine'),-3635920000000n);assert.deepEqual(coarse,expected.poleRows[0]);assert.deepEqual(fine,expected.poleRows[1]);console.log('Both full Q5 pole witnesses PASS.');
let A=prepare(group('selection'),group('q')),totals={};
for(let i=0;i<4;i++){let r=bucket(A,i,4);assert.deepEqual(r,expected.buckets[i]);for(let [k,v]of Object.entries(r))totals[k]=(totals[k]??0n)+BigInt(v);console.log('Outgoing target bucket '+i+' PASS');}
const R=Object.fromEntries(Object.entries(totals).map(([k,v])=>[k,String(v)]));assert.deepEqual(R,expected.finalIndependent);
const Z=totals.Z,H=totals.H,RR=totals.R,varianceN=RR*Z-H*H,p=-3635920000000n,pn=p*S*Z-D*H;
assert(varianceN>=0n&&pn>0n);
const L=floor(D*(H*pn-D*varianceN),S*Z*pn),U=ceil(D*H,S*Z),delta=p-U,c=43000000000n,den=delta-2n*D-U,vac=delta*D/den,gap=delta*delta*c/((delta+c)*den),upper=U+44000000000n-L;
assert(12n*2094n**2n*10n**8n-2100n**4n-12n*430n*10n**12n>0n);assert(2095n**2n<440n*10n**4n);
const result=Object.fromEntries(Object.entries({L,U,width:U-L,gapLower:gap,gapUpper:upper,vacuumLower:vac,k0GapLower:delta}).map(([k,v])=>[k,String(v)]));assert.deepEqual(result,expected.final);console.log(JSON.stringify(result));
