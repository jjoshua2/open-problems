function audit(author,expected){
const assert=(x,m)=>{if(!x)throw Error(m)},N=64,xy=i=>[i%8,i>>3],id=(x,y)=>((x%8+8)%8)+8*((y%8+8)%8),summ=(i,j)=>id(i%8+j%8,(i>>3)+(j>>3)),diff=(i,j)=>id(i%8-j%8,(i>>3)-(j>>3));
const edges=[];for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let [x,y]=xy(i),[u,v]=xy(j),dx=Math.min(Math.abs(x-u),8-Math.abs(x-u)),dy=Math.min(Math.abs(y-v),8-Math.abs(y-v));if(dx+dy===1)edges.push([i,j])}assert(edges.length===128,"edges");
let configs=[];for(let r of expected.obstruction.configs){let m=Array.from(r.mask,Number),n=m.reduce((a,b)=>a+b,0),sub=m.reduce((a,b,i)=>a+b*((i%8+(i>>3))%2===0),0),pairs=edges.reduce((a,[i,j])=>a+m[i]*m[j],0);assert(n===32&&sub===r.n&&pairs===r.pairs&&2*pairs===r.V,"charge mask");configs.push({n:r.n,particles:n,pairs});}
const root=e=>{let a=[0,0,0,0],k=(e%8+8)%8;a[k%4]=k<4?1:-1;return a},plus=(a,b)=>a.map((x,i)=>x+b[i]),scale=(a,s)=>a.map(x=>x*s),eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]),gamma=i=>{let [x,y]=xy(i);return [x,y].map(r=>plus(root(r),root(-r))).reduce(plus)},asQ=v=>{assert(v[2]===0&&v[1]===-v[3],"real cyclotomic");return [v[0],v[1]]},sgn=([a,b])=>!a?Math.sign(b):!b||Math.sign(a)===Math.sign(b)?Math.sign(a):a*a>2*b*b?Math.sign(a):Math.sign(b);
let abs=[0,0];for(let k=0;k<64;k++){let v=asQ(gamma(k)),s=sgn(v);abs=plus(abs,scale(v,s))}assert(eq(abs,[56,32]),"singular sum");let num=506274n,den=10000n;assert((num-28n*den)>0n&&(num-28n*den)**2n<2n*(16n*den)**2n,"sqrt2 lower");
let bin=Array(33).fill(0n);bin[0]=1n;for(let i=1;i<=32;i++)for(let j=i;j>0;j--)bin[j]+=bin[j-1];let tested=[];for(let r of expected.obstruction.tested){let z=0n,d=0n,h=0n;for(let n=r.lo;n<=r.hi;n++){z+=bin[n];d+=2n*BigInt(configs[n-12].pairs)*bin[n];if(n<r.hi)h+=(32n-BigInt(n))*bin[n]}let nn=d*16n*den-h*num,dd=16n*den*z;assert(String(nn)===r.numer&&String(dd)===r.den&&Boolean(nn*300000n<dd*(-91807n*64n))===r.belowActive,"aux interval");tested.push([r.lo,r.hi,String(nn),String(dd),r.belowActive])}
const original=new Function(author.slice(0,author.lastIndexOf("const fs=require('fs');"))+"return {obstruction:check(),compiled:compiler()};")(),e=original.compiled.export();
let pairblocks=Array.from({length:64},()=>[]),gblocks=Array.from({length:64},()=>[]);for(let i=0;i<64;i++)for(let j=0;j<64;j++){if(i<j)pairblocks[summ(i,j)].push([i,j]);gblocks[diff(i,j)].push([i,j])}assert(JSON.stringify(pairblocks)===JSON.stringify(e.D)&&JSON.stringify(gblocks)===JSON.stringify(e.G),"block ordering");
let pairloc=new Map();for(let k=0;k<64;k++)for(let x=0;x<pairblocks[k].length;x++){let[i,j]=pairblocks[k][x];pairloc.set(i*64+j,[k,x])}
const Dword=(i,j,k,l)=>[i+1,j+1,-l-1,-k-1],dagger=w=>w.slice().reverse().map(x=>-x),actions=(w,s,mp)=>{let a=1;for(let o=w.length-1;o>=0;o--){let p=mp.get(Math.abs(w[o])-1),bit=1<<p,present=!!(s&bit);if(present===(w[o]>0))return [0,0];let below=s&(bit-1),n=0;for(;below;below&=below-1)n++;if(n%2)a=-a;s^=bit}return[s,a]};
function localAssert(word,terms,desc){
 let sites=new Set(word.map(x=>Math.abs(x)-1)),expr=[];
 for(let [k,c]of terms){let w;if(k==="1")w=[];else if(k.startsWith("g:")){let i=+k.slice(2);w=[i+1,-i-1]}else{let [,K,x,y]=k.split(":");assert(+x<=+y,"canonical variable");let[i,j]=pairblocks[+K][+x],[u,v]=pairblocks[+K][+y];w=Dword(i,j,u,v)}for(let o of w)sites.add(Math.abs(o)-1);expr.push([w,c]);}
 let mp=new Map([...sites].sort((a,b)=>a-b).map((x,i)=>[x,i])),n=2**mp.size;assert(n<=16,"local support");
 let all=[[word,1],[dagger(word),1],...expr.flatMap(([w,c])=>[[w,-c],[dagger(w),-c]])];
 for(let s=0;s<n;s++){let res=Array(n).fill(0);for(let[w,c]of all){let[t,sg]=actions(w,s,mp);res[t]+=sg*c;}if(res.some(Boolean))throw Error("local CAR "+desc+" state "+s)}return n;
}
let counts={D:0,Q:0,G:0,fourier:0,energyNonzero:0,contractions:0,slater:0,localColumns:0};let en=new Map(),authorEn=new Map(e.energy),dkey=(K,x,y)=>"D:"+K+":"+Math.min(x,y)+":"+Math.max(x,y);
for(let K=0;K<64;K++)for(let x=0;x<pairblocks[K].length;x++)for(let y=0;y<=x;y++){
 let[i,j]=pairblocks[K][x],[k,l]=pairblocks[K][y],dt=[e.dvar(i,j,k,l)];assert(dt[0][0]===dkey(K,x,y)&&dt[0][1]===1,"D indexing");
 counts.localColumns+=localAssert(Dword(i,j,k,l),dt,"D");counts.D++;
 counts.localColumns+=localAssert([-j-1,-i-1,k+1,l+1],e.qentry(i,j,k,l),"Q");counts.Q++;
 // Independent real-space plane-wave pair amplitude ∑_{directed positive bond displacements} (z^j−z^i)* (z^l−z^k), with complex conjugate on bra.
 let v=[0,0,0,0];for(let dir of [0,1]){let a=xy(i)[dir],b=xy(j)[dir],c=xy(k)[dir],d=xy(l)[dir];for(let [r,s,t]of [[b,d,1],[b,c,-1],[a,d,-1],[a,c,1]])v=plus(v,scale(root(s-r),t))}
 let coeff=asQ(v).map(z=>z*2*(x===y?1:2)),key=dkey(K,x,y),got=authorEn.get(key)||[0,0];assert(eq(coeff,got),"Fourier coefficient "+key);if(coeff.some(Boolean))en.set(key,coeff);counts.fourier++;
}
assert(en.size===authorEn.size,"energy inventory");counts.energyNonzero=en.size;
for(let K=0;K<64;K++)for(let x=0;x<64;x++)for(let y=0;y<=x;y++){let[i,j]=gblocks[K][x],[k,l]=gblocks[K][y];let terms=e.gentry(i,j,k,l);counts.localColumns+=localAssert([j+1,-i-1,k+1,-l-1],terms,"G");counts.G++;}
for(let i=0;i<64;i++){let x=new Map(e.contractions[i]),used=new Set();for(let j=0;j<64;j++)if(i!==j){let [K,p]=pairloc.get(Math.min(i,j)*64+Math.max(i,j)),key=dkey(K,p,p);assert(x.get(key)===1,"contract diagonal");used.add(key)}assert(used.size===63&&x.size===64&&x.get("g:"+i)===-31,"contraction");assert(eq(e.kinetic[i][1],scale(asQ(gamma(i)),-1)),"kinetic");counts.contractions++}
let slater=[];for(let trial=0;trial<6;trial++){let occ=new Set(Array.from({length:64},(_,i)=>i).sort((a,b)=>((a*17+trial*29)%67)-((b*17+trial*29)%67)).slice(0,32));if(trial===3)occ=new Set(Array.from({length:32},(_,i)=>i*2));if(trial===4)occ=new Set(Array.from({length:64},(_,i)=>i).sort((i,j)=>sgn(plus(asQ(gamma(j)),scale(asQ(gamma(i)),-1)))).slice(0,32));if(trial===5)occ=new Set(Array.from({length:64},(_,i)=>i).filter(i=>i%8<4));assert(occ.size===32,"slater count");
let E=[0,0];for(let[K,block]of pairblocks.entries())for(let[x,p]of block.entries())if(p.every(k=>occ.has(k)))E=plus(E,en.get(dkey(K,x,x))||[0,0]);
 // Wick independently in cyclotomic integers via sum_{p,q} z^{p-q}; |<c†c>|² correction. 128 bond terms ×2.
 let ss=[0,0,0,0];for(let dir of [0,1])for(let i of occ)for(let j of occ)ss=plus(ss,root(xy(i)[dir]-xy(j)[dir]));let W=asQ(ss),pot=[4096-W[0]*2,-W[1]*2];assert(eq(E,pot)&&eq(E,expected.compiler.checkedDeterminants[trial].potentialNumeratorQsqrt2Over64),"Slater Fourier/Wick");slater.push([trial,...E]);counts.slater++;
}
assert(counts.D===32784&&counts.Q===32784&&counts.G===133120&&counts.energyNonzero===30144&&counts.fourier===32784&&counts.contractions===64&&counts.slater===6,"full counts");
const sLo=1414213562373095048n,sHi=sLo+1n,S=10n**18n;assert(sLo*sLo<2n*S*S&&sHi*sHi>2n*S*S,"directed sqrt2");
let summary={...original.compiled};delete summary.export;assert(JSON.stringify(summary)===JSON.stringify(expected.compiler),"author self replay");
return{configs,tested,absSpectrum:abs,Ddimensions:pairblocks.map(x=>x.length),Gdimensions:gblocks.map(x=>x.length),counts,slater,sqrt2:[String(sLo),String(sHi),String(S)],solverUnknowns:32848,solverBlocks:192,authorSelfReplay:true};
}

if(typeof require!=="undefined"&&require.main===module){const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");let root=process.argv[2]||".",read=(f,s)=>{let b=fs.readFileSync(path.join(root,f));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==s)throw Error(f+" hash");return b.toString()};let a=read("checker.js","33844b3e2266ff96ca4aefb23c2496237eaa4647"),r=JSON.parse(read("results.json","1c52234e7bf604127cbf9adf5395d691405ecf10"));console.log(JSON.stringify(audit(a,r),null,2));}
