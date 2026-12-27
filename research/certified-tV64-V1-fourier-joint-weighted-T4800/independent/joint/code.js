
function v1IndependentSetup(){
 const M=65536,pc=new Uint8Array(1<<20),words=Array.from({length:17},()=>[]);
 for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
 for(let i=0;i<M;i++)words[pc[i]].push(i);
 function permute(mask,perm){let list=[],dest=0,sg=1;for(let i=0;i<perm.length;i++)if(mask>>i&1){let j=perm[i];for(let k of list)if(k>j)sg=-sg;list.push(j);dest|=1<<j}return[dest,sg]}
 const maps={};for(let name of ["x","y","s","p"]){let dest=new Uint16Array(M),sg=new Int8Array(M),perm=Array.from({length:16},(_,i)=>{let x=i&3,y=i>>2;return name==="x"?3-x+4*y:name==="y"?x+4*(3-y):y+4*x});for(let m=0;m<M;m++){if(name==="p"){let y=65535,s=1;for(let i=15;i>=0;i--)if(m>>i&1){if((i%4+(i>>2)+pc[y&((1<<i)-1)])&1)s=-s;y^=1<<i}dest[m]=y;sg[m]=s}else [dest[m],sg[m]]=permute(m,perm)}
 for(let m=0;m<M;m++)if(dest[dest[m]]!==m||sg[m]*sg[dest[m]]!==1)throw Error("involutions");maps[name]={dest,sg}}
 function block(n,chars){let ix=new Int32Array(M).fill(-2),sg=new Int8Array(M),rep=[],sizes=[];for(let m of words[n]){if(ix[m]!==-2)continue;let orbit=[m],p=new Map([[m,1]]),bad=false;for(let j=0;j<orbit.length;j++){let x=orbit[j];for(let[name,ch]of Object.entries(chars)){let a=maps[name],y=a.dest[x],v=p.get(x)*a.sg[x]*ch;if(p.has(y)){if(p.get(y)!==v)bad=true}else{p.set(y,v);orbit.push(y)}}}
 for(let [x,v]of p){ix[x]=bad?-1:rep.length;sg[x]=bad?0:v}if(!bad){rep.push(m);sizes.push(orbit.length)}}return{ix,sg,rep,sizes}}
 function expand(wits){let orig=[];for(let w of wits){let b=block(w.n,w.chars);if(JSON.stringify(b.rep)!==JSON.stringify(w.rep)||JSON.stringify(b.sizes)!==JSON.stringify(w.sizes)||w.cut!==-4442452||w.scale!==262144)throw Error("witness");
 for(let j=0;j<w.vec.length;j++){let q=new Int32Array(M);for(let m of words[w.n])if(b.ix[m]>=0){let v=w.vec[j][b.ix[m]]*b.sg[m];if(!Number.isSafeInteger(v)||Math.abs(v)>=2**31)throw Error("vector range");q[m]=v}orig.push({i:w.i,n:w.n,col:j,chars:w.chars,q})}}
 function copy(a,name){let q=new Int32Array(M),g=maps[name];for(let m of words[a.n])q[g.dest[m]]=a.q[m]*g.sg[m];return {...a,n:name==="p"?16-a.n:a.n,chars:name==="p"?{...a.chars,PH:true}:{...a.chars,x:a.chars.y,y:a.chars.x,swap:true},q}}
 let states=[];for(let a of orig){states.push(a);if(a.chars.x===-1&&a.chars.y===1)states.push(copy(a,"s"))}for(let a of [...states])if(a.n<8)states.push(copy(a,"p"));return states
 }
 const uniPerm=Array.from({length:20},(_,i)=>i%4+4*(4-(i>>2))),ref=new Uint32Array(1<<20),rs=new Int8Array(1<<20);
 // Literal inversion parity for each union occupancy, no separate spectator formula.
 for(let x=0;x<1<<20;x++)[ref[x],rs[x]]=permute(x,uniPerm);
 return{pc,words,maps,expand,block,ref,rs}
}
function v1Gram(s,states,n){
 const B=-4542452,T=4800,Bn=[2398000,-748084,-2375326,-3725578,-4169099,-4402413,-4500526,-4528962,-4542452],f=r=>{r=Math.min(r,16-r);return r>=6?-4442452:Bn[r]},D=Array.from({length:5},(_,h)=>Array.from({length:5},(_,t)=>f(n-h)+f(n-t)-2*B-T));let L=1n,gcd=(a,b)=>b?gcd(b,a%b):a,guard=Infinity;for(let h=0;h<=4;h++)for(let t=0;t<=4;t++)if(n-h-t>=0&&n-h-t<=12){let z=BigInt(D[h][t]);if(z<=0n)throw Error("D");L=L*z/gcd(L,z);guard=Math.min(guard,D[h][t])}
 let W=D.map((r,h)=>r.map((d,t)=>n-h-t>=0&&n-h-t<=12?L/BigInt(d):0n)),cols=[],norms=[];for(let i=0;i<states.length;i++){let a=states[i],q=a.q,norm=0n,phase=0;for(let m of s.words[a.n]){let v=q[m];norm+=BigInt(v)**2n;if(v){let y=s.maps.y,p=q[y.dest[m]]*y.sg[m]/v;if(Math.abs(p)!==1||(phase&&phase!==p))throw Error("phase");phase=p}}
 norms.push({i:a.i,n:a.n,col:a.col,chars:a.chars,norm:String(norm),phase});}
 for(let t=0;t<16;t++)for(let i=0;i<states.length;i++){let a=states[i];if(a.n+s.pc[t]!==n)continue;let support=[];for(let m of s.words[a.n])if(a.q[m]){let x=m+(t<<16),wt=W[s.pc[m&15]][s.pc[t]];support.push([x,BigInt(a.q[m]),wt])}cols.push({t,i,r:a.n,phase:norms[i].phase*((s.pc[t]*a.n)&1?-1:1),support})}
 let k=cols.length,A=Array.from({length:k},(_,i)=>Array(i+1).fill(0n)),C=Array.from({length:k},(_,i)=>Array(i+1).fill(0n)),same=0,cross=0,products=0;
 // Independently contract literal left vectors and full 20-site signed reflections. Each product exact BigInt.
 for(let i=0;i<k;i++)for(let j=0;j<=i;j++){let a=cols[i],b=cols[j],v=states[b.i].q,va=states[a.i].q,aa=0n,cc=0n,rev=0n;
 if(a.t===b.t){same++;for(let [x,z,w]of a.support){let y=v[x&65535];if(y){aa+=z*BigInt(y)*w;products++}}}
 let m=n-s.pc[a.t]-s.pc[b.t];if(m>=0&&m<=12){cross++;for(let [x,z,w]of a.support){let y=s.ref[x];if((y>>16)===b.t){let val=v[y&65535];if(val){cc+=z*BigInt(val*s.rs[x])*w;products++}}}for(let [x,z,w]of b.support){let y=s.ref[x];if((y>>16)===a.t){let val=va[y&65535];if(val)rev+=z*BigInt(val*s.rs[x])*w}}if(cc!==rev)throw Error("full reflection cross symmetry")}
 A[i][j]=aa;C[i][j]=cc}
 let h=14695981039346656037n;for(let a of [A,C])for(let r of a)for(let v of r)for(let ch of String(v)+',')h=BigInt.asUintN(64,(h^BigInt(ch.charCodeAt(0)))*1099511628211n);
 return{n,k,D,L:String(L),den:L*2n**36n,guard,A,C,same,cross,products,norms,cols:cols.map(({support,...a})=>a),gramFNV:h.toString(16)}
}
function v1PSD(g,sign){let n=g.k,Q=2**36,Q2=BigInt(Q)**2n,den=g.den,T=(i,j)=>{let a=n-1-i,b=n-1-j;if(a<b)[a,b]=[b,a];return(a===b?den:0n)-g.A[a][b]-BigInt(sign)*g.C[a][b]},L=Array.from({length:n},(_,i)=>new Float64Array(i+1));for(let i=0;i<n;i++){let a=L[i];for(let j=0;j<=i;j++){let b=L[j],v=Number(T(i,j))/Number(den)-(i===j?.00001:0);for(let k=0;k<j;k++)v-=a[k]*b[k];if(i===j){if(!(v>0))throw Error("proposal");a[j]=Math.sqrt(v)}else a[j]=v/b[j]}}
 let Z=L.map(a=>Array.from(a,x=>{let v=Math.round(x*Q);if(!Number.isSafeInteger(v))throw Error("factor");return BigInt(v)})),m=Array(n).fill(0n),entries=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let dot=0n;for(let k=0;k<=j;k++)dot+=Z[i][k]*Z[j][k];let v=T(i,j)*Q2-den*dot;if(i===j)m[i]+=v;else{let a=v<0n?-v:v;m[i]-=a;m[j]-=a}entries++}
 let min=m.reduce((a,b)=>a<b?a:b);return{sign,pass:min>0n,entries,min:String(min),den:String(den*Q2),margin:Number(min)/Number(den*Q2)}
}
