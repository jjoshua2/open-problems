function audit(ref){
const n=16,idx=(x,y)=>((x+4)%4)*4+(y+4)%4,coords=Array.from({length:16},(_,i)=>[Math.floor(i/4),i%4]),E=[];
for(let [x,y]of coords)for(let [c,dx,dy]of [[0,-1,0],[1,0,-1],[2,0,0]])E.push([idx(x,y),16+idx(x+dx,y+dy),c]);
if(new Set(E.map(x=>x.slice(0,2).join())).size!==48)throw Error("edges");let incidence=Array.from({length:32},()=>[]);E.forEach(([a,b],j)=>{incidence[a].push(j);incidence[b].push(j)});if(incidence.some(x=>x.length!==3))throw Error("degree");
const other=(j,a)=>E[j][0]+E[j][1]-a,byColor=(a,c)=>incidence[a].find(j=>E[j][2]===c),walk=(a,colors)=>{let out=[];for(let c of colors){let j=byColor(a,c);out.push(j);a=other(j,a)}return{a,edges:out}};
let faces=coords.map(([x,y])=>{let a=idx(x,y),w=walk(a,[0,1,2,0,1,2]);if(w.a!==a||new Set(w.edges).size!==6)throw Error("face");return w.edges});
let loops=[walk(0,[0,2,0,2,0,2,0,2]),walk(0,[1,2,1,2,1,2,1,2])];if(loops.some(w=>w.a!==0))throw Error("loops");
let counts=Array(48).fill(0);for(let face of faces)for(let j of face)counts[j]++;if(counts.some(x=>x!==2))throw Error("incidence");
function rank(A){let piv=new Map,r=0;for(let row of A){let v=row.reduce((s,j)=>s^(1n<<BigInt(j)),0n);while(v){let p=v.toString(2).length-1;if(piv.has(p))v^=piv.get(p);else{piv.set(p,v);r++;break}}}return r}
let faceRank=rank(faces),cycleRank=rank([...faces,...loops.map(x=>x.edges)]);if(faceRank!==15||cycleRank!==17)throw Error("topology");
// independent tree construction: connectivity BFS on incrementally accepted edges, same ordered greedy criterion
let tree=[],extra=[],adj=Array.from({length:32},()=>[]);
function connected(a,b){let q=[a],seen=new Set(q);for(let x of q)for(let j of adj[x]){let y=other(j,x);if(!seen.has(y)){seen.add(y);q.push(y)}}return seen.has(b)}
for(let j=0;j<E.length;j++){let[a,b]=E[j];if(connected(a,b))extra.push(j);else{tree.push(j);adj[a].push(j);adj[b].push(j)}}if(tree.length!==31||extra.length!==17)throw Error("tree");
// Clifford monomials canonical increasing gamma, phase i^p, mask.
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n},phase=(p=0)=>[p,0n],gen=i=>[0,1n<<BigInt(i)],mm=(a,b)=>{let inv=0,v=b[1];while(v){let t=v&-v;inv+=pop(a[1]&~(t*2n-1n));v-=t}return[(a[0]+b[0]+2*inv)%4,a[1]^b[1]]},word=(ids,p=0)=>ids.reduce((a,i)=>mm(a,gen(i)),phase(p)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],sigma=(a,c)=>word([4*a+c,4*a+3],1),D=a=>word([4*a,4*a+1,4*a+2,4*a+3]),U=j=>{let[a,b,c]=E[j];return word([4*a+c,4*b+c],1)},P=i=>word([4*i+3,4*(16+i)+3],1),prod=A=>A.reduce(mm,phase());
for(let a=0;a<32;a++){if(!eq(mm(D(a),D(a)),phase())||!eq(mm(sigma(a,0),sigma(a,1)),mm(phase(1),mm(sigma(a,2),D(a)))))throw Error("Pauli");for(let j=0;j<48;j++){let z=mm(mm(D(a),U(j)),D(a)),v=E[j].slice(0,2).includes(a)?mm(phase(2),U(j)):U(j);if(!eq(z,v))throw Error("gauge action")}}
for(let [j,[a,b,c]]of E.entries()){let sp=mm(sigma(a,c),sigma(b,c)),bondP=word([4*a+3,4*b+3],1);if(!eq(sp,mm(phase(2),mm(U(j),bondP))))throw Error("bond sign")}
for(let face of faces){let sites=new Map;for(let j of face){let[a,b,c]=E[j];for(let x of[a,b]){if(!sites.has(x))sites.set(x,[]);sites.get(x).push(c)}}let W=prod([...sites].map(([a,c])=>sigma(a,[0,1,2].find(x=>!c.includes(x))))),dd=prod([...sites.keys()].map(D)),uu=prod(face.map(U));if(!eq(mm(W,dd),uu))throw Error("face Clifford");}
let Dall=prod(Array.from({length:32},(_,i)=>D(i))),UP=mm(prod(E.map((_,j)=>U(j))),prod(Array.from({length:16},(_,i)=>P(i))));if(!eq(Dall,UP))throw Error("global parity sign");
const rows=[],F=10n**55n,sign=(x)=>x<0n?-1n:x>0n?1n:0n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
function sqrt(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m}return [l,l*l===n?l:h]}
const rt=sqrt(2n*F*F),interval=([a,b])=>b>=0n?[a*F+b*rt[0],a*F+b*rt[1]]:[a*F+b*rt[1],a*F+b*rt[0]],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,b)=>[a[0]*b[0]+2n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
// determinant by integer subset permutation dynamic, exact independent of Bareiss
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function det(A){let N=A.length,dp=Array(1<<N).fill(0n);dp[0]=1n;let cols=A.map(r=>r.map((v,j)=>[j,v]).filter(x=>x[1]));for(let m=0;m<(1<<N)-1;m++){let a=dp[m];if(!a)continue;let i=pc(m);for(let [j,v]of cols[i])if(!(m&(1<<j))){let s=pc(m>>>(j+1))%2?-1n:1n;dp[m|(1<<j)]+=s*a*v}}return dp.at(-1)}
function evalPoly(p,x){return p.reduce((v,c)=>v*x+c,0n)}
// independent polynomial from determinant samples at 17 integer nodes via Newton forward interpolation with integer-scaled rational polynomial
function char(C){let ds=Array.from({length:17},(_,k)=>det(C.map((r,i)=>r.map((v,j)=>(i===j?BigInt(k):0n)-v)))),diff=ds.slice(),scale=1n;for(let i=1;i<=16;i++)scale*=BigInt(i);let poly=Array(17).fill(0n),basis=[1n],fac=1n;for(let k=0;k<=16;k++){for(let i=0;i<basis.length;i++)poly[i]+=diff[0]*basis[i]*(scale/fac);diff=diff.slice(1).map((v,i)=>v-diff[i]);let b=Array(basis.length+1).fill(0n);for(let [i,v]of basis.entries()){b[i]-=BigInt(k)*v;b[i+1]+=v}basis=b;fac*=BigInt(k+1)}
let out=poly.reverse().map(v=>{if(v%scale)throw Error("nonintegral characteristic");return v/scale});for(let k=0;k<=16;k++)if(evalPoly(out,BigInt(k))!==ds[k])throw Error("interpolation");return out}
for(let sx of [1,-1])for(let sy of [1,-1]){
let u=E.map(([a,b,c])=>c===0&&coords[a][0]===0?sx:c===1&&coords[a][1]===0?sy:1);
if(faces.some(f=>f.reduce((p,j)=>p*u[j],1)!==1))throw Error("vortex");let wind=loops.map(w=>w.edges.reduce((p,j)=>p*u[j],1));if(wind.join()!==[sx,sy].join())throw Error("Wilson signs");
let g=new Map([[0,1]]),q=[0];for(let a of q)for(let j of adj[a]){let b=other(j,a);if(!g.has(b)){g.set(b,g.get(a)*u[j]);q.push(b)}}if(g.size!==32)throw Error("tree fix");let mask=extra.reduce((s,j,b)=>s+(g.get(E[j][0])*u[j]*g.get(E[j][1])===-1?2**b:0),0);
let B=Array.from({length:16},()=>Array(16).fill(0n));E.forEach(([a,b],j)=>B[a][b-16]=BigInt(u[j]));let C=B.map(a=>B.map(b=>a.reduce((v,x,k)=>v+x*b[k],0n))),db=det(B),ch=char(C),A=ref.rows.find(r=>r.mask===mask);
if(!A||String(db)!==A.det||ch.map(String).join()!==A.char.join())throw Error("det/char");
// Exact analytic twisted momenta in Q(sqrt(2),i), represent real and imaginary parts in Z[sqrt2]/2. f=1+exp(ikx)+exp(iky), square modulus.
let phases=[[[2n,0n],[0n,0n]],[[0n,1n],[0n,1n]],[[0n,0n],[2n,0n]],[[0n,-1n],[0n,1n]],[[-2n,0n],[0n,0n]],[[0n,-1n],[0n,-1n]],[[0n,0n],[-2n,0n]],[[0n,1n],[0n,-1n]]];
let z=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++){let x=phases[2*i+(sx<0?1:0)],y=phases[2*j+(sy<0?1:0)],re=plus([2n,0n],plus(x[0],y[0])),im=plus(x[1],y[1]),n=plus(times(re,re),times(im,im));if(n.some(v=>v%4n))throw Error("radical");let zz=n.map(v=>v/4n),iv=interval(zz);if(iv[0]<=0n)throw Error("zero");z.push({z:zz,s:[sqrt(iv[0]*F)[0],sqrt(iv[1]*F)[1]]})}
z.sort((a,b)=>a.s[0]<b.s[0]?-1:a.s[0]>b.s[0]?1:0);
let poly=[[1n,0n]];for(let v of z){let p=Array.from({length:poly.length+1},()=>[0n,0n]);for(let[i,c]of poly.entries()){p[i]=plus(p[i],c);p[i+1]=plus(p[i+1],times(c,v.z.map(x=>-x)))}poly=p}if(poly.some((x,i)=>x[1]!==0n||x[0]!==ch[i]))throw Error("analytic spectrum");
for(let [i,v]of z.entries()){let ar=A.singular[i];if(v.z.map(String).join()!==ar.z.join()||v.s[0]<BigInt(ar.s[0])*10n**15n||v.s[1]>BigInt(ar.s[1])*10n**15n)throw Error("spectrum enclosure")}
let total=z.reduce((p,x)=>plus(p,x.s),[0n,0n]),target=u.reduce((p,x)=>p*x,1),vac=Number(sign(db)),allowed=target===vac,raw=allowed?[-total[1],-total[0]]:[-total[1]+2n*z[0].s[0],-total[0]+2n*z[0].s[1]],matter=[2n*(z[0].s[0]+z[1].s[0]),2n*(z[0].s[1]+z[1].s[1])];if(target!==A.target||vac!==A.vac||allowed!==A.vacuumAllowed)throw Error("parity");
rows.push({sx,sy,mask,det:db,char:ch,wind,z,target,vac,allowed,total,raw,matter})
}
let good=rows.filter(r=>r.allowed),bad=rows.find(r=>!r.allowed),masks=good.map(r=>r.mask).sort((a,b)=>a-b);if(masks.join()!=="31881,98953,130560"||bad.mask!==0||good.some(r=>r.char.join()!==good[0].char.join()))throw Error("degeneracy");
// prior refined ground negative lower (positive magnitude) minus exact largest vortex magnitude bound
const nG=21575354198186935718026n,dG=858612087820612432747n,nV=6585401n,dV=262144n,vort=68631n*10n**48n;
if((nG*dV-nV*dG)*10000000n<68631n*dG*dV)throw Error("prior gap");
let ground=good[0].raw,fourth=[bad.raw[0]-ground[1],bad.raw[1]-ground[0]],matter=good[0].matter;if(fourth[0]<=vort||matter[0]<=vort)throw Error("gap");let physical=[fl(vort,4n),ce(matter[1],4n)];
if(physical[0]<15n*F/10000n||physical[1]>F/2n)throw Error("gates");
return JSON.parse(JSON.stringify({scale:F,faceRank,cycleRank,faceCount:faces.length,tree:tree.length,extra:extra.length,globalSign:1,rows,masks,multiplicity:3,physicalHilbert:2n**32n,ground,fourth,matter,vort,priorVortexExact:[nG*dV-nV*dG,dG*dV],physical,primary:true,secondary:true},(_,x)=>typeof x==="bigint"?String(x):x))
}