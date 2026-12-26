const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a};function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
const P=s=>{let z=String(s);if(z.includes("/"))return q(...z.split("/"));let [a,b=""]=z.split(".");return q(a+b,10n**BigInt(b.length))},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join("/"),min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));function ck(c,s){if(!c)throw Error(s)}
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale)}
function geometry(L){
 let M=4*L,N=4*M,id=(x,y,z)=>((x+2)%2)+2*((y+2)%2)+4*((z+L)%L),D=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],pairs=new Map(),sitePairs=Array.from({length:M},()=>[]),down=[],edges=new Set();
 for(let z=0;z<L;z++)for(let y=0;y<2;y++)for(let x=0;x<2;x++){let t=D.map(([a,b,c],s)=>[id(x-a,y-b,z-c),s]);if(new Set(t.map(x=>x[0])).size!==4)throw Error("alias");down.push(t);for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let a=t[i],b=t[j];if(a[0]>b[0])[a,b]=[b,a];let k=a[0]+","+b[0],edge=(4*a[0]+a[1])+","+(4*b[0]+b[1]);if(edges.has(edge))throw Error("edge");edges.add(edge);if(!pairs.has(k))pairs.set(k,[]);pairs.get(k).push([a,b]);}}
 let doubles=0,singles=0;for(let [k,v] of pairs){if(v.length===1){singles++;continue}if(v.length!==2)throw Error("multiplicity");doubles++;for(let s=0;s<2;s++){let a=v[0][s],b=v[1][s];if(a[0]!==b[0]||a[1]===b[1])throw Error("same endpoint");sitePairs[a[0]].push([a[1],b[1]].sort((a,b)=>a-b).join(","));}}
 if(sitePairs.some(a=>a.sort().join(";")!=="0,1;0,2;1,2"))throw Error("triangle");if(edges.size!==6*M||down.length!==M)throw Error("cover");let deg=Array(N).fill(0);for(let s of edges){for(let i of s.split(",").map(Number))deg[i]++}if(deg.some(x=>x!==3))throw Error("degree");
 return {L,M,N,down:down.length,cross:edges.size,singles,doubles,upPairs:pairs.size,duplicateTypes:sitePairs[0],naiveB:[3*(singles+4*doubles),16],refinedB:[23*M,16]};
}function physical(sel,cert){
 const O=q(0),I=q(1),s=10n**40n,down=x=>low(x,s),up=x=>N(low(N(x),s)),outlo=x=>str(low(x,10n**12n)),outhi=x=>str(N(low(N(x),10n**12n)));
 function logUnit(x){ck(cmp(x,I)>=0n&&cmp(x,q(2))<=0n,"log");let y=up(D(S(x,I),A(x,I))),yy=up(pow(y,2)),a=O,t=y;for(let j=0;j<90;j++){a=up(A(a,D(t,q(2*j+1))));t=up(M(t,yy))}return up(M(q(2),A(a,D(t,M(q(181),S(I,yy))))))}
 let ln2=logUnit(q(2));function logUp(x){let k=0;while(cmp(x,q(2))>0n){x=D(x,q(2));k++;}return A(logUnit(x),M(q(k),ln2))}
 function exm(x){if(cmp(x,O)<=0n)return I;let k=1;while(cmp(x,q(k))>0n)k*=2;let y=down(D(x,q(k))),v=I,t=I;for(let j=1;j<=40;j++){t=down(D(M(t,y),q(j)));v=down(A(v,t))}let z=up(D(I,v));while(k>1){z=up(pow(z,2));k/=2}return z}
 let beta=[0,1,2,3,4,6,8].map(x=>q(x,2)),ent=beta.map(b=>{let Z=sum([q(2),M(q(9),exm(b)),M(q(5),exm(M(q(3),b)))]);return {beta:str(b),a:D(A(M(q(3,2),b),logUp(Z)),q(4)),c:D(b,q(2))}});
 let Smax=(e,z)=>A(z.a,M(z.c,e)),def=(e)=>{let star=O,pair=O;for(let a of cert.star)star=max(star,D(S(q(a.allSectorMu,4000000),e),q(a.l4,4)));for(let a of cert.pair)pair=max(pair,D(S(q(3*a.mu,2000000),e),q(3*a.l4,4)));return [star,pair]};
 let rows=[];for(let a of sel){let g=geometry(a.L),U=P(a.U),prev=P(a.previous),cut=q(-3,8),B=q(...g.refinedB),BN=q(...g.naiveB),Ne=q(a.N);
 function cap(e,b){let gap=S(cut,e);return cmp(gap,O)>0n?D(b,A(b,pow(M(Ne,gap),2))):I}
 let ground={new:outhi(cap(U,B)),oldU:outhi(cap(prev,B)),naive:outhi(cap(U,BN)),star:outlo(def(U)[0]),pair:outlo(def(U)[1]),oldStar:outlo(def(prev)[0])};
 let ts=[];for(let z of ["0",".005",".01",".015",".02",".025",".03",".04",".05",".06",".07",".08",".09",".1",".12",".15",".2"]){let T=P(z),forms={},cache=new Map();for(let [kind,b,E0,es] of [["new",B,U,ent],["oldU",B,prev,ent],["naive",BN,U,ent],["dimension",B,U,[ent[0]]]]){
 let e=I;for(let r of es){let den=S(I,M(T,r.c));if(cmp(den,O)>0n)e=min(e,D(A(E0,M(T,r.a)),den));}
 let d=def(e),best=min(I,S(I,d[0])),which="mean",chosen=null;
 if(T[0]===0n){best=min(best,cap(E0,b));which="ground";}else for(let h of [1,2,3,4,5,6,7]){let Ecut=A(E0,M(q(h,8),S(cut,E0))),pp=cap(Ecut,b);let tail=I;
 let key=kind==="naive"?"new"+h:kind+h;if(cache.has(key))tail=cache.get(key);else {let gmax=O;for(let r of es){let den=S(I,M(T,r.c));if(cmp(den,O)<=0n)continue;let gap=S(S(M(den,Ecut),M(T,r.a)),E0);gmax=max(gmax,gap);}if(cmp(gmax,O)>0n)tail=exm(D(M(Ne,gmax),T));cache.set(key,tail);}
 let val=A(pp,M(S(I,pp),tail));if(cmp(val,best)<0n){best=val;which="spectral";chosen={h,tail:outhi(tail),low:outhi(pp)};}}
 forms[kind]={energy:outhi(e),star:outlo(d[0]),pair:outlo(d[1]),cap:outhi(best),meanFromJoint:outlo(D(S(I,best),q(g.M))),meanBest:outlo(max(d[0],D(S(I,best),q(g.M)))),method:which,chosen};}
 ts.push({T:z,forms,strict:cmp(P(forms.new.cap),I)<0n,improvedOld:cmp(P(forms.new.cap),P(forms.oldU.cap))<0n,improvedNaive:cmp(P(forms.new.cap),P(forms.naive.cap))<0n,improvedDim:cmp(P(forms.new.cap),P(forms.dimension.cap))<0n,meanGain:cmp(P(forms.new.star),P(forms.new.pair))>0n});}
 let th=O;for(let c of cert.star){let h=q(c.allSectorMu,4000000),delta=S(h,U);if(cmp(delta,O)<=0n)continue;for(let r of ent){let v=D(delta,Smax(h,r));if(cmp(M(v,r.c),I)<0n)th=max(th,v);}}let lo=low(th,10n**6n),hi=A(lo,q(1,1000000));ck(cmp(lo,th)<0n&&cmp(th,hi)<0n,"threshold bracket");ground.meanFromJoint=outlo(D(S(I,cap(U,B)),q(g.M)));ground.meanBest=outlo(max(def(U)[0],D(S(I,cap(U,B)),q(g.M))));rows.push({id:a.id,geometry:g,ground,meanThreshold:str(lo),meanNext:str(hi),thermal:ts});
 }
 return {entropy:ent.map(z=>({beta:z.beta,a:str(z.a),c:str(z.c)})),rows};
}