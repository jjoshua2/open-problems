function build(w){
 const n=w.n,U=BigInt(w.U),sn=BigInt(Math.round(w.ss[0]*20)),g=316227766017n,Qg=100000000000n,den=400n*5n*Qg*Qg,g2=g*g;
 const pop=m=>{let p=0;for(;m;m&=m-1)p++;return p};let masks=[];for(let m=0;m<1<<n;m++)if(pop(m)===n/2)masks.push(m);
 let q=new Map();for(let a of masks)for(let b of masks)q.set(a+(b<<n),BigInt(w.q[q.size][0]));let id=0,cache=new Map(),V=[];
 const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v),mk=(map)=>{for(let [k,v] of map)if(!v)map.delete(k);let i=id++;V[i]=map;return i};
 let qid=mk(q),ap=new Map(),diag=m=>{let a=m&((1<<n)-1),b=m>>n,D=BigInt(pop(a&b)),N=BigInt(pop(m)),M=BigInt(n)-N+2n*D;return den*U*D+g2*(400n*(BigInt(n)-2n*N)+(sn*sn-40n*sn)*M)};
 function car(i,k,cr){let key=i+":"+k+":"+cr;if(ap.has(key))return ap.get(key);let out=new Map();for(let [m,v] of V[i])if(Boolean(m>>k&1)!==cr)out.set(m^(1<<k),pop(m&((1<<k)-1))%2?-v:v);let j=mk(out);ap.set(key,j);return j}
 function parity(i){let m=V[i].keys().next().value;if(m===undefined)return 1n;return pop(m)%2?-1n:1n}
 // centered H0 proposal Q: round exact y, c diagonal to milli precision, subtract per-block numerical seed energy
 let yy=BigInt(w.yy),shift=BigInt(w.shift);
 function hloc(i){let key="h:"+i;if(ap.has(key))return ap.get(key);let out=new Map();for(let [m,v] of V[i]){add(out,m,v*((diag(m)*1000n/den)-shift));for(let s=0;s<2;s++)for(let p=0;p<n-1;p++){let k=p+s*n;if(((m>>k)^(m>>(k+1)))&1)add(out,m^(3<<k),-yy*v)}}let j=mk(out);ap.set(key,j);return j}
 // vectors are [integer factor, left ID,right ID]
 function simp(a){let m=new Map();for(let [c,i,j] of a)if(V[i].size&&V[j].size)add(m,i+":"+j,c);return [...m].filter(x=>x[1]).map(([k,c])=>[c,...k.split(":").map(Number)])}
 function seam(a){let out=[];for(let [c,i,j] of a)for(let s=0;s<2;s++){let k=n-1+s*n,l=s*n,p=parity(i);out.push([-c*p,car(i,k,true),car(j,l,false)]);out.push([c*p,car(i,k,false),car(j,l,true)])}return simp(out)}
 function h0(a){return simp(a.flatMap(([c,i,j])=>[[c,hloc(i),j],[c,i,hloc(j)]]))}
 let P=[[1n,qid,qid]],A=seam(P),B=h0(A),C=seam(A),D=h0(B),E=seam(B);
 let basis=[P,A,B,C],labels=["P","KP","H0' KP","K²P"];
 function dots(i,j){let key=i+":"+j;if(cache.has(key))return cache.get(key);let z=0n,v=0n,k=0n;
 // empty / incompatible number sectors skip, but cache exact
 for(let [m,a] of V[i]){let b=V[j].get(m)||0n;z+=a*b;v+=a*b*diag(m);
 for(let s=0;s<2;s++)for(let p=0;p<n-1;p++){let h=p+s*n;if(((m>>h)^(m>>(h+1)))&1)k-=a*(V[j].get(m^(3<<h))||0n)}}
 let r=[z,v,k];cache.set(key,r);cache.set(j+":"+i,r);return r}
 function mat(a,b,hm){let g=0n,v=0n,k=0n;for(let [c,i,j] of a)for(let [d,u,w] of b){let l=dots(i,u),r=dots(j,w),f=c*d;g+=f*l[0]*r[0];if(hm){v+=f*(l[1]*r[0]+l[0]*r[1]);k+=f*(l[2]*r[0]+l[0]*r[2])}}
 return [g,v,k]}
 let G=[],H=[],KK=[];let sb=basis.map(seam);
 for(let i=0;i<basis.length;i++){G[i]=[];H[i]=[];KK[i]=[];for(let j=0;j<basis.length;j++){if(j<i){G[i][j]=G[j][i];H[i][j]=H[j][i];KK[i][j]=KK[j][i];continue}let [g,v,k]=mat(basis[i],basis[j],true);k+=mat(basis[i],sb[j],false)[0];G[i][j]=g;H[i][j]=v;KK[i][j]=k;}}
 if(G[0][0]<=0n||G[1][1]<=0n)throw Error("bad Gram");
 const stringify=m=>m.map(row=>row.map(String));return {U:w.U,s:w.ss[0],yy:String(yy),shift:String(shift),labels,terms:basis.map(x=>x.length),G:stringify(G),V:stringify(H),K:stringify(KK),den:String(den),vectors:V.length,cache:cache.size};
}
function pair(w){
 const n=w.n,U=BigInt(w.U),sn=BigInt(Math.round(w.ss[0]*20));if(w.ss.length!==1||Number(sn)/20!==w.ss[0])throw Error("branch");
 const g=316227766017n,Qg=100000000000n,den=400n*5n*Qg*Qg,g2=g*g,S=10n**40n;
 const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 let p=g2*2n*sn*sn,q=2n*25n*Qg*Qg*400n,t=0;while(2n*p>q){q*=2n;t++}
 let yl=S,yh=S,tl=S,th=S;for(let j=1n;j<=80n;j++){tl=fl(tl*p,q*j);th=ce(th*p,q*j);if(j%2n){yl-=th;yh-=tl}else{yl+=tl;yh+=th}}yl-=ce(th*p,81n*q);while(t--){yl=fl(yl*yl,S);yh=ce(yh*yh,S)}
 let masks=[];for(let m=0;m<1<<n;m++)if(pop(m)===n/2)masks.push(m);let f=new Map();for(let a of masks)for(let b of masks)f.set(a+(b<<n),BigInt(w.q[f.size][0]));
 function pop(m){let x=0;for(;m;m&=m-1)x++;return x}
 function apply(f,k,creation){let a=new Map();for(let [m,v] of f){if(Boolean(m>>k&1)===creation)continue;let z=m^(1<<k),s=pop(m&((1<<k)-1))%2?-1n:1n;a.set(z,v*s)}return a}
 function moment(f){let Z=0n,V=0n,K=0n;for(let [m,v] of f){let a=m&((1<<n)-1),b=m>>n,D=BigInt(pop(a&b)),N=BigInt(pop(a)+pop(b)),M=BigInt(n)-N+2n*D;Z+=v*v;V+=v*v*(den*U*D+g2*(400n*(BigInt(n)-2n*N)+(sn*sn-40n*sn)*M));
 for(let sp=0;sp<2;sp++)for(let i=0;i<n-1;i++){let k=i+sp*n;if(((m>>k)^(m>>(k+1)))&1)K-=v*(f.get(m^(3<<k))||0n)}
 }return [Z,V,K]}
 let [Z,V,K]=moment(f),B=0n,V2=0n,K2=0n,channels=[];
 for(let sp=0;sp<2;sp++)for(let cr of [true,false]){let a=moment(apply(f,n-1+sp*n,cr)),b=moment(apply(f,sp*n,!cr));B+=a[0]*b[0];V2+=a[1]*b[0]+b[1]*a[0];K2+=a[2]*b[0]+b[2]*a[0];channels.push([a.map(String),b.map(String)])}
 let rows=[];for(let eps=-50;eps<=0;eps++){let e=BigInt(eps),d=100n,NN=Z*Z*d*d+e*e*B,VV=2n*V*Z*d*d+e*e*V2,KK=2n*K*Z*d*d+2n*e*d*B+e*e*K2,lo=VV*S+KK*(KK<0n?yh:yl)*den,hi=VV*S+KK*(KK<0n?yl:yh)*den,dd=NN*den*S*BigInt(2*n),scale=10n**12n;rows.push({eps,lo:String(fl(lo*scale,dd)),hi:String(ce(hi*scale,dd))})}
 let best=rows.reduce((x,y)=>BigInt(y.hi)<BigInt(x.hi)?y:x);
 return {n,U:w.U,ss:w.ss,seed:[Z,V,K].map(String),B:String(B),V2:String(V2),K2:String(K2),channels,yl:String(yl),yh:String(yh),den:String(den),rows,best};
}
function heldout(build){
 let w={n:2,U:1,g:3.16227766017,w:5,ss:[.85],q:[[1,0],[2,0],[3,0],[4,0]],yy:"749",shift:"-6000"},r=build(w),den=BigInt(r.den),g2=316227766017n**2n,sn=17n,yy=749n,shift=-6000n;
 let pop=m=>{let p=0;for(;m;m&=m-1)p++;return p},add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v),hop=(m,i,j)=>{if(!(m>>j&1)||(m>>i&1))return null;let z=m^(1<<j),p=pop(m&((1<<j)-1))+pop(z&((1<<i)-1));return[z^(1<<i),p%2?1n:-1n]},diag=m=>{let D=BigInt(pop((m&3)&(m>>2&3))),N=BigInt(pop(m)),M=2n-N+2n*D;return den*D+g2*(400n*(2n-2n*N)+(sn*sn-40n*sn)*M)};
 let local=[];for(let a of [1,2])for(let b of [1,2])local.push(a+(b<<2));let P=new Map();for(let i=0;i<4;i++)for(let j=0;j<4;j++)P.set(local[i]+(local[j]<<4),BigInt(i+1)*BigInt(j+1));
 let seam=[[1,4],[3,6]],internal=[[0,1],[2,3],[4,5],[6,7]];
 function K(f,edges){let out=new Map();for(let [m,v] of f)for(let [i,j] of edges)for(let [a,b] of [[i,j],[j,i]]){let x=hop(m,a,b);if(x)add(out,x[0],x[1]*v)}return out}
 function Q(f){let out=new Map();for(let [m,v] of f)add(out,m,v*(diag(m&15)*1000n/den+diag(m>>4)*1000n/den-2n*shift));for(let [m,v] of K(f,internal))add(out,m,yy*v);return out}
 let A=K(P,seam),basis=[P,A,Q(A),K(A,seam)],checks=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++){let a=basis[i],b=basis[j],k=K(b,[...internal,...seam]),G=0n,V=0n,Km=0n;for(let [m,v] of a){let x=b.get(m)||0n;G+=v*x;V+=v*x*(diag(m&15)+diag(m>>4));Km+=v*(k.get(m)||0n)}
 if(String(G)!==r.G[i][j]||String(V)!==r.V[i][j]||String(Km)!==r.K[i][j])throw Error("heldout mismatch "+i+","+j);checks+=3}
 return {checks,r};}
function ray(r,q,y){let N=0n,V=0n,K=0n,S=10n**40n,scale=10n**12n;if(q.length!==4||q.some(x=>!/^[-]?\d+$/.test(x)))throw Error("coefficient format");for(let i=0;i<q.length;i++)for(let j=0;j<q.length;j++){let c=BigInt(q[i])*BigInt(q[j]);N+=c*BigInt(r.G[i][j]);V+=c*BigInt(r.V[i][j]);K+=c*BigInt(r.K[i][j]);}if(N<=0n)throw Error("norm");let yl=BigInt(y.yl),yh=BigInt(y.yh),den=BigInt(r.den),a=V*S+K*(K<0n?yh:yl)*den,b=V*S+K*(K<0n?yl:yh)*den,dd=16n*N*den*S,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);return{N:String(N),V:String(V),K:String(K),lo:String(fl(a*scale,dd)),hi:String(ce(b*scale,dd)),q}}
function transferRows(r,old){let x=[];for(let a of r){let s=old.find(z=>z.U===a.U),fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ce=(x,y)=>-fl(-x,y);let n=504n,lo=fl(496n*BigInt(a.lo)+8n*BigInt(s.rows.at(-1).lo),n),hi=ce(496n*BigInt(a.hi)+8n*BigInt(s.rows.at(-1).hi),n);x.push({U:a.U,kind:a.kind,site32:[a.lo,a.hi],site504:[String(lo),String(hi)],gain32:String(BigInt(s.best.hi)-BigInt(a.hi))})}return x}
function replayFollow(witnesses,coeff,expectedMats,expectedRows,expectedTransfer,expectedToy,oldPairs){
 const constants=[["749","-30877",.85],["774","-27820",.8]];
 if(witnesses.length!==2||coeff.length!==3||expectedMats.length!==2||oldPairs.length!==2)throw Error("packet shape");
 let m=[],old=[];for(let i=0;i<2;i++){let w=witnesses[i],c=constants[i];if(w.n!==8||w.U!==i+1||w.w!==5||w.g!==3.16227766017||w.ss.length!==1||w.ss[0]!==c[2]||w.q.length!==4900||w.q.some(a=>a.length!==2||!Number.isSafeInteger(a[0])||a[1]!==0))throw Error("witness guard");let a=build({...w,yy:c[0],shift:c[1]}),b=pair(w);if(JSON.stringify(a)!==JSON.stringify(expectedMats[i])||JSON.stringify(b)!==JSON.stringify(oldPairs[i]))throw Error("matrix or inherited anchors");m.push(a);old.push(b)}
 let rows=coeff.map(a=>({U:a.U,kind:a.kind,...ray(m[a.U-1],a.q,old[a.U-1])}));if(JSON.stringify(rows)!==JSON.stringify(expectedRows))throw Error("rows");let transfer=transferRows(rows,old);if(JSON.stringify(transfer)!==JSON.stringify(expectedTransfer))throw Error("transfer");let h=heldout(build);if(JSON.stringify(h)!==JSON.stringify(expectedToy))throw Error("toy");return {matrixEntries:96,heldout:h.checks,rows,transfer};
}