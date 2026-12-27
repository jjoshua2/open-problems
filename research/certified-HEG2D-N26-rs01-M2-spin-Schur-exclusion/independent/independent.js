function independentM2(filter='all'){
const R=6,W=13,V=W*W,S=10n**12n,E=1191354434813977n,k=24166097335305n,a=19332877868244n,b=43388800000000n,vl=1106466806106n,vu=1106466806107n,self=-56101677711431n;
const assert=(v,m)=>{if(!v)throw Error(m)},floor=(x,y)=>x/y-(x<0n&&x%y?1n:0n),ceil=(x,y)=>-floor(-x,y),abs=x=>x<0n?-x:x,min=(x,y)=>x<y?x:y,max=(x,y)=>x>y?x:y,root=n=>{if(n<2n)return n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let t=(r+n/r)>>1n;if(t>=r)return r;r=t}};
const enc=(x,y,s)=>s*V+(x+R)*W+y+R,xyz=Array.from({length:2*V},(_,i)=>[Math.floor((i%V)/W)-R,(i%V)%W-R,Math.floor(i/V)]),K=xyz.map(([x,y])=>x*x+y*y),sp=i=>xyz[i][2],dist=(i,j)=>(xyz[i][0]-xyz[j][0])**2+(xyz[i][1]-xyz[j][1])**2,den=K=>a*BigInt(K)+b-E,pack=A=>String.fromCharCode(...A),sort=A=>A.sort((x,y)=>x-y);
const orbitals=Array.from({length:V},(_,i)=>i).sort((i,j)=>K[i]-K[j]||i-j);
function generate(n,limit,spin){let out={};function dfs(pos,st,c){if(st.length===n){(out[c]??=[]).push(sort(st.slice()));return}let remain=n-st.length;for(let j=pos;j<=V-remain;j++){let bound=c;for(let h=0;h<remain;h++)bound+=K[orbitals[j+h]];if(bound>limit)break;dfs(j+1,[...st,orbitals[j]+spin*V],c+K[orbitals[j]])}}dfs(0,[],0);return out}
let ups=generate(15,39,0),dns=generate(11,21,1);assert(JSON.stringify(Object.keys(ups))==='["38","39"]'&&JSON.stringify(Object.keys(dns))==='["20","21"]','minimum shells');assert(ups[38].length===28&&ups[39].length===224&&dns[20].length===6&&dns[21].length===32,'census');
let groups=new Map;for(let [u,d]of [[38,20],[38,21],[39,20]])for(let A of ups[u])for(let B of dns[d]){let st=sort([...A,...B]),m=st.reduce((s,i)=>[s[0]+xyz[i][0],s[1]+xyz[i][1]],[0,0]),key=m.join(),g=groups.get(key)||{st:[],K0:u+d};assert(g.K0===u+d&&((m[0]+m[1]-u-d)%2===0),'parity');g.st.push(st);groups.set(key,g)}
assert(groups.size===205,'momentum census');let reps=[];for(let [key,g]of groups){let [x,y]=key.split(',').map(Number);if(x<0||y<0||x<y)continue;let keys=new Set,images=new Set(g.st.map(pack));for(let flip of [false,true])for(let sx of [-1,1])for(let sy of [-1,1]){const f=([x,y,s])=>flip?[sx*y,sy*x,s]:[sx*x,sy*y,s],m=f([x,y,0]).slice(0,2).join(),other=groups.get(m);assert(other&&other.K0===g.K0&&other.st.length===g.st.length,'orbit size');let ims=new Set(other.st.map(pack));for(let A of g.st)assert(ims.has(pack(sort(A.map(i=>enc(...f(xyz[i])))))),'D4 image');keys.add(m)}assert(images.size===g.st.length,'duplicate parent');reps.push({shape:key,K0:g.K0,count:keys.size,st:g.st})}
assert(reps.length===32&&reps.filter(x=>x.K0===58).reduce((s,r)=>s+r.count*r.st.length,0)===168&&reps.filter(x=>x.K0===59).reduce((s,r)=>s+r.count*r.st.length,0)===2240,'weighted D4 coverage');
assert(den(60)>0n&&den(61)>0n,'complement pole');
const rad=new Map,amp=new Map;function radical(d){assert(d>0,'zero transfer');if(!rad.has(d)){let D=BigInt(d),l=root(vl*vl/D),h=root(vu*vu/D);if(h*h*D<vu*vu)h++;rad.set(d,[l,h])}return rad.get(d)}
function val(p,q,c){let d=dist(p,c),e=sp(p)===sp(q)?dist(q,c):0;if(d===e)return[0n,0n];let key=d*10000+e;if(!amp.has(key)){let [l,h]=radical(d);if(e){let [m,n]=radical(e);l-=n;h-=m}amp.set(key,[l,h])}return amp.get(key)}
const rank=(A,x)=>{let l=0,r=A.length;while(l<r){let m=(l+r)>>1;if(A[m]<x)l=m+1;else r=m}return l};
function pairCore(A,i,j){return A.filter((_,h)=>h!==i&&h!==j)}
function signed(p,q,c,d,sg){let [l,h]=val(p,q,c);return sg?[ -h,-l ]:[l,h]}
function getAmplitude(A,core,i,j,c,d){return signed(A[i],A[j],c,d,(i+j-1+rank(core,c)+rank(core,d))%2)}
function candidate(p,q,c,d,occ){return c<d&&!occ.has(c)&&!occ.has(d)&&sp(c)===sp(p)&&sp(d)===sp(q)&&xyz[p][0]+xyz[q][0]===xyz[c][0]+xyz[d][0]&&xyz[p][1]+xyz[q][1]===xyz[c][1]+xyz[d][1]}
function other(p,q,c,s){let x=xyz[p][0]+xyz[q][0]-xyz[c][0],y=xyz[p][1]+xyz[q][1]-xyz[c][1];return Math.abs(x)<=R&&Math.abs(y)<=R?enc(x,y,s):-1}
function allPairs(p,q,occ,fn){for(let c=sp(p)*V;c<(sp(p)+1)*V;c++){let d=other(p,q,c,sp(q));if(d>=0&&candidate(p,q,c,d,occ))fn(c,d)}}
function productRange(a,b,d){let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(p.reduce(min),d),ceil(p.reduce(max),d)]}
let tailCache=new Map;function tail(K0,c,d){let ky=[K0,c,d].join();if(tailCache.has(ky))return tailCache.get(ky);let z=0n;for(let m=R+1-c;m<=128;m++){assert(4*m>=d,'tail monotonic');let D=den(K0+2*m*m-d*m);assert(D>0n,'tail D');z+=ceil(8n*vu*vu,BigInt(m)*D)}assert(a*(BigInt(K0)+129n**2n-129n*BigInt(d))+b-E>=0n,'integral tail guard');z+=ceil(4n*vu*vu,a*128n**2n);tailCache.set(ky,z);return z}
function mc(p,q){let c=Math.max(...xyz[p].slice(0,2).map(Math.abs),...xyz[q].slice(0,2).map(Math.abs)),n=4n*BigInt(dist(p,q)),d=root(n);if(d*d<n)d++;assert(xyz[p].slice(0,2).every((x,i)=>Math.abs(x+xyz[q][i])<=R-2),'tail geometry');return[c,Number(d)]}
let out=[];
for(let {shape,K0,count,st}of reps.filter(r=>filter==='all'||filter==='even'&&r.K0===58||filter==='odd'&&r.K0===59&&r.shape!=='1,0'||r.shape===filter)){
let n=st.length,occ=st.map(A=>new Set(A)),pmap=new Map(st.map((A,i)=>[pack(A),i])),cores=new Map,holes=st.map((A,j)=>{let h=[];for(let i=0;i<26;i++)for(let l=i+1;l<26;l++){let core=pairCore(A,i,l),key=pack(core),[c,d]=mc(A[i],A[l]),t=tail(K0,c,d);let g=cores.get(key)||[];g.push([j,t]);cores.set(key,g);h.push({i,l,core,key,t})}return h});
let diag=Array(n).fill(0n),glo=Array.from({length:n},()=>Array(n).fill(0n)),ghi=Array.from({length:n},()=>Array(n).fill(0n)),hlo=Array.from({length:n},()=>Array(n).fill(0n)),hhi=Array.from({length:n},()=>Array(n).fill(0n)),links=0,inner=0,zero=0;
for(let j=0;j<n;j++){let A=st[j],d0=k*BigInt(K0)+self;for(let {i,l,core}of holes[j]){let p=A[i],q=A[l];if(sp(p)===sp(q))d0-=radical(dist(p,q))[1];allPairs(p,q,occ[j],(c,d)=>{let ab=getAmplitude(A,core,i,l,c,d);if(!ab[0]&&!ab[1]){zero++;return}let kc=K0-K[p]-K[q]+K[c]+K[d];if(kc===K0){let child=pack(sort([...core,c,d])),l2=pmap.get(child);assert(l2!==undefined&&l2!==j,'P child');assert(!hlo[j][l2]&&!hhi[j][l2],'P duplicate');hlo[j][l2]=ab[0];hhi[j][l2]=ab[1];inner++;return}assert(kc>=K0+2&&(kc-K0)%2===0,'Q parity');let D=den(kc),sq=ab[0]<=0n&&ab[1]>=0n?0n:min(ab[0]**2n,ab[1]**2n),sqhi=max(ab[0]**2n,ab[1]**2n);glo[j][j]+=floor(sq,D);ghi[j][j]+=ceil(sqhi,D);links++})}diag[j]=d0}
let shared=new Map,pairIntersections=0;
for(let j=0;j<n;j++)for(let i=j+1;i<n;i++){let A=st[j],B=st[i],onlyA=A.filter(x=>!occ[i].has(x)),onlyB=B.filter(x=>!occ[j].has(x)),kdiff=onlyA.length;if(kdiff>4)continue;assert(kdiff>=2,'same momentum no single');let Aonly=new Set(onlyA);
for(let {i:h,l,core}of holes[j]){let p=A[h],q=A[l],diff=kdiff-(Aonly.has(p)?1:0)-(Aonly.has(q)?1:0);if(diff>2)continue;let BX=onlyB.concat([p,q].filter(v=>occ[i].has(v)));assert(BX.length===diff+2,'B minus core');
function visit(c,d){if(!candidate(p,q,c,d,occ[j]))return;let miss=(occ[i].has(c)?0:1)+(occ[i].has(d)?0:1);if(miss!==2-diff)return;
let kc=K0-K[p]-K[q]+K[c]+K[d];if(kc===K0)return;assert(kc>=K0+2,'shared Q');let aa=getAmplitude(A,core,h,l,c,d);if(!aa[0]&&!aa[1])return;
let child=sort([...core,c,d]),setC=new Set(child),holesB=B.map((v,t)=>[v,t]).filter(([v])=>!setC.has(v)),newB=child.filter(v=>!occ[i].has(v));assert(holesB.length===2&&newB.length===2,'shared B diff');
let [bp,qi]=holesB[0],[bq,qj]=holesB[1],[bc,bd]=newB;assert(candidate(bp,bq,bc,bd,occ[i]),'B child');let bb=getAmplitude(B,pairCore(B,qi,qj),qi,qj,bc,bd);if(!bb[0]&&!bb[1])return;
let [lo,hi]=productRange(aa,bb,den(kc));glo[j][i]+=lo;ghi[j][i]+=hi;let key=pack(child);shared.set(key,(shared.get(key)||0)+1);pairIntersections++}
if(diff===2){for(let s=0;s<BX.length;s++)for(let t=s+1;t<BX.length;t++){let c=Math.min(BX[s],BX[t]),d=Math.max(BX[s],BX[t]);visit(c,d)}}
else if(diff===1){for(let c0 of BX){let s=sp(c0)===sp(p)?sp(q):sp(p),d0=other(p,q,c0,s);if(d0>=0)visit(Math.min(c0,d0),Math.max(c0,d0))}}
else {allPairs(p,q,occ[j],visit)}
}
glo[i][j]=glo[j][i];ghi[i][j]=ghi[j][i];
}
let childCount=links;for(let ed of shared.values()){let m=Math.round((1+Math.sqrt(1+8*ed))/2);assert(m*(m-1)/2===ed,'shared clique');childCount-=m-1}
let tailRow=Array(n).fill(0n);for(let group of cores.values())for(let [j,t]of group)for(let [l,u]of group)tailRow[j]+=ceil(t+u,2n); // independent AM-GM not max
let gersh=[],trace=0n;for(let j=0;j<n;j++){let d=diag[j]-E-ghi[j][j]-tailRow[j],r=0n;trace+=ghi[j][j]+tailRow[j];for(let i=0;i<n;i++)if(i!==j){assert(hlo[i][j]===hlo[j][i]&&hhi[i][j]===hhi[j][i],'H hermitian');let lo=hlo[j][i]-ghi[j][i],hi=hhi[j][i]-glo[j][i];r+=max(abs(lo),abs(hi))}gersh.push(d-r)}
let md=gersh.reduce(min),Dmin=den(K0+2),delta=2000000000000n,loss=ceil(delta*trace,Dmin-delta),newMargin=md-delta-loss;
out.push({shape,K0,count,dim:n,childCount,links,inner,zero,tailClasses:cores.size,pairIntersections,sharedCount:shared.size,diag:diag.map(String),glo:glo.map(r=>r.map(String)),ghi:ghi.map(r=>r.map(String)),hlo:hlo.map(r=>r.map(String)),hhi:hhi.map(r=>r.map(String)),tailRow:tailRow.map(String),gersh:gersh.map(String),minG:String(md),trace:String(trace),Dmin:String(Dmin),loss:String(loss),newMargin:String(newMargin),pass:md>0n&&newMargin>0n})
}
return {census:{up0:ups[38].length,up1:ups[39].length,dn0:dns[20].length,dn1:dns[21].length,sectors:groups.size,reps:reps.length},E:String(E),out}
}
function scalarCheck(){
const S=10n**12n,Q=10n**40n,ceil=(x,y)=>(x+y-1n)/y,root=n=>{if(n<2n)return n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let t=(r+n/r)>>1n;if(t>=r)return r;r=t}};
function atan(d,N){let lo=0n,hi=0n;for(let j=0;j<N;j++){let den=BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1),a=Q/den,b=ceil(Q,den);if(j%2){lo-=b;hi-=a}else{lo+=a;hi+=b}}let tail=ceil(Q,BigInt(2*N+1)*BigInt(d)**BigInt(2*N+1));return N%2?[lo-tail,hi]:[lo,hi+tail]}
let x=atan(5,60),y=atan(239,20),pi=[16n*x[0]-4n*y[1],16n*x[1]-4n*y[0]];let klo=100n*pi[0]*S/(13n*Q),Llo=root(26n*pi[0]*Q),Lhi=root(26n*pi[1]*Q)+1n,vl=10n*S*Q/Lhi,vu=ceil(10n*S*Q,Llo),self=-ceil(13n*3900264921n*vu,1000000000n),a=4n*24166097335305n/5n,b=5n*8677760000000n;if(klo<24166097335305n||vl<1106466806106n||vu>1106466806107n||self<-56101677711431n||a!==19332877868244n||b!==43388800000000n)throw Error('scalar');return{pi:pi.map(String),klo:String(klo),vl:String(vl),vu:String(vu),self:String(self),a:String(a),b:String(b)}
}
function auditAuthor(a){
const E=1191354434813977n,U=1191349434813977n,d=2000000000000n,A=19332877868244n,B=43388800000000n,h=1002499999999n,abs=x=>x<0n?-x:x,ceil=(x,y)=>(x+y-1n)/y;
const assert=(v,m)=>{if(!v)throw Error(m)};let reps=[...a.even.reps,...a.oddLargest.reps,...a.oddRest.reps],z=[],nonwin=[];
assert(reps.length===32,'author reps');
for(let r of reps){let n=r.dim,M=r.mat.map(row=>row.map(BigInt)),D=r.diag.map(BigInt),g=r.gersh.map(BigInt);assert(M.length===n&&M.every(x=>x.length===n),'matrix');let trace=0n;for(let i=0;i<n;i++){assert(M[i].every((v,j)=>v===M[j][i]),'sym');let gg=M[i][i]-M[i].reduce((s,v,j)=>s+(i===j?0n:abs(v)),0n);assert(gg===g[i]&&gg>0n,'gersh');let t=D[i]-E-M[i][i];assert(t>=BigInt(r.tailRow[i]),'no negative reserve');trace+=t}
let m=g.reduce((x,y)=>x<y?x:y),Dmin=A*BigInt(r.K0+2)+B-E,loss=ceil(d*trace,Dmin-d),newMargin=m-d-loss;assert(newMargin>0n,'+2 positive');let ref=a.trace.z.find(x=>x.shape===r.shape);assert(ref&&String(trace)===ref.tr&&String(m)===ref.m&&String(Dmin)===ref.d&&String(loss)===ref.loss&&String(newMargin)===ref.newMargin,'author trace exact');
let dd=5000000000000n,loss5=ceil(dd*trace,Dmin-dd),m5=m-dd-loss5;if(m5<0n)nonwin.push([r.shape,String(m5)]);z.push({shape:r.shape,trace:String(trace),m:String(m),Dmin:String(Dmin),loss:String(loss),newMargin:String(newMargin)})
}
let shell=[];for(let x=-8;x<=8;x++)for(let y=-8;y<=8;y++)shell.push(x*x+y*y);shell.sort((a,b)=>a-b);let pre=[0];for(let x of shell)pre.push(pre[pre.length-1]+x);
let field=[];for(let s=2;s<=13;s++){let K=pre[13+s]+pre[13-s],free=A*BigInt(K)+B,L=s===2?E+d:free>1200000000000000n?free:1200000000000000n,margin=L-BigInt(s)*h-U,ref=a.trace.field.find(x=>x.spin===s);assert(ref&&K===ref.K&&String(L)===ref.L&&String(margin)===ref.margin&&margin>0n,'field strict');field.push({s,K,L:String(L),margin:String(margin)})}
return{z,nonwin,field,absentMargin:String(A*60n+B-(E+d)),minNew:z.reduce((x,y)=>BigInt(x.newMargin)<BigInt(y.newMargin)?x:y)}
}
const fs=require('fs');let mode=process.argv[2]||"all";
if(mode==="scalar")console.log(JSON.stringify(scalarCheck()));
else if(mode==="author")console.log(JSON.stringify(auditAuthor(JSON.parse(fs.readFileSync(process.argv[3],'utf8')))));
else console.log(JSON.stringify(independentM2(mode)));

