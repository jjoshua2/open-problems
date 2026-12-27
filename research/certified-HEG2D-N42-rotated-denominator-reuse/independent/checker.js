function constants(){
const P=10n**26n,C=(n,d)=>(n+d-1n)/d;
function atan(q){let l=0n,h=0n;for(let j=0n;j<46n;j++){let den=(2n*j+1n)*q**(2n*j+1n),a=P/den,b=C(P,den);if(j%2n){l-=b;h-=a}else{l+=a;h+=b}}return[l,h+C(P,93n*q**93n)]}
let a=atan(5n),b=atan(239n),L=16n*a[0]-4n*b[1],H=16n*a[1]-4n*b[0],pl=314159265358979323846n,pu=pl+1n,scale=10n**6n;if(L<pl*scale||H>pu*scale)throw Error("pi");let donor=8889930000000n,bv=5n*donor;return {scale:String(P),L:String(L),H:String(H),pl:String(pl),pu:String(pu),donorScale1e12:String(donor),b:String(bv)}
}

function audit(z){
const S=10n**12n,P=10n**20n,C=(n,d)=>(n+d-1n)/d;const a=11967972013675n,b=44449650000000n,E1=1720260000000000n,E2=1725100000000000n,D=(k,e)=>a*BigInt(k)+b-e;
let errs=[],controls=[],norm=([x,y])=>x*x+y*y,minus=(p,q)=>p.map((x,j)=>x-q[j]),id=o=>o.s+":"+o.p.join(","),sumK=A=>A.reduce((s,r)=>s+norm(r.p),0),mom=A=>A.reduce(([x,y],r)=>[x+r.p[0],y+r.p[1]],[0,0]);let orb=[];for(let s=0;s<2;s++)for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)if(norm([x,y])<=5)orb.push({p:[x,y],s});const hf=orb.map(id).sort();
if(sumK(orb)!==136||orb.length!==42)errs.push("HF");
const key=A=>A.map(id).sort().join(";"),hkey=key(orb);let groups=new Map,deltaCount={3:0,4:0};for(let u of orb)for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++){let p=[x,y],d=norm(p)-norm(u.p);if(norm(p)<=5||d<3||d>4)continue;let k=minus(p,u.p).join(","),A=orb.filter(v=>id(v)!==id(u)).concat({p,s:u.s});if(!groups.has(k))groups.set(k,[]);groups.get(k).push(A);deltaCount[d]++}
let reps=new Map;for(let [k,states] of groups){let shape=k.split(",").map(Number).map(Math.abs).sort((x,y)=>y-x).join(",");if(!reps.has(shape))reps.set(shape,{k,states,count:0});reps.get(shape).count++}
let validQ=true,tailRows=[];function tailproof(A,M,d0){for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){let delta=minus(A[i].p,A[j].p).map(Math.abs);for(let k=0;k<2;k++)if(d0-2*delta[k]<0||(d0-2*delta[k])*M<Math.floor(delta[1-k]**2/2))return false}return a*BigInt(sumK(A)+129**2-d0*129)+b-E1>=0n&&2*129>d0}
for(let [shape,r]of reps){let row=z.nonzero.rows.find(x=>x.shape===shape),m=Math.max(...r.states.flat().flatMap(x=>x.p.map(Math.abs))),M=row.R+1-m,K=sumK(r.states[0]);if(!row||row.count!==r.count||row.dim!==r.states.length||r.states.some(A=>sumK(A)!==K))errs.push(["group",shape]);for(let A of r.states){if(!tailproof(A,M,12))errs.push(["tail",shape]);for(let sw of [false,true])for(let sx of [-1,1])for(let sy of [-1,1]){let T=A.map(v=>({s:v.s,p:sw?[sx*v.p[1],sy*v.p[0]]:[sx*v.p[0],sy*v.p[1]]})),k=mom(T).join(",");if(!groups.get(k)?.some(B=>key(B)===key(T)))errs.push(["sym",shape])}}tailRows.push({shape,K,m,M,R:row.R,count:r.count,dim:r.states.length})}
let trial=z.P0.states,q=z.P0.q.map(BigInt),exactN=q.reduce((s,x)=>s+x*x,0n);if(exactN!==BigInt(z.P0.N)||key(trial[0])!==hkey||new Set(trial.map(key)).size!==17)errs.push("trial norm");let selected=new Set;for(let i=0;i<orb.length;i++)for(let j=i+1;j<orb.length;j++)if(orb[i].s!==orb[j].s)for(let g of [[1,0],[-1,0],[0,1],[0,-1]]){let u={s:orb[i].s,p:orb[i].p.map((x,k)=>x+g[k])},v={s:orb[j].s,p:orb[j].p.map((x,k)=>x-g[k])};if(hf.includes(id(u))||hf.includes(id(v)))continue;let A=orb.filter((_,k)=>k!==i&&k!==j).concat(u,v);if(sumK(A)===142)selected.add(key(A))}
if(selected.size!==16||trial.slice(1).some(A=>!selected.has(key(A)))||trial.some(A=>mom(A).some(Boolean)||A.filter(x=>x.s===0).length!==21))errs.push("trial support");
for(let i=0;i<trial.length;i++)if(!tailproof(trial[i],9,i===0?10:12)||trial[i].flatMap(x=>x.p).some(x=>Math.abs(x)>2))errs.push(["tail trial",i]);
let loss=S-BigInt(z.P0.gamma),W=["res","resOutside","resFar"].reduce((t,k)=>t+BigInt(z.P0[k]),0n);const scale=(x,k)=>C(x*D(k,E1),D(k,E2));let tightLoss=C(loss*D(142,E1)*(-D(136,E2)),D(142,E2)*(-D(136,E1))),gamma=S-tightLoss;
let authLoss=C(scale(loss,142)*(-D(136,E2)),-D(136,E1)),authGamma=S-authLoss;
let m1=BigInt(z.P0.Hlo)-E1*exactN-C(W*S,BigInt(z.P0.gamma)),m2=BigInt(z.P0.Hlo)-E2*exactN-C(scale(W,142)*S,authGamma);
if(m1!==BigInt(z.P0.margin)||m2!==BigInt(z.reweighted.margin)||authGamma!==BigInt(z.reweighted.gamma)||m2<=0||gamma<=0||D(136,E1)>=0n||D(136,E2)>=0n||D(141,E2)<=0n)errs.push("reweight P0");let ne=[];
for(let r of z.nonzero.rows){let got=z.reweighted.rows.find(x=>x.shape===r.shape),diag=r.diag.map(BigInt),off=r.off.map(BigInt),gr=r.finiteGram.map(BigInt),tail=BigInt(r.tailTrace);if(BigInt(r.tail)*BigInt(r.dim)!==tail)errs.push(["trace",r.shape]);let e1=diag.map((x,i)=>x-E1-off[i]-gr[i]-tail),e2=diag.map((x,i)=>x-E2-off[i]-scale(gr[i]+tail,141));if(e1.some((x,i)=>x!==BigInt(r.margins[i])||x<=0n)||e2.some((x,i)=>x!==BigInt(got.margins[i])||x<=0n))errs.push(["nonzero margin",r.shape]);ne.push({shape:r.shape,e1:e1.map(String),e2:e2.map(String)})}
return{errs,deltaCount,groups:groups.size,representatives:tailRows,selected:selected.size,N:String(exactN),poles:[String(D(136,E1)),String(D(136,E2)),String(D(141,E2)),String(D(142,E2))],ratio141:[String(D(141,E1)),String(D(141,E2))],ratio142:[String(D(142,E1)),String(D(142,E2))],W:String(W),gamma2:String(gamma),authorGamma2:String(authGamma),margin1:String(m1),margin2:String(m2),tightMargin2:String(BigInt(z.P0.Hlo)-E2*exactN-C(scale(W,142)*S,gamma)),nonzero:ne}
}

function p0audit(z){
const S=10n**12n,P=10n**20n,C=(n,d)=>(n+d-1n)/d;const pl=314159265358979323846n,pu=pl+1n,root=n=>{if(n<0n)throw Error("negative");if(n===0n)return 0n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},sup=n=>{let x=root(n);return x*x===n?x:x+1n},k=100n*pl*S/(21n*P),ku=C(100n*pu*S,21n*P),ll=root(42n*pl*P),lu=root(42n*pu*P)+1n,vu=C(10n*S*P,ll),vl=10n*S*P/lu,selflo=-C(21n*3900264921n*vu,1000000000n),selfhi=-(21n*3900264919n*vl/1000000000n),A=k*4n/5n,b=44449650000000n,E=1720260000000000n;
const R=10,W=21,V=441,code=(x,y,s)=>s*V+(x+R)*W+y+R,decode=n=>{let s=(n/V)|0,v=n%V;return [(v/W|0)-R,v%W-R,s]},K=([x,y])=>x*x+y*y,dist=([x,y],[a,b])=>(x-a)**2+(y-b)**2,dec=Array.from({length:2*V},(_,i)=>decode(i)),states=z.P0.states.map(A=>A.map(v=>code(...v.p,v.s)).sort((a,b)=>a-b)),q=z.P0.q.map(BigInt),ref=states[0],refset=new Set(ref),rIndex=new Map(ref.map((v,i)=>[v,i])),keys=states.map(A=>A.join(",")),sel=new Map(keys.map((x,i)=>[x,i]));let amp=new Map;
function mag(d){if(!amp.has(d)){let l=root(BigInt(d)*P*P),u=l+1n; amp.set(d,[vl*P/u,C(vu*P,l)])}return amp.get(d)}
function diag(A){let N=A.reduce((x,v)=>x+K(dec[v]),0),l=BigInt(N)*k+selflo,h=BigInt(N)*ku+selfhi;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(dec[A[i]][2]===dec[A[j]][2]){let d=mag(dist(dec[A[i]],dec[A[j]]));l-=d[1];h-=d[0]}return {N,l,h}}
function signed(l,h,sg){return sg<0?[-h,-l]:[l,h]}function absI(l,h){return -l>h?-l:h}
const G=new Map,extras=[],classes=new Map,far=new Map,tailRows=[],di=states.map(diag),HV0=[0n,0n];let Hlo=0n,Hhi=0n,seen=0;
function weighted(rep,l,h,w){if(w<0n){rep[0]+=h*w;rep[1]+=l*w}else{rep[0]+=l*w;rep[1]+=h*w}}
function tail(K0,d0){let s=0n;for(let m=9n;m<=128n;m++)s+=C(vu*vu*8n*m,m*m*(A*(BigInt(K0)+2n*m*m-BigInt(d0)*m)+b-E));return s+C(vu*vu*8n,A*2n*128n**2n)}
for(let r=0;r<states.length;r++){
let src=states[r], set=new Set(src),Q=q[r],D=di[r];Hlo+=Q*Q*D.l;Hhi+=Q*Q*D.h;if(r===0)weighted(HV0,D.l,D.h,Q);else {let w=G.get(keys[r])??{K:D.N,a:[0n,0n]};weighted(w.a,D.l,D.h,Q);G.set(keys[r],w)}
let ec=new Map,ex=0n;for(let i=0;i<42;i++)for(let j=i+1;j<42;j++){
let p=dec[src[i]],v=dec[src[j]],st=src.filter((_,h)=>h!==i&&h!==j),restKey=st.join(","); // tail computed separately below to avoid per-pair arithmetic
for(let tx=-2*R;tx<=2*R;tx++){let ux=p[0]+tx,vx=v[0]-tx;if(Math.abs(ux)>R||Math.abs(vx)>R)continue;for(let ty=-2*R;ty<=2*R;ty++){let uy=p[1]+ty,vy=v[1]-ty;if(Math.abs(uy)>R||Math.abs(vy)>R)continue;let c=code(ux,uy,p[2]),d=code(vx,vy,v[2]);if(c>=d||set.has(c)||set.has(d))continue;let dd=tx*tx+ty*ty,ee=dist([ux,uy],v);if(p[2]===v[2]&&dd===ee)continue;let [l,h]=mag(dd);if(p[2]===v[2]){let [ll,hh]=mag(ee);l-=hh;h-=ll}
let arr=src.slice(),parity=0;let idx=arr.indexOf(src[i]);parity+=idx;arr.splice(idx,1);idx=arr.indexOf(src[j]);parity+=idx;arr.splice(idx,1);idx=arr.findIndex(x=>x>d);if(idx<0)idx=arr.length;parity+=idx;arr.splice(idx,0,d);idx=arr.findIndex(x=>x>c);if(idx<0)idx=arr.length;parity+=idx;arr.splice(idx,0,c);[l,h]=signed(l,h,parity%2?-1:1);let ky=arr.join(","),Kj=D.N-K(p)-K(v)+K([ux,uy])+K([vx,vy]),j0=sel.get(ky);if(j0!==undefined){if(j0>r){let z=[0n,0n];weighted(z,l,h,2n*Q*q[j0]);Hlo+=z[0];Hhi+=z[1]}if(j0===0&&r!==0)weighted(HV0,l,h,Q)}if(ky===keys[0])continue;
let rank=arr.filter(x=>!refset.has(x)).length;if(rank<=2){let x=G.get(ky)??{K:Kj,a:[0n,0n]};if(x.K!==Kj)throw Error("K mismatch");weighted(x.a,l,h,Q);G.set(ky,x)}else{let holes=ref.filter(x=>!arr.includes(x)).map(x=>rIndex.get(x)).join(","),v=absI(l,h);let term=C(v*v,A*BigInt(Kj)+b-E);ec.set(holes,(ec.get(holes)||0n)+term);ex+=term}seen++;
}}}
extras.push(String(ex));let w=Q<0n?-Q:Q;for(let [m,v]of ec)classes.set(m,(classes.get(m)||0n)+w*sup(v*S));let t=tail(D.N,r===0?10:12);tailRows.push(String(t));for(let i=0;i<42;i++)for(let j=i+1;j<42;j++){let key=src.filter((_,k)=>k!==i&&k!==j).join(",");far.set(key,(far.get(key)||0n)+w*sup(t*S))}
}
let W0=0n,reb=0n;for(let [id,x] of G){let den=A*BigInt(x.K)+b-E,[l,h]=x.a.map(v=>1000n*v),j=sel.get(id);if(j!==undefined){let t=q[j];l-=t>=0n?t*HV0[1]:t*HV0[0];h-=t>=0n?t*HV0[0]:t*HV0[1];reb+=C(t*t*S*S,den*1000000n)}let v=absI(l,h);W0+=C(v*v,den*1000000n)}
let sum=m=>[...m.values()].reduce((t,v)=>t+C(v*v,S),0n);
return {A:String(A),Hlo:String(Hlo),Hhi:String(Hhi),gamma:String(S-C((E-A*136n-b)*reb,S)),res:String(W0),resOutside:String(sum(classes)),resFar:String(sum(far)),G:G.size,classes:classes.size,farClasses:far.size,extra:extras,tail:tailRows,seen}
}

function nonzero(z){
const S=10n**12n,P=10n**20n,C=(x,y)=>(x+y-1n)/y,pl=314159265358979323846n,pu=pl+1n,root=n=>{if(n===0n)return 0n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},k=100n*pl*S/(21n*P),ll=root(42n*pl*P),lu=root(42n*pu*P)+1n,vu=C(10n*S*P,ll),vl=10n*S*P/lu,self=-C(21n*3900264921n*vu,1000000000n),a=k*4n/5n,b=44449650000000n,E=1720260000000000n,N=([x,y])=>x*x+y*y,dist=([x,y],[p,q])=>(x-p)**2+(y-q)**2;
let occ=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)if(N([x,y])<=5)occ.push([x,y]);let groups=new Map;
for(let h of occ)for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++){let p=[x,y],d=N(p)-N(h);if(N(p)<=5||d<3||d>4)continue;for(let s=0;s<2;s++){let j=[x-h[0],y-h[1]].join(",");if(!groups.has(j))groups.set(j,[]);groups.get(j).push({h,p,s})}}
let reps=new Map;for(let [j,v]of groups){let shape=j.split(",").map(Number).map(Math.abs).sort((a,b)=>b-a).join(",");if(!reps.has(shape))reps.set(shape,{states:v,count:0});reps.get(shape).count++}
let amp=new Map;function mag(d){if(!amp.has(d)){let l=root(BigInt(d)*P*P),u=l+1n;amp.set(d,[vl*P/u,C(vu*P,l)])}return amp.get(d)}
let all=[],errors=[];
for(let [shape,rep]of reps){let published=z.nonzero.rows.find(v=>v.shape===shape),R=published.R,W=2*R+1,V=W*W,code=([x,y],s)=>s*V+(x+R)*W+y+R,dec=Array.from({length:2*V},(_,n)=>{let s=n/V|0,v=n%V;return [v/W|0,v%W,s].map((x,j)=>j<2?x-R:x)}),ref=occ.flatMap(p=>[code(p,0),code(p,1)]).sort((a,b)=>a-b),states=rep.states.map(v=>ref.filter(j=>j!==code(v.h,v.s)).concat(code(v.p,v.s)).sort((a,b)=>a-b)),keys=states.map(v=>v.join(",")),ix=new Map(keys.map((x,j)=>[x,j])),columns=new Map,off=Array(states.length).fill(0n),diag=[],zero=0;
for(let [r,A]of states.entries()){let T=A.reduce((s,x)=>s+N(dec[x]),0),set=new Set(A),d=BigInt(T)*k+self;
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){let p=dec[A[i]],q=dec[A[j]];if(p[2]===q[2])d-=mag(dist(p,q))[1];let base=A.filter((_,k)=>k!==i&&k!==j);
for(let dx=-2*R;dx<=2*R;dx++){let ux=p[0]+dx,vx=q[0]-dx;if(Math.abs(ux)>R||Math.abs(vx)>R)continue;for(let dy=-2*R;dy<=2*R;dy++){let uy=p[1]+dy,vy=q[1]-dy;if(Math.abs(uy)>R||Math.abs(vy)>R)continue;let c=code([ux,uy],p[2]),d=code([vx,vy],q[2]);if(c>=d||set.has(c)||set.has(d))continue;let dd=dx*dx+dy*dy,ee=dist([ux,uy],q);if(p[2]===q[2]&&dd===ee){zero++;continue}let [l,h]=mag(dd),av=h;if(p[2]===q[2]){let [L,H]=mag(ee);av=h-L>H-l?h-L:H-l}let ky=base.concat(c,d).sort((a,b)=>a-b).join(","),Tj=T-N(p)-N(q)+N([ux,uy])+N([vx,vy]);if(ix.has(ky)){off[r]+=av;continue}if(Tj<141)throw Error("missing P");let x=columns.get(ky);if(!x){x={Tj,vec:Array(states.length).fill(0n)};columns.set(ky,x)}if(x.Tj!==Tj||x.vec[r]!==0n)throw Error("duplicate");x.vec[r]=av;
}}}
diag.push(d)}
let gr=Array(states.length).fill(0n),pc=Array(states.length).fill(0);for(let {Tj,vec} of columns.values()){let sum=vec.reduce((s,x)=>s+x,0n),den=a*BigInt(Tj)+b-E;for(let [i,v] of vec.entries())if(v){gr[i]+=C(v*sum,den);pc[i]++}}let m=Math.max(...states.flatMap(A=>A.flatMap(x=>dec[x].slice(0,2).map(Math.abs)))),K0=states[0].reduce((s,x)=>s+N(dec[x]),0),tail=0n;for(let n=BigInt(R+1-m);n<=128n;n++)tail+=C(861n*vu*vu*8n*n,n*n*(a*(BigInt(K0)+2n*n*n-12n*n)+b-E));tail+=C(861n*vu*vu*8n,a*2n*128n**2n);let trace=BigInt(states.length)*tail;
let row={shape,count:rep.count,dim:states.length,R,links:columns.size,percol:pc,zero,diag:diag.map(String),off:off.map(String),finiteGram:gr.map(String),tail:String(tail),tailTrace:String(trace),margins:diag.map((v,i)=>String(v-E-off[i]-gr[i]-trace))};for(let k in row)if(JSON.stringify(row[k])!==JSON.stringify(published[k]))errors.push([shape,k,row[k],published[k]]);all.push(row);
}
return{errors,all}
}

if(typeof module!=='undefined')module.exports={constants,audit,p0audit,nonzero};
