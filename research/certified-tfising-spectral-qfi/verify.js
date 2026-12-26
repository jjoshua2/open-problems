function verify(src,anchors){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
function p(s){s=String(s);if(s.includes("/"))return Q(...s.split("/"));if(s.includes(".")){let z=s[0]==="-";if(z)s=s.slice(1);let [a,b]=s.split(".");return Q((z?-1n:1n)*BigInt((a||"0")+b),10n**BigInt(b.length))}return Q(s)}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],max=(a,b)=>cmp(a,b)>=0n?a:b,min=(a,b)=>cmp(a,b)<=0n?a:b,pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),fmt=a=>a[1]===1n?String(a[0]):a.join("/"),sum=a=>a.reduce(add,Q(0)),assert=(a,m)=>{if(!a)throw Error(m)};const Z=Q(0),O=Q(1),D=10n**30n,E=10n**12n;
function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}
const ce=(a,d=D)=>neg(fl(neg(a),d));
function isqrt(n){if(n<0n)throw Error("sqrt");if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const sqrtlo=a=>Q(isqrt(a[0]*D*D/a[1]),D),sqrthi=a=>add(sqrtlo(a),Q(1,D));
const expcache=new Map;
function exm(a){let k=fmt(a);if(expcache.has(k))return expcache.get(k);assert(cmp(a,Z)>=0n,"exp minus");let n=0;while(cmp(a,O)>0n){a=div(a,Q(2));n++}let t=O,s=O,l,u;for(let j=1;j<=34;j++){t=mul(t,div(a,Q(j)));s=j%2?sub(s,t):add(s,t);if(j===33)l=fl(s);if(j===34)u=ce(s)}for(let j=0;j<n;j++){l=fl(pow(l,2));u=ce(pow(u,2));}let out=[l,u];expcache.set(k,out);return out}
function checkLn2(){let x=p(".693148"),s=O,t=O;for(let j=1;j<=20;j++){t=mul(t,div(x,Q(j)));s=add(s,t)}assert(cmp(s,Q(2))>0n,"ln2 upper")}checkLn2();
function tanhlo(a){let u=exm(mul(Q(2),a))[1];return max(Z,div(sub(O,u),add(O,u)))}
const grid=[".025",".05",".075",".1",".125",".15",".175",".2",".25",".3",".4",".5","1"].map(p);
function cut(h,B,k,T){let beta=div(O,T),best=Z,arg=Z;for(let s of [...grid.filter(x=>cmp(x,beta)<=0n),beta]){let f=fl(mul(exm(mul(Q(2*B),s))[0],pow(tanhlo(mul(h,s)),k)));if(cmp(f,best)>0n){best=f;arg=s}}return{best,arg}}

function tileUpper(h,L){let tiles=[];for(let k of [2,3]){let sites=k*k,edges=[];for(let x=0;x<k;x++)for(let y=0;y<k;y++){let i=x*k+y;if(x+1<k)edges.push([i,i+k]);if(y+1<k)edges.push([i,i+1]);}
let N=1<<sites,den=h[1],shift=BigInt(sites)*h[0]+BigInt(edges.length)*den,v=Array.from({length:N},(_,i)=>i===0?1n:0n),pop=b=>{let s=0;while(b){b&=b-1;s++}return s};
function H(v){return v.map((x,i)=>-h[0]*BigInt(sites-2*pop(i))*x-den*edges.reduce((a,[j,k])=>a+v[i^(1<<j)^(1<<k)],0n))}
for(let j=0;j<42;j++){let w=H(v);v=v.map((x,i)=>shift*x-w[i])}
let hv=H(v),norm=v.reduce((a,x)=>a+x*x,0n),en=Q(v.reduce((a,x,i)=>a+x*hv[i],0n),norm*den);assert(v.every((x,i)=>pop(i)%2===0||x===0n),"tile parity");
let n=L*L,m=Math.floor(L/k),s=m*k,nt=m*m,nd=Math.floor(s*(L-s)/2)+Math.floor((L-s)*L/2),sing=n-sites*nt-2*nd;assert(sites*nt+2*nd+sing===n&&sing>=0&&sing<=2,"tile cover");
let dim=neg(sqrtlo(add(O,mul(Q(4),pow(h,2))))),upper=div(add(add(mul(Q(nt),en),mul(Q(nd),dim)),mul(Q(-sing),h)),Q(n));tiles.push({k,upper,tile:fmt(en),nt,nd,sing,norm:String(norm)})}
let best=tiles.reduce((a,b)=>cmp(a.upper,b.upper)<0n?a:b);return {...best,all:tiles.map(t=>({...t,upper:fmt(ce(t.upper,E))}))}}
const qfi=(F,M,T)=>div(div(F,T),sqrthi(add(O,div(M,mul(Q(4),mul(F,pow(T,2)))))));
const wy=(F,M,T)=>div(div(F,mul(Q(8),T)),sqrthi(add(O,div(M,mul(Q(16),mul(F,pow(T,2)))))));
function geometry(L){let deg=[],edges=[];for(let i=0;i<L*L;i++){let x=Math.floor(i/L),y=i%L,a=[];for(let [dx,dy]of [[1,0],[-1,0],[0,1],[0,-1]])if(x+dx>=0&&x+dx<L&&y+dy>=0&&y+dy<L)a.push((x+dx)*L+y+dy);deg.push(a.length);for(let j of a)if(j>i)edges.push([i,j])}let M=new Map;for(let [i,j]of edges){let d=deg[i]+deg[j]-1;M.set(d,(M.get(d)||0)+1)}let dm=new Map;for(let d of deg)dm.set(d,(dm.get(d)||0)+1);assert(edges.length===2*L*(L-1)&&deg.reduce((a,b)=>a+b,0)===2*edges.length,"open graph");return{N:L*L,b:edges.length,site:[...dm],pair:[...M],deficit:4*L}}
function lookup(id){let A=src.filter(x=>x.id===id);assert(A.length===2&&A[0].sha===A[1].sha&&A.every(x=>x.model==="TFIsing"&&x.lattice==="square"),"source "+id);return A[0]}
const target=["TFIsing/square_inf_3.04438","TFIsing/square_256_P_3.05","TFIsing/square_64_O_3",...[121,441].flatMap(n=>[3,3.5,4].map(h=>"TFIsing/square_"+n+"_O_"+h))];let rows=[];
for(let id of target){let a=lookup(id),h=p(a.params.h),op=a.boundary==="O",L=op?Math.sqrt(a.n_sites):0,g=op?geometry(L):{N:1,b:2,site:[[4,1]],pair:[[7,2]],deficit:0},b=p(g.b),N=p(g.N),w=div(b,N),d=anchors.lower[id];assert(d,"lower missing");let EL=p(d),EU=anchors.upper[id]?p(anchors.upper[id]):null,tile=null;
if(!EU){assert(op&&g.N%2===1,"odd dimer");let dim=div(add(mul(Q(-(g.N-1)/2),sqrtlo(add(O,mul(Q(4),pow(h,2))))),neg(h)),N),x=min(O,div(h,mul(Q(2),w))),prod=neg(add(mul(w,sub(O,pow(x,2))),mul(h,x)));tile=tileUpper(h,L);EU=min(min(dim,prod),tile.upper)}EU=ce(EU,E);
assert(cmp(EL,EU)<=0n,"energy interval");
for(let nameT of [".01",".025",".05",".055",".06",".065",".07",".0725",".075",".08",".085",".09",".1",".5","2","4"]){let T=p(nameT),energyU=add(EU,mul(T,p(".693148"))),uCut=g.site.map(([d,c])=>({d,c,...cut(h,d,1,T)})),pairCut=g.pair.map(([d,c])=>({d,c,...cut(h,d,2,T)})),xCut=div(sum(uCut.map(r=>mul(Q(r.c),r.best))),N),pCut=div(sum(pairCut.map(r=>mul(Q(r.c),r.best))),N);
// mean bond ZZ and site X anticommute after incidence weighting only if degrees equal; for arbitrary open use only exact energy -w-hx.
let xEnergy=max(Z,div(sub(neg(energyU),w),h));let xCircle=Z;if(!op){let A=neg(energyU),r=add(pow(w,2),pow(h,2));if(cmp(A,w)>0n&&cmp(pow(A,2),r)<=0n)xCircle=max(Z,div(sub(mul(h,A),mul(w,sqrthi(sub(r,pow(A,2))))),r));}
// for open can use degree-weighted x' and bound difference <=deficit/(2b), but simple secants suffice.
let sec=Z,secID=null;if(op)for(let [s,v]of Object.entries(anchors.lower)){if(!s.startsWith("TFIsing/square_"+g.N+"_O_"))continue;let q=lookup(s),hp=p(q.params.h);if(cmp(hp,h)>=0n)continue;let y=div(sub(sub(p(v),mul(T,p(".693148"))),EU),sub(h,hp));if(cmp(y,sec)>0n){sec=y;secID=s}}
let x=fl(max(xCut,max(xEnergy,max(xCircle,sec))),E);assert(cmp(x,Z)>0n&&cmp(x,O)<=0n,"site x");
let pComm=max(Z,sub(sub(mul(Q(4),x),div(Q(g.deficit),N)),w)),P=fl(max(pCut,pComm),E);assert(cmp(P,Z)>0n&&cmp(P,w)<=0n,"pair floor");
let FL=mul(mul(Q(4),h),x),A=min(add(h,mul(Q(2),w)),sub(mul(Q(-2),EL),mul(h,x))),Mlocal=mul(mul(Q(16),pow(h,2)),A),M0=mul(mul(Q(16),pow(h,2)),sub(A,mul(Q(2),P))),Mnorm=mul(mul(Q(16),pow(h,2)),add(h,mul(Q(2),w))),MQ=mul(mul(Q(16),pow(h,2)),add(A,mul(Q(2),w))),gap=mul(mul(Q(16),h),P),gapDirect=mul(mul(Q(16),h),max(pCut,max(Z,sub(Q(4),div(add(div(Q(g.deficit),N),w),x)))));assert(cmp(M0,Z)>0n&&cmp(M0,Mlocal)<0n&&cmp(Mlocal,Mnorm)<=0n,"moment bounds");
let M5=mul(Q(500),mul(pow(mul(mul(Q(4),h),add(h,Q(4))),2),add(h,Q(4)))),
q0=fl(qfi(FL,M0,T),E),qbase=fl(qfi(FL,Mlocal,T),E),qnorm=fl(qfi(FL,Mnorm,T),E),qQ=fl(qfi(FL,MQ,T),E);
assert(cmp(q0,qbase)>0n&&cmp(qbase,qnorm)>=0n,"QFI gain");
let r={id,h:fmt(h),T:fmt(T),cold_uniform:p(nameT)[0]*10n<=p(nameT)[1],N:op?g.N:a.n_sites,B_per_site:fmt(w),EL:fmt(EL),EU:fmt(EU),tile:tile?{...tile,upper:fmt(ce(tile.upper,E))}:null,x:fmt(x),x_cut:fmt(fl(xCut,E)),x_energy:fmt(fl(xEnergy,E)),x_circle:fmt(fl(xCircle,E)),x_secant:fmt(fl(sec,E)),secant_source:secID,pair_sum_per_site:fmt(P),pair_cut:fmt(fl(pCut,E)),pair_commuting:fmt(fl(pComm,E)),cut_site:uCut.map(r=>({degree:r.d,count:r.c,s:fmt(r.arg),lower:fmt(fl(r.best,E))})),cut_pair:pairCut.map(r=>({touching:r.d,count:r.c,s:fmt(r.arg),lower:fmt(fl(r.best,E))})),F_lower:fmt(fl(FL,E)),M3_mean_local_upper:fmt(ce(Mlocal,E)),M3_uniform_upper:fmt(ce(M0,E)),M3_checker_upper:fmt(ce(MQ,E)),M3_norm_comparator:fmt(ce(Mnorm,E)),normalized_second_moment_checker_minus_uniform_lower:fmt(fl(gapDirect,E)),M5_uniform_upper:fmt(ce(M5,E)),QFI_uniform_per_site_lower:fmt(q0),QFI_local_mean_lower:fmt(qbase),QFI_checker_per_site_lower:fmt(qQ),QFI_uniform_norm_comparator:fmt(qnorm),WY_uniform_per_site_lower:fmt(fl(wy(FL,M0,T),E)),no_pair_moment_reserve_QFI_comparator:fmt(qbase),commuting_pair_win:cmp(pComm,pCut)>0n,energy_reserve_win:cmp(Mlocal,Mnorm)<0n,conventional_depth1_witness_nonwin:cmp(q0,Q(4))<=0n};rows.push(r)
}}
return{rows,counts:{rows:rows.length,commuting_pair_wins:rows.filter(x=>x.commuting_pair_win).length,energy_reserve_wins:rows.filter(x=>x.energy_reserve_win).length,QFI_strict:rows.filter(x=>cmp(p(x.QFI_uniform_per_site_lower),p(x.no_pair_moment_reserve_QFI_comparator))>0n).length,depth_nonwins:rows.filter(x=>x.conventional_depth1_witness_nonwin).length}};
}
if(typeof require!=="undefined"&&require.main===module){let f=require("fs");console.log(JSON.stringify(verify(...process.argv.slice(2).map(x=>JSON.parse(f.readFileSync(x,"utf8")))),null,2))}
